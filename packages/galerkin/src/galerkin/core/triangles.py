# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Checks and element data for conforming P1 triangle meshes.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``triangle_geometry`` keeps its validated output in a small cache keyed by the
mesh content (see ``GEOMETRY_CACHE_ENTRIES``), so the solvers that check the
same mesh repeatedly validate it once.
"""
import hashlib
import itertools
import threading
from collections import OrderedDict

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from ..mesh import Mesh
from .backend import is_live
from .checks import real_array

# Validated geometries kept, least recently used first. One entry holds copies
# of the node and triangle arrays, the areas, the boundary set and the labels: a
# few MB for a mesh of 30k nodes. Eight entries cover the meshes a coupled
# workflow or a test module alternates between without holding every mesh of a
# convergence study.
GEOMETRY_CACHE_ENTRIES = 8
_geometry_cache = OrderedDict()
_edge_cache = OrderedDict()
_geometry_lock = threading.Lock()


def clear_geometry_cache():
    """Forget every cached ``triangle_geometry`` result."""
    with _geometry_lock:
        _geometry_cache.clear()
        _edge_cache.clear()


def _content_key(nodes, triangles, extra):
    """Key of a mesh's content, or None when the arrays must go through the checks first.

    The SHA-256 of each array's dtype, shape and C-order bytes, with ``extra``
    (the orientation flag, or the node count of an edge table) beside it: two
    meshes share a key exactly when their coordinates and connectivity are
    byte-identical, so a mesh changed in place (``mesh.nodes += origin``) is
    validated afresh and a mesh of another dtype never reuses a result.
    JAX/PyTorch arrays, booleans and non-numeric dtypes are left to the checks,
    which refuse them.
    """
    if is_live(nodes) or is_live(triangles):
        return None
    try:
        nodes, triangles = np.asarray(nodes), np.asarray(triangles)
    except (TypeError, ValueError):
        return None
    if nodes.dtype.kind not in "iuf" or triangles.dtype.kind not in "iu":
        return None
    digest = hashlib.sha256()
    for array in (nodes, triangles):
        digest.update(repr((array.dtype.str, array.shape)).encode("ascii"))
        digest.update(np.ascontiguousarray(array).tobytes())
    return digest.digest(), extra


def overlap_pairs(centers, radii, block=4096):
    """Arrays (lo, hi), lo < hi, sorted by lo then hi: every pair whose interiors may overlap.

    radii are each triangle's largest centroid-to-vertex distance. Interiors can
    overlap only if |c_i - c_k| < r_i + r_k <= 2*max(r_i, r_k), so querying each
    centroid with twice its own radius finds every such pair from its larger
    triangle, and the work follows the local triangle size, not the largest
    triangle. The 1e-12 margin keeps a pair at exactly that bound, where the
    tree and numpy may round the distance differently. Centroids are queried in
    blocks and each found pair is kept only as one int64 key, so memory follows
    the number of pairs, not the tree's Python lists for the whole mesh.
    """
    count = len(centers)
    tree, keys = cKDTree(centers), [np.zeros(0, dtype=np.int64)]
    for start in range(0, count, block):
        stop = min(start+block, count)
        found = tree.query_ball_point(centers[start:stop], 2*radii[start:stop]*(1+1e-12))
        # repeat counts as intp: np.repeat refuses int64 counts where intp is 32-bit (wasm32)
        sizes = np.fromiter(map(len, found), dtype=np.intp, count=stop-start)
        rows = np.repeat(np.arange(start, stop, dtype=np.int64), sizes)
        cols = np.fromiter(itertools.chain.from_iterable(found), dtype=np.int64, count=len(rows))
        del found
        keep = rows != cols
        rows, cols = rows[keep], cols[keep]
        keys.append(np.minimum(rows, cols)*count+np.maximum(rows, cols))
    # A pair found from both sides appears twice. Sorting and dropping repeats
    # is much faster than np.unique on these keys.
    key = np.concatenate(keys)
    del keys
    key.sort()
    return np.divmod(key[np.diff(key, prepend=-1) != 0], count)


def overlap_candidates(centers, radii, block=4096):
    """Yield (i, ids), ids > i ascending: the pairs of ``overlap_pairs`` grouped by their lower index."""
    lo, hi = overlap_pairs(centers, radii, block=block)
    bounds = np.searchsorted(lo, np.arange(len(centers)+1))
    for i in np.flatnonzero(bounds[1:] > bounds[:-1]):
        yield int(i), hi[bounds[i]:bounds[i+1]]


def _close_pairs(q, centers, radii, block):
    """Yield arrays (lo, hi), lo < hi: once each, every pair whose interiors may overlap.

    A pair closer than r_i + r_k <= 2*max(r_i, r_k) is found from its larger triangle
    (``overlap_pairs``) and kept from that side only, the higher index deciding between
    equal radii, so no list of all pairs is needed to drop repeats. A pair with disjoint
    or touching coordinate boxes is left out: its interiors cannot overlap. In a mesh of
    flat cells those are most of the pairs.
    """
    count = len(centers)
    tree = cKDTree(centers)
    low, high = q.min(axis=1), q.max(axis=1)
    for start in range(0, count, block):
        stop = min(start+block, count)
        found = tree.query_ball_point(centers[start:stop], 2*radii[start:stop]*(1+1e-12))
        sizes = np.fromiter(map(len, found), dtype=np.intp, count=stop-start)
        rows = np.repeat(np.arange(start, stop, dtype=np.int64), sizes)
        cols = np.fromiter(itertools.chain.from_iterable(found), dtype=np.int64, count=len(rows))
        del found
        a, b = radii[rows], radii[cols]
        keep = (a > b) | ((a == b) & (rows > cols))
        for d in range(2):
            keep &= (low[rows, d] < high[cols, d]) & (low[cols, d] < high[rows, d])
        rows, cols = rows[keep], cols[keep]
        lo, hi = np.minimum(rows, cols), np.maximum(rows, cols)
        keep = np.linalg.norm(centers[hi]-centers[lo], axis=1) < radii[hi]+radii[lo]
        yield lo[keep], hi[keep]


def _close_pairs_with(chosen, q, centers, radii, block):
    """Yield arrays (lo, hi): the pairs of ``_close_pairs`` with a triangle of ``chosen`` (ascending indices), once each."""
    count = len(centers)
    in_chosen = np.zeros(count, dtype=bool)
    in_chosen[chosen] = True
    low, high = q.min(axis=1), q.max(axis=1)
    # from the larger triangle of a pair, as in _close_pairs: any triangle against the chosen, then a chosen one against the rest
    for rows_of, cols_of, repeated in ((np.arange(count), chosen, False), (chosen, np.arange(count), True)):
        tree = cKDTree(centers[cols_of])
        for start in range(0, len(rows_of), block):
            some = rows_of[start:start+block]
            found = tree.query_ball_point(centers[some], 2*radii[some]*(1+1e-12))
            sizes = np.fromiter(map(len, found), dtype=np.intp, count=len(some))
            rows = np.repeat(some.astype(np.int64), sizes)
            cols = cols_of[np.fromiter(itertools.chain.from_iterable(found), dtype=np.int64, count=len(rows))]
            del found
            a, b = radii[rows], radii[cols]
            keep = (a > b) | ((a == b) & (rows > cols))
            if repeated:
                keep &= ~in_chosen[cols]
            for d in range(2):
                keep &= (low[rows, d] < high[cols, d]) & (low[cols, d] < high[rows, d])
            rows, cols = rows[keep], cols[keep]
            lo, hi = np.minimum(rows, cols), np.maximum(rows, cols)
            keep = np.linalg.norm(centers[hi]-centers[lo], axis=1) < radii[hi]+radii[lo]
            yield lo[keep], hi[keep]


def _boundary_triangles(t, det, counts, slots):
    """The triangles with an exterior edge, ascending, or None when two triangles with a common edge lie on one side of it.

    With every triangle taken counter-clockwise and every inner edge run through once each way, the number of triangles over
    a point is the winding number of the exterior edges around it. It changes only across an exterior edge, by one, and is 0
    far away. So where two triangles overlap, the region covered twice ends at an exterior edge with a second triangle over
    the one it belongs to: a mesh has an overlap exactly when a triangle with an exterior edge overlaps another one."""
    first = np.cumsum(counts)-counts
    inner = first[counts == 2]
    forward = (t < np.roll(t, -1, axis=1)) == (det > 0)[:, None]
    forward = forward.ravel()
    if np.any(forward[slots[inner]] == forward[slots[inner+1]]):
        return None
    return np.unique(slots[first[counts == 1]]//3)


def _interiors_overlap(q, centers, radii, block=512, chunk=1 << 16, chosen=None):
    """Whether any two triangles' interiors overlap: a separating-axis test on every candidate pair, or on those with a
    triangle of ``chosen``.

    A pair (i, k) of ``_close_pairs`` is kept when the centroid distance is below r_i + r_k, then the
    six edge normals of both triangles, taken relative to centroid i, are tried
    as separating axes; the interiors overlap when the projections overlap on
    every axis by more than 1e-12 of the larger radius. The pairs are found
    block by block, so memory follows the block, not the mesh, and tested in
    chunks: where thousands of triangles meet at a node, one block has millions.

    The x and y coordinates are kept in separate contiguous arrays and every
    projection is ``x*a_x + y*a_y``, the same two products and one sum as a
    two-term dot product, with maxima and minima over the three vertices taken
    pairwise: exact operations, so the overlaps are those of a stacked
    ``einsum`` and ``max``/``min`` over the vertex axis, several times faster.
    """
    qx, qy = np.ascontiguousarray(q[..., 0]), np.ascontiguousarray(q[..., 1])
    cx, cy = centers[:, 0], centers[:, 1]
    pairs = _close_pairs(q, centers, radii, block) if chosen is None else _close_pairs_with(chosen, q, centers, radii, block)
    for lo, hi in pairs:
        for start in range(0, len(lo), chunk):
            i, k = lo[start:start+chunk], hi[start:start+chunk]
            here = qx[i]-cx[i][:, None], qy[i]-cy[i][:, None]
            other = qx[k]-cx[i][:, None], qy[k]-cy[i][:, None]
            # Edge e runs from vertex e to e+1; its normal (-dy, dx) is an axis.
            dx, dy = (np.concatenate([np.roll(a, -1, axis=1)-a, np.roll(b, -1, axis=1)-b], axis=1)
                      for a, b in zip(here, other))
            ax, ay = -dy, dx
            length = np.sqrt(ax*ax+ay*ay)
            ax, ay = ax/length, ay/length
            (a_max, a_min), (b_max, b_min) = (_projection_bounds(x, y, ax, ay) for x, y in (here, other))
            overlap = np.minimum(a_max, b_max)-np.maximum(a_min, b_min)
            if np.any(np.all(overlap > 1e-12*np.maximum(radii[i], radii[k])[:, None], axis=1)):
                return True
    return False


def _projection_bounds(x, y, ax, ay):
    """Largest and smallest projection of three vertices (P, 3) on each axis (P, A): two (P, A)."""
    v0, v1, v2 = (x[:, j, None]*ax+y[:, j, None]*ay for j in range(3))
    return np.maximum(np.maximum(v0, v1), v2), np.minimum(np.minimum(v0, v1), v2)


def edge_table(triangles, nodes):
    """The edges of a (T, 3) triangle array: (edges, counts, slots), cached by content.

    The boundary samplers look selected edges up here instead of rebuilding an
    owner table over every triangle, so the table is kept under the content of
    ``triangles`` (and ``nodes``) in a cache bounded like the geometry cache and
    returned read-only; ``clear_geometry_cache`` empties it too.

    ``edges`` (E, 2), int64 whatever the integer type of ``triangles``, lists each
    distinct edge once as (low, high) node, sorted by low*nodes+high; ``counts`` (E,) is the number of triangles that contain
    it; ``slots`` (3T,) the flat index 3*triangle+local edge of every
    occurrence, grouped by edge in that order (local edge e joins vertices e and
    e+1 mod 3, so the vertex opposite slot k is triangle k//3's vertex
    (k%3+2)%3). Within a group the triangles ascend: ``slots[first]//3`` is the
    lowest triangle containing an edge, its only one on the boundary.
    """
    t = np.asarray(triangles)
    key = _content_key(np.zeros(0), t, nodes) if t.dtype.kind in "iu" else None
    if key is not None:
        with _geometry_lock:
            found = _edge_cache.get(key)
            if found is not None:
                _edge_cache.move_to_end(key)
                return found
    # 64-bit keys: low*nodes+high passes 2**31 above 46,340 nodes, and where the triangles
    # are 32-bit (the default integer of wasm32, or an int32 array anywhere) the product
    # wraps without a warning and divmod then returns edges that are not in the mesh
    first = t.astype(np.int64)
    second = np.roll(first, -1, axis=1)
    flat = (np.minimum(first, second)*nodes+np.maximum(first, second)).ravel()
    unique, inverse, counts = np.unique(flat, return_inverse=True, return_counts=True)
    table = np.column_stack(np.divmod(unique, nodes)), counts, np.argsort(inverse.ravel(), kind="stable")
    for array in table:
        array.flags.writeable = False
    if key is not None:
        with _geometry_lock:
            _edge_cache[key] = table
            _edge_cache.move_to_end(key)
            while len(_edge_cache) > GEOMETRY_CACHE_ENTRIES:
                _edge_cache.popitem(last=False)
    return table


def _split_vertices(t, counts, slots, nodes):
    """The vertices whose triangles do not form one fan joined through shared edges; none for a sound mesh.

    Each triangle corner (triangle, vertex) is a node of a graph; an interior
    edge links the corners its two triangles have at each of its endpoints.
    Corners of different vertices are never linked, so the fans are connected
    exactly when the graph has one component per mesh vertex. Two triangles
    both containing a vertex and sharing an edge share an edge at that vertex
    (otherwise they would be the same triangle), so this is the depth-first
    search over each vertex's incident triangles, restricted to its own edges.
    """
    corner = np.arange(3*len(t)).reshape(len(t), 3)
    ahead = np.roll(corner, -1, axis=1)
    low_first = t <= np.roll(t, -1, axis=1)
    low = np.where(low_first, corner, ahead).ravel()
    high = np.where(low_first, ahead, corner).ravel()
    shared = slots[np.repeat(counts == 2, counts)].reshape(-1, 2)
    rows = np.concatenate([low[shared[:, 0]], high[shared[:, 0]]])
    cols = np.concatenate([low[shared[:, 1]], high[shared[:, 1]]])
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(3*len(t), 3*len(t)))
    components, label = connected_components(graph, directed=False)
    if components == nodes:
        return np.empty(0, dtype=int)
    fans = np.unique(np.stack([t.ravel(), label], axis=1), axis=0)
    return np.flatnonzero(np.bincount(fans[:, 0], minlength=nodes) > 1)


def _splits_edge(p, a, b, node):
    """The scalar test: ``node`` lies strictly inside the segment from ``a`` to ``b``."""
    v = p[b]-p[a]
    length = np.linalg.norm(v)
    w = p[node]-p[a]
    s = w@v/(length*length)
    return 1e-12 < s < 1-1e-12 and abs(v[0]*w[1]-v[1]*w[0]) <= 1e-12*length*length


def _node_inside_edge(p, edges, band=1e-9):
    """Whether some node lies strictly inside some edge: a hanging node of a nonconforming mesh.

    One ball query finds, for every edge, the nodes within half its length of its
    midpoint (with the 1e-12 margin); the edge's own ends are dropped. A node is
    inside when its parameter s along the edge is in (1e-12, 1-1e-12) and its
    cross product with the edge is at most 1e-12 of the squared length. These
    values are computed for all candidates at once; where one is within
    ``band`` of its threshold the scalar expressions decide, so the vectorised
    arithmetic (which may differ from the scalar one in the last bit) never
    changes a decision.
    """
    a, b = edges[:, 0], edges[:, 1]
    v = p[b]-p[a]
    length = np.linalg.norm(v, axis=1)
    found = cKDTree(p).query_ball_point((p[a]+p[b])/2, length/2*(1+1e-12))
    # repeat counts as intp, as in overlap_pairs
    sizes = np.fromiter(map(len, found), dtype=np.intp, count=len(found))
    edge = np.repeat(np.arange(len(edges)), sizes)
    node = np.fromiter(itertools.chain.from_iterable(found), dtype=np.int64, count=len(edge))
    del found
    keep = (node != a[edge]) & (node != b[edge])
    edge, node = edge[keep], node[keep]
    w, ve, l2 = p[node]-p[a[edge]], v[edge], (length*length)[edge]
    s = (w[:, 0]*ve[:, 0]+w[:, 1]*ve[:, 1])/l2
    cross = np.abs(ve[:, 0]*w[:, 1]-ve[:, 1]*w[:, 0])
    inside = (1e-12 < s) & (s < 1-1e-12) & (cross <= 1e-12*l2)
    near = (np.abs(s-1e-12) <= band) | (np.abs(s-(1-1e-12)) <= band) | (np.abs(cross-1e-12*l2) <= band*l2)
    if np.any(inside & ~near):
        return True
    return any(_splits_edge(p, a[e], b[e], k) for e, k in zip(edge[near], node[near]))


def triangle_geometry(mesh, *, counterclockwise=True):
    """Check a P1 triangle mesh and return (nodes, triangles, area, boundary, components, labels).

    The mesh must be a conforming manifold without unused or coincident nodes,
    duplicate or overlapping triangles, hinges or hanging nodes. With
    ``counterclockwise`` every triangle must be counter-clockwise; otherwise
    either orientation is accepted. ``boundary`` is the set of exterior nodes,
    ``labels`` the connected component of each node.

    A result is cached under the content of ``mesh.nodes`` and ``mesh.triangles``
    (``GEOMETRY_CACHE_ENTRIES`` meshes, least recently used dropped), so the
    same mesh is checked once however many solver calls it enters. Every call
    returns its own copies: changing them never changes a later result.
    """
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    key = _content_key(mesh.nodes, mesh.triangles, bool(counterclockwise))
    if key is not None:
        with _geometry_lock:
            found = _geometry_cache.get(key)
            if found is not None:
                _geometry_cache.move_to_end(key)
        if found is not None:
            return _copies(found)
    result = _validated_geometry(mesh, counterclockwise)
    if key is not None:
        with _geometry_lock:
            _geometry_cache[key] = result
            _geometry_cache.move_to_end(key)
            while len(_geometry_cache) > GEOMETRY_CACHE_ENTRIES:
                _geometry_cache.popitem(last=False)
    return _copies(result)


def _copies(result):
    p, t, area, boundary, count, labels = result
    return p.copy(), t.copy(), area.copy(), set(boundary), count, labels.copy()


def _validated_geometry(mesh, counterclockwise):
    """The checks behind ``triangle_geometry``, on a mesh not seen before."""
    p, t = real_array(mesh.nodes, "mesh.nodes"), np.array(mesh.triangles)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < 3:
        raise ValueError("mesh.nodes must have shape (N, 2), N >= 3")
    if t.ndim != 2 or t.shape[1] != 3 or not len(t) or t.dtype.kind not in "iu":
        raise ValueError("mesh.triangles must be a nonempty integer (T, 3) array")
    if np.any(t < 0) or np.any(t >= len(p)):
        raise ValueError("triangle index outside mesh nodes")
    if len(np.unique(t)) != len(p):
        raise ValueError("mesh contains unused nodes")
    if len(np.unique(p, axis=0)) != len(p):
        raise ValueError("mesh contains coincident nodes")
    if len(np.unique(np.sort(t, axis=1), axis=0)) != len(t):
        raise ValueError("mesh contains duplicate triangles")
    q = p[t]
    j = q[:, 1:]-q[:, :1]
    det = j[:, 0, 0]*j[:, 1, 1]-j[:, 0, 1]*j[:, 1, 0]
    scale2 = np.max(np.sum(j*j, axis=2), axis=1)
    if counterclockwise:
        if np.any(~np.isfinite(det)) or np.any(det <= 1e-14*scale2):
            raise ValueError("triangles must be counter-clockwise and nondegenerate")
    elif np.any(~np.isfinite(det)) or np.any(abs(det) <= 1e-14*scale2):
        raise ValueError("degenerate or numerically singular triangles")
    edges, counts, slots = edge_table(t, len(p))
    if counts.max() > 2:
        raise ValueError("nonmanifold mesh edge")
    boundary = frozenset(np.unique(edges[counts == 1]).tolist())
    split = _split_vertices(t, counts, slots, len(p))
    if len(split):
        x, y = p[split[0]]
        raise ValueError(f"nonmanifold vertex or triangles joined only at a point: at ({x:.6g}, {y:.6g}) m"
                         + (f" and {len(split)-1} more" if len(split) > 1 else "")
                         + ". Parts of the body touch there by a corner only: let them overlap, or leave a gap between them")
    centers = q.mean(axis=1)
    radii = np.linalg.norm(q-centers[:, None], axis=2).max(axis=1)
    if _interiors_overlap(q, centers, radii, chosen=_boundary_triangles(t, det, counts, slots)):
        raise ValueError("mesh triangles have overlapping interiors")
    if _node_inside_edge(p, edges):
        raise ValueError("nonconforming mesh: node inside an edge")
    row, col = np.repeat(t, 3, axis=1).ravel(), np.tile(t, (1, 3)).ravel()
    graph = coo_matrix((np.ones(len(row)), (row, col)), shape=(len(p), len(p)))
    count, labels = connected_components(graph, directed=False)
    return p, t, abs(det)/2, frozenset(boundary), count, labels


def vector_strain(nodes, triangles):
    """Strain-displacement matrices (T,3,6) for [exx, eyy, gamma_xy] and DOFs (T,6).

    Two displacement components per node, DOF 2*node+component. The triangles
    must already have passed ``triangle_geometry``.
    """
    q = nodes[triangles]
    inv = np.linalg.inv(q[:, 1:]-q[:, :1])
    grad = np.stack([-inv.sum(axis=2), inv[:, :, 0], inv[:, :, 1]], axis=1)
    bmat = np.zeros((len(triangles), 3, 6))
    bmat[:, 0, 0::2] = grad[:, :, 0]
    bmat[:, 1, 1::2] = grad[:, :, 1]
    bmat[:, 2, 0::2] = grad[:, :, 1]
    bmat[:, 2, 1::2] = grad[:, :, 0]
    dofs = (2*triangles[:, :, None]+np.arange(2)).reshape(-1, 6)
    return bmat, dofs
