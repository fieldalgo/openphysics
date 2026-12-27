# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Normalize Qhull's planar triangulation before mesh refinement."""
from functools import lru_cache
from typing import NamedTuple

import numpy as np

try:  # compiled exact predicates (Shewchuk's orient2d/incircle); same rule as _flip_exact
    from ._exact import canonical as _canonical
except ImportError:  # pragma: no cover - a build without the extension uses the rational path
    _canonical = None


#: Testing aid: True runs the rational Python legalization even when the extension is present.
_PYTHON_ONLY = False


class _Topology(NamedTuple):
    simplices: np.ndarray
    neighbors: np.ndarray
    vertex_neighbor_vertices: tuple[np.ndarray, np.ndarray]


def _order_triangles(triangles):
    """Rotate each CCW simplex to its least vertex index, then order the rows."""
    first = triangles.argmin(axis=1)
    columns = (first[:, None] + np.arange(3)) % 3
    rows = np.take_along_axis(triangles, columns, axis=1)
    return rows[np.lexsort(rows.T[::-1])]


def _edge_adjacency(triangles, npoints):
    # Column j identifies the edge opposite vertex j, as in scipy.spatial.Delaunay.
    edges = triangles[:, [[1, 2], [2, 0], [0, 1]]].reshape(-1, 2)
    edges.sort(axis=1)
    keys = edges[:, 0].astype(np.int64) * npoints + edges[:, 1]
    order = np.argsort(keys, kind="stable")
    shared = np.flatnonzero(keys[order[1:]] == keys[order[:-1]])
    return keys, order[shared], order[shared + 1]


def _possible_flips(points, triangles, left, right):
    # For CCW abc a positive incircle determinant places d inside the circle.
    # Filter clearly legal edges. Resolve close signs (and all ties) exactly.
    a, b, c = (points[triangles[left // 3, (left % 3 + i) % 3]] for i in range(3))
    d = points[triangles[right // 3, right % 3]]
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        ax, ay = (a - d).T
        bx, by = (b - d).T
        cx, cy = (c - d).T
        aa, bb, cc = ax*ax + ay*ay, bx*bx + by*by, cx*cx + cy*cy
        bc, cb, ca, ac, ab, ba = bx*cy, by*cx, cx*ay, cy*ax, ax*by, ay*bx
        det = aa*(bc - cb) + bb*(ca - ac) + cc*(ab - ba)
        scale = aa*(abs(bc) + abs(cb)) + bb*(abs(ca) + abs(ac)) + cc*(abs(ab) + abs(ba))
    # Conservative relative to the binary64 first-stage incircle error bound
    # (10 + 96u)u * scale, u = 2**-53. Only the subsequent exact sign can flip an edge.
    uncertain = ~np.isfinite(det) | ~np.isfinite(scale) | (scale < np.finfo(float).tiny)
    return np.flatnonzero(uncertain | (det >= -1e-13 * scale))


def _flip_exact(ratios, a, b, c, d):
    # Binary64 denominators are powers of two. A common integer scale preserves
    # the sign of both orientation and incircle even for almost-flat cells.
    vertices = [ratios(i) for i in (a, b, c, d)]
    denominator = max(den for xy in vertices for _, den in xy)
    pa, pb, pc, pd = [tuple(num * (denominator // den) for num, den in xy) for xy in vertices]

    def orient(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    if orient(pa, pb, pc) <= 0 or orient(pa, pb, pd) <= 0 or orient(pa, pd, pc) <= 0:
        return False
    (ax, ay), (bx, by), (cx, cy) = [(x - pd[0], y - pd[1]) for x, y in (pa, pb, pc)]
    det = ((ax*ax + ay*ay) * (bx*cy - by*cx) + (bx*bx + by*by) * (cx*ay - cy*ax)
           + (cx*cx + cy*cy) * (ax*by - ay*bx))
    return det > 0 or (det == 0 and sorted((a, d)) < sorted((b, c)))


def canonical_topology(points, simplices, neighbors=None):
    """Legalize interior diagonals, choosing the least index pair for exact ties.

    Input simplices (and their SciPy neighbors, which select the compiled path)
    come from a planar SciPy Delaunay triangulation. Its hull
    and point indices are preserved. Strict flips improve the Delaunay lifting
    functional. At equal lifting value the multiset of diagonal keys decreases.
    """
    npoints = len(points)

    if _canonical is not None and not _PYTHON_ONLY and neighbors is not None:
        # Exact flips (the rule of _flip_exact) from SciPy's triangles and neighbours, then the
        # same row order and adjacency, all in compiled code.
        triangles = np.array(simplices, dtype=np.int64, order="C")
        out = np.empty_like(triangles)
        indptr = np.empty(npoints + 1, dtype=np.int64)
        indices = np.empty(6 * len(triangles) + 1, dtype=np.int64)
        count = _canonical(np.ascontiguousarray(points, dtype=np.float64), triangles,
                           np.ascontiguousarray(neighbors, dtype=np.int64), out, indptr, indices)
        # The dtypes of the rational path: native integers for offsets and neighbours (32-bit
        # under wasm32), the input's for the rows.
        return _Topology(triangles.astype(np.asarray(simplices).dtype, copy=False), out.astype(np.intp, copy=False),
                         (indptr.astype(np.intp, copy=False), indices[:count]))

    triangles = _order_triangles(simplices)

    @lru_cache(maxsize=None)
    def ratios(i):
        return tuple(float(x).as_integer_ratio() for x in points[i])

    while True:
        keys, left, right = _edge_adjacency(triangles, npoints)
        changed = set()
        for k in _possible_flips(points, triangles, left, right):
            lf, rf = int(left[k]), int(right[k])
            i, j = lf // 3, rf // 3
            if i in changed or j in changed:
                continue
            # Accepted flips within one pass have disjoint triangle interiors.
            a, b, c = (int(triangles[i, (lf + offset) % 3]) for offset in range(3))
            d = int(triangles[j, rf % 3])
            if _flip_exact(ratios, a, b, c, d):
                triangles[i], triangles[j] = (a, b, d), (a, d, c)
                changed.update((i, j))
        if not changed:
            break
        triangles = _order_triangles(triangles)

    return _topology(triangles, keys, left, right, npoints)


def _topology(triangles, keys, left, right, npoints):
    neighbors = np.full(triangles.size, -1, dtype=np.intp)
    neighbors[left], neighbors[right] = right // 3, left // 3
    keys = np.unique(keys)
    first, second = keys // npoints, keys % npoints
    start = np.concatenate((first, second))
    end = np.concatenate((second, first))
    offsets = np.r_[0, np.cumsum(np.bincount(start, minlength=npoints))]
    node_neighbors = end[np.lexsort((end, start))]
    return _Topology(triangles, neighbors.reshape(-1, 3), (offsets, node_neighbors))
