# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Penalty contact between two exterior face tags of a mesh (deformable bodies), for explicit dynamics.

Private: the geometry, pair forces, ledger terms and step frequency of the contact between deformable bodies of
galerkin.explicit_dynamics3d. The method is the registered one (registration 92b0ee55 and its amendment 1):

- **Two passes at half weight.** Each declared pair (a, b) runs a pass with the nodes of a against the
  triangles of b and one with the nodes of b against the triangles of a, each at half the spring. The pair's
  tags are taken in sorted order, so the declaration order does not change a bit of the result.
- **Search.** The candidates of a step are the slave nodes in the capture boxes of the master triangles over the
  step (inflated by the largest nodal motion, 1e-3 of the shortest edge and the largest current penetration);
  they get exact closest points. The boxes are searched with galerkin._contact_search, widened by a skin of
  SKIN of the smallest reference length of the paired tags plus the largest current penetration, and the
  candidates of the widened boxes are kept. At the next steps they are tested again against the step's own
  boxes, which gives exactly the pairs of a new search, as long as the step's inflation and penetration plus
  twice the largest nodal displacement since the search stay within the widened boxes' inflation and
  penetration; past that the boxes are searched again (the search interval of amendment 2).
- **Projection.** For each slave node, the nearest triangle (ties: the lowest triangle index of the tag), the
  closest point x_c and its barycentric weights phi. On a face the outward direction is the face normal; on an
  edge or vertex it is the angle-weighted pseudo-normal of the incident faces. The gap is
  g = sign((x_s - x_c) . n_psi) |x_s - x_c|, and the force normal is (x_s - x_c)/|x_s - x_c| with that sign
  (the pseudo-normal itself when x_s = x_c), so the pair's moment vanishes without friction.
- **Rim.** A node whose closest point is on the rim of the master tag (an edge with one incident tag face, or
  a vertex of one) and lies off the face's footprint gets no pair from that tag.
- **Thin bodies.** A pair forms only if the node was outside the tag at the step before (g >= 0), or, on first
  detection, at a depth of at most FIRST_DEPTH of the master face's reference length: its shortest edge, or the
  height of its element above it if smaller (the local thickness of a thin body). A formed pair deeper than
  STOP_DEPTH of that length stops the run (PairTooDeep).
- **Springs.** k_s = kappa omega_0^2 (m/A)_min A_s / 2 with A_s the tributary area of the slave node on its own
  tag and (m/A)_min the smallest lumped mass over tributary area of all nodes of both tags. The normal force is
  -k_s g n on the slave node and its reaction phi_i k_s g n on the master nodes; Coulomb friction uses a stick
  spring of the same stiffness on the relative slip of the node against the convected point sum phi_i x_i.
- **Frequency.** The Gershgorin sum of M^-1/2 K_c M^-1/2 over the formed pairs,
  omega_c^2 = max_a sum_{p contains a} k_p |b_a^p| sum_b |b_b^p| / sqrt(m_a m_b), b^p = (1 on s; -phi_i on the
  master nodes), recomputed every step from the actual pairs.
"""

from __future__ import annotations

import numpy as np

from ._contact_search import boxes_of_triangles, in_order, pairs_in_parts, points_in_boxes

#: largest depth (share of the master triangle's shortest edge) at which a pair may form on first detection
FIRST_DEPTH = 0.25
#: leave out the crossing check while no point can have come within reach of DEPTH since the last check: twice
#: the largest nodal motion since then below the last check's margin (the pair status unchanged)
CROSSING_SKIP = True
#: pairs (a node or an edge, and a face near it) worked out at once, about 0.1 GB; a mesh much finer in one place has millions
PAIRS = 2**17
#: an edge passing through the other body counts if a point of its chord lies deeper than this share of the
#: reference length (the smaller of the shortest edge and the element's height) of the faces it crosses
DEPTH = 0.25
#: depth (share of the shortest edge of the master triangle) beyond which a formed pair stops the run
STOP_DEPTH = 0.5
#: largest depth (share of the face's reference length) of a pair formed by the initial state; a deeper starting
#: overlap is refused (its spring energy would throw the bodies apart: review of 2026-12-23, point 3)
INITIAL_DEPTH = 1e-3
#: a node off the rim's footprint by at most this share of the master triangle's shortest edge still pairs, so
#: that nodes placed on the rim of a matching face do not switch on and off with rounding-size lateral motion
RIM_TOLERANCE = 1e-3

#: the skin of the search (share of the smallest reference length of the paired tags), added to the capture
#: boxes with the largest current penetration so that a search serves several steps
SKIN = 0.1
#: the engine's steps take their candidates from the skin (False: a new search every step, for the gate)
SKIN_SEARCH = True
#: check every candidate list taken from the skin against a new search (tests)
CHECK_SKIN = False

#: a self-contact candidate is kept only if the node looks toward it, -n_v . n_T >= FACING with n_v the node's
#: angle-weighted normal: a node on the edge of two coplanar sides does not look toward the other part's side in
#: their plane (n_v at 45 degrees to it), and a corner landing on a corner looks toward the other's face, not its top
FACING = 0.05
#: a self-contact node off a face's footprint by at most this share of the face's reference length, behind its
#: plane, is taken against the plane: the rims of coplanar sides, which the Poisson bulge sets a little beside each
#: other (on the U of SC1 by up to about 1 % of a cell), and not the nodes of a face that reaches past the other's
BESIDE = 0.02

# pair status of a slot at a step
NONE, OUTSIDE, PAIRED, REJECTED = 0, 1, 2, 3


class PairTooDeep(Exception):
    """A pair the run cannot carry: kind "stop" (a formed pair deeper than STOP_DEPTH), "first" (a self-contact
    node found inside another part of its body deeper than FIRST_DEPTH as it pairs), "spring" (a self-contact
    pair whose node has no area facing the triangle) or "lost" (a self-contact node inside another part of its
    body behind a face with which it cannot pair: no face of that part was found)."""

    def __init__(self, node, depth, edge, kind="stop"):
        super().__init__(node, depth, edge)
        self.node, self.depth, self.edge, self.kind = node, depth, edge, kind


def closest_points(p, a, b, c):
    """Closest points of the triangles (a, b, c) to the points p (all (K, 3)), after Ericson's regions.

    Returns the barycentric weights (K, 3) of (a, b, c) and the feature (K,): 0 the interior, 1, 2, 3 the
    vertices a, b, c, 4, 5, 6 the edges ab, bc, ca. The first matching region wins, in Ericson's order.
    """
    if len(p) > PAIRS:                                  # every triangle by itself: PAIRS at a time
        parts = [closest_points(*(q[k:k + PAIRS] for q in (p, a, b, c))) for k in range(0, len(p), PAIRS)]
        return tuple(np.concatenate(q) for q in zip(*parts))
    ab, ac = b - a, c - a
    ap, bp, cp = p - a, p - b, p - c
    d1, d2 = np.einsum("ki,ki->k", ab, ap), np.einsum("ki,ki->k", ac, ap)
    d3, d4 = np.einsum("ki,ki->k", ab, bp), np.einsum("ki,ki->k", ac, bp)
    d5, d6 = np.einsum("ki,ki->k", ab, cp), np.einsum("ki,ki->k", ac, cp)
    vc = d1*d4 - d3*d2
    vb = d5*d2 - d1*d6
    va = d3*d6 - d5*d4
    k = len(p)
    w = np.zeros((k, 3))
    feature = np.full(k, -1)
    done = np.zeros(k, bool)

    def take(mask, weights, code):
        m = mask & ~done
        w[m] = weights[m] if weights.ndim == 2 else weights
        feature[m] = code
        done[m] = True

    take((d1 <= 0) & (d2 <= 0), np.array([1.0, 0.0, 0.0]), 1)
    take((d3 >= 0) & (d4 <= d3), np.array([0.0, 1.0, 0.0]), 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = d1/(d1 - d3)
        take((vc <= 0) & (d1 >= 0) & (d3 <= 0), np.stack([1 - v, v, np.zeros(k)], axis=1), 4)
        take((d6 >= 0) & (d5 <= d6), np.array([0.0, 0.0, 1.0]), 3)
        t = d2/(d2 - d6)
        take((vb <= 0) & (d2 >= 0) & (d6 <= 0), np.stack([1 - t, np.zeros(k), t], axis=1), 6)
        s = (d4 - d3)/((d4 - d3) + (d5 - d6))
        take((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), np.stack([np.zeros(k), 1 - s, s], axis=1), 5)
        denom = va + vb + vc
        vv, ww = vb/denom, vc/denom
        take(np.ones(k, bool), np.stack([1 - vv - ww, vv, ww], axis=1), 0)
    return w, feature


def _barycentric(x, a, b, c):
    """Barycentric weights (K, 3) of points x in the planes of the triangles (a, b, c), unclipped."""
    v0, v1, v2 = b - a, c - a, x - a
    d00, d01, d11 = (np.einsum("ki,ki->k", v0, v0), np.einsum("ki,ki->k", v0, v1), np.einsum("ki,ki->k", v1, v1))
    d20, d21 = np.einsum("ki,ki->k", v2, v0), np.einsum("ki,ki->k", v2, v1)
    det = d00*d11 - d01*d01
    v = (d11*d20 - d01*d21)/det
    w = (d00*d21 - d01*d20)/det
    return np.stack([1 - v - w, v, w], axis=1)


def _exterior_faces(tets):
    """The triangles (F, 3) of tetrahedra (T, 4) that belong to one tetrahedron only: the exterior surface."""
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 2, 3]], tets[:, [0, 1, 3]], tets[:, [0, 1, 2]]])
    key = np.sort(faces, axis=1)
    _, first, counts = np.unique(key, axis=0, return_index=True, return_counts=True)
    return faces[np.sort(first[counts == 1])].astype(np.int64)


def _segment_hits(p0, p1, corners, opposite):
    """Where each segment p0 -> p1 (K, 3) crosses its triangle (K, 3, 3), with no margin from its sides: the
    parameter t in (0, 1), the sign of the crossing (-1 entering the body: against the outward normal, which points
    away from the vertex opposite (K, 3) in its tetrahedron; +1 leaving), and whether it crosses."""
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    d = p1 - p0
    e1, e2 = b - a, c - a
    h = np.cross(d, e2)
    det = np.einsum("ki,ki->k", e1, h)
    scale = np.linalg.norm(d, axis=1)*np.linalg.norm(e1, axis=1)*np.linalg.norm(e2, axis=1)
    ok = np.abs(det) > 1e-12*np.maximum(scale, 1e-300)
    inv = np.where(ok, 1.0/np.where(ok, det, 1.0), 0.0)
    sv = p0 - a
    u = inv*np.einsum("ki,ki->k", sv, h)
    q = np.cross(sv, e1)
    v = inv*np.einsum("ki,ki->k", d, q)
    t = inv*np.einsum("ki,ki->k", e2, q)
    w = 1.0 - u - v
    tol = -1e-12
    normal = np.cross(e1, e2)
    outward = np.where((np.einsum("ki,ki->k", normal, opposite - a) > 0)[:, None], -normal, normal)
    sign = np.where(np.einsum("ki,ki->k", d, outward) < 0, -1.0, 1.0)
    return t, sign, ok & (t > 0) & (t < 1) & (u >= tol) & (v >= tol) & (w >= tol)


def _chords(t, sign):
    """The chords (t_a, t_b) of one edge from its crossings: merged where they coincide (closer than 1e-9 of the
    edge with the same sign: one point on an edge or corner shared by triangles), an entry and the next exit; an
    entry and an exit at the same point make none. Also the first and the last crossing, (t, sign)."""
    order = np.argsort(t, kind="stable")
    t, sign = t[order], sign[order]
    keep = np.ones(len(t), dtype=bool)
    keep[1:] = ~((np.diff(t) < 1e-9) & (sign[1:] == sign[:-1]))
    t, sign = t[keep], sign[keep]
    chords = []
    i = 0
    while i < len(t):
        if sign[i] < 0:
            j = i + 1
            while j < len(t) and sign[j] < 0:
                j += 1
            if j < len(t) and t[j] - t[i] > 1e-9:
                chords.append((float(t[i]), float(t[j])))
            i = j + 1
        else:
            i += 1
    if not len(t):
        return chords, None, None
    return chords, (float(t[0]), float(sign[0])), (float(t[-1]), float(sign[-1]))


def _face_reference(x, tri, opposite):
    """Per face: the smaller of its shortest edge and the height of its element over it."""
    a, b, c = x[tri[:, 0]], x[tri[:, 1]], x[tri[:, 2]]
    lengths = np.stack([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1), np.linalg.norm(a - c, axis=1)],
                       axis=1).min(axis=1)
    cross = np.cross(b - a, c - a)
    n = cross/np.maximum(np.linalg.norm(cross, axis=1), 1e-300)[:, None]
    height = np.abs(np.einsum("ki,ki->k", x[opposite] - a, n))
    return np.minimum(lengths, height)


def _points_deeper_than(points, limits, x, tri, ends=None, adjacency=None):
    """Per point (P, 3): whether it lies farther than its limit (P,) from every triangle of tri (F, 3) at x. With
    ends (P, 2) and adjacency (self-contact), the triangles holding a node that shares an element with an end of the
    point's edge are left out. Only the triangles whose box comes within the largest limit are measured."""
    corners = x[tri]
    reach = float(np.max(limits))
    box, point = points_in_boxes(points, corners.min(axis=1) - reach, corners.max(axis=1) + reach)
    if ends is not None and len(box):
        near = np.zeros(len(box), dtype=bool)
        for j in range(3):
            v = tri[box, j]
            near |= np.asarray(adjacency[ends[point, 0], v]).ravel() | np.asarray(adjacency[ends[point, 1], v]).ravel()
        box, point = box[~near], point[~near]
    depth = np.full(len(points), np.inf)
    if len(box):
        a, b, c = x[tri[box, 0]], x[tri[box, 1]], x[tri[box, 2]]
        q = points[point]
        w, _ = closest_points(q, a, b, c)
        xc = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
        np.minimum.at(depth, point, np.linalg.norm(q - xc, axis=1))
    return depth > limits, depth


class _Tag:
    """The triangles of one face tag: outward-wound (F, 3), its edges, rim and vertex incidence."""

    def __init__(self, faces, num_nodes, tets=None):
        self.tri = np.asarray(faces, dtype=np.int64)
        # the vertex of each face's tetrahedron opposite the face: the element height is the local thickness
        self.opposite = None if tets is None else _opposite_vertices(self.tri, np.asarray(tets, dtype=np.int64))
        self.nodes = np.unique(self.tri.ravel())
        f = len(self.tri)
        corner_edges = np.stack([self.tri[:, [0, 1]], self.tri[:, [1, 2]], self.tri[:, [2, 0]]], axis=1)  # ab bc ca
        key = np.sort(corner_edges, axis=2).reshape(-1, 2)
        self.edges, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        self.tri_edges = inverse.reshape(f, 3)
        self.edge_faces = counts
        self.rim_edge = counts == 1
        self.rim_vertex = np.zeros(num_nodes, bool)
        self.rim_vertex[self.edges[self.rim_edge].ravel()] = True

    def frame(self, x):
        """Unit face normals (F, 3), edge and vertex pseudo-normals ((E, 3), (N, 3)) and the reference length of
        each face (F,): its shortest edge, or the height of its element above it if smaller (a thin body)."""
        a, b, c = x[self.tri[:, 0]], x[self.tri[:, 1]], x[self.tri[:, 2]]
        cross = np.cross(b - a, c - a)
        area2 = np.linalg.norm(cross, axis=1)
        n = cross/np.where(area2 > 0, area2, 1.0)[:, None]
        edge_n = np.zeros((len(self.edges), 3))
        np.add.at(edge_n, self.tri_edges.ravel(), np.repeat(n, 3, axis=0))
        edge_n /= np.maximum(np.linalg.norm(edge_n, axis=1), 1e-300)[:, None]
        vertex_n = np.zeros((len(x), 3))
        for i, (p, q, r) in enumerate(((a, b, c), (b, c, a), (c, a, b))):
            u, v = q - p, r - p
            cosang = np.einsum("ki,ki->k", u, v)/np.maximum(np.linalg.norm(u, axis=1)*np.linalg.norm(v, axis=1),
                                                            1e-300)
            angle = np.arccos(np.clip(cosang, -1.0, 1.0))
            np.add.at(vertex_n, self.tri[:, i], angle[:, None]*n)
        length = np.linalg.norm(vertex_n, axis=1)
        vertex_n /= np.where(length > 0, length, 1.0)[:, None]
        lengths = np.stack([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1),
                            np.linalg.norm(a - c, axis=1)], axis=1)
        reference = lengths.min(axis=1)
        if self.opposite is not None:
            height = np.abs(np.einsum("ki,ki->k", x[self.opposite] - a, n))
            reference = np.minimum(reference, height)
        return n, edge_n, vertex_n, reference


def nodes_inside(x, tets, points, tol=-1e-9):
    """The indices into points (P,) of the nodes x[points] in a closed tetrahedron of tets (T, 4) at x: all four
    barycentric coordinates above tol (a node on an element's face, edge or corner counts, so a node on the body's
    surface does too: the caller tells touching from overlapping by the pair status)."""
    points = np.asarray(points, dtype=np.int64)
    if not len(points) or not len(tets):
        return np.zeros(0, dtype=np.int64)
    corners = x[tets]                                                   # (T, 4, 3)
    lo, hi = corners.min(axis=1), corners.max(axis=1)
    box, point = points_in_boxes(x[points], lo, hi)
    if not box.size:
        return np.zeros(0, dtype=np.int64)
    a = corners[box, 0]
    m = np.stack([corners[box, 1] - a, corners[box, 2] - a, corners[box, 3] - a], axis=2)   # (K, 3, 3)
    lam = np.linalg.solve(m, (x[points[point]] - a)[:, :, None])[:, :, 0]
    bary = np.concatenate([1.0 - lam.sum(axis=1, keepdims=True), lam], axis=1)
    inside = np.all(bary > tol, axis=1)
    return np.unique(point[inside])


def vertex_normals(faces, x):
    """Angle-weighted unit normals (N, 3) at the nodes x (N, 3) of the triangles faces (F, 3), as in the tags' frame
    (zero at nodes of no face), and each node's largest angle (rad) between that normal and its incident faces."""
    tri = np.asarray(faces)
    a, b, c = x[tri[:, 0]], x[tri[:, 1]], x[tri[:, 2]]
    cross = np.cross(b - a, c - a)
    area2 = np.linalg.norm(cross, axis=1)
    n = cross/np.where(area2 > 0, area2, 1.0)[:, None]
    out = np.zeros((len(x), 3))
    for i, (p, q, r) in enumerate(((a, b, c), (b, c, a), (c, a, b))):
        u, v = q - p, r - p
        cosang = np.einsum("ki,ki->k", u, v)/np.maximum(np.linalg.norm(u, axis=1)*np.linalg.norm(v, axis=1), 1e-300)
        np.add.at(out, tri[:, i], np.arccos(np.clip(cosang, -1.0, 1.0))[:, None]*n)
    length = np.linalg.norm(out, axis=1)
    out = out/np.where(length > 0, length, 1.0)[:, None]
    # the local curvature of each node: the largest angle between its normal and its incident faces' normals
    # (0 inside a flat face and on its rim; about a cell's angle on a tessellated curved surface)
    span = np.zeros(len(x))
    for i in range(3):
        angle = np.arccos(np.clip(np.einsum("ki,ki->k", n, out[tri[:, i]]), -1.0, 1.0))
        np.maximum.at(span, tri[:, i], angle)
    return out, span


def _opposite_vertices(tri, tets):
    """For each face (F, 3) of the tetrahedra (T, 4), the vertex of its tetrahedron not on it."""
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 2, 3]], tets[:, [0, 1, 3]], tets[:, [0, 1, 2]]])
    opposite = np.concatenate([tets[:, 0], tets[:, 1], tets[:, 2], tets[:, 3]])
    n = int(max(tets.max(), tri.max())) + 1
    def key(f):
        f = np.sort(f, axis=1)
        return (f[:, 0]*n + f[:, 1])*n + f[:, 2]
    keys = key(faces)
    order = np.argsort(keys)
    where = np.searchsorted(keys[order], key(tri))
    found = order[np.minimum(where, len(order) - 1)]
    if not np.array_equal(keys[found], key(tri)):
        raise ValueError("a tagged face is not a face of any tetrahedron")
    return opposite[found]


def tributary_areas(tag, x):
    """A third of each incident triangle's area, per node of the mesh (N,)."""
    a, b, c = x[tag.tri[:, 0]], x[tag.tri[:, 1]], x[tag.tri[:, 2]]
    area = 0.5*np.linalg.norm(np.cross(b - a, c - a), axis=1)
    out = np.zeros(len(x))
    np.add.at(out, tag.tri.ravel(), np.repeat(area/3, 3))
    return out


def _incidence(cells, n):
    """CSR of the cells (C, k) at each of n nodes: (ptr (n + 1,), cell indices)."""
    cells = np.asarray(cells, dtype=np.int64)
    node = cells.ravel()
    cell = np.repeat(np.arange(len(cells)), cells.shape[1])
    order = np.argsort(node, kind="stable")
    ptr = np.zeros(n + 1, dtype=np.int64)
    np.add.at(ptr, node + 1, 1)
    return np.cumsum(ptr), cell[order]


def _self_ratio(tag, x, mass):
    """(m/A)_min of a self-contact tag: the smallest m_a/A_a over its nodes, A_a the largest projected area of the
    node's triangles over the normals of its own triangles, sum_i (A_i/3) max(0, n_i . n_j), at the reference."""
    a, b, c = x[tag.tri[:, 0]], x[tag.tri[:, 1]], x[tag.tri[:, 2]]
    cross = np.cross(b - a, c - a)
    area = 0.5*np.linalg.norm(cross, axis=1)
    n = cross/np.maximum(2*area, 1e-300)[:, None]
    ptr, tris = _incidence(tag.tri, len(x))
    best = np.inf
    for node in tag.nodes:
        mine = tris[ptr[node]:ptr[node + 1]]
        projected = np.maximum(0.0, n[mine] @ n[mine].T)*(area[mine]/3)[:, None]     # (i, j)
        largest = float(projected.sum(axis=0).max())
        best = min(best, float(mass[node])/largest)
    return best


class PairContact:
    """The declared pairs of exterior face tags, with their slots, state and per-step evaluation."""

    def __init__(self, mesh, mass, pairs, kappa, omega0_sq, self_tags=None):
        """pairs: {(tag_a, tag_b): friction coefficient}; self_tags: {name: (faces (F, 3), friction coefficient)},
        the tags in contact with themselves (self-contact). Refusals are the caller's (tags, shared nodes, one
        body); the pairs are taken in sorted order of their sorted tag names, then the self tags by name."""
        x = mesh.nodes
        self.nodes_ref = np.asarray(x, dtype=float)
        self.mass = mass
        self.n = len(x)
        canonical = sorted((tuple(sorted(key)), mu) for key, mu in pairs.items())
        self_tags = dict(sorted((self_tags or {}).items()))
        tags = {}
        for (a, b), _ in canonical:
            for name in (a, b):
                if name not in tags:
                    tags[name] = _Tag(mesh.tagged_faces[name], self.n, mesh.tets)
        for name, (faces, _) in self_tags.items():
            tags[name] = _Tag(faces, self.n, mesh.tets)
        self.tags = tags
        # (m/A)_min over all nodes of the paired tags, from the reference configuration
        ratio = np.inf
        area_of = {}
        for name, tag in tags.items():
            area_of[name] = tributary_areas(tag, x)
            if name not in self_tags:
                ratio = min(ratio, float(np.min(mass[tag.nodes]/area_of[name][tag.nodes])))
        # the passes: (slave tag, master tag, mu), slots = the slave tag's nodes
        self.passes = []
        slot_node, slot_pass, slot_k, slot_mu = [], [], [], []
        for (a, b), mu in canonical:
            for slave, master in ((a, b), (b, a)):
                nodes = tags[slave].nodes
                self.passes.append((slave, master))
                slot_node.append(nodes)
                slot_pass.append(np.full(len(nodes), len(self.passes) - 1))
                slot_k.append(0.5*kappa*omega0_sq*ratio*area_of[slave][nodes])
                slot_mu.append(np.full(len(nodes), float(mu)))
        # self-contact: one pass of the tag's nodes against its own triangles at half weight (each touching pair of
        # nodes meets both ways, as the two passes of a pair), then an empty pass, so that passes come in twos
        self.self_pass = [False]*len(self.passes)
        self.self_ratio = {}
        for name, (_, mu) in self_tags.items():
            tag = tags[name]
            self.self_ratio[name] = _self_ratio(tag, x, mass)
            for nodes in (tag.nodes, np.zeros(0, dtype=np.int64)):
                self.passes.append((name, name))
                self.self_pass.append(True)
                slot_node.append(nodes)
                slot_pass.append(np.full(len(nodes), len(self.passes) - 1))
                slot_k.append(np.zeros(len(nodes)))
                slot_mu.append(np.full(len(nodes), float(mu)))
        self.has_self = bool(self_tags)
        self.half_k = 0.5*kappa*omega0_sq
        self.node = np.concatenate(slot_node)
        self.pass_of = np.concatenate(slot_pass)
        self.k = np.concatenate(slot_k)
        self.mu = np.concatenate(slot_mu)
        starts = np.concatenate([[0], np.cumsum([len(s) for s in slot_node])])
        self.slices = [slice(int(starts[i]), int(starts[i + 1])) for i in range(len(slot_node))]
        #: per slot, whether it belongs to a self-contact pass
        self.self_slot = np.concatenate([np.full(sl.stop - sl.start, flag, dtype=bool)
                                         for sl, flag in zip(self.slices, self.self_pass)]) if self.slices else \
            np.zeros(0, dtype=bool)
        #: per slot, the reference normal of its node on its own (slave) tag, for the patch check
        normals = {name: vertex_normals(tag.tri, x) for name, tag in tags.items()}
        self.slot_normal = np.concatenate([normals[slave][0][self.node[sl]] for (slave, _), sl in
                                           zip(self.passes, self.slices)])
        self.slot_span = np.concatenate([normals[slave][1][self.node[sl]] for (slave, _), sl in
                                         zip(self.passes, self.slices)])
        self.shortest_reference = min(float(tags[name].frame(x)[3].min()) for name in tags)
        # the reach of the check of the initial state: the largest edge of the paired tags
        # the body (connected part of the mesh) of each tag, for the check of the initial state
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        tets = np.asarray(mesh.tets)
        rows = np.repeat(tets, 4, axis=1).ravel()
        cols = np.tile(tets, (1, 4)).ravel()
        graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(self.n, self.n))
        _, label = connected_components(graph, directed=False)
        element_label = label[tets[:, 0]]
        self.body_tets = {name: tets[np.isin(element_label, np.unique(label[tag.nodes]))] for name, tag in tags.items()}
        # two tags on one connected body would each lie in the other's body (its own elements) and be refused at the
        # start as deep overlap: refused here for what it is, contact of a body with itself
        for (a, b), _ in canonical:
            common = np.intersect1d(label[tags[a].nodes], label[tags[b].nodes])
            if common.size:
                raise ValueError(f"contact pair ({a!r}, {b!r}): both tags lie on one connected body; declare its "
                                 "contact with itself as self-contact")
        # self-contact: the tetrahedra at each node (the element test) and the triangles at each node (the areas)
        self.tets = tets
        self.self_data = {}
        for name in self_tags:
            tag = tags[name]
            xr = self.nodes_ref
            a, b, c = xr[tag.tri[:, 0]], xr[tag.tri[:, 1]], xr[tag.tri[:, 2]]
            self.self_data[name] = dict(node_tets=_incidence(tets, self.n), node_tris=_incidence(tag.tri, self.n),
                                        area=0.5*np.linalg.norm(np.cross(b - a, c - a), axis=1))
        #: the exterior triangles of each tag's body, for the crossing check
        self.body_faces = {name: _exterior_faces(body) for name, body in self.body_tets.items()}
        #: the vertex opposite each exterior face in its tetrahedron (its outward side and its element height)
        self.body_opposite = {name: _opposite_vertices(self.body_faces[name], body)
                              for name, body in self.body_tets.items()}
        self.searches = 0
        self.skin_checks = 0
        self.cross_skipped = 0
        self._cache = None
        self.initial_reach = max(float(np.max(np.linalg.norm(x[t.edges[:, 0]] - x[t.edges[:, 1]], axis=1)))
                                 for t in tags.values())

    def crossings(self, x, status):
        """Per pass, the number of edges of its slave tag, with no formed pair at either end (status per slot), that
        pass through the master tag's body at x (N, 3) between its nodes, which node-to-face contact does not see
        (registration XW). The edge is cut by the exterior triangles of that body (for self-contact: its own body,
        leaving out the faces at the edge's ends), with no margin from their sides; the crossings, merged where they
        coincide (an edge or corner shared by triangles), are paired as entry and exit along the edge. A chord runs
        from an entry to the next exit, or between a crossing and an end of the edge that lies inside the body. The
        edge counts if a chord's points at 1/4, 1/2 and 3/4 lie deeper below the body's surface than DEPTH of the
        reference length of the faces it crosses (for self-contact, the faces holding a node that shares an element
        with either end of the edge are left out of that distance): a contact penetration, however long its chord,
        stays shallow."""
        last = getattr(self, "_cross_last", None)
        if CROSSING_SKIP and last is not None and np.array_equal(last[2], status):
            moved = float(np.max(np.linalg.norm(x - last[0], axis=1)))
            if 2.0*moved < last[1]:
                self.cross_skipped += 1
                return [0]*len(self.passes)
        out, margin = [], np.inf
        for (slave, master), sl in zip(self.passes, self.slices):
            edges = self.tags[slave].edges
            formed = np.zeros(self.n, dtype=bool)
            formed[self.node[sl][status[sl] == PAIRED]] = True
            edges = edges[~(formed[edges[:, 0]] | formed[edges[:, 1]])]
            count, m = self._deep_crossings(x, edges, master, slave == master) if len(edges) else (0, np.inf)
            # a pass with no unpaired edge now can get one only when the status changes, which ends the skip
            out.append(count)
            margin = min(margin, m)
        self._cross_last = (x.copy(), margin, status.copy())
        self.cross_checked = getattr(self, "cross_checked", 0) + 1
        return out

    def _deep_crossings(self, x, edges, master, own):
        """The number of edges (E, 2) that pass deeply through the body of tag master at x (see crossings)."""
        tri = self.body_faces[master]
        opposite = self.body_opposite[master]
        reference = _face_reference(x, tri, opposite)
        # with no chord now, a point's depth grows at most as fast as twice the nodes move: the margin is the bound
        floor = DEPTH*float(np.min(reference))
        p0, p1 = x[edges[:, 0]], x[edges[:, 1]]
        # an edge that meets a face's box has its midpoint within half the longest edge extent of it, per axis
        half = 0.5*np.max(np.abs(p1 - p0), axis=0)
        corners = x[tri]
        near = np.all(corners.max(axis=1) >= np.minimum(p0, p1).min(axis=0) - half, axis=1) & \
            np.all(corners.min(axis=1) <= np.maximum(p0, p1).max(axis=0) + half, axis=1)
        if not near.any():
            return 0, floor
        ids = np.flatnonzero(near)
        lo, hi = corners[ids].min(axis=1) - half, corners[ids].max(axis=1) + half
        # on a mesh much finer in one place millions of pairs come near and few of them cross: only those are kept
        hits = []
        for box, edge, _ in pairs_in_parts(0.5*(p0 + p1), lo, hi):
            for k in range(0, len(box), PAIRS):
                b, e = ids[box[k:k + PAIRS]], edge[k:k + PAIRS]
                if own:
                    apart = ~np.any(tri[b][:, :, None] == edges[e][:, None, :], axis=(1, 2))
                    b, e = b[apart], e[apart]
                t, sign, ok = _segment_hits(p0[e], p1[e], x[tri[b]], x[opposite[b]])
                hits.append((b[ok], e[ok], t[ok], sign[ok]))
        if not hits:
            return 0, floor
        box, edge, t, sign = in_order(*(np.concatenate(part) for part in zip(*hits)))
        if not len(edge):
            return 0, floor
        # the chords of each edge; the ends that might lie inside, tested together
        per_edge = {}
        ends = []
        for e in np.unique(edge):
            mine = edge == e
            chords, first, last = _chords(t[mine], sign[mine])
            want = []
            if first is not None and first[1] > 0:
                want.append((int(edges[e, 0]), (0.0, first[0])))
            if last is not None and last[1] < 0:
                want.append((int(edges[e, 1]), (last[0], 1.0)))
            ends.extend(node for node, _ in want)
            per_edge[e] = (chords, want, DEPTH*float(np.min(reference[box[mine]])))
        inside = self._inside_nodes(x, master, np.unique(np.array(ends, dtype=np.int64))) if ends else set()
        # every chord's points, with the limit and the edge they belong to
        points, limits, owner, lengths = [], [], [], []
        for e, (chords, want, limit) in per_edge.items():
            chords = chords + [c for node, c in want if node in inside]
            for a, b in chords:
                for f in (0.25, 0.5, 0.75):
                    points.append(p0[e] + (a + f*(b - a))*(p1[e] - p0[e]))
                    limits.append(limit)
                    owner.append(e)
                    lengths.append((b - a)*float(np.linalg.norm(p1[e] - p0[e])))
        if not points:
            return 0, floor
        deep, depth = _points_deeper_than(np.array(points), np.array(limits), x, tri,
                                          edges[np.array(owner)] if own else None,
                                          self._adjacency(master) if own else None)
        # the margin to the warning: a point between the samples lies at most a quarter of its chord deeper than
        # the nearest sample (the distance changes at most as fast as the point moves along the edge)
        owner, limits, lengths = np.array(owner), np.array(limits), np.array(lengths)
        slack = np.min(limits - np.where(np.isfinite(depth), depth, np.inf) - 0.25*lengths) if len(depth) else floor
        return int(np.unique(owner[deep]).size), float(min(floor, slack))

    def _inside_nodes(self, x, master, nodes):
        """The nodes of nodes that lie in a closed tetrahedron of master's body that does not have them as a vertex."""
        tets = self.body_tets[master]
        corners = x[tets]
        box, point = points_in_boxes(x[nodes], corners.min(axis=1), corners.max(axis=1))
        own = np.any(tets[box] == nodes[point][:, None], axis=1)
        box, point = box[~own], point[~own]
        if not len(box):
            return set()
        a = corners[box, 0]
        m = np.stack([corners[box, 1] - a, corners[box, 2] - a, corners[box, 3] - a], axis=2)
        lam = np.linalg.solve(m, (x[nodes[point]] - a)[:, :, None])[:, :, 0]
        bary = np.concatenate([1.0 - lam.sum(axis=1, keepdims=True), lam], axis=1)
        return set(int(k) for k in nodes[np.unique(point[np.all(bary > -1e-9, axis=1)])])

    def _adjacency(self, master):
        """The node-to-node adjacency (sharing a tetrahedron) of master's body, as a sparse boolean matrix (cached)."""
        cache = getattr(self, "_adjacency_cache", None)
        if cache is None:
            cache = self._adjacency_cache = {}
        if master not in cache:
            from scipy.sparse import coo_matrix
            tets = self.body_tets[master]
            rows = np.repeat(tets, 4, axis=1).ravel()
            cols = np.tile(tets, (1, 4)).ravel()
            cache[master] = coo_matrix((np.ones(len(rows), dtype=bool), (rows, cols)), shape=(self.n, self.n)).tocsr()
        return cache[master]

    def inside_other_body(self, x):
        """Per slot, whether its node lies in a closed element of the master tag's body at x (N, 3)."""
        out = np.zeros(len(self.node), dtype=bool)
        for (slave, master), sl in zip(self.passes, self.slices):
            nodes = self.node[sl]
            if slave == master:
                # self-contact: a node inside an element of its body that does not have it as a vertex
                if len(nodes):
                    out[sl] = self._inside_own_body(x, master, nodes)
                continue
            hit = nodes_inside(x, self.body_tets[master], nodes)
            out[sl.start + hit] = True
        return out

    def _inside_own_body(self, x, name, nodes):
        """Per node of nodes: whether it lies in a closed tetrahedron of its tag's body that does not have it as a
        vertex."""
        tets = self.body_tets[name]
        corners = x[tets]
        box, point = points_in_boxes(x[nodes], corners.min(axis=1), corners.max(axis=1))
        own = np.any(tets[box] == nodes[point][:, None], axis=1)
        box, point = box[~own], point[~own]
        out = np.zeros(len(nodes), dtype=bool)
        if not len(box):
            return out
        a = corners[box, 0]
        m = np.stack([corners[box, 1] - a, corners[box, 2] - a, corners[box, 3] - a], axis=2)
        lam = np.linalg.solve(m, (x[nodes[point]] - a)[:, :, None])[:, :, 0]
        bary = np.concatenate([1.0 - lam.sum(axis=1, keepdims=True), lam], axis=1)
        out[np.unique(point[np.all(bary > -1e-9, axis=1)])] = True
        return out

    def initial_state(self, reach=0.0):
        """The state before the first step; reach widens the capture boxes (the check of the initial state)."""
        s = len(self.node)
        return dict(status=np.zeros(s, dtype=np.int8), stick=np.zeros((s, 3)), force=np.zeros((s, 3)),
                    masters=np.zeros((s, 3), dtype=np.int64), phi=np.zeros((s, 3)), gap=np.full(s, np.inf),
                    reference=np.full(s, np.inf), penetration=np.array([float(reach)]),
                    **({"k": np.zeros(s)} if self.has_self else {}))

    def _candidates(self, x0, x1, inflation, penetration, cache):
        """Per pass i, the (triangle, slave node) pairs with the node at x1 in the triangle's capture box over
        x0 -> x1 inflated by inflation[i] + penetration: from a new search, or (cache) from the candidates of the
        last search's widened boxes while those contain every box of this step."""
        c = self._cache if cache else None
        if c is not None:
            moved = max(float(np.max(np.linalg.norm(x0 - c["x"], axis=1))),
                        float(np.max(np.linalg.norm(x1 - c["x"], axis=1))))
            # a box of this step lies within the widened box of the search if its inflation and penetration and
            # twice the largest displacement since the search (each corner and each node moved at most that) stay
            # within the widened inflation and penetration, kept a rounding margin below it
            if all(f + penetration + 2.0*moved <= t*(1.0 - 1e-12) for f, t in zip(inflation, c["total"])):
                out = []
                for i, (_, master) in enumerate(self.passes):
                    lo, hi = boxes_of_triangles(x0, self.tags[master].tri, moved=x1, inflation=inflation[i],
                                                penetration=penetration)
                    box, point = c["pairs"][i]
                    p = x1[self.node[self.slices[i]][point]]
                    keep = np.all((p >= lo[box]) & (p <= hi[box]), axis=1)
                    out.append((box[keep], point[keep]))
                if CHECK_SKIN:
                    fresh = self._candidates(x0, x1, inflation, penetration, False)
                    self.searches -= 1
                    for (b0, p0), (b1, p1) in zip(out, fresh):
                        if not (np.array_equal(b0, b1) and np.array_equal(p0, p1)):
                            raise AssertionError("the skin's candidates differ from a new search")
                    self.skin_checks += 1
                return out
        self.searches += 1
        widen = SKIN*self.shortest_reference + penetration
        out, kept = [], []
        for i, (_, master) in enumerate(self.passes):
            tri = self.tags[master].tri
            nodes = self.node[self.slices[i]]
            lo, hi = boxes_of_triangles(x0, tri, moved=x1, inflation=inflation[i], penetration=penetration)
            if not cache:
                out.append(points_in_boxes(x1[nodes], lo, hi))
                continue
            wide = boxes_of_triangles(x0, tri, moved=x1, inflation=inflation[i] + widen, penetration=penetration)
            box, point = points_in_boxes(x1[nodes], *wide)
            kept.append((box, point))
            keep = np.all((x1[nodes[point]] >= lo[box]) & (x1[nodes[point]] <= hi[box]), axis=1)
            out.append((box[keep], point[keep]))
        if cache:
            self._cache = dict(x=x1.copy(), pairs=kept, total=[f + widen + penetration for f in inflation])
        return out

    def _project(self, x0, x1, penetration, cache=False, state=None):
        """Per slot at x1: nearest triangle index (-1 if none), its master nodes (S, 3), phi (S, 3), signed gap,
        unit normal (S, 3), the master triangle's shortest edge, and whether the node is off the tag's rim.
        cache: take the candidates from the skin of the last search (the steps of a run). state: the state of the
        step before, for the self-contact passes (their choice depends on which slots were paired)."""
        s = len(self.node)
        tri_of = np.full(s, -1)
        masters = np.zeros((s, 3), dtype=np.int64)
        phi = np.zeros((s, 3))
        gap = np.full(s, np.inf)
        normal = np.zeros((s, 3))
        edge = np.full(s, np.inf)
        motion = float(np.max(np.linalg.norm(x1 - x0, axis=1))) if len(x0) else 0.0
        #: per slot, a self-contact node behind its nearest face but not inside the body there (set below)
        self.self_rejected = np.zeros(s, dtype=bool)
        frames = {name: self.tags[name].frame(x1) for name in sorted({m for _, m in self.passes})}
        inflation = [motion + 1e-3*float(frames[m][3].min()) for _, m in self.passes]
        if self.has_self:
            # a self-contact node can come behind a face it looks toward over that face's edge (a corner landing on
            # a corner): its capture boxes reach FIRST_DEPTH of the tag's largest reference length beyond the face
            inflation = [f + (FIRST_DEPTH*float(frames[m][3].max()) if self_pass else 0.0)
                         for f, (_, m), self_pass in zip(inflation, self.passes, self.self_pass)]
        candidates = self._candidates(x0, x1, inflation, penetration, cache)
        for i, (slave, master) in enumerate(self.passes):
            sl = self.slices[i]
            tag = self.tags[master]
            n_f, n_e, n_v, shortest = frames[master]
            nodes = self.node[sl]
            box, point = candidates[i]
            if not box.size:
                continue
            if self.self_pass[i]:
                self._project_self(i, x1, frames[master], box, point, state,
                                   (tri_of, masters, phi, gap, normal, edge))
                continue
            a, b, c = x1[tag.tri[box, 0]], x1[tag.tri[box, 1]], x1[tag.tri[box, 2]]
            p = x1[nodes[point]]
            w, feature = closest_points(p, a, b, c)
            xc = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
            r = p - xc
            dist2 = np.einsum("ki,ki->k", r, r)
            # the nearest triangle per node; ties to the lowest triangle index
            order = np.lexsort((box, dist2, point))
            first = np.concatenate([[True], point[order][1:] != point[order][:-1]])
            pick = order[first]
            pt, tb, ft, rr = point[pick], box[pick], feature[pick], r[pick]
            dist = np.sqrt(dist2[pick])
            # the outward direction at the closest point: face normal, or the edge or vertex pseudo-normal
            psi = n_f[tb].copy()
            on_edge = ft >= 4
            on_vertex = (ft >= 1) & (ft <= 3)
            psi[on_edge] = n_e[tag.tri_edges[tb[on_edge], ft[on_edge] - 4]]
            psi[on_vertex] = n_v[tag.tri[tb[on_vertex], ft[on_vertex] - 1]]
            sign = np.where(np.einsum("ki,ki->k", rr, psi) < 0, -1.0, 1.0)
            safe = np.where(dist > 0, dist, 1.0)
            nrm = np.where((dist > 0)[:, None], sign[:, None]*rr/safe[:, None], psi)
            g = sign*dist
            # the rim: an edge with one tag face, or a vertex on such an edge, with the node off the footprint
            rim = np.zeros(len(pt), bool)
            if tag.rim_edge.any():
                edge_ids = np.where(on_edge, tag.tri_edges[tb, np.clip(ft - 4, 0, 2)], -1)
                rim_e = on_edge & tag.rim_edge[np.maximum(edge_ids, 0)]
                rim_v = on_vertex & tag.rim_vertex[tag.tri[tb, np.clip(ft - 1, 0, 2)]]
                # off the footprint: the node's offset has a part beyond the incident face's plane normal cone
                tangential = rr - np.einsum("ki,ki->k", rr, n_f[tb])[:, None]*n_f[tb]
                off = np.linalg.norm(tangential, axis=1) > RIM_TOLERANCE*shortest[tb]
                rim = (rim_e | rim_v) & off
                # on the rim within the tolerance, the gap is the signed distance to the face's plane and the
                # reaction acts at the node's projection on it (unclipped weights, slightly negative just beyond
                # the rim): |x_s - x_c| there is mostly the lateral offset, and its sign would flip as the node
                # crosses the plane, making the potential jump by k offset^2 / 2
                plane = (rim_e | rim_v) & ~off
                if plane.any():
                    nf = n_f[tb[plane]]
                    corner = x1[tag.tri[tb[plane], 0]]
                    gp = np.einsum("ki,ki->k", p[pick][plane] - corner, nf)
                    foot = p[pick][plane] - gp[:, None]*nf
                    w_plane = _barycentric(foot, x1[tag.tri[tb[plane], 0]], x1[tag.tri[tb[plane], 1]],
                                           x1[tag.tri[tb[plane], 2]])
                    g[plane] = gp
                    nrm[plane] = nf
                    w_pick = w[pick]
                    w_pick[plane] = w_plane
                else:
                    w_pick = w[pick]
            else:
                w_pick = w[pick]
            idx = sl.start + pt
            keep = ~rim
            tri_of[idx[keep]] = tb[keep]
            masters[idx[keep]] = tag.tri[tb[keep]]
            phi[idx[keep]] = w_pick[keep]
            gap[idx[keep]] = g[keep]
            normal[idx[keep]] = nrm[keep]
            edge[idx[keep]] = shortest[tb[keep]]
        return tri_of, masters, phi, gap, normal, edge

    def _element_test(self, x, name, nodes, tris):
        """Per candidate (node, triangle): whether the node lies in a closed tetrahedron of the mesh that does not
        have it as a vertex and shares a vertex with the triangle (the node is inside another part of its body,
        behind that triangle). nodes (K,), tris (K, 3)."""
        k = len(nodes)
        out = np.zeros(k, dtype=bool)
        if not k:
            return out
        ptr, cells = self.self_data[name]["node_tets"]
        cand, tet = [], []
        for j in range(3):
            v = tris[:, j]
            count = ptr[v + 1] - ptr[v]
            cand.append(np.repeat(np.arange(k), count))
            starts = np.repeat(ptr[v], count)
            offset = np.arange(int(count.sum())) - np.repeat(np.cumsum(count) - count, count)
            tet.append(cells[starts + offset])
        cand, tet = np.concatenate(cand), np.concatenate(tet)
        key = np.unique(cand.astype(np.int64)*len(self.tets) + tet)
        cand, tet = key//len(self.tets), key % len(self.tets)
        corners = self.tets[tet]
        own = np.any(corners == nodes[cand][:, None], axis=1)
        cand, tet, corners = cand[~own], tet[~own], corners[~own]
        if not len(cand):
            return out
        p = x[corners]
        a = p[:, 0]
        m = np.stack([p[:, 1] - a, p[:, 2] - a, p[:, 3] - a], axis=2)
        lam = np.linalg.solve(m, (x[nodes[cand]] - a)[:, :, None])[:, :, 0]
        bary = np.concatenate([1.0 - lam.sum(axis=1, keepdims=True), lam], axis=1)
        hit = np.all(bary > -1e-9, axis=1)
        out[np.unique(cand[hit])] = True
        return out

    def _element_neighbours(self, name, nodes, tris):
        """Per (node, triangle): whether a vertex of the triangle shares a tetrahedron with the node."""
        ptr, cells = self.self_data[name]["node_tets"]
        out = np.zeros(len(nodes), dtype=bool)
        for k, (node, tri) in enumerate(zip(nodes, tris)):
            around = self.tets[cells[ptr[node]:ptr[node + 1]]]
            out[k] = bool(np.isin(tri, around).any())
        return out

    def _facing(self, nodes, tris, n_f, n_v):
        """Per candidate (node, triangle index of the tag): how squarely the node looks toward the triangle, -n_v .
        n_T with n_v the node's angle-weighted normal on the tag and n_T the triangle's, at the current state."""
        return -np.einsum("ki,ki->k", n_v[nodes], n_f[tris])

    def _project_self(self, i, x1, frame, box, point, state, out):
        """The choice of a self-contact pass, the same at every step: the node's own triangles are left out, and so
        are those it does not look toward (FACING); the nearest of the rest is the node's. Behind it, the node pairs
        only if it is inside the body there (self_rejected marks the others)."""
        tri_of, masters, phi, gap, normal, edge = out
        sl = self.slices[i]
        name = self.passes[i][1]
        tag = self.tags[name]
        n_f, n_e, n_v, shortest = frame
        nodes = self.node[sl]
        tri = tag.tri[box]
        own = np.any(tri == nodes[point][:, None], axis=1)
        box, point, tri = box[~own], point[~own], tri[~own]
        if not box.size:
            return
        a, b, c = x1[tri[:, 0]], x1[tri[:, 1]], x1[tri[:, 2]]
        p = x1[nodes[point]]
        w, feature = closest_points(p, a, b, c)
        xc = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
        r = p - xc
        dist2 = np.einsum("ki,ki->k", r, r)
        psi = n_f[box].copy()
        on_edge = feature >= 4
        on_vertex = (feature >= 1) & (feature <= 3)
        psi[on_edge] = n_e[tag.tri_edges[box[on_edge], feature[on_edge] - 4]]
        psi[on_vertex] = n_v[tri[on_vertex, feature[on_vertex] - 1]]
        sign = np.where(np.einsum("ki,ki->k", r, psi) < 0, -1.0, 1.0)
        # only the triangles the node looks toward count (FACING): its own surface around it and a side of the
        # other part in the plane of its own side do not; of those, the nearest decides
        facing = self._facing(nodes[point], box, n_f, n_v) >= FACING
        box, point, tri, w, r, dist2, psi, sign, feature = (box[facing], point[facing], tri[facing], w[facing],
                                                            r[facing], dist2[facing], psi[facing], sign[facing],
                                                            feature[facing])
        if not box.size:
            return
        order = np.lexsort((box, dist2, point))
        first = np.concatenate([[True], point[order][1:] != point[order][:-1]])
        pick = order[first]
        pt, tb, rr = point[pick], box[pick], r[pick]
        dist = np.sqrt(dist2[pick])
        sg = sign[pick]
        safe = np.where(dist > 0, dist, 1.0)
        nrm = np.where((dist > 0)[:, None], sg[:, None]*rr/safe[:, None], psi[pick])
        g = sg*dist
        w_pick = w[pick].copy()
        idx = sl.start + pt
        # beside the face: a node whose closest point is on the face's edge, off its footprint by at most BESIDE of
        # the face's reference length and behind its plane, is taken against the plane (the rims of coplanar
        # sides, which their Poisson bulge sets beside each other), as the rim of a pair within its tolerance
        ft = feature[pick]
        nf = n_f[tb]
        lateral = rr - np.einsum("ki,ki->k", rr, nf)[:, None]*nf
        corner = x1[tag.tri[tb, 0]]
        plane_gap = np.einsum("ki,ki->k", x1[nodes[pt]] - corner, nf)
        beside = (ft != 0) & (np.linalg.norm(lateral, axis=1) <= BESIDE*shortest[tb]) & (plane_gap < 0)
        if beside.any():
            foot = x1[nodes[pt[beside]]] - plane_gap[beside][:, None]*nf[beside]
            t3 = tag.tri[tb[beside]]
            w_pick[beside] = _barycentric(foot, x1[t3[:, 0]], x1[t3[:, 1]], x1[t3[:, 2]])
            g[beside] = plane_gap[beside]
            nrm[beside] = nf[beside]
        # a node behind the nearest face pairs only if it lies inside another part of the body behind it (the
        # element test), or is within FIRST_DEPTH of the face's reference length behind it, inside or beside its
        # footprint; otherwise it is behind a face it is not inside of (the far side of a thin wall), unpaired
        behind = g < 0
        if behind.any():
            good = self._element_test(x1, name, nodes[pt[behind]], tag.tri[tb[behind]])
            near = ((ft[behind] == 0) | beside[behind]) & (-g[behind] <= FIRST_DEPTH*shortest[tb[behind]])
            # not with a triangle a vertex of which shares an element with the node: on a thin tapered part the node
            # lies a thickness behind its own back face, which can belong to a thicker element (a review's blade)
            if near.any():
                near[near] = ~self._element_neighbours(name, nodes[pt[behind][near]], tag.tri[tb[behind][near]])
            bad = ~(good | near)
            self.self_rejected[idx[behind]] = bad
            if bad.any():
                # a node behind its nearest face with no face to pair, yet inside another part of the body (in an
                # element that does not have it as a vertex): that part's faces were not found, a passage in silence
                lost = nodes[pt[behind][bad]]
                inside = self._inside_own_body(x1, name, lost)
                if inside.any():
                    k = int(np.flatnonzero(inside)[0])
                    raise PairTooDeep(int(lost[k]), float(-g[behind][bad][k]), float(shortest[tb[behind][bad][k]]),
                                      kind="lost")
        tri_of[idx] = tb
        masters[idx] = tag.tri[tb]
        phi[idx] = w_pick
        gap[idx] = g
        normal[idx] = nrm
        edge[idx] = shortest[tb]

    def _self_springs(self, x, new, tri_of, normal_tri):
        """The springs of self-contact slots that pair at this step (new, boolean over slots): k = kappa omega_0^2
        (m/A)_min A_s / 2 with A_s = sum over the node's triangles of (A_i/3) max(0, -n_i . n_T), the current
        normals, reference areas. Returns k per slot (0 elsewhere)."""
        k = np.zeros(len(self.node))
        for i, (_, name) in enumerate(self.passes):
            if not self.self_pass[i]:
                continue
            sl = self.slices[i]
            slots = np.flatnonzero(new[sl]) + sl.start
            if not len(slots):
                continue
            tag = self.tags[name]
            data = self.self_data[name]
            ptr, tris = data["node_tris"]
            a, b, c = x[tag.tri[:, 0]], x[tag.tri[:, 1]], x[tag.tri[:, 2]]
            cross = np.cross(b - a, c - a)
            n_now = cross/np.maximum(np.linalg.norm(cross, axis=1), 1e-300)[:, None]
            for s in slots:
                node = self.node[s]
                mine = tris[ptr[node]:ptr[node + 1]]
                facing = np.maximum(0.0, -(n_now[mine] @ n_now[tri_of[s]]))
                area = float(np.sum(data["area"][mine]/3*facing))
                if area <= 0:
                    raise PairTooDeep(int(node), 0.0, 0.0, kind="spring")
                k[s] = self.half_k*self.self_ratio[name]*area
        return k

    def step(self, u0, u1, state, cache=False):
        """The pair forces of the step u0 -> u1 (both (N, 3)) from the state of the step before.

        Returns the new state, the nodal force (3 N,), the contact energy, the friction dissipation of the step,
        the smallest gap of the formed and outside pairs (inf if none) and omega_c^2 of the formed pairs. cache
        takes the candidates from the skin of the last search (the steps of a run; the pairs are the same).
        """
        x0 = self.nodes_ref + u0
        x1 = self.nodes_ref + u1
        tri_of, masters, phi, gap, normal, edge = self._project(x0, x1, float(state["penetration"][0]), cache,
                                                                state if self.has_self else None)
        before = state["status"]
        found = tri_of >= 0
        inside = found & (gap < 0)
        first = before == NONE
        allowed = (before == OUTSIDE) | (before == PAIRED) | (first & (-gap <= FIRST_DEPTH*edge))
        if self.has_self:
            # a self-contact slot pairs when its node is inside the body behind its face; one that was in front of
            # a face it looks toward at the step before (outside) and pairs deeper than FIRST_DEPTH passed in one
            # step: the run stops. A slot that comes inside sideways, from beside the body (rejected, or with no
            # face it looks toward: the rims of coplanar sides), pairs at its depth
            allowed = np.where(self.self_slot, ~self.self_rejected, allowed)
            pairing = self.self_slot & inside & allowed & (before != PAIRED)
            too_deep = pairing & (before == OUTSIDE) & (-gap > FIRST_DEPTH*edge)
            if too_deep.any():
                s = int(np.flatnonzero(too_deep)[0])
                raise PairTooDeep(int(self.node[s]), float(-gap[s]), float(edge[s]), kind="first")
        formed = inside & allowed
        status = np.where(~found, NONE, np.where(~inside, OUTSIDE, np.where(formed, PAIRED, REJECTED)))
        deep = formed & (-gap > STOP_DEPTH*edge)
        if deep.any():
            s = int(np.flatnonzero(deep)[0])
            raise PairTooDeep(int(self.node[s]), float(-gap[s]), float(edge[s]))
        if self.has_self:
            # a self-contact spring is set as its pair forms and kept until the pair is released
            kept = np.where(self.self_slot & formed & (before == PAIRED), state["k"], 0.0)
            k_self = kept + self._self_springs(x1, pairing, tri_of, None)
            k = np.where(self.self_slot, k_self, self.k)
            # the stick spring of a released self-contact pair is the one it had (its stored energy is released)
            k_stick = np.where(k > 0, k, np.where(state["k"] > 0, state["k"], 1.0))
        else:
            k = k_stick = self.k
        g = np.where(formed, gap, 0.0)
        normal_force = -k*g                                   # >= 0 on formed pairs
        # friction: the stick force of the step before (zero unless the slot was paired), projected on the new
        # tangent plane and loaded by the tangential relative slip of the node against the convected point
        du = u1 - u0
        was = (before == PAIRED)[:, None]
        relative = du[self.node] - np.einsum("si,sij->sj", phi, du[masters])
        prev = np.where(was, state["stick"], 0.0)
        projected = prev - normal*np.einsum("si,si->s", prev, normal)[:, None]
        slide = relative - normal*np.einsum("si,si->s", relative, normal)[:, None]
        trial = projected - k_stick[:, None]*slide
        size = np.sqrt(np.einsum("si,si->s", trial, trial))
        limit = self.mu*normal_force
        scale = np.where(size > limit, limit/np.where(size > 0, size, 1.0), 1.0)
        new_stick = np.where(formed[:, None], trial*scale[:, None], 0.0)
        # dissipation: the work of the tangential forces on the relative motion (trapezoidal, as the integrator
        # applies them) less the change of the stick energy, once per pair (a slot carries the node's force and its
        # reaction); it includes the stick energy that a pair which opens releases, as for rigid surfaces
        work = -0.5*np.einsum("si,si->s", prev + new_stick, relative)
        stored = (np.einsum("si,si->s", new_stick, new_stick) - np.einsum("si,si->s", prev, prev))/(2*k_stick)
        dissipated = float(np.sum(np.where(formed | (before == PAIRED), work - stored, 0.0)))
        force = normal_force[:, None]*normal + new_stick
        nodal = np.zeros((self.n, 3))
        np.add.at(nodal, self.node, force)
        np.add.at(nodal, masters.ravel(), -(phi[:, :, None]*force[:, None, :]).reshape(-1, 3))
        energy = float(np.sum(0.5*k*g*g + np.einsum("si,si->s", new_stick, new_stick)/(2*k_stick)))
        visible = found & ((status == PAIRED) | (status == OUTSIDE))
        min_gap = float(np.min(gap[visible])) if visible.any() else np.inf
        omega_sq = self.frequency_sq(formed, masters, phi, k)
        new = dict(status=status.astype(np.int8), stick=new_stick, force=force, masters=masters, phi=phi,
                   gap=gap, reference=edge, penetration=np.array([float(np.max(-g)) if formed.any() else 0.0]))
        if self.has_self:
            new["k"] = np.where(formed, k, 0.0)
        return new, nodal.ravel(), energy, dissipated, min_gap, omega_sq

    def frequency_sq(self, formed, masters, phi, k=None):
        """Gershgorin bound of M^-1/2 K_c M^-1/2 over the formed pairs (isotropic springs k (b b^T) x I); k per
        slot, the pass springs by default."""
        if not formed.any():
            return 0.0
        s = np.flatnonzero(formed)
        k = (self.k if k is None else k)[s]
        nodes = np.concatenate([self.node[s][:, None], masters[s]], axis=1)       # (P, 4)
        b = np.concatenate([np.ones((len(s), 1)), -phi[s]], axis=1)               # (P, 4)
        root = np.sqrt(self.mass[nodes])                                          # (P, 4)
        scaled = np.abs(b)/root                                                   # |b_b| / sqrt(m_b)
        row = k[:, None]*scaled*scaled.sum(axis=1)[:, None]                       # k |b_a|/sqrt(m_a) sum_b ...
        total = np.zeros(self.n)
        np.add.at(total, nodes.ravel(), row.ravel())
        return float(total.max())

    def gaps(self, u, state):
        """The smallest gap at the displacement u of the slots that the state has paired or outside, without
        changing the state (for interpolated outputs); inf if none."""
        x = self.nodes_ref + u
        tri_of, masters, phi, gap, normal, edge = self._project(x, x, float(state["penetration"][0]),
                                                                state=state if self.has_self else None)
        seen = (tri_of >= 0) & ((state["status"] == PAIRED) | (state["status"] == OUTSIDE))
        return float(np.min(gap[seen])) if seen.any() else np.inf


#: leave out the undeclared overlap check while no node can have come deeper than its limit since the last check:
#: twice the largest nodal motion since then below the last check's margin (the pair status unchanged)
OVERLAP_SKIP = True


class UndeclaredOverlap:
    """The undeclared overlap check (registration UW): an exterior node of one connected body that lies in an element
    of another, deeper below that body's surface than DEPTH of the nearest face's reference length (more than it was
    in the starting state), and in no formed pair against that body. Contact that nobody declared gives no force;
    this only names it. formed, wherever it is taken: the sorted keys body*N + node of the nodes in a formed pair
    against body (or None), an array the caller does not change afterwards (the same object while nothing changed)."""

    def __init__(self, mesh, labels):
        tets = np.asarray(mesh.tets, dtype=np.int64)
        self.labels = np.asarray(labels)
        self.n = len(self.labels)
        self.count = int(self.labels.max()) + 1 if len(self.labels) else 0
        self.tets, self.faces, self.opposite, self.nodes = [], [], [], []
        owner = self.labels[tets[:, 0]]
        for b in range(self.count):
            t = tets[owner == b]
            f = _exterior_faces(t)
            self.tets.append(t)
            self.faces.append(f)
            self.opposite.append(_opposite_vertices(f, t))
            self.nodes.append(np.unique(f))
        self.checked = self.skipped = self.partial = 0
        self._last = None
        self.start = {}

    def _depths(self, x, b, nodes, reference, reach=None):
        """For the nodes (P,) inside body b's elements at x: (nodes, depth, limit): the distance to b's nearest
        exterior face and DEPTH times that face's reference length (reference: per face of b). With reach (a
        distance), only faces within it are measured, and a node farther than it from every face gets depth inf."""
        tri = self.faces[b]
        inside = nodes[nodes_inside(x, self.tets[b], nodes)] if len(nodes) else nodes
        some = max(1, PAIRS//max(1, len(tri)))
        if reach is None and len(inside) > some:        # every node with every face: some of the nodes at a time
            parts = [self._depths_of(x, b, inside[k:k + some], reference, None) for k in range(0, len(inside), some)]
            return (inside, *(np.concatenate(q) for q in zip(*parts)))
        return (inside, *self._depths_of(x, b, inside, reference, reach))

    def _depths_of(self, x, b, inside, reference, reach):
        """(depth, limit) of ``_depths`` for the nodes inside, which lie in body b's elements."""
        tri = self.faces[b]
        depth = np.full(len(inside), np.inf)
        limit = np.full(len(inside), DEPTH*float(np.min(reference)) if len(reference) else np.inf)
        if not len(inside):
            return depth, limit
        corners = x[tri]
        if reach is None:
            box = np.repeat(np.arange(len(tri)), len(inside))
            point = np.tile(np.arange(len(inside)), len(tri))
        else:
            box, point = points_in_boxes(x[inside], corners.min(axis=1) - reach, corners.max(axis=1) + reach)
        if len(box):
            a, bb, c = corners[box, 0], corners[box, 1], corners[box, 2]
            q = x[inside[point]]
            w, _ = closest_points(q, a, bb, c)
            xc = w[:, :1]*a + w[:, 1:2]*bb + w[:, 2:]*c
            d = np.linalg.norm(q - xc, axis=1)
            # the nearest face; among faces equally near, the smallest reference length
            order = np.lexsort((reference[box], d, point))
            point, d, box = point[order], d[order], box[order]
            first = np.r_[True, point[1:] != point[:-1]]
            depth[point[first]] = d[first]
            limit[point[first]] = DEPTH*reference[box[first]]
        return depth, limit

    def _all(self, x, formed, references, exact=False):
        """Every (node, body) with the node of another body inside body's elements and not in a formed pair against
        it: {(node, body): (depth, limit)}; exact: every face measured."""
        out = {}
        for b in range(self.count):
            if not len(self.faces[b]):
                continue
            lo, hi = x[self.nodes[b]].min(axis=0), x[self.nodes[b]].max(axis=0)
            others = [self.nodes[a] for a in range(self.count) if a != b]
            if not others:
                continue
            others = np.concatenate(others)
            near = others[np.all((x[others] >= lo) & (x[others] <= hi), axis=1)]
            if formed is not None and len(near) and len(formed):
                near = near[~np.isin(b*self.n + near, formed, assume_unique=False)]
            if not len(near):
                continue
            reach = None
            if not exact:
                d0 = max((self.start.get((int(k), b), 0.0) for k in near), default=0.0) if self.start else 0.0
                reach = DEPTH*float(np.max(references[b])) + d0
            inside, depth, limit = self._depths(x, b, near, references[b], reach)
            for k, d, lim in zip(inside, depth, limit):
                out[(int(k), b)] = (float(d), float(lim))
        return out

    def _references(self, x):
        return [_face_reference(x, self.faces[b], self.opposite[b]) for b in range(self.count)]

    def begin(self, x, formed):
        """The starting state: each overlapping node's depth, kept; returns the start overlap farthest above its
        limit as (node, body, depth, limit) or None."""
        found = self._all(x, formed, self._references(x), exact=True)
        self.start = {key: d for key, (d, _) in found.items()}
        worst = None
        for (k, b), (d, lim) in found.items():
            if d > lim and (worst is None or d - lim > worst[2] - worst[3]):
                worst = (k, b, d, lim)
        return worst

    def step(self, x, formed):
        """The nodes that count at x: [(node, body, depth, limit)]. The check is left out while twice the largest
        nodal motion since the last check is below its margin and no node has left a formed pair since then (a node
        that forms a pair is only left out; one that leaves it counts from then on, possibly already deep)."""
        last = self._last
        if OVERLAP_SKIP and last is not None:
            d = x - last[0]
            moved = float(np.sqrt(np.max(np.einsum("ij,ij->i", d, d))))
            margin = last[1]
            held = last[2]
            released = (np.zeros(0, dtype=np.int64) if held is None or not len(held) or formed is held else
                        held if formed is None else np.setdiff1d(held, formed, assume_unique=True))
            if len(released) and 2.0*moved < margin:
                # only the nodes let go are measured: from here a node moves at most moved + its motion since the
                # last check, so the margin left to each is its room below the smallest limit of the body (the
                # nearest face, and so the limit, can change) less twice what was moved; a node let go outside has
                # all of that room, which the last check, where it was held, did not measure (from the review)
                self.partial += 1
                for b in np.unique(released//self.n):
                    nodes = released[released//self.n == b] % self.n
                    reference = _face_reference(x, self.faces[b], self.opposite[b])
                    floor_b = DEPTH*float(np.min(reference))
                    margin = min(margin, floor_b - 2.0*moved)
                    inside, depth, limit = self._depths(x, int(b), nodes, reference)
                    for k, d, lim in zip(inside, depth, limit):
                        grown = d - self.start.get((int(k), int(b)), 0.0)
                        margin = min(margin, (lim if grown > lim else floor_b) - grown - 2.0*moved)
                self._last = (last[0], margin, formed)
            if 2.0*moved < margin:
                self.skipped += 1
                return []
        self.checked += 1
        references = self._references(x)
        floors = [DEPTH*float(np.min(r)) if len(r) else np.inf for r in references]
        floor = min(floors, default=np.inf)
        found = self._all(x, formed, references)
        # a node's starting depth is its allowance only until it leaves the other body (from the review)
        if self.start:
            held = set() if formed is None else set(formed.tolist())
            for key in [key for key in self.start if key not in found and key[1]*self.n + key[0] not in held]:
                del self.start[key]
        out, margin = [], floor
        for (k, b), (d, lim) in found.items():
            grown = d - self.start.get((k, b), 0.0)
            if grown > lim and not np.isfinite(d):
                _, dd, ll = self._depths(x, b, np.array([k]), references[b])
                d, lim = float(dd[0]), float(ll[0])
                grown = d - self.start.get((k, b), 0.0)
            if grown > lim:
                out.append((k, b, d, lim))
            else:
                # the room below the body's smallest limit, not the nearest face's: another face, with a smaller
                # limit, can become the nearest (from the review: graded meshes); none left, the next step checks
                margin = min(margin, floors[b] - grown)
                if self.start.get((k, b), 0.0) > 0.0:
                    # it keeps its allowance only while inside: it cannot leave before moving its depth
                    margin = min(margin, d)
        self._last = (x.copy(), margin, formed)
        return out
