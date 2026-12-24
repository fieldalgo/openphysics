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

from ._contact_search import boxes_of_triangles, points_in_boxes

#: largest depth (share of the master triangle's shortest edge) at which a pair may form on first detection
FIRST_DEPTH = 0.25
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

# pair status of a slot at a step
NONE, OUTSIDE, PAIRED, REJECTED = 0, 1, 2, 3


class PairTooDeep(Exception):
    def __init__(self, node, depth, edge):
        super().__init__(node, depth, edge)
        self.node, self.depth, self.edge = node, depth, edge


def closest_points(p, a, b, c):
    """Closest points of the triangles (a, b, c) to the points p (all (K, 3)), after Ericson's regions.

    Returns the barycentric weights (K, 3) of (a, b, c) and the feature (K,): 0 the interior, 1, 2, 3 the
    vertices a, b, c, 4, 5, 6 the edges ab, bc, ca. The first matching region wins, in Ericson's order.
    """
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


def segments_pierce(p0, p1, corners, depth=0.0):
    """Whether each segment p0 -> p1 (K, 3) passes through its triangle corners (K, 3, 3) deeply: crossing the
    triangle's plane inside the triangle (Moller-Trumbore), with both ends farther than depth times the triangle's
    shortest edge from that plane and the crossing point farther than that from the triangle's sides. A segment in
    the triangle's plane does not pierce it; nor does one that grazes it by the size of a contact penetration."""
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
    # the margin in length: depth times the shortest edge; the distance of the crossing point to each side is its
    # barycentric weight times the height over that side
    edge = np.stack([np.linalg.norm(c - b, axis=1), np.linalg.norm(e2, axis=1), np.linalg.norm(e1, axis=1)], axis=1)
    twice_area = np.linalg.norm(np.cross(e1, e2), axis=1)
    inset = np.min(np.stack([w, u, v], axis=1)*twice_area[:, None]/np.maximum(edge, 1e-300), axis=1)
    normal = np.cross(e1, e2)/np.maximum(twice_area, 1e-300)[:, None]
    ends = np.minimum(np.abs(np.einsum("ki,ki->k", p0 - a, normal)), np.abs(np.einsum("ki,ki->k", p1 - a, normal)))
    margin = depth*np.min(edge, axis=1)
    return ok & (t > 0) & (t < 1) & (np.minimum(np.minimum(u, v), w) > 0) & (inset > margin) & (ends > margin)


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


class PairContact:
    """The declared pairs of exterior face tags, with their slots, state and per-step evaluation."""

    def __init__(self, mesh, mass, pairs, kappa, omega0_sq):
        """pairs: {(tag_a, tag_b): friction coefficient}. Refusals are the caller's (tags, self pairs, shared
        nodes); the pairs are taken in sorted order of their sorted tag names."""
        x = mesh.nodes
        self.nodes_ref = np.asarray(x, dtype=float)
        self.mass = mass
        self.n = len(x)
        canonical = sorted((tuple(sorted(key)), mu) for key, mu in pairs.items())
        tags = {}
        for (a, b), _ in canonical:
            for name in (a, b):
                if name not in tags:
                    tags[name] = _Tag(mesh.tagged_faces[name], self.n, mesh.tets)
        self.tags = tags
        # (m/A)_min over all nodes of the paired tags, from the reference configuration
        ratio = np.inf
        area_of = {}
        for name, tag in tags.items():
            area_of[name] = tributary_areas(tag, x)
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
        self.node = np.concatenate(slot_node)
        self.pass_of = np.concatenate(slot_pass)
        self.k = np.concatenate(slot_k)
        self.mu = np.concatenate(slot_mu)
        starts = np.concatenate([[0], np.cumsum([len(s) for s in slot_node])])
        self.slices = [slice(int(starts[i]), int(starts[i + 1])) for i in range(len(slot_node))]
        #: per slot, the reference normal of its node on its own (slave) tag, for the patch check
        normals = {name: vertex_normals(mesh.tagged_faces[name], x) for name in tags}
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
                raise ValueError(f"contact pair ({a!r}, {b!r}): both tags lie on one connected body (the elements "
                                 "joining them share nodes); contact of a body with itself (self-contact) is not "
                                 "supported: pair tags of separate bodies")
        #: the exterior triangles of each tag's body, for the crossing check
        self.body_faces = {name: _exterior_faces(body) for name, body in self.body_tets.items()}
        self.searches = 0
        self.skin_checks = 0
        self._cache = None
        self.initial_reach = max(float(np.max(np.linalg.norm(x[t.edges[:, 0]] - x[t.edges[:, 1]], axis=1)))
                                 for t in tags.values())

    def crossings(self, x, status):
        """Per pass, the number of edges of its slave tag that pierce an exterior triangle of the master tag's body at
        x (N, 3) with no formed pair at either end (status per slot): bodies passing through each other between their
        nodes, which node-to-face contact does not see (no edge-to-edge contact). The whole exterior of that body
        counts, not only the master tag: an edge parallel to the tag (two crossing beams) enters through the sides.
        A node formed against the other face makes its own edges cross that face by its small penetration; those
        edges are not counted, nor are crossings shallower than FIRST_DEPTH of the face (a contact penetration, or
        a face bulging past the other's rim)."""
        out = []
        for (slave, master), sl in zip(self.passes, self.slices):
            edges, tri = self.tags[slave].edges, self.body_faces[master]
            formed = np.zeros(self.n, dtype=bool)
            formed[self.node[sl][status[sl] == PAIRED]] = True
            edges = edges[~(formed[edges[:, 0]] | formed[edges[:, 1]])]
            if not len(edges):
                out.append(0)
                continue
            p0, p1 = x[edges[:, 0]], x[edges[:, 1]]
            # an edge that meets a triangle has its midpoint within half its length of that triangle's box; only the
            # triangles whose box meets the box of all the edges can be met
            half = 0.5*float(np.max(np.linalg.norm(p1 - p0, axis=1)))
            corners = x[tri]
            near = np.all(corners.max(axis=1) >= np.minimum(p0, p1).min(axis=0) - half, axis=1) & \
                np.all(corners.min(axis=1) <= np.maximum(p0, p1).max(axis=0) + half, axis=1)
            if not near.any():
                out.append(0)
                continue
            tri = tri[near]
            lo, hi = boxes_of_triangles(x, tri, inflation=half)
            box, edge = points_in_boxes(0.5*(p0 + p1), lo, hi)
            hit = segments_pierce(p0[edge], p1[edge], x[tri[box]], FIRST_DEPTH)
            out.append(int(np.unique(edge[hit]).size))
        return out

    def inside_other_body(self, x):
        """Per slot, whether its node lies in a closed element of the master tag's body at x (N, 3)."""
        out = np.zeros(len(self.node), dtype=bool)
        for (slave, master), sl in zip(self.passes, self.slices):
            nodes = self.node[sl]
            hit = nodes_inside(x, self.body_tets[master], nodes)
            out[sl.start + hit] = True
        return out

    def initial_state(self, reach=0.0):
        """The state before the first step; reach widens the capture boxes (the check of the initial state)."""
        s = len(self.node)
        return dict(status=np.zeros(s, dtype=np.int8), stick=np.zeros((s, 3)), force=np.zeros((s, 3)),
                    masters=np.zeros((s, 3), dtype=np.int64), phi=np.zeros((s, 3)), gap=np.full(s, np.inf),
                    reference=np.full(s, np.inf), penetration=np.array([float(reach)]))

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

    def _project(self, x0, x1, penetration, cache=False):
        """Per slot at x1: nearest triangle index (-1 if none), its master nodes (S, 3), phi (S, 3), signed gap,
        unit normal (S, 3), the master triangle's shortest edge, and whether the node is off the tag's rim.
        cache: take the candidates from the skin of the last search (the steps of a run)."""
        s = len(self.node)
        tri_of = np.full(s, -1)
        masters = np.zeros((s, 3), dtype=np.int64)
        phi = np.zeros((s, 3))
        gap = np.full(s, np.inf)
        normal = np.zeros((s, 3))
        edge = np.full(s, np.inf)
        motion = float(np.max(np.linalg.norm(x1 - x0, axis=1))) if len(x0) else 0.0
        frames = {name: self.tags[name].frame(x1) for name in sorted({m for _, m in self.passes})}
        inflation = [motion + 1e-3*float(frames[m][3].min()) for _, m in self.passes]
        candidates = self._candidates(x0, x1, inflation, penetration, cache)
        for i, (slave, master) in enumerate(self.passes):
            sl = self.slices[i]
            tag = self.tags[master]
            n_f, n_e, n_v, shortest = frames[master]
            nodes = self.node[sl]
            box, point = candidates[i]
            if not box.size:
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

    def step(self, u0, u1, state, cache=False):
        """The pair forces of the step u0 -> u1 (both (N, 3)) from the state of the step before.

        Returns the new state, the nodal force (3 N,), the contact energy, the friction dissipation of the step,
        the smallest gap of the formed and outside pairs (inf if none) and omega_c^2 of the formed pairs. cache
        takes the candidates from the skin of the last search (the steps of a run; the pairs are the same).
        """
        x0 = self.nodes_ref + u0
        x1 = self.nodes_ref + u1
        tri_of, masters, phi, gap, normal, edge = self._project(x0, x1, float(state["penetration"][0]), cache)
        before = state["status"]
        found = tri_of >= 0
        inside = found & (gap < 0)
        first = before == NONE
        allowed = (before == OUTSIDE) | (before == PAIRED) | (first & (-gap <= FIRST_DEPTH*edge))
        formed = inside & allowed
        status = np.where(~found, NONE, np.where(~inside, OUTSIDE, np.where(formed, PAIRED, REJECTED)))
        deep = formed & (-gap > STOP_DEPTH*edge)
        if deep.any():
            s = int(np.flatnonzero(deep)[0])
            raise PairTooDeep(int(self.node[s]), float(-gap[s]), float(edge[s]))
        k = self.k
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
        trial = projected - k[:, None]*slide
        size = np.sqrt(np.einsum("si,si->s", trial, trial))
        limit = self.mu*normal_force
        scale = np.where(size > limit, limit/np.where(size > 0, size, 1.0), 1.0)
        new_stick = np.where(formed[:, None], trial*scale[:, None], 0.0)
        # dissipation: the work of the tangential forces on the relative motion (trapezoidal, as the integrator
        # applies them) less the change of the stick energy, once per pair (a slot carries the node's force and its
        # reaction); it includes the stick energy that a pair which opens releases, as for rigid surfaces
        work = -0.5*np.einsum("si,si->s", prev + new_stick, relative)
        stored = (np.einsum("si,si->s", new_stick, new_stick) - np.einsum("si,si->s", prev, prev))/(2*k)
        dissipated = float(np.sum(np.where(formed | (before == PAIRED), work - stored, 0.0)))
        force = normal_force[:, None]*normal + new_stick
        nodal = np.zeros((self.n, 3))
        np.add.at(nodal, self.node, force)
        np.add.at(nodal, masters.ravel(), -(phi[:, :, None]*force[:, None, :]).reshape(-1, 3))
        energy = float(np.sum(0.5*k*g*g + np.einsum("si,si->s", new_stick, new_stick)/(2*k)))
        visible = found & ((status == PAIRED) | (status == OUTSIDE))
        min_gap = float(np.min(gap[visible])) if visible.any() else np.inf
        omega_sq = self.frequency_sq(formed, masters, phi)
        new = dict(status=status.astype(np.int8), stick=new_stick, force=force, masters=masters, phi=phi,
                   gap=gap, reference=edge, penetration=np.array([float(np.max(-g)) if formed.any() else 0.0]))
        return new, nodal.ravel(), energy, dissipated, min_gap, omega_sq

    def frequency_sq(self, formed, masters, phi):
        """Gershgorin bound of M^-1/2 K_c M^-1/2 over the formed pairs (isotropic springs k (b b^T) x I)."""
        if not formed.any():
            return 0.0
        s = np.flatnonzero(formed)
        k = self.k[s]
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
        tri_of, masters, phi, gap, normal, edge = self._project(x, x, float(state["penetration"][0]))
        seen = (tri_of >= 0) & ((state["status"] == PAIRED) | (state["status"] == OUTSIDE))
        return float(np.min(gap[seen])) if seen.any() else np.inf
