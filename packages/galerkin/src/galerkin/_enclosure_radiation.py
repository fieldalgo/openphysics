# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation between the surfaces of a grey diffuse 2D enclosure (package-private).

Exterior edges named in ``enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": T
or None}`` exchange radiation with each other. Every edge is one patch i of length L_i, with the
mean of T^4 over the edge (four-point Gauss, exact for P1) as its emissive power. View factors
come from Hottel's crossed-strings rule, L_i F_ij = (sum of crossed strings - sum of uncrossed
strings) / 2, exact for patches that see each other completely. The radiosities J solve [I - diag(1 - eps) F] J = diag(eps) sigma <T^4>
+ diag(1 - eps) F_amb sigma T_amb^4, and the net outward flux of a patch is
q_i = J_i - (F J)_i - F_amb,i sigma T_amb^4, applied as the consistent load q_i L_i / 2 on each
of its two nodes. Its tangent is exact: (I - F) [I - diag(1 - eps) F]^-1 diag(eps) sigma d<T^4>/dT.

Geometry (planar only):

- closed (ambient None): one closed loop is the wall, a convex polygon with the cavity inside it;
  at most one more loop, a convex polygon strictly inside the wall and facing out, is an obstacle.
  View factors past the obstacle come from ``_view_factors_2d`` (crossed strings on the mutually
  visible parts, the exact visible-interval integral where the obstacle may shadow a pair). Every
  row of F must sum to 1 within 1e-10.
- open (an ambient temperature): either every pair sees each other completely (each in front of the
  other's line, no string crossing another patch), or the patches are the outlines of exactly two
  separate convex bodies (``_view_factors_2d`` without an obstacle). F_amb,i = 1 - sum_j F_ij.

Anything else is refused by name. The matrices are dense (at most MAX_PATCHES patches).
Internal, consistent SI units.
"""
from collections.abc import Mapping

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import coo_array, csr_array

from . import _view_factors_2d as _vf2d
from .core.boundary import scalar_boundary_geometry
from .core.checks import finite_scalar

__all__ = ["MAX_PATCHES", "Enclosure", "Combined", "enclosure_radiation", "combine", "anchor",
           "view_factors", "string_lengths"]

#: Dense matrices of this many patches take about 32 MB each (F, the radiosity matrix and its LU,
#: the dense tangent block: about 130 MB) and one LU of about 2.7e9 flop (1-3 s).
MAX_PATCHES = 2000
CLOSURE_TOLERANCE = 1e-10
_GEOMETRY = 1e-12           # relative tolerance of the geometric predicates (of the enclosure size)


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def string_lengths(P, Q):
    """(S,) straight string lengths |PQ| (an unobstructed enclosure)."""
    return np.linalg.norm(np.asarray(Q, dtype=float) - np.asarray(P, dtype=float), axis=1)


def view_factors(a, b, normal):
    """(N, N) view factors of patches from a to b, oriented with the cavity on their left.

    ``a``, ``b`` (N, 2) end points, ``normal`` (N, 2) unit normals into the cavity. A pair whose
    patches lie behind each other's lines (or on them) has F = 0.
    """
    n = len(a)
    length = np.linalg.norm(b - a, axis=1)
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    I, J = I.ravel(), J.ravel()
    scale = max(float(np.max(np.ptp(np.vstack([a, b]), axis=0))), np.finfo(float).tiny)
    tol = _GEOMETRY * scale
    # front tests: signed distances of j's end points from i's line (positive: in front)
    da = np.einsum("kd,kd->k", a[J] - a[I], normal[I])
    db = np.einsum("kd,kd->k", b[J] - a[I], normal[I])
    ea = np.einsum("kd,kd->k", a[I] - a[J], normal[J])
    eb = np.einsum("kd,kd->k", b[I] - a[J], normal[J])
    sees = (np.maximum(da, db) > tol) & (np.maximum(ea, eb) > tol) & (I != J)
    F = np.zeros(n * n)
    k = np.flatnonzero(sees)
    if len(k):
        i, j = I[k], J[k]
        # oriented with the cavity on the left, a_i - a_j and b_i - b_j are the crossed strings
        crossed = string_lengths(a[i], a[j]) + string_lengths(b[i], b[j])
        uncrossed = string_lengths(a[i], b[j]) + string_lengths(b[i], a[j])
        F[k] = 0.5 * (crossed - uncrossed) / length[i]
    F = F.reshape(n, n)
    F[np.abs(F) <= 4 * np.finfo(float).eps] = 0.0
    return F, dict(front=(da, db, ea, eb, I, J, tol))


def _loops(edges):
    """Closed loops of an edge set in which every node has degree 2: list of edge index arrays."""
    nodes, counts = np.unique(edges, return_counts=True)
    if np.any(counts != 2):
        raise ValueError("enclosure_radiation: the surfaces of a closed enclosure must form closed loops "
                         "(every end point shared by exactly two edges)")
    by_node = {}
    for e, (u, v) in enumerate(edges):
        by_node.setdefault(int(u), []).append(e)
        by_node.setdefault(int(v), []).append(e)
    unused = set(range(len(edges)))
    loops = []
    while unused:
        e0 = min(unused)
        loop, node = [e0], int(edges[e0][1])
        unused.discard(e0)
        while True:
            nxt = [e for e in by_node[node] if e in unused]
            if not nxt:
                break
            e = nxt[0]
            unused.discard(e)
            loop.append(e)
            node = int(edges[e][0]) if int(edges[e][1]) == node else int(edges[e][1])
        loops.append(np.array(loop))
    return loops


def _convex(polygon, tol):
    turn = _cross(np.roll(polygon, -1, axis=0) - polygon, np.roll(polygon, -2, axis=0) - np.roll(polygon, -1, axis=0))
    return np.all(turn >= -tol) or np.all(turn <= tol)


class Enclosure:
    """The patches, view factors and radiosity operators of one enclosure (see the module text)."""

    def __init__(self, n_nodes, edges, a, b, normal, emissivity, ambient, F, reference):
        self.n = n_nodes
        self.edges = edges                     # (N, 2) node indices, oriented a -> b
        self.a, self.b, self.normal = a, b, normal
        self.length = np.linalg.norm(b - a, axis=1)
        self.emissivity = emissivity
        self.ambient = ambient                 # None: closed
        self.F = F
        self.F_amb = np.zeros(len(edges)) if ambient is None else 1.0 - F.sum(axis=1)
        self.reference = reference
        self.nodes = np.unique(edges)
        self.active = bool(np.any(emissivity > 0))
        x, w = np.polynomial.legendre.leggauss(4)
        self.s, self.w = (x + 1) / 2, w / 2
        N = len(edges)
        A = np.eye(N) - (1 - emissivity)[:, None] * F
        try:
            self._lu = lu_factor(A, check_finite=True)
        except Exception as exc:                 # pragma: no cover - lu_factor raises on nonfinite input only
            raise ValueError("enclosure_radiation: singular radiosity system") from exc
        if np.any(np.abs(np.diag(self._lu[0])) <= 1e-14 * np.max(np.abs(np.diag(self._lu[0])))):
            raise ValueError("enclosure_radiation: singular radiosity system (a closed set of surfaces with "
                             "zero emissivity exchanges with nothing that fixes its radiosity)")
        self._ambient_source = (1 - emissivity) * self.F_amb * (0.0 if ambient is None else SIGMA * ambient ** 4)
        # dq/ds, s = <T^4>: (I - F) A^-1 diag(eps) sigma
        self.M = (np.eye(N) - F) @ lu_solve(self._lu, np.diag(emissivity * SIGMA))
        rows = np.repeat(np.arange(N), 2)
        self._P = coo_array(((np.repeat(self.length / 2, 2)), (edges.ravel(), rows)), shape=(n_nodes, N)).tocsr()

    def _mean_power(self, T, power):
        Ta, Tb = np.asarray(T)[self.edges[:, 0]], np.asarray(T)[self.edges[:, 1]]
        values = (1 - self.s)[None, :] * Ta[:, None] + self.s[None, :] * Tb[:, None]
        return values ** power @ self.w, values

    def radiosity(self, T):
        s, _ = self._mean_power(T, 4)
        J = lu_solve(self._lu, self.emissivity * SIGMA * s + self._ambient_source)
        G = self.F @ J + self.F_amb * (0.0 if self.ambient is None else SIGMA * self.ambient ** 4)
        return J, G

    def flux(self, T):
        J, G = self.radiosity(T)
        return J - G

    def outward(self, T):
        return self._P @ self.flux(T)

    def magnitude(self, T):
        J, G = self.radiosity(T)
        return self._P @ (np.abs(J) + np.abs(G))

    def _ds_dT(self, T):
        """(N, n) sparse d<T^4>/dT."""
        _, values = self._mean_power(T, 4)
        cubes = 4 * values ** 3 * self.w[None, :]
        da = cubes @ (1 - self.s)
        db = cubes @ self.s
        N = len(self.edges)
        return csr_array((np.concatenate([da, db]), (np.tile(np.arange(N), 2),
                                                      np.concatenate([self.edges[:, 0], self.edges[:, 1]]))),
                         shape=(N, self.n))

    def tangent(self, T):
        return csr_array(self._P @ (self.M @ self._ds_dT(T).toarray()))

    def linearized(self):
        """(matrix, load) of q ~ matrix @ T - load, the tangent at the uniform reference temperature."""
        reference = np.full(self.n, self.reference)
        matrix = self.tangent(reference)
        return matrix, matrix @ reference - self.outward(reference)


class Combined:
    """Surface radiation to the surroundings plus an enclosure, as one object for the Newton solve."""

    def __init__(self, surface, enclosure):
        self.parts = [x for x in (surface, enclosure) if x is not None]
        self.surface = surface
        self.enclosure = enclosure
        self.n = self.parts[0].n
        self.nodes = np.unique(np.concatenate([x.nodes for x in self.parts]))
        self.active = any(x.active for x in self.parts)
        empty = np.zeros((0, 4))
        self.emissivity = surface.emissivity if surface is not None else empty
        self.edges = surface.edges if surface is not None else np.zeros((0, 2), dtype=int)
        self.ambient = surface.ambient if surface is not None else empty

    def outward(self, T):
        return sum(x.outward(T) for x in self.parts)

    def magnitude(self, T):
        return sum(x.magnitude(T) for x in self.parts)

    def tangent(self, T):
        return sum(x.tangent(T) for x in self.parts)

    def linearized(self):
        pieces = [x.linearized() for x in self.parts]
        return sum(m for m, _ in pieces), sum(l for _, l in pieces)


def enclosure_radiation(mesh, p, t, prescribed, data, measure):
    """The validated ``Enclosure`` of ``data`` (None when data is None or every emissivity is 0)."""
    if data is None:
        return None
    if not isinstance(data, Mapping) or set(data) - {"surfaces", "ambient_temperature"} or "surfaces" not in data:
        raise ValueError('enclosure_radiation must be {"surfaces": {tag: emissivity}, "ambient_temperature": '
                         'K or None}')
    if measure.axisymmetric:
        raise ValueError("enclosure_radiation is planar only; an axisymmetric enclosure is not supported")
    surfaces = data["surfaces"]
    if not isinstance(surfaces, Mapping) or not surfaces:
        raise ValueError("enclosure_radiation surfaces must map boundary edge tags to emissivities")
    ambient = data.get("ambient_temperature")
    if ambient is not None:
        ambient = finite_scalar(ambient, "enclosure_radiation ambient_temperature")
        if ambient <= 0:
            raise ValueError("enclosure_radiation ambient_temperature must be an absolute temperature > 0 K")
    emissivities = {}
    for tag, value in surfaces.items():
        if callable(value):
            raise ValueError(f"enclosure_radiation surfaces[{tag!r}] emissivity must be a constant")
        eps = finite_scalar(value, f"enclosure_radiation surfaces[{tag!r}] emissivity")
        if not 0 <= eps <= 1:
            raise ValueError(f"enclosure_radiation surfaces[{tag!r}] emissivity must lie in [0, 1]")
        emissivities[tag] = eps
    # A surface held at a prescribed temperature still emits to the others: no prescribed-edge refusal
    # (the convection rule), hence no prescribed nodes passed here.
    geometry = scalar_boundary_geometry(mesh, p, t, {}, None, {tag: (0.0, 1.0) for tag in surfaces},
                                        convection_name="enclosure_radiation")
    edges, normals, eps = [], [], []
    for _kind, tag, tag_edges, _points, normal, shape, _weights in geometry:
        per_edge = normal.reshape(len(tag_edges), shape.shape[0], 2)[:, 0, :]
        edges.append(np.asarray(tag_edges, dtype=int))
        normals.append(per_edge)
        eps.append(np.full(len(tag_edges), emissivities[tag]))
    edges, normal, emissivity = np.concatenate(edges), np.concatenate(normals), np.concatenate(eps)
    if not np.any(emissivity > 0):
        return None
    if len(edges) > MAX_PATCHES:
        raise ValueError(f"enclosure_radiation has {len(edges)} edges; at most {MAX_PATCHES} (dense view factors)")
    # orient every patch a -> b with the cavity on its left
    a, b = p[edges[:, 0]].astype(float), p[edges[:, 1]].astype(float)
    left = np.column_stack([-(b - a)[:, 1], (b - a)[:, 0]])
    flip = np.einsum("kd,kd->k", left, normal) < 0
    edges = np.where(flip[:, None], edges[:, ::-1], edges)
    a, b = p[edges[:, 0]].astype(float), p[edges[:, 1]].astype(float)
    scale = max(float(np.max(np.ptp(np.vstack([a, b]), axis=0))), np.finfo(float).tiny)
    tol = _GEOMETRY * scale
    body = -np.ones(len(edges), dtype=int)
    obstacle = None
    if ambient is None:
        wall, bodies = _classify(p, edges, tol, closed=True)
        if len(bodies) > 1:
            raise ValueError("enclosure_radiation: at most one obstacle inside a closed enclosure (two or more "
                             "are not supported)")
        if bodies:
            loop, polygon = bodies[0]
            inside = _cross(np.roll(wall, -1, axis=0)[None, :, :] - wall[None, :, :],
                            polygon[:, None, :] - wall[None, :, :])
            if not np.all(inside > tol * scale):
                raise ValueError("enclosure_radiation: the obstacle must lie strictly inside the wall "
                                 "(touching or crossing it is not supported)")
            body[loop] = 0
            obstacle = (polygon, 0)
        F = _vf2d.view_factors(a, b, normal, body, obstacle)
        closure = np.max(np.abs(F.sum(axis=1) - 1.0))
        if closure > CLOSURE_TOLERANCE:
            raise ValueError(f"enclosure_radiation: the surfaces do not close (largest |sum_j F_ij - 1| = "
                             f"{closure:.3e}); give ambient_temperature for an open arrangement")
    elif np.all(np.unique(edges, return_counts=True)[1] == 2):
        # open and made of closed loops: exactly two separate convex bodies, nothing else
        wall, bodies = _classify(p, edges, tol, closed=False)
        if wall is not None or len(bodies) != 2:
            raise ValueError("enclosure_radiation: an open arrangement of closed outlines must be exactly two "
                             "convex bodies facing outward (three or more could shadow each other)")
        (l0, p0), (l1, p1) = bodies
        if _polygons_meet(p0, p1, tol * scale):
            raise ValueError("enclosure_radiation: the two bodies of an open arrangement must not touch or overlap")
        body[l0], body[l1] = 0, 1
        F = _vf2d.view_factors(a, b, normal, body, None)
    else:
        F, info = view_factors(a, b, normal)
        _check_open(a, b, info)
    reference = ambient if ambient is not None else (float(np.mean(list(prescribed.values()))) if prescribed
                                                     else 300.0)
    return Enclosure(len(p), edges, a, b, normal, emissivity, ambient, F, reference)


def _classify(p, edges, tol, closed):
    """(wall polygon or None, [(loop edge indices, CCW body polygon)]) of an edge set of closed loops.

    A loop whose patches (cavity on their left) run counterclockwise bounds the cavity: the wall. One
    running clockwise faces outward: a body (an obstacle in a closed cavity). Every loop must be a
    convex polygon."""
    scale = tol / _GEOMETRY
    wall, bodies = None, []
    for loop in _loops(edges):
        polygon = p[_ordered(edges[loop])].astype(float)
        area = 0.5 * np.sum(_cross(polygon, np.roll(polygon, -1, axis=0)))
        if not _convex(polygon, tol * scale):
            raise ValueError("enclosure_radiation: every loop must be a convex polygon (a non-convex wall, "
                             "obstacle or body is not supported)")
        if area > 0:
            if wall is not None or not closed:
                raise ValueError("enclosure_radiation: a closed enclosure has exactly one wall loop around the "
                                 "cavity" if closed else "enclosure_radiation: an open arrangement has no wall "
                                 "loop (give ambient_temperature=None for a closed cavity)")
            wall = polygon
        else:
            bodies.append((loop, polygon[::-1]))
    if closed and wall is None:
        raise ValueError("enclosure_radiation: a closed enclosure needs a wall loop around the cavity")
    return wall, bodies


def _polygons_meet(P, Q, tol):
    """Whether two convex polygons touch or overlap (no separating edge axis with a gap)."""
    for poly in (P, Q):
        edges = np.roll(poly, -1, axis=0) - poly
        for e in edges:
            axis = np.array([-e[1], e[0]])
            if (P @ axis).max() < (Q @ axis).min() - tol * np.linalg.norm(axis) or \
                    (Q @ axis).max() < (P @ axis).min() - tol * np.linalg.norm(axis):
                return False
    return True


def _ordered(loop_edges):
    """Node sequence of a loop whose edges are oriented head to tail (after the patch orientation)."""
    succ = {int(u): int(v) for u, v in loop_edges}
    start = int(loop_edges[0][0])
    order, node = [start], succ[start]
    while node != start:
        order.append(node)
        node = succ[node]
    return np.array(order)


def _check_open(a, b, info):
    """Refuse a pair of an open arrangement that does not see the other completely."""
    da, db, ea, eb, I, J, tol = info["front"]
    pair = I != J
    front_i = np.maximum(da, db) > tol
    front_j = np.maximum(ea, eb) > tol
    mutual = pair & front_i & front_j
    partial = mutual & ((np.minimum(da, db) < -tol) | (np.minimum(ea, eb) < -tol))
    if partial.any():
        k = np.flatnonzero(partial)[0]
        raise ValueError(f"enclosure_radiation: patches {I[k]} and {J[k]} see each other only partly; an open "
                         "arrangement needs every pair fully visible")
    k = np.flatnonzero(mutual)
    if not len(k):
        return
    i, j = I[k], J[k]
    strings = [(a[i], a[j]), (b[i], b[j]), (a[i], b[j]), (b[i], a[j])]
    for P, Q in strings:
        for e in range(len(a)):
            if _crosses(P, Q, a[e], b[e], tol).any():
                bad = np.flatnonzero(_crosses(P, Q, a[e], b[e], tol))[0]
                raise ValueError(f"enclosure_radiation: patch {e} obstructs the view between patches {i[bad]} and "
                                 f"{j[bad]}; an open arrangement must be unobstructed")


def _crosses(P, Q, A, B, tol):
    """Whether segments PQ properly cross segment AB (shared end points and touching do not count)."""
    d1 = _cross(Q - P, A - P)
    d2 = _cross(Q - P, B - P)
    d3 = _cross(B - A, P - A)
    d4 = _cross(B - A, Q - A)
    scale = np.linalg.norm(Q - P, axis=-1) * np.linalg.norm(B - A)
    return (d1 * d2 < -tol * scale ** 2) & (d3 * d4 < -tol * scale ** 2)


def combine(surface, enclosure):
    """The radiation object of the Newton solve: None, one of the two, or both combined.

    An edge that radiates to the surroundings (``radiation``) and in the enclosure is refused:
    it would count its emission twice."""
    if enclosure is None:
        return surface
    if surface is not None:
        shared = set(map(tuple, np.sort(surface.edges, axis=1))) & set(map(tuple, np.sort(enclosure.edges, axis=1)))
        if shared:
            raise ValueError("an edge in both radiation and enclosure_radiation would count its emission twice "
                             f"(edge {sorted(shared)[0]})")
    return Combined(surface, enclosure)


def anchor(radiating, labels, anchors, constrained):
    """Anchor a component held only by an active enclosure, at the enclosure's reference temperature,
    when another component (or the ambient) fixes the level; updates anchors/constrained in place."""
    enclosure = getattr(radiating, "enclosure", None)
    if enclosure is None or not enclosure.active:
        return
    held = enclosure.ambient is not None or any(constrained[labels[n]] for n in enclosure.nodes)
    if not held:
        return
    for node in enclosure.nodes[np.isin(enclosure.nodes, enclosure.edges[enclosure.emissivity > 0].ravel())]:
        c = labels[node]
        if not constrained[c]:
            anchors[c] = enclosure.reference
            constrained[c] = True
