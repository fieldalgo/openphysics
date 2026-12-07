# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation between the surfaces of a grey diffuse 2D enclosure (package-private).

Exterior edges named in ``enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": T
or None}`` exchange radiation with each other. Every edge is one patch i of length L_i, with the
mean of T^4 over the edge (four-point Gauss, exact for P1) as its emissive power. View factors
come from Hottel's crossed-strings rule, L_i F_ij = (sum of crossed strings - sum of uncrossed
strings) / 2, with every string the shortest path around the enclosure's obstacle (a taut
string). The radiosities J solve [I - diag(1 - eps) F] J = diag(eps) sigma <T^4>
+ diag(1 - eps) F_amb sigma T_amb^4, and the net outward flux of a patch is
q_i = J_i - (F J)_i - F_amb,i sigma T_amb^4, applied as the consistent load q_i L_i / 2 on each
of its two nodes. Its tangent is exact: (I - F) [I - diag(1 - eps) F]^-1 diag(eps) sigma d<T^4>/dT.

Geometry (planar only):

- closed (ambient None): the patches form closed loops. One loop, the wall, has the cavity inside
  it and must be a convex polygon; at most one other loop, the obstacle, has the cavity outside it,
  must be a convex polygon strictly inside the wall. Strings wrap around the obstacle exactly
  (tangent points and the obstacle's perimeter). Every row of F must sum to 1 within 1e-10.
- open (an ambient temperature): no obstacle; every pair must see each other completely (each in
  front of the other's line, no string crossing another patch). F_amb,i = 1 - sum_j F_ij.

Anything else is refused by name. The matrices are dense (at most MAX_PATCHES patches).
Internal, consistent SI units.
"""
from collections.abc import Mapping

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import coo_array, csr_array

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


class _Obstacle:
    """A convex polygon (CCW vertices) for taut strings."""

    def __init__(self, vertices, scale):
        self.v = np.asarray(vertices, dtype=float)
        self.m = len(self.v)
        self.edges = np.roll(self.v, -1, axis=0) - self.v
        lengths = np.linalg.norm(self.edges, axis=1)
        self.cumulative = np.concatenate(([0.0], np.cumsum(lengths)))
        self.perimeter = self.cumulative[-1]
        self.tol = _GEOMETRY * scale
        self.scale = scale
        self.centre = self.v.mean(axis=0)

    def blocked(self, P, Q):
        """(S,) whether segment PQ passes through the polygon's interior (Cyrus-Beck clipping)."""
        d = Q - P
        # inside half-plane of edge k: cross(e_k, X - V_k) > 0; along X = P + s d
        num = _cross(self.edges[None, :, :], P[:, None, :] - self.v[None, :, :])        # (S, m) value at s = 0
        den = _cross(self.edges[None, :, :], d[:, None, :])                             # rate in s
        lower = np.zeros(len(P))
        upper = np.ones(len(P))
        entering = den > 0
        leaving = den < 0
        with np.errstate(divide="ignore", invalid="ignore"):
            s = -num / den
        lower = np.maximum(lower, np.max(np.where(entering, s, -np.inf), axis=1))
        upper = np.minimum(upper, np.min(np.where(leaving, s, np.inf), axis=1))
        outside = np.any((den == 0) & (num <= self.tol), axis=1)        # parallel and outside (or on) an edge
        length = np.linalg.norm(d, axis=1)
        return ~outside & ((upper - lower) * length > self.tol)

    def tangents(self, P):
        """(S,), (S,) vertex indices where the polygon's visible chain from P starts and ends.

        A vertex P of the polygon is its own tangent point (both indices)."""
        side = _cross(self.edges[None, :, :], P[:, None, :] - self.v[None, :, :])       # < 0: edge k visible
        visible = side < -self.tol
        begins = visible & ~np.roll(visible, 1, axis=1)
        ends = visible & ~np.roll(visible, -1, axis=1)
        start = np.argmax(begins, axis=1)
        end = (np.argmax(ends, axis=1) + 1) % self.m
        none = ~visible.any(axis=1)
        if none.any():
            nearest = np.argmin(np.linalg.norm(self.v[None, :, :] - P[none][:, None, :], axis=2), axis=1)
            start[none] = nearest
            end[none] = nearest
        return start, end

    def arc(self, a, b, ccw):
        forward = (self.cumulative[b] - self.cumulative[a]) % self.perimeter
        return np.where(ccw, forward, (self.perimeter - forward) % self.perimeter)


def _wrapped(P, Q, obstacle, ccw):
    """(S,) taut paths from P to Q that go around the obstacle counterclockwise (ccw) or clockwise.

    Hugging a convex body counterclockwise keeps it on the left: the leg P -> t leaves every vertex
    on its left (cross >= 0), the walk runs counterclockwise from t to u, and the leg u -> Q again
    keeps every vertex on its left. Among admissible tangent vertices the nearest one is used (a
    vertex P of the obstacle is its own tangent point).
    """
    sign = 1.0 if ccw else -1.0
    v = obstacle.v
    # admissible departure vertices: all vertices on the required side of the ray P -> v_t
    side_t = sign * _cross((v[None, :, None, :] - P[:, None, None, :]), (v[None, None, :, :] - P[:, None, None, :]))
    ok_t = np.all(side_t >= -obstacle.tol * obstacle.scale, axis=2)                        # (S, m)
    dist_t = np.where(ok_t, np.linalg.norm(v[None, :, :] - P[:, None, :], axis=2), np.inf)
    t = np.argmin(dist_t, axis=1)
    # admissible arrival vertices: all vertices on the required side of the ray v_u -> Q
    side_u = sign * _cross((Q[:, None, None, :] - v[None, :, None, :]), (v[None, None, :, :] - v[None, :, None, :]))
    ok_u = np.all(side_u >= -obstacle.tol * obstacle.scale, axis=2)
    dist_u = np.where(ok_u, np.linalg.norm(v[None, :, :] - Q[:, None, :], axis=2), np.inf)
    u = np.argmin(dist_u, axis=1)
    return (np.min(dist_t, axis=1) + obstacle.arc(t, u, ccw) + np.min(dist_u, axis=1))


def string_lengths(P, Q, obstacle=None, ccw=True, chunk=512):
    """(S,) lengths of taut strings from P to Q in one winding class around the convex obstacle.

    Without an obstacle: the straight distance. With one, a path's class is the sign of the angle
    it sweeps about a point inside the obstacle: ``ccw`` asks for the class that passes the
    obstacle counterclockwise. The straight segment is that class's taut string when it misses the
    obstacle's interior and sweeps the right way; otherwise the string wraps around the obstacle.
    """
    P, Q = np.asarray(P, dtype=float), np.asarray(Q, dtype=float)
    direct = np.linalg.norm(Q - P, axis=1)
    if obstacle is None:
        return direct
    if len(P) > chunk:
        return np.concatenate([string_lengths(P[k:k + chunk], Q[k:k + chunk], obstacle, ccw, chunk)
                               for k in range(0, len(P), chunk)])
    swept = _cross(P - obstacle.centre, Q - obstacle.centre)
    straight = ~obstacle.blocked(P, Q) & ((swept > 0) if ccw else (swept < 0))
    out = direct.copy()
    wrap = ~straight
    if wrap.any():
        out[wrap] = _wrapped(P[wrap], Q[wrap], obstacle, ccw)
    return out


def view_factors(a, b, normal, obstacle=None):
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
        channels = (True,) if obstacle is None else (True, False)
        total = np.zeros(len(k))
        for ccw in channels:
            # Crofton: the lines that meet both patches and pass the obstacle on one side, measured by
            # the taut strings of that side (no lines: a nonpositive value, rounded to zero)
            crossed = string_lengths(a[i], a[j], obstacle, ccw) + string_lengths(b[i], b[j], obstacle, ccw)
            uncrossed = string_lengths(a[i], b[j], obstacle, ccw) + string_lengths(b[i], a[j], obstacle, ccw)
            total += np.maximum(0.5 * (crossed - uncrossed), 0.0)
        F[k] = total / length[i]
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
    geometry = scalar_boundary_geometry(mesh, p, t, prescribed, None, {tag: (0.0, 1.0) for tag in surfaces},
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
    obstacle = None
    if ambient is None:
        wall = None
        for loop in _loops(edges):
            # traverse the loop in patch orientation; its signed area says on which side the cavity is
            order = _ordered(edges[loop])
            polygon = p[order].astype(float)
            area = 0.5 * np.sum(_cross(polygon, np.roll(polygon, -1, axis=0)))
            if not _convex(polygon, tol * scale):
                raise ValueError("enclosure_radiation: every loop of a closed enclosure must be a convex polygon "
                                 "(a non-convex wall or obstacle is not supported)")
            if area > 0:                       # cavity on the left of a CCW loop: inside it, the wall
                if wall is not None:
                    raise ValueError("enclosure_radiation: a closed enclosure needs exactly one wall loop")
                wall = polygon
            else:                              # cavity outside: an obstacle (CW in patch orientation)
                if obstacle is not None:
                    raise ValueError("enclosure_radiation: at most one obstacle inside a closed enclosure "
                                     "(two or more are not supported)")
                obstacle = _Obstacle(polygon[::-1], scale)
        if wall is None:
            raise ValueError("enclosure_radiation: a closed enclosure needs a wall loop around the cavity")
        if obstacle is not None:
            inside = _cross(np.roll(wall, -1, axis=0)[None, :, :] - wall[None, :, :],
                            obstacle.v[:, None, :] - wall[None, :, :])
            if not np.all(inside > tol * scale):
                raise ValueError("enclosure_radiation: the obstacle must lie strictly inside the wall "
                                 "(touching or crossing it is not supported)")
    F, info = view_factors(a, b, normal, obstacle)
    if ambient is None:
        closure = np.max(np.abs(F.sum(axis=1) - 1.0))
        if closure > CLOSURE_TOLERANCE:
            raise ValueError(f"enclosure_radiation: the surfaces do not close (largest |sum_j F_ij - 1| = "
                             f"{closure:.3e}); give ambient_temperature for an open arrangement")
    else:
        _check_open(a, b, info)
    reference = ambient if ambient is not None else (float(np.mean(list(prescribed.values()))) if prescribed
                                                     else 300.0)
    return Enclosure(len(p), edges, a, b, normal, emissivity, ambient, F, reference)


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
    """The radiation object of the Newton solve: None, one of the two, or both combined."""
    if enclosure is None:
        return surface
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
