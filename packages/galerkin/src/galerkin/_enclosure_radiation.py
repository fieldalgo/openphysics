# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation exchange between grey diffuse surfaces of 2D planar P1 heat meshes (package-private).

Every exterior edge of the tags in ``enclosure_radiation`` is a patch of constant radiosity; the
emitting side of an edge is the side its outward normal points to (out of the solid). Every exterior
edge of the mesh, listed or not, is opaque and can hide one patch from another.

View factors. ``view_factor_lengths`` returns L_i F_ij, the line measure (divided by 2) of the lines
from patch i to patch j that meet no other exterior edge first. Each pair is first clipped exactly to
the part of each patch in front of the other's line. When no other exterior edge enters the interior
of the convex hull of the two clipped segments, L_i F_ij is Hottel's crossed-string expression
(exact). Otherwise the source segment is split where the line through two event vertices (the ends of
the target and of the blocking edges in the hull) crosses it and at the feet of the perpendiculars
from those vertices, pieces longer than 1/8 of the source are split evenly, and each piece takes a
16-point Gauss-Legendre rule. At each source point the exact view factor of the visible part of the
target is (|sin a - sin b| summed over its unshadowed angular ranges)/2. The two directions of a pair
are computed independently; the solve uses the symmetrized (L F + (L F)^T)/2.

Radiosity. With the patch emission E_k = sigma <T^4>_k (four-point Gauss, exact for a linear edge
temperature), the irradiation G = F J + f sigma T_amb^4 with the open fraction f = 1 - sum_j F_ij
(to the surroundings at the patch's ambient temperature) and the radiosity J = eps E + (1 - eps) G,
the outward nodal rate is integral(eps sigma T^4 phi) - eps_k G_k integral(phi). With F = 0 this is
the surface radiation of ``galerkin._radiation`` (G = sigma T_amb^4). The tangent is exact.
"""
import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.sparse import coo_array, csr_array

__all__ = ["GAUSS_ORDER", "MAX_PATCHES", "PIECE_FRACTION", "EnclosureRadiation", "enclosure_radiation", "exterior_edges",
           "view_factor_lengths"]

GAUSS_ORDER = 16          # points per piece of a partly hidden source segment (registered)
PIECE_FRACTION = 1.0/8    # longest piece, as a fraction of the clipped source segment (registered)
_REL = 1e-12              # relative geometric tolerance (of the mesh size)
MAX_PATCHES = 2000        # listed edges at most: O(P^2 B) view factors, a dense P x P Newton block


def check_size(count):
    """ValueError when more than MAX_PATCHES edges are listed (before any view-factor work)."""
    if count > MAX_PATCHES:
        raise ValueError(f"enclosure radiation takes at most {MAX_PATCHES} listed edges; {count} were given "
                         "(the view factors cost O(P^2 B) and the Newton tangent has a dense P x P block)")


def exterior_edges(nodes, triangles):
    """(B,2) exterior edges, each ordered so that the outward side is on the left of a -> b."""
    t = np.asarray(triangles)
    p = np.asarray(nodes, dtype=float)
    d1, d2 = p[t[:, 1]]-p[t[:, 0]], p[t[:, 2]]-p[t[:, 0]]
    ccw = d1[:, 0]*d2[:, 1]-d1[:, 1]*d2[:, 0] > 0
    t = np.where(ccw[:, None], t, t[:, [0, 2, 1]])
    directed = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])   # interior on the left
    key = np.sort(directed, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    once = counts[inverse.ravel()] == 1
    return directed[once][:, ::-1].copy()                                  # interior on the right


def _cross(a, b):
    return a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]


def _clip(a, b, origin, normal, tol):
    """The part of segment a -> b with normal . (x - origin) >= 0, or None when it is (nearly) empty."""
    da, db = normal@(a-origin), normal@(b-origin)
    if max(da, db) <= tol:
        return None
    if da < 0:
        a = a+(b-a)*(da/(da-db))
    elif db < 0:
        b = a+(b-a)*(da/(da-db))
    return a, b


def _segment_in_polygon(s0, s1, polygon, tol):
    """(K,2) end points of the parts of the K segments s0 -> s1 inside the convex counterclockwise
    polygon (strictly inside by ``tol``), and a mask of the nonempty ones."""
    lo, hi = np.zeros(len(s0)), np.ones(len(s0))
    m = len(polygon)
    for k in range(m):
        v0, v1 = polygon[k], polygon[(k+1) % m]
        edge = v1-v0
        length = np.hypot(*edge)
        if length <= tol:
            continue
        g0 = _cross(edge, s0-v0)/length-tol            # inside: g > 0
        g1 = _cross(edge, s1-v0)/length-tol
        with np.errstate(divide="ignore", invalid="ignore"):
            cut = g0/(g0-g1)
        lo = np.where((g0 <= 0) & (g1 > 0), np.maximum(lo, cut), lo)
        hi = np.where((g0 > 0) & (g1 <= 0), np.minimum(hi, cut), hi)
        out = (g0 <= 0) & (g1 <= 0)
        hi = np.where(out, -1.0, hi)
    keep = hi-lo > _REL
    d = s1-s0
    return s0+lo[:, None]*d, s0+hi[:, None]*d, keep


def _crossed_strings(p0, p1, q0, q1):
    def dist(x, y):
        return float(np.hypot(*(y-x)))
    return 0.5*(dist(p0, q0)+dist(p1, q1)-dist(p1, q0)-dist(p0, q1))


def _hidden(p0, p1, q0, q1, b0, b1, tol):
    """End points of the blocking edges inside the hull of the two clipped segments (as a convex
    polygon p0, p1, q0, q1 counterclockwise), and whether that polygon was convex."""
    polygon = np.array([p0, p1, q0, q1])
    turns = [_cross(polygon[(k+1) % 4]-polygon[k], polygon[(k+2) % 4]-polygon[(k+1) % 4]) for k in range(4)]
    convex = min(turns) >= -tol*max(1.0, max(abs(t) for t in turns))
    if not convex:
        from scipy.spatial import ConvexHull
        hull = ConvexHull(polygon)
        polygon = polygon[hull.vertices]
    c0, c1, keep = _segment_in_polygon(b0, b1, polygon, tol)
    return c0[keep], c1[keep]


def _visible_factor(x, tangent, q0, q1, c0, c1, tol):
    """(Q,) point-to-segment view factors from the points x (Q,2) with unit tangent ``tangent`` (the
    normal on its left) to the segment q0 -> q1, less the angular shadows of the segments c0 -> c1."""
    def sine(y):
        d = y-x[:, None, :] if y.ndim == 3 else y-x
        return (d@tangent)/np.hypot(d[..., 0], d[..., 1])
    s0, s1 = sine(q0), sine(q1)
    full = 0.5*abs(s1-s0)
    if not len(c0):
        return full
    lo_t, hi_t = np.minimum(s0, s1), np.maximum(s0, s1)
    # each blocking segment clipped to the triangle x, q0, q1 (counterclockwise per point)
    Q, K = len(x), len(c0)
    (ax, ay), (bx, by) = c0.T.copy(), c1.T.copy()
    lo, hi = np.zeros((Q, K)), np.ones((Q, K))
    orient = np.sign(_cross(q0-x, q1-x))[:, None]
    for v0, v1 in ((x, np.broadcast_to(q0, x.shape)), (np.broadcast_to(q0, x.shape), np.broadcast_to(q1, x.shape)),
                   (np.broadcast_to(q1, x.shape), x)):
        ex, ey = (v1-v0).T[:, :, None]
        vx, vy = v0.T[:, :, None]
        length = np.hypot(ex, ey)
        g0 = orient*(ex*(ay-vy)-ey*(ax-vx))/length+tol
        g1 = orient*(ex*(by-vy)-ey*(bx-vx))/length+tol
        out0, out1 = g0 < 0, g1 < 0
        with np.errstate(divide="ignore", invalid="ignore"):
            cut = g0/(g0-g1)
        np.maximum(lo, cut, out=lo, where=out0 & ~out1)
        np.minimum(hi, cut, out=hi, where=out1 & ~out0)
        hi[out0 & out1] = -1.0
    keep = hi > lo
    dx, dy = bx-ax, by-ay
    ya = np.stack([ax+lo*dx, ay+lo*dy], axis=-1)
    yb = np.stack([ax+hi*dx, ay+hi*dy], axis=-1)
    sa, sb = sine(ya), sine(yb)
    start = np.clip(np.minimum(sa, sb), lo_t[:, None], hi_t[:, None])
    end = np.clip(np.maximum(sa, sb), lo_t[:, None], hi_t[:, None])
    start = np.where(keep, start, lo_t[:, None])
    end = np.where(keep, end, lo_t[:, None])
    order = np.argsort(start, axis=1)
    start = np.take_along_axis(start, order, 1)
    end = np.take_along_axis(end, order, 1)
    reach = np.maximum.accumulate(end, axis=1)
    previous = np.concatenate([lo_t[:, None], reach[:, :-1]], axis=1)
    shadow = np.sum(np.maximum(end-np.maximum(start, previous), 0.0), axis=1)
    return np.maximum(full-0.5*shadow, 0.0)


_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(GAUSS_ORDER)
_NODES, _WEIGHTS = (_NODES+1)/2, _WEIGHTS/2


def _quadrature(p0, p1, q0, q1, c0, c1, tol, order=None):
    """L F from p0 -> p1 to q0 -> q1 past the blocking segments c0 -> c1 (piecewise Gauss)."""
    nodes, weights = (_NODES, _WEIGHTS) if order is None else (
        (np.polynomial.legendre.leggauss(order)[0]+1)/2, np.polynomial.legendre.leggauss(order)[1]/2)
    direction = p1-p0
    length = float(np.hypot(*direction))
    tangent = direction/length
    vertices = np.concatenate([np.array([q0, q1]), c0, c1])
    cuts = [0.0, 1.0]
    # feet of the perpendiculars
    feet = (vertices-p0)@tangent/length
    cuts.extend(feet[(feet > 0) & (feet < 1)])
    # lines through two event vertices
    i, j = np.triu_indices(len(vertices), 1)
    u, v = vertices[i], vertices[j]
    w = v-u
    denominator = _cross(direction, w)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = _cross(u-p0, w)/denominator
    ok = np.abs(denominator) > _REL*length*np.hypot(w[:, 0], w[:, 1])
    s = s[ok]
    cuts.extend(s[(s > 0) & (s < 1)])
    cuts = np.unique(np.asarray(cuts))
    pieces = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b-a <= 1e-14:
            continue
        count = int(np.ceil((b-a)/PIECE_FRACTION-1e-12))
        if count == 1:
            pieces.append((a, b))
            continue
        edges = np.linspace(a, b, count+1)
        pieces.extend(zip(edges[:-1], edges[1:]))
    starts = np.array([a for a, _ in pieces])
    widths = np.array([b-a for a, b in pieces])
    s = (starts[:, None]+widths[:, None]*nodes[None, :]).ravel()
    weight = (widths[:, None]*weights[None, :]).ravel()
    x = p0+s[:, None]*direction
    return length*float(weight@_visible_factor(x, tangent, q0, q1, c0, c1, tol))


def _clip_many(a, b, origin, normal, tol):
    """Vectorized ``_clip``: (K,2) segments a -> b against one or K half-planes; (a', b', nonempty)."""
    da = np.sum(normal*(a-origin), axis=-1)
    db = np.sum(normal*(b-origin), axis=-1)
    keep = np.maximum(da, db) > tol
    with np.errstate(divide="ignore", invalid="ignore"):
        cut = a+(b-a)*(da/(da-db))[:, None]
    a2 = np.where((da < 0)[:, None], cut, a)
    b2 = np.where((db < 0)[:, None], cut, b)
    return a2, b2, keep


def view_factor_lengths(nodes, patches, blockers, *, occlusion=True, order=None):
    """(P,P) L_i F_ij for the oriented patches (P,2) among the opaque oriented ``blockers`` (B,2).

    Row i is computed from patch i (not symmetrized). ``occlusion=False`` ignores the blockers (a
    check of the tests); ``order`` replaces the registered Gauss order (a check of the tests).
    """
    p = np.asarray(nodes, dtype=float)
    patches = np.asarray(patches)
    blockers = np.asarray(blockers)
    a, b = p[patches[:, 0]], p[patches[:, 1]]
    length = np.hypot(*(b-a).T)
    scale = float(np.max(np.ptp(p, axis=0))) if len(p) else 1.0
    tol = _REL*scale
    normal = np.column_stack([-(b-a)[:, 1], (b-a)[:, 0]])/length[:, None]      # left = outward
    blocker_index = {tuple(sorted(e)): k for k, e in enumerate(map(tuple, blockers))}
    patch_blocker = np.array([blocker_index.get(tuple(sorted(e)), -1) for e in map(tuple, patches)])
    b0, b1 = p[blockers[:, 0]], p[blockers[:, 1]]
    (b0x, b0y), (b1x, b1y) = b0.T.copy(), b1.T.copy()
    P = len(patches)
    lf = np.zeros((P, P))
    for i in range(P):
        others = np.flatnonzero(np.arange(P) != i)
        # the source clipped to the front of each target's line, the targets to the front of i's line
        p0, p1, ok_source = _clip_many(np.broadcast_to(a[i], (len(others), 2)), np.broadcast_to(b[i], (len(others), 2)),
                                       a[others], normal[others], tol)
        q0, q1, ok_target = _clip_many(a[others], b[others], a[i], normal[i], tol)
        ok = ok_source & ok_target
        others, p0, p1, q0, q1 = others[ok], p0[ok], p1[ok], q0[ok], q1[ok]
        if not len(others):
            continue
        crossed = 0.5*(np.hypot(*(q0-p0).T)+np.hypot(*(q1-p1).T)-np.hypot(*(q0-p1).T)-np.hypot(*(q1-p0).T))
        if not occlusion:
            lf[i, others] = crossed
            continue
        polygon = np.stack([p0, p1, q0, q1], axis=1)                                   # (J,4,2)
        turns = np.stack([_cross(polygon[:, (k+1) % 4]-polygon[:, k], polygon[:, (k+2) % 4]-polygon[:, (k+1) % 4])
                          for k in range(4)], axis=1)
        convex = turns.min(axis=1) >= -tol*np.maximum(1.0, np.abs(turns).max(axis=1))
        # blocking edges strictly inside each (convex) hull, all targets at once
        lo = np.zeros((len(others), len(blockers)))
        hi = np.ones((len(others), len(blockers)))
        for k in range(4):
            vx, vy = polygon[:, k].T[:, :, None]
            ex, ey = (polygon[:, (k+1) % 4]-polygon[:, k]).T[:, :, None]
            elen = np.hypot(ex, ey)
            with np.errstate(divide="ignore", invalid="ignore"):
                g0 = (ex*(b0y-vy)-ey*(b0x-vx))/elen-tol
                g1 = (ex*(b1y-vy)-ey*(b1x-vx))/elen-tol
                cut = g0/(g0-g1)
            real = elen > tol
            in0, in1 = g0 > 0, g1 > 0
            np.maximum(lo, cut, out=lo, where=real & in1 & ~in0)
            np.minimum(hi, cut, out=hi, where=real & in0 & ~in1)
            hi[real & ~(in0 | in1)] = -1.0
        inside = hi-lo > _REL
        own = patch_blocker[i]
        if own >= 0:
            inside[:, own] = False
        target_own = patch_blocker[others]
        has = target_own >= 0
        inside[np.flatnonzero(has), target_own[has]] = False
        clear = convex & ~inside.any(axis=1)
        lf[i, others[clear]] = crossed[clear]
        bmin, bmax = np.minimum(b0, b1), np.maximum(b0, b1)
        for m in np.flatnonzero(~clear):
            j = others[m]
            corners = polygon[m]
            cmin, cmax = corners.min(axis=0), corners.max(axis=0)
            near = np.all((bmax > cmin+tol) & (bmin < cmax-tol), axis=1)
            near[patch_blocker[[i, j]][patch_blocker[[i, j]] >= 0]] = False
            c0, c1 = _hidden(p0[m], p1[m], q0[m], q1[m], b0[near], b1[near], tol)
            if not len(c0):
                lf[i, j] = _crossed_strings(p0[m], p1[m], q0[m], q1[m])
            else:
                lf[i, j] = _quadrature(p0[m], p1[m], q0[m], q1[m], c0, c1, tol, order)
    return lf


class EnclosureRadiation:
    """The radiating patches of one solve, with the interface of ``galerkin._radiation.SurfaceRadiation``.

    ``edges`` (E,m), ``shape`` (Q,m), ``weights`` (E,Q) and ``emissivity``, ``ambient`` (E,Q) are those of the
    facet rule (constants per facet): in 2D the four-point edge rule (m = 2), in 3D Radon's seven-point
    triangle rule (m = 3, ``galerkin._enclosure_radiation3d``); ``lf`` the raw (E,E) L_i F_ij (A_i F_ij in 3D).
    """

    def __init__(self, n, edges, shape, weights, emissivity, ambient, lf):
        self.n, self.edges, self.shape, self.weights = n, edges, shape, weights
        self.emissivity, self.ambient = emissivity, ambient
        self.nodes = np.unique(edges)
        self.active = bool(np.any(emissivity > 0))
        self.length = weights.sum(axis=1)
        self.lf = lf
        sym = 0.5*(lf+lf.T)
        self.view_factor = sym/self.length[:, None]
        self.open_fraction = 1.0-self.view_factor.sum(axis=1)
        eps = emissivity[:, 0]
        self.eps = eps
        P = len(edges)
        # J = eps E + (1-eps) (F J + f Eamb) -> J = R^-1 (eps E + (1-eps) f Eamb)
        self._R = np.eye(P)-(1.0-eps)[:, None]*self.view_factor
        self._ambient_emission = SIGMA*ambient[:, 0]**4
        # dG/dE = F R^-1 diag(eps)
        self._dG_dE = self.view_factor@np.linalg.solve(self._R, np.diag(eps))
        self._G_const = self.view_factor@np.linalg.solve(self._R, (1.0-eps)*self.open_fraction
                                                         *self._ambient_emission) \
            + self.open_fraction*self._ambient_emission
        self._phi = np.einsum("eq,qa->ea", weights, shape)            # integral of phi_a on each edge
        m = edges.shape[1]                                            # nodes per facet: 2 (edges), 3 (faces)
        self._rows = np.repeat(edges, m, axis=1).ravel()
        self._cols = np.tile(edges, (1, m)).ravel()

    def _at_points(self, T):
        return np.einsum("qa,ea->eq", self.shape, np.asarray(T)[self.edges])

    def _vector(self, density):
        local = np.einsum("eq,qa,eq->ea", self.weights, self.shape, density)
        return np.bincount(self.edges.ravel(), local.ravel(), minlength=self.n)

    def emission(self, T):
        """(E,) patch emission sigma <T^4> in W/m^2."""
        return SIGMA*np.sum(self.weights*self._at_points(T)**4, axis=1)/self.length

    def irradiation(self, T):
        """(E,) patch irradiation G in W/m^2."""
        return self._dG_dE@self.emission(T)+self._G_const

    def radiosity(self, T):
        E, G = self.emission(T), self.irradiation(T)
        return self.eps*E+(1.0-self.eps)*G

    def patch_flux(self, T):
        """(E,) net outward flux J - G of each patch, W/m^2."""
        return self.radiosity(T)-self.irradiation(T)

    def outward(self, T):
        surface = self._at_points(T)
        emitted = self._vector(self.emissivity*SIGMA*surface**4)
        absorbed = self.eps*self.irradiation(T)
        return emitted-np.bincount(self.edges.ravel(), (absorbed[:, None]*self._phi).ravel(), minlength=self.n)

    def magnitude(self, T):
        surface = self._at_points(T)
        emitted = self._vector(self.emissivity*SIGMA*surface**4)
        absorbed = self.eps*np.abs(self.irradiation(T))
        return emitted+np.bincount(self.edges.ravel(), (absorbed[:, None]*self._phi).ravel(), minlength=self.n)

    def tangent(self, T):
        surface = self._at_points(T)
        local = np.einsum("eq,qa,qb,eq->eab", self.weights, self.shape, self.shape,
                          4*self.emissivity*SIGMA*surface**3)
        sparse = coo_array((local.ravel(), (self._rows, self._cols)), shape=(self.n, self.n)).tocsr()
        # dE_k/dT_b = integral(4 sigma T^3 phi_b)/L_k
        dE = np.einsum("eq,qa,eq->ea", self.weights, self.shape, 4*SIGMA*surface**3)/self.length[:, None]
        # outward_a -= sum_k eps_k phi_ka G_k ;  dG_k/dT_b = sum_m dG_dE[k, m] dE_m/dT_b
        P, m = self.edges.shape
        left = self.eps[:, None]*self._phi                       # (E,m): row nodes edges[k]
        coupling = self._dG_dE                                   # (E,E)
        # block[k, a, m, b] = left[k,a] * coupling[k,m] * dE[m,b]
        block = np.einsum("ka,km,mb->kamb", left, coupling, dE)
        rows = np.broadcast_to(self.edges[:, :, None, None], (P, m, P, m)).ravel()
        cols = np.broadcast_to(self.edges[None, None, :, :], (P, m, P, m)).ravel()
        dense = coo_array((-block.ravel(), (rows, cols)), shape=(self.n, self.n)).tocsr()
        return csr_array(sparse+dense)

    def linearized(self):
        """The Robin pair of the tangent at the ambient temperature (the start of Newton's method)."""
        T = np.zeros(self.n)
        T[self.edges] = np.broadcast_to(self.ambient[:, :1], self.edges.shape)   # constant per facet
        matrix = self.tangent(T)
        return matrix, matrix@T-self.outward(T)


def _constant(value, name, low, high=None, strict_low=False):
    from .core.checks import real_array
    if callable(value):
        raise ValueError(f"{name} must be a constant scalar (callbacks are not supported in enclosure_radiation)")
    out = real_array(value, name)
    if out.shape != ():
        raise ValueError(f"{name} must be scalar")
    v = float(out)
    if (v <= low if strict_low else v < low) or (high is not None and v > high):
        bound = f"> {low:g}" if strict_low else f"in [{low:g}, {high:g}]"
        raise ValueError(f"{name} must be {bound}")
    return v


def enclosure_radiation(mesh, p, t, prescribed, mapping, measure):
    """The validated ``EnclosureRadiation`` of the ``enclosure_radiation`` mapping, or None.

    The edges are validated as radiation's are (exterior, one owner, no duplicates within the mapping,
    not between two prescribed nodes); the values are constant scalars, 0 <= emissivity <= 1 and an
    ambient temperature > 0 K. Planar coordinates only (no axisymmetric view factors).
    """
    from collections.abc import Mapping
    from .core.boundary import scalar_boundary_geometry
    if mapping is None:
        return None
    if not isinstance(mapping, Mapping):
        raise ValueError("enclosure_radiation must map boundary edge tags to (emissivity, ambient_temperature) "
                         "pairs")
    for tag, condition in mapping.items():
        if not isinstance(condition, (tuple, list)) or len(condition) != 2:
            raise ValueError(f"enclosure_radiation[{tag!r}] must be a pair (emissivity, ambient_temperature)")
    if measure.axisymmetric:
        raise ValueError("enclosure_radiation is planar only: axisymmetric view factors are not implemented")
    geometry = scalar_boundary_geometry(mesh, p, t, prescribed, None, mapping, convection_name="enclosure_radiation")
    edges_all, weights_all, eps_all, ambient_all = [], [], [], []
    shape = None
    for _kind, tag, edges, _points, _normal, shape, weights in geometry:
        eps_value, ambient_value = mapping[tag]
        eps = _constant(eps_value, f"enclosure_radiation[{tag!r}] emissivity", 0.0, 1.0)
        ambient = _constant(ambient_value, f"enclosure_radiation[{tag!r}] ambient_temperature", 0.0,
                            strict_low=True)
        edges_all.append(edges)
        weights_all.append(weights)
        eps_all.append(np.full(weights.shape, eps))
        ambient_all.append(np.full(weights.shape, ambient))
    if not edges_all:
        return None
    edges = np.concatenate(edges_all).astype(int)
    check_size(len(edges))
    blockers = exterior_edges(p, t)
    oriented = {tuple(sorted(e)): e for e in map(tuple, blockers)}
    patches = np.array([oriented[tuple(sorted(e))] for e in map(tuple, edges)])
    eps = np.concatenate(eps_all)
    lf = view_factor_lengths(p, patches, blockers) if np.any(eps > 0) else np.zeros((len(edges), len(edges)))
    return EnclosureRadiation(len(p), edges, shape, np.concatenate(weights_all), eps, np.concatenate(ambient_all),
                              lf)
