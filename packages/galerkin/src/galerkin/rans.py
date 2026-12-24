# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady incompressible RANS flow with the Spalart–Allmaras one-equation model (SA-neg, noft2).

Experimental: the turbulent flat plate converges on its validation meshes, but its skin friction is not yet
grid-converged within the registered 2 % and no separated flow has been validated; use for verification and method
development only.

Solves, per metre of depth, on straight-sided triangles in metres:

    rho (u . grad) u - div(2 (mu + mu_t) eps(u)) + grad p = f,     div u = 0,
    u . grad nt = P - D + (1/sigma) [div((nu + nt f_n) grad nt) + c_b2 |grad nt|^2] + s,

for the velocity u (Taylor–Hood P2), the pressure p (P1) and the Spalart–Allmaras working variable nt (P2),
with nu = mu/rho and mu_t = rho nt f_v1 for nt >= 0, 0 otherwise. The model is the standard one of Spalart and
Allmaras (La Recherche Aerospatiale 1, 1994) without the trip and f_t2 terms, with the negative-nt branch and the
S-tilde limiting of Allmaras, Johnson and Spalart (ICCFD7-1902, 2012); the constants are fixed (``CONSTANTS``).
The flow is fully turbulent; there is no transition model.

Discretization: Galerkin with SUPG on the momentum and nt equations; the strong residuals include the P2 second
derivatives, so the stabilization is consistent. The SUPG parameters use the element metric
G = p^2 sum_a grad lambda_a (x) grad lambda_a (lambda_a the barycentric coordinates, p = 2):
tau_m = [2 u.G u + 2 nu_eff^2 G:G]^(-1/2) for the momentum and tau_s = [2 u.G u + 2 nu_s^2 G:G + s^2]^(-1/2) for nt,
s = |d(D - P)/d nt| the reaction rate of the source. On a thin wall cell the advective part takes the length along u
and the viscous part the wall-normal length.
A gradient-jump penalty gamma int_e nu_eff h_perp [d_n phi][d_n psi] over the interior edges (gamma = 1, h_perp the
mean height of the two triangles across the edge, phi = u, v, nt) damps the vertex-to-midpoint oscillation of the P2
fields along thin wall cells; it vanishes for fields with a continuous gradient.
The wall distance d is the exact distance to the wall edges (straight segments).

Solution: Newton's method on the coupled system with pseudo-transient continuation. The element Jacobians are the
exact derivatives of the element residuals, computed by complex-step differentiation; a local pseudo time step,
whose CFL number grows as the residual falls (switched evolution relaxation), adds the mass of the velocity and nt
equations. A step that raises the residual more than tenfold is undone with a smaller CFL number. The iteration
stops when the normalized residual of the momentum, the continuity and the nt equations, each against its own
largest term, is at most 1e-8; otherwise
RansConvergenceError carries the history. NumPy and SciPy only. See docs/packages/galerkin/rans.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh
from ._public import ResultSurface, refuse_tagged_text, refuse_text

__all__ = ["CONSTANTS", "RansConvergenceError", "RansExperimentalWarning", "RansInflowWarning",
           "RansResolutionWarning", "RansSpalartAllmarasResult", "solve_rans_spalart_allmaras_2d", "wall_distance",
           "WALL_Y_PLUS_LIMIT"]

CB1, SIGMA, CB2, KAPPA = 0.1355, 2.0 / 3.0, 0.622, 0.41
CW2, CW3, CV1, CV2, CV3, CT3, CN1 = 0.3, 2.0, 7.1, 0.7, 0.9, 1.2, 16.0
CW1 = CB1 / KAPPA ** 2 + (1.0 + CB2) / SIGMA
#: the model constants (read only)
CONSTANTS = MappingProxyType({"c_b1": CB1, "sigma": SIGMA, "c_b2": CB2, "kappa": KAPPA, "c_w1": CW1, "c_w2": CW2,
                              "c_w3": CW3, "c_v1": CV1, "c_v2": CV2, "c_v3": CV3, "c_t3": CT3, "c_n1": CN1})

_TOLERANCE = 1e-8
_MAX_STEPS = 400
_CFL_START = 1.0
_CFL_MAX = 1e12
_CFL_FLOOR = 1e-3
_CFL_GROWTH = 5.0               # at most this factor per step (switched evolution relaxation)
_REJECT = 10.0                  # a step that raises the residual by more than this is undone
_STEP = 1e-30                       # the complex step
_TANGENTIAL_PART = 1e-3            # a free component c with |n_c| up to this is tangential (the edge does not fix p)
_NORMAL_PART = 0.25                # from this |n_c| on, the free component's normal stress fixes the pressure;
                                   # between the two the edge is refused. Measured 2026-12-23 (post hoc): a channel
                                   # turned by up to 1e-3 with a (None, 0.0) symmetry line keeps Poiseuille's shear to
                                   # 2e-3 with the gauge; a (None, 0.0) outlet fixes p for |n_x| 0.27 to 1 and does not
                                   # converge for |n_x| 0.07, 0.01 and 0.002
_CIP_GAMMA = 1.0                    # the edge-gradient-jump coefficient gamma (amendment 2)


class RansExperimentalWarning(UserWarning):
    """Issued by every solve: the turbulent results are not validated (docs/packages/galerkin/rans.md#validation)."""


EXPERIMENTAL_NOTE = ("galerkin.rans is experimental: on the turbulent flat plate the skin friction is 13 to 17 % above "
                     "the Coles-Fernholz correlation at the registered momentum-thickness Reynolds number (2.6 to "
                     "6.6 % with the momentum thickness integrated only to the edge of the layer, post hoc) and not "
                     "grid-converged within the registered 2 %; use it for "
                     "verification and method development, not for engineering results "
                     "(docs/packages/galerkin/rans.md#validation)")


class RansInflowWarning(UserWarning):
    """The velocity enters through a boundary tag that prescribed_spalart_allmaras_working_variable gives no value."""


class RansResolutionWarning(UserWarning):
    """The first wall vertex lies above y+ = WALL_Y_PLUS_LIMIT: the wall is resolved, not modelled."""


# the largest first-vertex y+ before the solve warns. Measured (post hoc, 2026-12-23) on the flat plate M3 with its
# first wall spacing stretched 2.7 to 10.8 times (largest first-vertex y+ 3.0 to 11.3) c_f(0.97) is within 1.4 % of
# an independent marching solution of the same model, and 6.5 % above it at 21.6 times (y+ 20.9); 5 leaves a factor
# of two
WALL_Y_PLUS_LIMIT = 5.0


class RansConvergenceError(RuntimeError):
    """The pseudo-transient iteration did not converge; ``history`` holds the normalized residual of every step."""

    def __init__(self, message, history):
        super().__init__(message)
        self.history = tuple(float(r) for r in history)


@dataclass(frozen=True, eq=False)
class RansSpalartAllmarasResult(ResultSurface):
    """A steady RANS–SA flow, per metre of depth.

    velocity (N + E, 2) m/s, spalart_allmaras_working_variable (N + E,) m^2/s, eddy_viscosity (N + E,) Pa s
    (rho nt f_v1, 0 where nt < 0) and wall_distance (N + E,) m at the P2 degrees of freedom (the nodes, then the
    midpoints of ``edges``); pressure (N,) Pa. On each wall tag, at its edge midpoints (``wall_points``
    {tag: (E_tag, 2)}): wall_shear_stress {tag: (E_tag,) Pa}, the shear the fluid exerts on the wall along the
    edge tangent as listed in the mesh, and skin_friction_coefficient {tag: (E_tag,)} = wall shear / (rho U_ref^2
    / 2) when ``characteristic_velocity`` was given (else empty). residual_history holds the normalized residual of
    every pseudo-time step; iteration_count their number. Arrays are read-only. ``evaluate(points)`` interpolates
    the fields at points of the mesh.
    """
    mesh: Mesh
    edges: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    spalart_allmaras_working_variable: np.ndarray
    eddy_viscosity: np.ndarray
    wall_distance: np.ndarray
    wall_points: dict
    wall_shear_stress: dict
    skin_friction_coefficient: dict
    wall_y_plus: dict
    residual_history: tuple
    iteration_count: int

    BASIS = "planar"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "spalart_allmaras_working_variable": "m^2/s", "eddy_viscosity": "Pa s",
        "wall_distance": "m", "wall_points": "m", "wall_shear_stress": "Pa", "skin_friction_coefficient": "1",
        "wall_y_plus": "1", "iteration_count": "1"})

    def evaluate(self, points):
        """{"velocity": (M, 2), "pressure": (M,), "spalart_allmaras_working_variable": (M,)} at points (M, 2) in
        the mesh; a point outside every triangle raises ValueError."""
        pts = np.asarray(points, dtype=float).reshape(-1, 2)
        tri, bary = _locate(self.mesh, pts)
        space = _p2.space(self.mesh)
        cells = space.cells[tri]                                              # (M, 6)
        lam = bary
        vertex = lam * (2 * lam - 1)
        edge = np.stack([4 * lam[:, i] * lam[:, j] for i, j in _p2.LOCAL_EDGES], axis=1)
        n6 = np.concatenate([vertex, edge], axis=1)
        t = np.asarray(self.mesh.triangles)[tri]
        return {"velocity": np.einsum("mi,mic->mc", n6, self.velocity[cells]),
                "pressure": np.einsum("mi,mi->m", lam, self.pressure[t]),
                "spalart_allmaras_working_variable": np.einsum("mi,mi->m", n6,
                                                               self.spalart_allmaras_working_variable[cells])}


def _locate(mesh, pts, chunk=256):
    """(triangle index (M,), barycentrics (M, 3)) of each point; the first triangle containing it."""
    nodes, tris = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    a, b, c = nodes[tris[:, 0]], nodes[tris[:, 1]], nodes[tris[:, 2]]
    d1, d2 = b - a, c - a
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    out_t = np.empty(len(pts), dtype=int)
    out_b = np.empty((len(pts), 3))
    scale = np.finfo(float).eps * 64
    for s in range(0, len(pts), chunk):
        p = pts[s:s + chunk]
        r = p[:, None, :] - a[None, :, :]                                    # (m, T, 2)
        l1 = (r[..., 0] * d2[:, 1] - r[..., 1] * d2[:, 0]) / det
        l2 = (d1[:, 0] * r[..., 1] - d1[:, 1] * r[..., 0]) / det
        l0 = 1 - l1 - l2
        inside = (l0 >= -scale) & (l1 >= -scale) & (l2 >= -scale)
        if not np.all(inside.any(axis=1)):
            bad = int(np.flatnonzero(~inside.any(axis=1))[0]) + s
            raise ValueError(f"point {pts[bad].tolist()} is outside the mesh")
        k = inside.argmax(axis=1)
        rows = np.arange(len(p))
        out_t[s:s + chunk] = k
        out_b[s:s + chunk] = np.stack([l0[rows, k], l1[rows, k], l2[rows, k]], axis=1)
    return out_t, out_b


# ============================================================================= wall distance

def _wall_segments(mesh, wall_tags):
    segs = []
    nodes = np.asarray(mesh.nodes, dtype=float)
    for tag in wall_tags:
        if tag not in mesh.boundary_edges:
            raise ValueError(f"wall_tags tag {tag!r} is not a tag of mesh.boundary_edges")
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        if not len(edges):
            raise ValueError(f"wall_tags tag {tag!r} has no edges")
        segs.append(nodes[edges])
    if not segs:
        raise ValueError("wall_tags must name at least one boundary_edges tag")
    return np.concatenate(segs)                                              # (S, 2, 2)


def _distance_to_segments(points, segs, chunk=2048):
    a, b = segs[:, 0], segs[:, 1]
    ab = b - a
    length2 = np.einsum("sd,sd->s", ab, ab)
    out = np.empty(len(points))
    for s in range(0, len(points), chunk):
        p = points[s:s + chunk]
        ap = p[:, None, :] - a[None]                                         # (m, S, 2)
        t = np.clip(np.einsum("msd,sd->ms", ap, ab) / length2, 0.0, 1.0)
        diff = ap - t[..., None] * ab[None]
        out[s:s + chunk] = np.sqrt(np.min(np.einsum("msd,msd->ms", diff, diff), axis=1))
    return out


def wall_distance(mesh, wall_tags, points):
    """The exact Euclidean distance (M,) from points (M, 2) to the union of the straight edges of the
    ``wall_tags`` tags of ``mesh.boundary_edges``."""
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if isinstance(wall_tags, str):
        wall_tags = (wall_tags,)
    pts = np.asarray(points, dtype=float).reshape(-1, 2)
    return _distance_to_segments(pts, _wall_segments(mesh, wall_tags))


# ============================================================================= the model at points



# ============================================================================= the model at points

def sa_terms(nt, nu, S, d):
    """The SA-neg (noft2) terms at points, real or complex (complex-step safe: branches on real parts):
    (production P, destruction D, f_n, d f_n / d nt, f_v1 (0 where nt < 0), d(nt f_v1)/d nt, the reaction rate
    |d(D - P)/d nt| with f_w and S-tilde frozen)."""
    with np.errstate(all="ignore"):
        chi = nt / nu
        pos = np.real(nt) >= 0
        chi3 = chi ** 3
        fv1 = np.where(pos, chi3 / (chi3 + CV1 ** 3), 0.0)
        fv2 = 1.0 - chi / (1.0 + chi * fv1)
        kd2 = (KAPPA * d) ** 2
        sbar = nt * fv2 / kd2
        denom = (CV3 - 2 * CV2) * S - sbar
        limited = S + S * (CV2 ** 2 * S + CV3 * sbar) / np.where(np.real(denom) == 0, 1.0, denom)
        stilde = np.where(np.real(sbar) >= -CV2 * np.real(S), S + sbar, limited)
        sk = stilde * kd2
        r = np.where(np.real(sk) > 0, nt / np.where(np.real(sk) > 0, sk, 1.0), 10.0)
        r = np.where(np.real(r) > 10.0, 10.0, r)
        r = np.where(np.real(r) < 0.0, 0.0, r)                       # only on the unused branch (nt < 0)
        g = r + CW2 * (r ** 6 - r)
        fw = g * ((1 + CW3 ** 6) / (g ** 6 + CW3 ** 6)) ** (1.0 / 6.0)
        P = np.where(pos, CB1 * stilde * nt, CB1 * (1 - CT3) * S * nt)
        D = np.where(pos, CW1 * fw * (nt / d) ** 2, -CW1 * (nt / d) ** 2)
        cn = np.where(pos, 1.0, CN1 - chi3)
        fn = np.where(pos, 1.0, (CN1 + chi3) / cn)
        dfn = np.where(pos, 0.0, 6 * CN1 * chi ** 2 / cn ** 2 / nu)
        dfv = np.where(pos, fv1 + 3 * chi3 * CV1 ** 3 / (chi3 + CV1 ** 3) ** 2, 0.0)
        # the reaction rate |d(D - P)/d nt| with f_w and S-tilde frozen (for the SUPG parameter)
        rate = np.where(pos, 2 * CW1 * fw * nt / d ** 2 - CB1 * stilde, -2 * CW1 * nt / d ** 2 - CB1 * (1 - CT3) * S)
        rate = np.where(np.real(rate) >= 0, rate, -rate)
    return P, D, fn, dfn, fv1, dfv, rate


# ============================================================================= the problem

def _field_values(value, x, y, shape, name):
    raw = value(x, y) if callable(value) else value
    if isinstance(raw, str):
        refuse_text(name, raw)
    arr = np.asarray(raw, dtype=float)
    out = np.broadcast_to(arr, x.shape + shape).astype(float)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


class _Problem:
    def __init__(self, mesh, rho, mu, prescribed_velocity, prescribed_sa, wall_tags, wall_distance_fn, force, source):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        self.mesh = mesh
        self.rho, self.mu = rho, mu
        self.nu = mu / rho
        nodes = np.asarray(mesh.nodes, dtype=float)
        self.t = np.asarray(mesh.triangles, dtype=int)
        self.space = _p2.space(mesh)
        self.n1, self.n2 = len(nodes), self.space.size
        sp_ = self.space
        self.coords = np.concatenate([nodes, 0.5 * (nodes[sp_.edges[:, 0]] + nodes[sp_.edges[:, 1]])])
        grad, area, _b, _w, _p = _p2.affine_geometry(mesh)
        bary, weights = triangle_symmetric_rule(6)
        p = nodes[self.t]
        self.points = np.einsum("qa,tad->tqd", bary, p)                     # (T, Q, 2)
        self.w = area[:, None] * weights[None, :]                            # (T, Q)
        self.N = _p2.basis(bary)                                             # (Q, 6)
        self.G = _p2.basis_gradients(grad, bary)                             # (T, Q, 6, 2)
        self.P1 = bary                                                       # (Q, 3)
        self.lam_grad = grad                                                 # (T, 3, 2)
        self.H = self._hessians(grad)                                        # (T, 6, 2, 2)
        self.h = np.sqrt(2 * area)
        tri_nodes = nodes[self.t]
        longest = np.max(np.linalg.norm(tri_nodes - np.roll(tri_nodes, 1, axis=1), axis=2), axis=1)
        self.h_min = 2 * area / longest                                     # the smallest altitude
        self.metric = 4.0 * np.einsum("tad,tae->tde", grad, grad)            # G = p^2 sum_a grad l_a grad l_a^T
        self.metric_norm2 = np.einsum("tde,tde->t", self.metric, self.metric)  # G:G
        self._interior_edges(nodes, area)
        self.area = area
        self._exterior()
        # wall distance at the quadrature points and the dofs
        self.wall_tags = tuple(wall_tags)
        self.wall_distance_function = wall_distance_fn
        if wall_distance_fn is not None:
            if not callable(wall_distance_fn):
                raise ValueError("wall_distance must be a callable (x, y) -> distance")
            dq = _field_values(wall_distance_fn, self.points[..., 0], self.points[..., 1], (), "wall_distance")
            dd = _field_values(wall_distance_fn, self.coords[:, 0], self.coords[:, 1], (), "wall_distance")
            if np.any(dq <= 0) or np.any(dd < 0):
                raise ValueError("wall_distance must be > 0 inside the domain and >= 0 on it")
        else:
            segs = _wall_segments(mesh, self.wall_tags)
            dq = _distance_to_segments(self.points.reshape(-1, 2), segs).reshape(self.points.shape[:2])
            dd = _distance_to_segments(self.coords, segs)
        self.dq, self.dofs_distance = dq, dd
        # boundary conditions
        self._dirichlet(prescribed_velocity, prescribed_sa)
        self.force = (None if force is None else
                      _field_values(force, self.points[..., 0], self.points[..., 1], (2,), "body_force_density"))
        self.source = (None if source is None else
                       _field_values(source, self.points[..., 0], self.points[..., 1], (), "spalart_allmaras_source"))
        # the pressure is fixed by a natural boundary or by an edge whose normal velocity is free (an outlet held
        # only tangentially, (None, 0.0) on x = const); without either, a mean-zero gauge
        self.gauge = not len(self.natural_edges) and not len(self.free_normal_edges)
        self.mean = np.bincount(self.t.ravel(), weights=np.repeat(area / 3.0, 3), minlength=self.n1)

    def _interior_edges(self, nodes, area):
        """Interior edges with their two triangles, unit normals, lengths, the mean height across them and the
        P2 normal derivatives of both triangles' basis functions at three Gauss points of the edge."""
        t = self.t
        loc = [(0, 1), (1, 2), (2, 0)]
        rows = []
        for k, (a, b) in enumerate(loc):
            rows.append(np.stack([np.minimum(t[:, a], t[:, b]), np.maximum(t[:, a], t[:, b]),
                                  np.arange(len(t)), np.full(len(t), a), np.full(len(t), b)], axis=1))
        allr = np.concatenate(rows)
        order = np.lexsort((allr[:, 2], allr[:, 1], allr[:, 0]))
        allr = allr[order]
        same = np.all(allr[1:, :2] == allr[:-1, :2], axis=1)
        first = np.flatnonzero(same)
        A, B = allr[first], allr[first + 1]
        self.cip_tri = np.stack([A[:, 2], B[:, 2]], axis=1)                  # (E, 2)
        va, vb = nodes[A[:, 0]], nodes[A[:, 1]]
        tangent = vb - va
        length = np.linalg.norm(tangent, axis=1)
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1) / length[:, None]
        self.cip_length, self.cip_normal = length, normal
        self.cip_height = (area[A[:, 2]] + area[B[:, 2]]) / length           # mean of the two heights 2A/|e|
        gs = np.array([0.5 - np.sqrt(0.15), 0.5, 0.5 + np.sqrt(0.15)])
        self.cip_weights = np.array([5.0, 8.0, 5.0]) / 18.0
        grad = self.lam_grad
        dn = []
        for side in (A, B):
            tri = side[:, 2]
            lam = np.zeros((len(side), 3, 3))
            # the edge runs from the smaller to the larger global node: find their local indices in tri
            ia = np.argmax(t[tri] == side[:, [0]], axis=1)
            ib = np.argmax(t[tri] == side[:, [1]], axis=1)
            lam[np.arange(len(side))[:, None], np.arange(3)[None, :], ia[:, None]] = 1.0 - gs[None, :]
            lam[np.arange(len(side))[:, None], np.arange(3)[None, :], ib[:, None]] = gs[None, :]
            g = grad[tri]                                                    # (E, 3, 2)
            vert = [(4 * lam[:, :, i] - 1)[..., None] * g[:, None, i, :] for i in range(3)]
            edge = [4 * (lam[:, :, j][..., None] * g[:, None, i, :] + lam[:, :, i][..., None] * g[:, None, j, :])
                    for i, j in _p2.LOCAL_EDGES]
            gb = np.stack(vert + edge, axis=2)                               # (E, 3, 6, 2)
            dn.append(np.einsum("eqid,ed->eqi", gb, normal))
        self.cip_dn = dn                                                     # two (E, 3, 6)
        cells = self.space.cells
        n1, n2 = self.n1, self.n2
        side_dofs = [np.concatenate([cells[tri], cells[tri] + n2, cells[tri] + 2 * n2 + n1], axis=1)
                     for tri in (A[:, 2], B[:, 2])]
        self.cip_dofs = np.concatenate(side_dofs, axis=1)                    # (E, 36)
        # the velocity at the Gauss points from side A (continuous across the edge)
        lamA = np.zeros((len(A), 3, 3))
        iaA = np.argmax(t[A[:, 2]] == A[:, [0]], axis=1)
        ibA = np.argmax(t[A[:, 2]] == A[:, [1]], axis=1)
        lamA[np.arange(len(A))[:, None], np.arange(3)[None, :], iaA[:, None]] = 1.0 - gs[None, :]
        lamA[np.arange(len(A))[:, None], np.arange(3)[None, :], ibA[:, None]] = gs[None, :]
        vert = [lamA[:, :, i] * (2 * lamA[:, :, i] - 1) for i in range(3)]
        edge = [4 * lamA[:, :, i] * lamA[:, :, j] for i, j in _p2.LOCAL_EDGES]
        self.cip_basis_a = np.stack(vert + edge, axis=2)                     # (E, 3, 6)

    def cip_residual(self, Le):
        """Edge residuals (E, 36) of the gradient-jump penalty gamma int_e c nu_eff h_perp [d_n phi][d_n psi] over the
        interior edges, for phi = u, v and nt; h_perp is the mean height of the two triangles across the edge,
        nu_eff = nu + nt f_v1 (nt >= 0) on the edge, and c = rho for u and v (the momentum rows carry the units of
        rho) and 1 for nt. Le (E, 36): u, v, nt of both triangles."""
        dA, dB = self.cip_dn
        nta = np.einsum("eqi,ei->eq", self.cip_basis_a, Le[:, 12:18])
        with np.errstate(all="ignore"):
            chi = nta / self.nu
            fv1 = np.where(np.real(nta) >= 0, chi ** 3 / (chi ** 3 + CV1 ** 3), 0.0)
        nu_eff = self.nu + np.where(np.real(nta) >= 0, nta, 0.0) * fv1
        weight = (_CIP_GAMMA * self.cip_length * self.cip_height)[:, None] * self.cip_weights[None, :] * nu_eff
        partsA, partsB = [], []
        for f in range(3):
            phiA, phiB = Le[:, 6 * f:6 * f + 6], Le[:, 18 + 6 * f:18 + 6 * f + 6]
            jump = np.einsum("eqi,ei->eq", dA, phiA) - np.einsum("eqi,ei->eq", dB, phiB)
            wf = weight * self.rho if f < 2 else weight                     # momentum rows: rho nu_eff = mu_eff
            partsA.append(np.einsum("eq,eq,eqi->ei", wf, jump, dA))
            partsB.append(-np.einsum("eq,eq,eqi->ei", wf, jump, dB))
        return np.concatenate(partsA + partsB, axis=1)

    def cip_jacobian(self, Le):
        J = np.empty((Le.shape[0], 36, 36))
        base = Le.astype(complex)
        for k in range(36):
            Lc = base.copy()
            Lc[:, k] += 1j * _STEP
            J[:, :, k] = self.cip_residual(Lc).imag / _STEP
        return J

    @staticmethod
    def _hessians(grad):
        """(T, 6, 2, 2) second derivatives of the P2 basis (constant on a straight-sided triangle)."""
        outer = np.einsum("tad,tbe->tabde", grad, grad)                    # (T, 3, 3, 2, 2)
        vertex = [4 * outer[:, i, i] for i in range(3)]
        edge = [4 * (outer[:, i, j] + outer[:, j, i]) for i, j in _p2.LOCAL_EDGES]
        return np.stack(vertex + edge, axis=1)

    def _exterior(self):
        t = self.t
        local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        owner = np.concatenate([np.arange(len(t))] * 3)
        key = np.sort(local, axis=1)
        _u, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        once = counts[inverse.ravel()] == 1
        self.exterior, self.exterior_owner = local[once], owner[once]
        self.exterior_index = {tuple(sorted(e)): k for k, e in enumerate(self.exterior.tolist())}

    def tag_edges(self, tag, name):
        if tag not in self.mesh.boundary_edges:
            raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges")
        edges = np.asarray(self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        idx = []
        for a, b in edges.tolist():
            k = self.exterior_index.get((min(a, b), max(a, b)))
            if k is None:
                raise ValueError(f"{name} tag {tag!r} holds an edge ({a}, {b}) that is not on the exterior boundary")
            idx.append(k)
        if not idx:
            raise ValueError(f"{name} tag {tag!r} has no edges")
        return np.asarray(idx, dtype=int), edges

    def inflow_without_nt(self, prescribed_sa):
        """{tag: inflow} for the prescribed-velocity tags through which the given velocity enters (int u . n ds < 0 by
        more than 1e-9 of int |u . n| ds, 5-point Gauss) and that prescribed_sa does not name."""
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        xi, wi = np.polynomial.legendre.leggauss(5)
        xi, wi = (xi + 1) / 2, wi / 2
        named = set(prescribed_sa or {}) | set(self.wall_tags)
        out = {}
        for tag, value in self.prescribed_velocity.items():
            if tag in named:
                continue
            idx, _e = self.tag_edges(tag, "prescribed_velocity")
            a, b = nodes[self.exterior[idx, 0]], nodes[self.exterior[idx, 1]]
            pts = a[:, None, :] + xi[None, :, None] * (b - a)[:, None, :]
            comps = (value if isinstance(value, (tuple, list)) and len(value) == 2 and not callable(value)
                     else None)
            if comps is not None and any(c is None for c in comps):
                u = np.stack([np.zeros(pts.shape[:2]) if comp is None else
                              _field_values(comp, pts[..., 0], pts[..., 1], (), f"prescribed_velocity[{tag!r}]")
                              for comp in comps], axis=-1)
            else:
                u = _field_values(value, pts[..., 0], pts[..., 1], (2,), f"prescribed_velocity[{tag!r}]")
            tangent = b - a
            length = np.linalg.norm(tangent, axis=1)
            normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1) / length[:, None]
            un = np.einsum("kqc,kc->kq", u, normal) @ wi * length
            inflow = float(np.sum(np.minimum(un, 0.0)))
            if inflow < -1e-9 * max(float(np.sum(np.abs(un))), np.finfo(float).tiny):
                out[tag] = -inflow
        return out

    def held_flux(self):
        """(net, absolute, rounding, quadrature): int u . n ds over the exterior (m^2/s per metre of depth) of the given
        velocity data, each tag's value on its own edges by 5-point Gauss quadrature (a component free on an edge left
        out; walls carry none), int |u . n| ds, the flux that rounded coordinates alone can make (4 eps times the root
        of the summed squares of |u| |x| L per edge, as galerkin.navier_stokes), and the quadrature's own error, taken
        as the difference of the 5-point and the 3-point net flux. The given data, not their P2 interpolant: a
        divergence-free field given as a callable carries no net flux, while its interpolant does to the interpolation
        error; a profile that is not a polynomial (the 1/7 power law, a table) carries the quadrature's error."""
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        totals = {}
        for points in (5, 3):
            xi, wi = np.polynomial.legendre.leggauss(points)
            xi, wi = (xi + 1) / 2, wi / 2
            net = absolute = squares = 0.0
            for tag, value in self.prescribed_velocity.items():
                idx, _e = self.tag_edges(tag, "prescribed_velocity")
                a, b = nodes[self.exterior[idx, 0]], nodes[self.exterior[idx, 1]]        # (K, 2), counterclockwise
                pts = a[:, None, :] + xi[None, :, None] * (b - a)[:, None, :]             # (K, Q, 2)
                comps = (value if isinstance(value, (tuple, list)) and len(value) == 2 and not callable(value)
                         else None)
                if comps is not None and any(c is None for c in comps):
                    u = np.stack([np.zeros(pts.shape[:2]) if comp is None else
                                  _field_values(comp, pts[..., 0], pts[..., 1], (), f"prescribed_velocity[{tag!r}]")
                                  for comp in comps], axis=-1)
                else:
                    u = _field_values(value, pts[..., 0], pts[..., 1], (2,), f"prescribed_velocity[{tag!r}]")
                u = np.where(self.free_components[idx][:, None, :], 0.0, u)
                tangent = b - a
                length = np.linalg.norm(tangent, axis=1)
                normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1) / length[:, None]  # outward
                un = np.einsum("kqc,kc->kq", u, normal)
                net += float(np.sum(length * (un @ wi)))
                absolute += float(np.sum(length * (np.abs(un) @ wi)))
                reach = np.maximum(np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1))
                squares += float(np.sum((np.linalg.norm(u, axis=2).max(axis=1) * reach * length) ** 2))
            totals[points] = (net, absolute, squares)
        net, absolute, squares = totals[5]
        return net, absolute, 4 * np.finfo(float).eps * np.sqrt(squares), abs(net - totals[3][0])

    def refuse_net_flux(self):
        """ValueError where the held velocities of an enclosed domain carry a net flux."""
        # the gauge's multiplier would take up any defect of the held boundary flux and remove the mass silently
        net, absolute, rounding, quadrature = self.held_flux()
        if abs(net) > max(1e-12 * absolute, rounding, quadrature, np.finfo(float).tiny):
            raise ValueError("with velocity held on every boundary edge (at least its normal part) the held velocities "
                             f"must carry zero net flux (they carry {net:.3e} m^2/s per metre of depth of "
                             f"{absolute:.3e} through the boundary): incompressible flow has nowhere to go; leave an "
                             "outlet natural or give it the velocity that balances the inflow")

    def _edge_dofs(self, k):
        a, b = self.exterior[k]
        return a, b, self.space.edge_dof[(min(a, b), max(a, b))]

    def _dirichlet(self, prescribed_velocity, prescribed_sa):
        held_u = [dict(), dict()]
        held_nt = {}
        covered = np.zeros(len(self.exterior), dtype=bool)

        def put(store, dof, value, what):
            if dof in store and abs(store[dof] - value) > 1e-12 * max(abs(value), abs(store[dof]), 1e-300):
                raise ValueError(f"{what} gives degree of freedom {dof} (at {self.coords[dof].tolist()}) two values")
            store.setdefault(dof, value)

        for tag in self.wall_tags:
            idx, _e = self.tag_edges(tag, "wall_tags")
            covered[idx] = True
            for k in idx.tolist():
                for dof in self._edge_dofs(k):
                    put(held_u[0], dof, 0.0, "wall_tags")
                    put(held_u[1], dof, 0.0, "wall_tags")
                    put(held_nt, dof, 0.0, "wall_tags")
        if prescribed_velocity is not None and not isinstance(prescribed_velocity, Mapping):
            raise ValueError("prescribed_velocity must map boundary tags to velocities (m/s)")
        partial = np.zeros(len(self.exterior), dtype=bool)
        free_normal = np.zeros(len(self.exterior), dtype=bool)
        free_components = np.zeros((len(self.exterior), 2), dtype=bool)   # per edge: the components left free
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        self.prescribed_velocity = dict(prescribed_velocity or {})
        for tag, value in (prescribed_velocity or {}).items():
            idx, _e = self.tag_edges(tag, "prescribed_velocity")
            comps = (value if isinstance(value, (tuple, list)) and len(value) == 2 and not callable(value)
                     else None)
            dofs = sorted({d for k in idx.tolist() for d in self._edge_dofs(k)})
            x, y = self.coords[dofs, 0], self.coords[dofs, 1]
            if comps is not None and any(c is None for c in comps):
                for c, comp in enumerate(comps):
                    if comp is None:
                        # a free component with a part along the edge normal leaves the normal stress natural there,
                        # which fixes the pressure as a natural boundary does
                        free_components[idx, c] = True
                        for k in idx.tolist():
                            a, b = nodes[self.exterior[k][0]], nodes[self.exterior[k][1]]
                            tangent = (b - a) / np.linalg.norm(b - a)
                            part = abs(tangent[1 - c])                                   # |n_c|
                            if part >= _NORMAL_PART:
                                free_normal[k] = True
                            elif part > _TANGENTIAL_PART:
                                raise ValueError(
                                    f"prescribed_velocity[{tag!r}] leaves component {'xy'[c]} free on an edge from "
                                    f"{a.tolist()} to {b.tolist()} whose normal has |n_{'xy'[c]}| = {part:.3g}: neither "
                                    f"tangential (up to {_TANGENTIAL_PART:g}) nor normal enough (from {_NORMAL_PART:g}) "
                                    "to fix the pressure reliably; make the edge parallel to an axis or hold the whole "
                                    "velocity there")
                        continue
                    vals = _field_values(comp, x, y, (), f"prescribed_velocity[{tag!r}]")
                    for dof, v in zip(dofs, vals.tolist()):
                        put(held_u[c], dof, v, "prescribed_velocity")
                partial[idx] = True
            else:
                vals = _field_values(value, x, y, (2,), f"prescribed_velocity[{tag!r}]")
                for dof, v in zip(dofs, vals.tolist()):
                    put(held_u[0], dof, v[0], "prescribed_velocity")
                    put(held_u[1], dof, v[1], "prescribed_velocity")
                covered[idx] = True
        if prescribed_sa is not None and not isinstance(prescribed_sa, Mapping):
            raise ValueError("prescribed_spalart_allmaras_working_variable must map boundary tags to values (m^2/s)")
        for tag, value in (prescribed_sa or {}).items():
            idx, _e = self.tag_edges(tag, "prescribed_spalart_allmaras_working_variable")
            dofs = sorted({d for k in idx.tolist() for d in self._edge_dofs(k)})
            vals = _field_values(value, self.coords[dofs, 0], self.coords[dofs, 1], (), f"prescribed_spalart_allmaras_working_variable[{tag!r}]")
            for dof, v in zip(dofs, vals.tolist()):
                put(held_nt, dof, v, "prescribed_spalart_allmaras_working_variable")
        self.natural_edges = np.flatnonzero(~covered & ~partial)
        self.free_normal_edges = np.flatnonzero(free_normal & ~covered)
        self.free_components = free_components & ~covered[:, None]
        self.held_u = [np.array(sorted(h), dtype=int) for h in held_u]
        self.held_u_values = [np.array([h[d] for d in sorted(h)]) for h in held_u]
        self.held_nt = np.array(sorted(held_nt), dtype=int)
        self.held_nt_values = np.array([held_nt[d] for d in sorted(held_nt)])
    # ------------------------------------------------------------------ the discrete residual
    def dof_map(self):
        """(T, 21) global unknowns of each element: u (6), v (6), p (3), nt (6)."""
        n1, n2, c = self.n1, self.n2, self.space.cells
        return np.concatenate([c, c + n2, self.t + 2 * n2, c + 2 * n2 + n1], axis=1)

    def tau(self, w, nu_eff, reaction=None):
        """The SUPG parameter [2 u.G u + 2 nu_eff^2 G:G + reaction^2]^(-1/2) at the quadrature points."""
        advective = np.einsum("tqd,tde,tqe->tq", w, self.metric, w)
        total = 2.0 * advective + 2.0 * nu_eff ** 2 * self.metric_norm2[:, None]
        if reaction is not None:
            total = total + reaction ** 2
        return 1.0 / np.sqrt(total)                                   # real or complex; scales exactly by 2^k

    def residual(self, L, magnitude=False, stokes=False):
        """Element residuals (T, 21) for local unknowns L (T, 21), real or complex; with ``magnitude`` also the
        sums of the absolute values of the element vectors of each term (for the normalization). ``stokes`` drops
        the convection, the eddy viscosity and the stabilization of the flow equations (the starting solve)."""
        rho, mu, nu = self.rho, self.mu, self.nu
        N, G, H, W = self.N, self.G, self.H, self.w
        U = np.stack([L[:, 0:6], L[:, 6:12]], axis=-1)                     # (T, 6, 2)
        pc, nc = L[:, 12:15], L[:, 15:21]
        w = np.einsum("qi,tic->tqc", N, U)
        gu = np.einsum("tqid,tic->tqcd", G, U)                              # [component, derivative]
        hu = np.einsum("tide,tic->tcde", H, U)                              # (T, component, d1, d2)
        p = np.einsum("qa,ta->tq", self.P1, pc)
        gp = np.einsum("tad,ta->td", self.lam_grad, pc)
        nt = np.einsum("qi,ti->tq", N, nc)
        gnt = np.einsum("tqid,ti->tqd", G, nc)
        lnt = np.einsum("tidd,ti->t", H, nc)
        omega = gu[..., 1, 0] - gu[..., 0, 1]
        S = np.where(np.real(omega) >= 0, omega, -omega)
        P, D, fn, dfn, fv1, dfv, rate = sa_terms(nt, nu, S, self.dq)
        mu_eff = mu + rho * nt * fv1 if not stokes else mu + 0 * nt
        gmu = rho * dfv[..., None] * gnt if not stokes else 0 * gnt
        rho_c = 0.0 if stokes else rho
        div = gu[..., 0, 0] + gu[..., 1, 1]
        lap_u = hu[:, :, 0, 0] + hu[:, :, 1, 1]                             # (T, component)
        grad_div = hu[:, 0, :, 0] + hu[:, 1, :, 1]                          # d_c (div u)
        sym = gu + np.swapaxes(gu, -1, -2)
        conv = np.einsum("tqd,tqcd->tqc", w, gu)
        f = self.force if self.force is not None else 0.0
        strong = (rho_c * conv - mu_eff[..., None] * (lap_u + grad_div)[:, None, :]
                  - np.einsum("tqd,tqcd->tqc", gmu, sym) + gp[:, None, :] - f)
        test = np.einsum("tqd,tqid->tqi", w, G)                             # u . grad N_i
        tau_m = self.tau(w, mu_eff / rho) * (0.0 if stokes else 1.0)
        m_terms = [np.einsum("tq,qi,tqc->tic", W * rho_c, N, conv),
                   np.einsum("tq,tqcd,tqid->tic", W * mu_eff, sym, G),
                   -np.einsum("tq,tq,tqic->tic", W, p, G),
                   np.einsum("tq,tqi,tqc->tic", W * tau_m, test, strong)]
        if self.force is not None:
            m_terms.append(-np.einsum("tq,qi,tqc->tic", W, N, self.force))
        c_terms = [-np.einsum("tq,qa,tq->ta", W, self.P1, div)]
        diffc = (nu + nt * fn) / SIGMA
        conv_nt = np.einsum("tqd,tqd->tq", w, gnt)
        gg = np.einsum("tqd,tqd->tq", gnt, gnt)
        Q = P - D + (self.source if self.source is not None else 0.0)
        r_sa = conv_nt - diffc * lnt[:, None] - ((fn + nt * dfn) + CB2) / SIGMA * gg - Q
        nu_sa = np.where(np.real(diffc) > nu / SIGMA, diffc, nu / SIGMA)
        tau_s = self.tau(w, nu_sa, rate)
        s_terms = [np.einsum("tq,qi,tq->ti", W, N, conv_nt - CB2 / SIGMA * gg),
                   -np.einsum("tq,qi,tq->ti", W, N, Q),
                   np.einsum("tq,tqid,tqd->ti", W * diffc, G, gnt),
                   np.einsum("tq,tqi,tq->ti", W * tau_s, test, r_sa)]
        mom, cont, sa = sum(m_terms), sum(c_terms), sum(s_terms)
        out = np.concatenate([mom[..., 0], mom[..., 1], cont, sa], axis=1)
        if not magnitude:
            return out
        am = sum(np.abs(t) for t in m_terms)
        # the continuity magnitude: int q |u| (tr G)^(1/2), a velocity over the cell length in the rows' units. The
        # rows' own terms (du/dx, dv/dy) vanish in a developed flow and cannot measure them
        speed = np.sqrt(np.abs(np.einsum("tqc,tqc->tq", w, w)))
        ac = np.einsum("tq,qa,tq,t->ta", W, self.P1, speed, np.sqrt(np.abs(np.trace(self.metric, axis1=1, axis2=2))))
        mag = np.concatenate([am[..., 0], am[..., 1], ac, sum(np.abs(t) for t in s_terms)], axis=1)
        return out, mag

    def jacobian(self, L, stokes=False):
        """(T, 21, 21) exact element Jacobians by complex-step differentiation."""
        J = np.empty((L.shape[0], 21, 21))
        base = L.astype(complex)
        for k in range(21):
            Lc = base.copy()
            Lc[:, k] += 1j * _STEP
            J[:, :, k] = self.residual(Lc, stokes=stokes).imag / _STEP
        return J

    def element_mass(self):
        """(T, 6, 6) P2 mass matrices int N_i N_j."""
        return np.einsum("tq,qi,qj->tij", self.w, self.N, self.N)

    def damping(self, x, residual):
        """{scalar: (T,) rate, 1/s} added to the pseudo-time term of a scalar equation at this normalized ``residual``."""
        return {}

    def advanced(self, x, change):
        """The unknowns after a step of the iteration; a model may bound the change."""
        return x + change

    def local_dt(self, x, cfl):
        """Pseudo time step per element (T,): cfl over the sum of the local rates (convection |u|/h, viscosity
        nu_eff/h_min^2 with h_min the smallest altitude, the velocity gradient and the SA production c_b1 S)."""
        L = x[self.dof_map()]
        U = np.stack([L[:, 0:6], L[:, 6:12]], axis=-1)
        w = np.einsum("qi,tic->tqc", self.N, U)
        gu = np.einsum("tqid,tic->tqcd", self.G, U)
        nt = np.einsum("qi,ti->tq", self.N, L[:, 15:21])
        speed = np.sqrt(np.einsum("tqc,tqc->tq", w, w)).max(axis=1)
        shear = np.sqrt(np.einsum("tqcd,tqcd->tq", gu, gu)).max(axis=1)
        nu_eff = (self.nu + np.abs(nt) / SIGMA).max(axis=1)
        rate = speed / self.h + nu_eff / self.h_min ** 2 + (1.0 + CB1) * shear
        return cfl / (rate + 1e-300)


def _wall_shear(problem, u, wall_tags, rho, characteristic_velocity):
    """{tag: points}, {tag: shear}, {tag: c_f} at the wall edge midpoints, from the owning triangle's P2 gradient."""
    pts, shear, cf = {}, {}, {}
    nodes = np.asarray(problem.mesh.nodes, dtype=float)
    n2, cells = problem.n2, problem.space.cells
    for tag in wall_tags:
        idx, listed = problem.tag_edges(tag, "wall_tags")
        out_p, out_s = [], []
        for k, (a, b) in zip(idx.tolist(), listed.tolist()):
            tri = problem.exterior_owner[k]
            ea, eb = problem.exterior[k]                                     # counterclockwise, domain on the left
            tang = nodes[eb] - nodes[ea]
            tang = tang / np.linalg.norm(tang)
            normal = np.array([tang[1], -tang[0]])                          # outward
            mid = 0.5 * (nodes[a] + nodes[b])
            lam = _barycentric(nodes[problem.t[tri]], mid)
            g = problem.lam_grad[tri]                                        # (3, 2)
            grads = np.concatenate([(4 * lam[:, None] - 1) * g,
                                    np.stack([4 * (lam[j] * g[i] + lam[i] * g[j]) for i, j in _p2.LOCAL_EDGES])])
            uc = np.stack([u[:n2][cells[tri]], u[n2:][cells[tri]]], axis=-1)   # (6, 2)
            gu = np.einsum("id,ic->cd", grads, uc)                           # [component, derivative]
            sigma = problem.mu * (gu + gu.T)
            listed_t = nodes[b] - nodes[a]
            listed_t = listed_t / np.linalg.norm(listed_t)
            out_s.append(float(-(sigma @ normal) @ listed_t))
            out_p.append(mid)
        pts[tag] = readonly_copy(np.asarray(out_p).reshape(-1, 2))
        shear[tag] = readonly_copy(np.asarray(out_s))
        if characteristic_velocity is not None:
            cf[tag] = readonly_copy(np.asarray(out_s) / (0.5 * rho * characteristic_velocity ** 2))
    return pts, shear, cf


def _wall_y_plus(problem, shear, wall_tags):
    """{tag: (E_tag,)} y+ of the first wall vertex of every wall edge: the wall distance of the third vertex of the
    edge's triangle times u_tau = sqrt(|tau_w| / rho), over nu."""
    out = {}
    for tag in wall_tags:
        idx, listed = problem.tag_edges(tag, "wall_tags")
        values = []
        for k, tau in zip(idx.tolist(), np.asarray(shear[tag]).tolist()):
            tri = problem.t[problem.exterior_owner[k]]
            a, b = problem.exterior[k]
            third = [v for v in tri.tolist() if v not in (a, b)][0]
            values.append(problem.dofs_distance[third] * np.sqrt(abs(tau) / problem.rho) / problem.nu)
        out[tag] = readonly_copy(np.asarray(values, dtype=float))
    return out


def _barycentric(p, x):
    d1, d2 = p[1] - p[0], p[2] - p[0]
    det = d1[0] * d2[1] - d1[1] * d2[0]
    r = x - p[0]
    l1 = (r[0] * d2[1] - r[1] * d2[0]) / det
    l2 = (d1[0] * r[1] - d1[1] * r[0]) / det
    return np.array([1 - l1 - l2, l1, l2])


def _positive(value, name):
    refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a finite real scalar > 0")
    try:
        v = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a finite real scalar > 0") from None
    if not np.isfinite(v) or v <= 0 or isinstance(value, complex):
        raise ValueError(f"{name} must be a finite real scalar > 0")
    return v




def _march(problem, x, held, *, label, max_steps, stokes_start, growth=1.0, watch_scalars=False):
    """(unknowns, residual history) of the pseudo-transient Newton iteration from ``x`` (from the Stokes flow of the held
    velocities with ``stokes_start``). The unknowns are u, v (N + E each), p (N), the scalar transport fields of the
    problem (N + E each, starting at 2 (N + E) + N) and, with a gauge, its multiplier; ``held`` are the given ones.
    ``growth`` is the factor of the pseudo time step at an unchanged residual; ``watch_scalars`` lets the scalars' residuals
    control that step too, each over its largest term at the first assembly."""
    n1, n2, rho = problem.n1, problem.n2, problem.rho
    size = len(x)
    base = size - (1 if problem.gauge else 0)
    scalars = tuple(range(2 * n2 + n1, base, n2))
    free = np.ones(size, dtype=bool)
    free[held] = False
    flow_rows = np.zeros(size, dtype=bool)
    flow_rows[:2 * n2 + n1] = True
    if problem.gauge:
        flow_rows[-1] = True
    dofs = problem.dof_map()
    edofs = problem.cip_dofs
    edge_width, width = edofs.shape[1], dofs.shape[1]
    edge_rows = np.repeat(edofs, edge_width, axis=1).ravel()
    edge_cols = np.tile(edofs, (1, edge_width)).ravel()
    cell_rows = np.repeat(dofs, width, axis=1).ravel()
    cell_cols = np.tile(dofs, (1, width)).ravel()
    mass = problem.element_mass()
    cells = problem.space.cells
    mrows = np.repeat(cells, 6, axis=1).ravel()
    mcols = np.tile(cells, (1, 6)).ravel()
    mean = problem.mean
    prange = np.arange(n1) + 2 * n2

    def assemble(xv):
        L = xv[dofs]
        Re, mag = problem.residual(L, magnitude=True)
        R = np.bincount(dofs.ravel(), weights=Re.ravel(), minlength=size)
        scale = np.bincount(dofs.ravel(), weights=mag.ravel(), minlength=size)
        if _CIP_GAMMA:
            Ce = problem.cip_residual(xv[edofs])
            R += np.bincount(edofs.ravel(), weights=Ce.ravel(), minlength=size)
            scale += np.bincount(edofs.ravel(), weights=np.abs(Ce).ravel(), minlength=size)
        if problem.gauge:
            lam = xv[-1]
            R[prange] += lam * mean
            scale[prange] += abs(lam) * mean
            R[-1] = mean @ xv[prange]
            scale[-1] = mean @ np.abs(xv[prange])
        return R, scale

    # each block of equations against its own largest term: the momentum rows (N), the continuity rows (m^2/s per
    # metre of depth), the gauge row and the scalar rows have different units, so one scale over the flow rows let a
    # change of units end the iteration early (the laminar air plate in mm-tonne-s: 3 steps, c_f 34 times too large)
    continuity_rows = np.zeros(size, dtype=bool)
    continuity_rows[prange] = True
    gauge_row = np.zeros(size, dtype=bool)
    if problem.gauge:
        gauge_row[-1] = True
    momentum_rows = flow_rows & ~continuity_rows & ~gauge_row
    # the gauge row is linear in p, so every Newton step meets it to rounding; its own scale (the mean of |p|) is 0
    # for a zero pressure, so it is left out of the stopping test
    scalar_rows = [np.zeros(size, dtype=bool) for _start in scalars]
    for rows, begin in zip(scalar_rows, scalars):
        rows[begin:begin + n2] = True
    parts = [part for part in (momentum_rows & free, continuity_rows & free, *(rows & free for rows in scalar_rows))
             if np.any(part)]
    momentum_free = np.zeros(size, dtype=bool)
    momentum_free[:2 * n2] = True
    momentum_free &= free
    control_scale = []

    def normalized(R, scale):
        return max((float(np.max(np.abs(R[part]))) / max(float(np.max(scale[part])), np.finfo(float).tiny)
                    for part in parts), default=0.0)

    def control_norm(R, scale):
        # the step control uses the momentum residual over the momentum rows' largest term at the first assembly,
        # held fixed: it grows with a diverging state, which the self-normalized residual (bounded by 1) does not
        # show, and it does not depend on the units. Chosen after measurement (post hoc): the plain 2-norm of all
        # rows summed different units, and a combination of the three blocks' norms took 37 to 140 steps on the
        # flat plate M1 depending on the CPU kernel; the momentum block alone takes the old 26 and 34
        watched = [momentum_free, *((rows & free for rows in scalar_rows) if watch_scalars else ())]
        if not control_scale:
            control_scale.extend(max(float(np.max(scale[rows], initial=0.0)), np.finfo(float).tiny) for rows in watched)
        norms = [float(np.linalg.norm(R[rows])) / size0 for rows, size0 in zip(watched, control_scale)]
        return norms[0] if len(norms) == 1 else float(np.max(norms))

    # the blocks of unknowns and of equations: u, v, p (with continuity), each scalar, and the gauge
    blocks = np.zeros(size, dtype=int)
    blocks[n2:2 * n2], blocks[2 * n2:2 * n2 + n1] = 1, 2
    for k, begin in enumerate(scalars):
        blocks[begin:begin + n2] = 3 + k
    if problem.gauge:
        blocks[-1] = 3 + len(scalars)
    n_blocks = int(blocks.max()) + 1

    def factor_solve(J, rhs, rows):
        """Solve J dx = rhs with powers of two that take the units out: each block of equations times 2^r_b and each
        block of unknowns times 2^c_b, from the largest entries of the blocks that always carry the coupling (the
        velocity diagonal blocks, the pressure gradient, the divergence, the scalars' diagonal blocks, the gauge, and
        the dependence on each scalar where it is significant), then each row divided by the power of two nearest its
        largest entry. A change of units by powers of two multiplies every entry of a block pair by the same power of
        two, so the scaled system, its pivoting and its rounding are the same and the step maps exactly. The step is
        the same in exact arithmetic for any units."""
        J = J.tocoo()
        on = rows[J.row] & (J.data != 0)
        peak = np.zeros((n_blocks, n_blocks))
        np.maximum.at(peak, (blocks[J.row[on]], blocks[J.col[on]]), np.abs(J.data[on]))

        def lg(a, b):
            return float(np.round(np.log2(peak[a, b]))) if peak[a, b] > 0 else 0.0
        U, V, P, G = 0, 1, 2, 3 + len(scalars)
        r, c = np.zeros(n_blocks), np.zeros(n_blocks)                   # log2 factors; c_u = 0
        r[U], r[V] = -lg(U, U), -lg(V, V)
        c[V] = -lg(V, V) - r[V]
        c[P] = -lg(U, P) - r[U]
        r[P] = -lg(P, U) - c[U]
        for T in range(3, 3 + len(scalars)):
            # against the momentum, or else against an earlier scalar, where the coupling is significant
            for A in (U, *range(3, T)):
                if peak[A, T] * peak[T, A] > 1e-30 * peak[A, A] * peak[T, T]:     # invariant under a change of units
                    c[T] = -lg(A, T) - r[A]
                    break
            r[T] = -lg(T, T) - c[T]
        if problem.gauge:
            r[G], c[G] = -lg(G, P) - c[P], -lg(P, G) - r[P]
        r, c = np.exp2(r)[blocks], np.exp2(c)[blocks]
        S = (sp.diags(r) @ J.tocsr() @ sp.diags(c)).tocsr()
        rowmax = abs(S).max(axis=1).toarray().ravel()
        rowmax = np.exp2(np.round(np.log2(np.where(rowmax > 0, rowmax, 1.0))))
        return c * splu((sp.diags(1.0 / rowmax) @ S).tocsc()).solve(rhs * r / rowmax)

    def gauge_matrix():
        return sp.csr_matrix((np.concatenate([mean, mean]), (np.concatenate([prange, np.full(n1, size - 1)]),
                                                             np.concatenate([np.full(n1, size - 1), prange]))),
                             (size, size))

    def constrained(J, rows):
        keep = np.ones(size)
        keep[rows] = 0.0
        return (sp.diags(keep) @ J + sp.csr_matrix((np.ones(len(rows)), (rows, rows)), (size, size))).tocsc()

    if stokes_start:
        # the Stokes flow with the boundary velocities (the scalars held): a divergence-free starting velocity
        L = x[dofs]
        Re = problem.residual(L, stokes=True)
        R = np.bincount(dofs.ravel(), weights=Re.ravel(), minlength=size)
        J = sp.csr_matrix((problem.jacobian(L, stokes=True).ravel(), (cell_rows, cell_cols)), (size, size))
        if problem.gauge:
            J = J + gauge_matrix()
            R[prange] += x[-1] * mean
            R[-1] = mean @ x[prange]
        frozen = np.union1d(held, np.arange(2 * n2 + n1, base))
        rhs = -R
        rhs[frozen] = 0.0
        x = x + factor_solve(constrained(J, frozen), rhs, ~np.isin(np.arange(size), frozen))

    history = []
    cfl = _CFL_START
    previous, accepted, saved = None, None, None
    for step in range(max_steps + 1):
        R, scale = assemble(x)
        res = normalized(R, scale)
        control = control_norm(R, scale)
        # with watch_scalars also a residual that jumps in a few rows, as at a leading edge, which the norms over all rows do not show
        jumped = previous is not None and (control > _REJECT * previous or watch_scalars and res > _REJECT * accepted)
        if not (np.isfinite(res) and np.isfinite(control)) or jumped:
            if saved is None:
                raise RansConvergenceError(f"the {label} residual is not finite at step {step}", history + [res])
            history.append(res)
            x = saved.copy()
            cfl = max(cfl / 10.0, _CFL_FLOOR)
            R, scale = assemble(x)
            res, control = normalized(R, scale), previous
        else:
            history.append(res)
            if previous is not None:
                cfl = min(_CFL_MAX, cfl * min(max(growth * previous / control, 0.1), _CFL_GROWTH))
            previous, accepted, saved = control, res, x.copy()
        if res <= _TOLERANCE:
            break
        if step == max_steps:
            raise RansConvergenceError(f"the {label} iteration did not reach {_TOLERANCE:g} in {max_steps} steps "
                                       f"(last residual {res:.3e})", history)
        Je = problem.jacobian(x[dofs])
        J = sp.csr_matrix((Je.ravel(), (cell_rows, cell_cols)), (size, size))
        if _CIP_GAMMA:
            J = J + sp.csr_matrix((problem.cip_jacobian(x[edofs]).ravel(), (edge_rows, edge_cols)), (size, size))
        if problem.gauge:
            J = J + gauge_matrix()
        dt = problem.local_dt(x, cfl)
        local = mass / dt[:, None, None]
        begins = (0, n2, *scalars)
        blocks_of_mass = [(rho if k < 2 else 1.0) * local.ravel() for k in range(len(begins))]
        for k, rate in problem.damping(x, res).items():
            blocks_of_mass[2 + k] = blocks_of_mass[2 + k] + (mass * rate[:, None, None]).ravel()
        pseudo = sp.csr_matrix((np.concatenate(blocks_of_mass),
                                (np.concatenate([mrows + begin for begin in begins]),
                                 np.concatenate([mcols + begin for begin in begins]))), (size, size))
        J = constrained((J + pseudo).tocsr(), held)
        rhs = -R
        rhs[held] = 0.0
        x = problem.advanced(x, factor_solve(J, rhs, free))
    return x, history


def solve_rans_spalart_allmaras_2d(mesh, *, mass_density, dynamic_viscosity, wall_tags, prescribed_velocity=None,
                                   prescribed_spalart_allmaras_working_variable=None, body_force_density=None, spalart_allmaras_source=None,
                                   wall_distance=None, initial_velocity=None, initial_spalart_allmaras_working_variable=None,
                                   characteristic_velocity=None, max_steps=_MAX_STEPS):
    """Steady 2D RANS with the Spalart–Allmaras model; returns a :class:`RansSpalartAllmarasResult`.

    Experimental: the turbulent flat plate converges on its validation meshes, but its skin friction is not yet
    grid-converged within the registered 2 % and no separated flow has been validated; use for verification and
    method development only.

    mesh: a galerkin.mesh.Mesh in metres (straight-sided triangles). mass_density (kg/m^3) and dynamic_viscosity
    (Pa s): constant scalars > 0. wall_tags: boundary_edges tags (a tag or a sequence) with no-slip, nt = 0, from
    which the wall distance is measured. prescribed_velocity {tag: (u, v)}: a constant 2-vector, a callable
    (x, y) -> (..., 2), or a pair whose None component is free (a symmetry or slip line). prescribed_spalart_allmaras_working_variable
    {tag: value or callable} (m^2/s, >= 0), for example 3 nu at an inflow. Other boundaries are natural: the
    do-nothing traction and zero nt flux. body_force_density (N/m^3; constant or callable) and spalart_allmaras_source (m^2/s^2;
    callable) are for verification. wall_distance: an optional callable (x, y) -> d replacing the computed distance
    (verification; wall_tags may then be empty). initial_velocity and initial_spalart_allmaras_working_variable: constants or callables
    (default: the Stokes flow with the boundary velocities, and the largest prescribed nt). characteristic_velocity U_ref (m/s) gives the skin-friction
    coefficient. Raises RansConvergenceError when the normalized residual does not reach 1e-8 in ``max_steps``.
    """
    warnings.warn(EXPERIMENTAL_NOTE, RansExperimentalWarning, stacklevel=2)
    refuse_text("mass_density", mass_density)
    refuse_text("dynamic_viscosity", dynamic_viscosity)
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    if characteristic_velocity is not None:
        characteristic_velocity = _positive(characteristic_velocity, "characteristic_velocity")
    refuse_tagged_text("prescribed_velocity", prescribed_velocity)
    refuse_tagged_text("prescribed_spalart_allmaras_working_variable", prescribed_spalart_allmaras_working_variable)
    if isinstance(wall_tags, str):
        wall_tags = (wall_tags,)
    wall_tags = tuple(wall_tags)
    if not wall_tags and wall_distance is None:
        raise ValueError("wall_tags must name at least one boundary_edges tag (or give a wall_distance callable)")
    problem = _Problem(mesh, rho, mu, prescribed_velocity, prescribed_spalart_allmaras_working_variable, wall_tags, wall_distance,
                       body_force_density, spalart_allmaras_source)
    if len(problem.held_nt_values) and np.any(problem.held_nt_values < 0):
        raise ValueError("prescribed_spalart_allmaras_working_variable must be >= 0")
    for tag, inflow in problem.inflow_without_nt(prescribed_spalart_allmaras_working_variable).items():
        warnings.warn(f"the velocity enters through {tag!r} ({inflow:.3g} m^2/s per metre of depth) but "
                      "prescribed_spalart_allmaras_working_variable gives it no value: nt has a natural (zero-flux) "
                      "condition there, the inflow brings no turbulence and the flow can stay laminar (on the flat "
                      "plate M1 c_f(0.97) is then the laminar 3.1e-4, 9 times too small); give the free-stream value, "
                      "for example 3 nu",
                      RansInflowWarning, stacklevel=2)
    if problem.gauge:
        problem.refuse_net_flux()
    n1, n2 = problem.n1, problem.n2
    base = 3 * n2 + n1
    size = base + (1 if problem.gauge else 0)
    x = np.zeros(size)
    if initial_velocity is not None:
        v0 = _field_values(initial_velocity, problem.coords[:, 0], problem.coords[:, 1], (2,), "initial_velocity")
        x[:n2], x[n2:2 * n2] = v0[:, 0], v0[:, 1]
    nt0 = float(np.max(problem.held_nt_values)) if len(problem.held_nt_values) else 0.0
    x[2 * n2 + n1:base] = (_field_values(initial_spalart_allmaras_working_variable, problem.coords[:, 0], problem.coords[:, 1], (),
                                         "initial_spalart_allmaras_working_variable") if initial_spalart_allmaras_working_variable is not None else nt0)
    held = np.concatenate([problem.held_u[0], problem.held_u[1] + n2, problem.held_nt + 2 * n2 + n1])
    x[held] = np.concatenate([*problem.held_u_values, problem.held_nt_values])
    x, history = _march(problem, x, held, label="RANS-SA", max_steps=max_steps, stokes_start=initial_velocity is None)
    u = x[:2 * n2]
    velocity = np.stack([u[:n2], u[n2:]], axis=1)
    pressure = x[2 * n2:2 * n2 + n1]
    nt = x[2 * n2 + n1:base]
    chi = nt / problem.nu
    fv1 = np.where(nt >= 0, chi ** 3 / (chi ** 3 + CV1 ** 3), 0.0)
    pts, shear, cf = _wall_shear(problem, u, wall_tags, rho, characteristic_velocity)
    y_plus = _wall_y_plus(problem, shear, wall_tags)
    largest = max((float(np.max(v)) for v in y_plus.values() if len(v)), default=0.0)
    if largest > WALL_Y_PLUS_LIMIT:
        warnings.warn(f"the first wall vertex lies at y+ up to {largest:.3g}, above {WALL_Y_PLUS_LIMIT:g}: the wall is "
                      "resolved, not modelled, and the wall shear loses accuracy (on the flat plate c_f is 6.5 % high "
                      "at y+ 21); refine the mesh at the wall (wall_y_plus gives y+ per wall edge)",
                      RansResolutionWarning, stacklevel=2)
    return RansSpalartAllmarasResult(
        mesh=mesh, edges=readonly_copy(problem.space.edges), velocity=readonly_copy(velocity),
        pressure=readonly_copy(pressure), spalart_allmaras_working_variable=readonly_copy(nt),
        eddy_viscosity=readonly_copy(rho * nt * fv1), wall_distance=readonly_copy(problem.dofs_distance),
        wall_points=MappingProxyType(pts), wall_shear_stress=MappingProxyType(shear),
        skin_friction_coefficient=MappingProxyType(cf), wall_y_plus=MappingProxyType(y_plus),
        residual_history=tuple(history),
        iteration_count=len(history) - 1)
