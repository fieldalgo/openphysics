# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the RANS solvers ``galerkin.rans`` and ``galerkin.rans_sst`` share: the discrete Spalart-Allmaras problem with its
geometry, conditions, stabilization and penalty, on which the k-omega problem builds; the pseudo-transient Newton iteration;
and the wall's shear and y+. The equations and the methods are described in ``galerkin.rans``."""
import copy
from collections.abc import Mapping
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from ._public import refuse_text
from ._saddle_point import Elimination, balanced
from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh

CB1, SIGMA, CB2, KAPPA = 0.1355, 2.0 / 3.0, 0.622, 0.41
CW2, CW3, CV1, CV2, CV3, CT3, CN1 = 0.3, 2.0, 7.1, 0.7, 0.9, 1.2, 16.0
CW1 = CB1 / KAPPA ** 2 + (1.0 + CB2) / SIGMA
#: the model constants (read only)
CONSTANTS = MappingProxyType({"c_b1": CB1, "sigma": SIGMA, "c_b2": CB2, "kappa": KAPPA, "c_w1": CW1, "c_w2": CW2,
                              "c_w3": CW3, "c_v1": CV1, "c_v2": CV2, "c_v3": CV3, "c_t3": CT3, "c_n1": CN1})

TOLERANCE = 1e-8
MAX_STEPS = 400
CFL_START = 1.0
CFL_MAX = 1e12
CFL_FLOOR = 1e-3
CFL_GROWTH = 5.0               # at most this factor per step (switched evolution relaxation)
REJECT = 10.0                  # a step that raises the residual by more than this is undone
# the stall rule of the Spalart-Allmaras solve (registered 2027-01-01 with its amendment): when the controlling
# residual rose on STALL_STEPS accepted steps in a row with the stopping residual at or below STALL_RESIDUAL, switched
# evolution relaxation has lowered the CFL on every one of them while the iterate still moves; the CFL is then raised
# to the largest CFL of an accepted step, at least CFL_STALL, and kept at least there until a step is undone; at most
# STALL_ACTS times in one solve (the flat plate at nu = 5e-8 on its finest mesh: the CFL fell 85 -> 5.9 over 33 steps
# and the residual rose from 5.4e-4; held at 1e2 or 1e4 it converged in 29 and 7 steps)
STALL_STEPS = 3
STALL_RESIDUAL = 1e-2
CFL_STALL = 1e3
STALL_ACTS = 3
COMPLEX_STEP = 1e-30                       # the complex step
JACOBIAN_ELEMENTS = 256            # elements per pass of the Jacobian: their arrays stay in the processor's cache
PIVOT = 1e-3                   # diagonal pivots down to this share of their column in the nested-dissection factor:
#                                 0.01 cost two digits on the flat plate, 0.1 twice the fill
TANGENTIAL_PART = 1e-3            # a free component c with |n_c| up to this is tangential (the edge does not fix p)
NORMAL_PART = 0.25                # from this |n_c| on, the free component's normal stress fixes the pressure;
                                   # between the two the edge is refused. Measured 2026-12-23 (post hoc): a channel
                                   # turned by up to 1e-3 with a (None, 0.0) symmetry line keeps Poiseuille's shear to
                                   # 2e-3 with the gauge; a (None, 0.0) outlet fixes p for |n_x| 0.27 to 1 and does not
                                   # converge for |n_x| 0.07, 0.01 and 0.002
CIP_GAMMA = 1.0                    # the edge-gradient-jump coefficient gamma (amendment 2)


class RansConvergenceError(RuntimeError):
    """The pseudo-transient iteration did not converge; ``history`` holds the normalized residual of every step."""

    def __init__(self, message, history):
        super().__init__(message)
        self.history = tuple(float(r) for r in history)


def locate(mesh, pts, chunk=256):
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


def wall_segments(mesh, wall_tags):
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


def distance_to_segments(points, segs, chunk=2048):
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


def field_values(value, x, y, shape, name):
    raw = value(x, y) if callable(value) else value
    if isinstance(raw, str):
        refuse_text(name, raw)
    arr = np.asarray(raw, dtype=float)
    out = np.broadcast_to(arr, x.shape + shape).astype(float)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


class RansProblem:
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
            dq = field_values(wall_distance_fn, self.points[..., 0], self.points[..., 1], (), "wall_distance")
            dd = field_values(wall_distance_fn, self.coords[:, 0], self.coords[:, 1], (), "wall_distance")
            if np.any(dq <= 0) or np.any(dd < 0):
                raise ValueError("wall_distance must be > 0 inside the domain and >= 0 on it")
        else:
            segs = wall_segments(mesh, self.wall_tags)
            dq = distance_to_segments(self.points.reshape(-1, 2), segs).reshape(self.points.shape[:2])
            dd = distance_to_segments(self.coords, segs)
        self.dq, self.dofs_distance = dq, dd
        # boundary conditions
        self._dirichlet(prescribed_velocity, prescribed_sa)
        self.force = (None if force is None else
                      field_values(force, self.points[..., 0], self.points[..., 1], (2,), "body_force_density"))
        self.source = (None if source is None else
                       field_values(source, self.points[..., 0], self.points[..., 1], (), "spalart_allmaras_source"))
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
        weight = self._cip_weight(np.matmul(self.cip_basis_a, Le[:, 12:18, None])[..., 0])
        flux = weight[..., None] * self._cip_jump(Le)                       # (E, 3, 3): point, field
        flux[..., :2] *= self.rho                                           # momentum rows: rho nu_eff = mu_eff
        rows = [np.matmul(np.swapaxes(dA, 1, 2), flux), -np.matmul(np.swapaxes(dB, 1, 2), flux)]     # (E, 6, 3)
        return np.concatenate([np.swapaxes(r, 1, 2).reshape(len(Le), 18) for r in rows], axis=1)

    def _cip_weight(self, nta):
        """(E, 3) gamma |e| h_perp w_q nu_eff at the Gauss points, from nt there."""
        with np.errstate(all="ignore"):
            chi = nta / self.nu
            fv1 = np.where(np.real(nta) >= 0, chi ** 3 / (chi ** 3 + CV1 ** 3), 0.0)
        nu_eff = self.nu + np.where(np.real(nta) >= 0, nta, 0.0) * fv1
        return (CIP_GAMMA * self.cip_length * self.cip_height)[:, None] * self.cip_weights[None, :] * nu_eff

    def _cip_jump(self, Le):
        """(E, 3, 3) the jump of the normal derivative at the Gauss points, of u, v and nt."""
        fields = np.swapaxes(Le.reshape(len(Le), 2, 3, 6), 2, 3)            # (E, side, 6, field)
        return np.matmul(self.cip_dn[0], fields[:, 0]) - np.matmul(self.cip_dn[1], fields[:, 1])

    def cip_jacobian(self, Le):
        """(E, 36, 36) the derivative of ``cip_residual``, which is linear in Le but for nu_eff, a function of nt on side A
        alone: the matrix at the present weight and, from one complex step of the weight, the columns of that nt."""
        nta = np.matmul(self.cip_basis_a, Le[:, 12:18, None])[..., 0]
        weight, slope = self._cip_weight(nta), self._cip_weight(nta + 1j * COMPLEX_STEP).imag / COMPLEX_STEP
        both = np.concatenate([self.cip_dn[0], -self.cip_dn[1]], axis=2)    # (E, 3, 12): the jump's row on both sides
        frozen = np.matmul(np.swapaxes(weight[..., None] * both, 1, 2), both)
        moved = np.matmul(np.swapaxes(self._cip_jump(Le)[:, :, None, :] * (slope[..., None] * both)[..., None], 1, 2)
                          .transpose(0, 3, 1, 2), self.cip_basis_a[:, None])                          # (E, field, 12, 6)
        J = np.zeros((len(Le), 36, 36))
        for f in range(3):
            scale = self.rho if f < 2 else 1.0
            at = np.r_[6 * f:6 * f + 6, 18 + 6 * f:24 + 6 * f]
            J[:, at[:, None], at[None, :]] = scale * frozen
            J[:, at, 12:18] += scale * moved[:, f]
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
                              field_values(comp, pts[..., 0], pts[..., 1], (), f"prescribed_velocity[{tag!r}]")
                              for comp in comps], axis=-1)
            else:
                u = field_values(value, pts[..., 0], pts[..., 1], (2,), f"prescribed_velocity[{tag!r}]")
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
                                  field_values(comp, pts[..., 0], pts[..., 1], (), f"prescribed_velocity[{tag!r}]")
                                  for comp in comps], axis=-1)
                else:
                    u = field_values(value, pts[..., 0], pts[..., 1], (2,), f"prescribed_velocity[{tag!r}]")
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
                            if part >= NORMAL_PART:
                                free_normal[k] = True
                            elif part > TANGENTIAL_PART:
                                raise ValueError(
                                    f"prescribed_velocity[{tag!r}] leaves component {'xy'[c]} free on an edge from "
                                    f"{a.tolist()} to {b.tolist()} whose normal has |n_{'xy'[c]}| = {part:.3g}: neither "
                                    f"tangential (up to {TANGENTIAL_PART:g}) nor normal enough (from {NORMAL_PART:g}) "
                                    "to fix the pressure reliably; make the edge parallel to an axis or hold the whole "
                                    "velocity there")
                        continue
                    vals = field_values(comp, x, y, (), f"prescribed_velocity[{tag!r}]")
                    for dof, v in zip(dofs, vals.tolist()):
                        put(held_u[c], dof, v, "prescribed_velocity")
                partial[idx] = True
            else:
                vals = field_values(value, x, y, (2,), f"prescribed_velocity[{tag!r}]")
                for dof, v in zip(dofs, vals.tolist()):
                    put(held_u[0], dof, v[0], "prescribed_velocity")
                    put(held_u[1], dof, v[1], "prescribed_velocity")
                covered[idx] = True
        if prescribed_sa is not None and not isinstance(prescribed_sa, Mapping):
            raise ValueError("prescribed_spalart_allmaras_working_variable must map boundary tags to values (m^2/s)")
        for tag, value in (prescribed_sa or {}).items():
            idx, _e = self.tag_edges(tag, "prescribed_spalart_allmaras_working_variable")
            dofs = sorted({d for k in idx.tolist() for d in self._edge_dofs(k)})
            vals = field_values(value, self.coords[dofs, 0], self.coords[dofs, 1], (), f"prescribed_spalart_allmaras_working_variable[{tag!r}]")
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
        advective = np.sum(np.matmul(w, self.metric) * w, axis=-1)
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
        cells, points = len(L), len(N)
        fields = np.stack([L[:, 0:6], L[:, 6:12], L[:, 15:21]], axis=-1)    # (T, 6, 3): u, v, nt
        pc = L[:, 12:15]
        slopes = np.swapaxes(G, 2, 3).reshape(cells, 2 * points, 6)         # (T, 2 Q, 6): derivative d at point q
        values = np.matmul(N, fields)
        w, nt = values[..., :2], values[..., 2]
        gradients = np.swapaxes(np.matmul(slopes, fields).reshape(cells, points, 2, 3), 2, 3)
        gu, gnt = gradients[:, :, :2], gradients[:, :, 2]                   # [component, derivative]
        second = np.matmul(np.swapaxes(H.reshape(cells, 6, 4), 1, 2), fields)                         # (T, 4, 3)
        hu = np.swapaxes(second[..., :2], 1, 2).reshape(cells, 2, 2, 2)     # (T, component, d1, d2)
        lnt = second[:, 0, 2] + second[:, 3, 2]
        p = pc @ self.P1.T
        gp = np.matmul(pc[:, None], self.lam_grad)[:, 0]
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
        conv = np.sum(w[:, :, None] * gu, axis=-1)
        f = self.force if self.force is not None else 0.0
        strong = (rho_c * conv - mu_eff[..., None] * (lap_u + grad_div)[:, None, :]
                  - np.sum(gmu[:, :, None] * sym, axis=-1) + gp[:, None, :] - f)
        test = w[..., :1] * G[..., 0] + w[..., 1:] * G[..., 1]              # u . grad N_i
        tau_m = self.tau(w, mu_eff / rho) * (0.0 if stokes else 1.0)
        diffc = (nu + nt * fn) / SIGMA
        conv_nt = np.sum(w * gnt, axis=-1)
        gg = np.sum(gnt * gnt, axis=-1)
        Q = P - D + (self.source if self.source is not None else 0.0)
        r_sa = conv_nt - diffc * lnt[:, None] - ((fn + nt * dfn) + CB2) / SIGMA * gg - Q
        nu_sa = np.where(np.real(diffc) > nu / SIGMA, diffc, nu / SIGMA)
        tau_s = self.tau(w, nu_sa, rate)
        # the integrals against N_i, against grad N_i and against u . grad N_i, each of all its terms in one product
        plain = np.empty((cells, points, 6 if self.force is not None else 4), dtype=L.dtype)
        plain[..., :2] = (W * rho_c)[..., None] * conv
        plain[..., 2], plain[..., 3] = W * (conv_nt - CB2 / SIGMA * gg), -W * Q
        if self.force is not None:
            plain[..., 4:] = -W[..., None] * self.force
        plain = np.matmul(N.T, plain)
        flux = np.zeros((cells, points, 2, 5), dtype=L.dtype)               # [derivative, term]
        flux[..., :2] = (W * mu_eff)[..., None, None] * sym
        flux[:, :, 0, 2] = flux[:, :, 1, 3] = -W * p
        flux[..., 4] = (W * diffc)[..., None] * gnt
        flux = np.matmul(np.swapaxes(slopes, 1, 2), flux.reshape(cells, 2 * points, 5))
        streamed = np.matmul(np.swapaxes(test, 1, 2),
                             np.concatenate([(W * tau_m)[..., None] * strong, (W * tau_s * r_sa)[..., None]], axis=-1))
        m_terms = [plain[..., :2], flux[..., :2], flux[..., 2:4], streamed[..., :2]]
        if self.force is not None:
            m_terms.append(plain[..., 4:])
        c_terms = [-(W * div) @ self.P1]
        s_terms = [plain[..., 2], plain[..., 3], flux[..., 4], streamed[..., 2]]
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
        """(T, 21, 21) exact element Jacobians by complex-step differentiation, some elements at a time."""
        J = np.empty((L.shape[0], 21, 21))
        for first in range(0, len(L), JACOBIAN_ELEMENTS):
            some = slice(first, first + JACOBIAN_ELEMENTS)
            part, base = self._elements(some), L[some].astype(complex)
            for k in range(21):
                Lc = base.copy()
                Lc[:, k] += 1j * COMPLEX_STEP
                J[some, :, k] = part.residual(Lc, stokes=stokes).imag / COMPLEX_STEP
        return J

    def _elements(self, some):
        """This problem with what ``residual`` reads per element cut to the elements ``some``."""
        part = copy.copy(self)
        for name in ("w", "G", "H", "lam_grad", "dq", "metric", "metric_norm2", "force", "source"):
            value = getattr(self, name)
            setattr(part, name, None if value is None else value[some])
        return part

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


def wall_shear(problem, u, wall_tags, rho, characteristic_velocity):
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
            lam = barycentric(nodes[problem.t[tri]], mid)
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


# The edge-to-edge alternation of the wall shear (registered 2027-01-01). On the level-3 flat plate at nu = 5e-8 the
# shear from the owning triangle's P2 gradient alternated from one wall edge to the next over 93 % of the plate (by
# about +-18 % of its local value; +-33 % with the first cell 0.275 times as high), today's and a held-CFL solve alike,
# with no warning. d_i = |c_i - m_i| / max(|m_i|, FLOOR S), m_i the mean of the two neighbours, S the chain's median
# |c|: a sawtooth of half-amplitude a gives d = 2a / (1 -+ a), so T = 0.05 is a of about 2.5 %. A run of at least
# RUN edges with alternating signs of c_i - m_i and d_i >= T, covering at least LENGTH of its chain, warns.
ALTERNATION_T = 0.05
ALTERNATION_RUN = 5
ALTERNATION_LENGTH = 0.05           # the short real sawtooth right behind a leading edge (0.5-0.9 % of the wall) is
ALTERNATION_FLOOR = 0.5             # not reported; a near-zero stretch around reattachment with 1 % stays quiet
ALTERNATION_TURN = 30.0             # degrees: a wall that turns more is cut there (the two sides are not neighbours)


def wall_chains(mesh, tag):
    """Lists of positions in mesh.boundary_edges[tag], each in order along a stretch of wall that turns by at most
    ALTERNATION_TURN degrees between neighbouring edges. A closed wall is one open chain from an arbitrary edge."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2).tolist()
    at = {}
    for i, (a, b) in enumerate(edges):
        at.setdefault(a, []).append(i)
        at.setdefault(b, []).append(i)
    cos_turn = np.cos(np.radians(ALTERNATION_TURN))
    seen = set()

    def walk(i, v):
        """The edges after edge i beyond its vertex v, in order, while the wall turns by at most ALTERNATION_TURN."""
        a, b = edges[i]
        d = nodes[v] - nodes[b if v == a else a]
        out = []
        while True:
            nxt = [j for j in at[v] if j not in seen]
            if not nxt:
                return out
            a, b = edges[nxt[0]]
            far = b if a == v else a
            dn = nodes[far] - nodes[v]
            if float(d @ dn) < cos_turn * np.linalg.norm(d) * np.linalg.norm(dn):
                return out
            seen.add(nxt[0])
            out.append(nxt[0])
            v, d = far, dn

    chains = []
    for first in range(len(edges)):
        if first in seen:
            continue
        seen.add(first)
        a, b = edges[first]
        chains.append(walk(first, a)[::-1] + [first] + walk(first, b))
    return chains


def alternation(values, lengths):
    """(first, last, d) of the run, among all runs of interior positions of one chain's values where c_i - m_i
    alternates in sign with d_i >= ALTERNATION_T, that is longest along the wall, counting only runs of at least
    ALTERNATION_RUN edges covering at least ALTERNATION_LENGTH of the chain's length; None if there is none or if the
    chain carries no shear (S = 0)."""
    c = np.asarray(values, dtype=float)
    lengths = np.asarray(lengths, dtype=float)
    S = float(np.median(np.abs(c))) if len(c) else 0.0
    if len(c) < ALTERNATION_RUN + 2 or S == 0.0:
        return None
    m = 0.5 * (c[:-2] + c[2:])
    s = c[1:-1] - m
    d = np.abs(s) / np.maximum(np.abs(m), ALTERNATION_FLOOR * S)
    runs, start = [], None
    for i in range(len(s)):
        if d[i] >= ALTERNATION_T and start is not None and np.sign(s[i]) == -np.sign(s[i - 1]):
            continue
        if start is not None:
            runs.append((start, i - 1))
        start = i if d[i] >= ALTERNATION_T else None
    if start is not None:
        runs.append((start, len(s) - 1))
    total, best, best_length = float(np.sum(lengths)), None, 0.0
    for a, b in runs:
        along = float(np.sum(lengths[a + 1:b + 2]))
        if b - a + 1 >= ALTERNATION_RUN and along >= ALTERNATION_LENGTH * total and along > best_length:
            best, best_length = (a, b), along
    if best is None:
        return None
    return best[0] + 1, best[1] + 1, d[best[0]:best[1] + 1]


def chain_senses(mesh, tag, chain):
    """+1 or -1 per edge of a chain (positions in mesh.boundary_edges[tag]): whether the chain walks it as listed."""
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    a, b = edges[chain[0]]
    if len(chain) > 1 and a in edges[chain[1]]:
        v = b
    else:
        v = a
    senses = []
    for k in chain:
        a, b = edges[k]
        senses.append(1.0 if a == v else -1.0)
        v = b if a == v else a
    return np.asarray(senses)


def alternating_wall_shear(mesh, points, shear, wall_tags):
    """The texts of the warnings for the walls whose shear alternates from edge to edge (see ALTERNATION_T). The shear
    is signed along each edge as listed; it is read along the chain's direction, so a listing that changes direction
    along the wall is not taken for an alternation."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    texts = []
    for tag in wall_tags:
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        lengths = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
        for chain in wall_chains(mesh, tag):
            values = np.asarray(shear[tag], dtype=float)[chain] * chain_senses(mesh, tag, chain)
            found = alternation(values, lengths[chain])
            if found is None:
                continue
            first, last, d = found
            a, b = np.asarray(points[tag])[chain[first]], np.asarray(points[tag])[chain[last]]
            share = 100 * float(np.sum(lengths[chain][first:last + 1]) / np.sum(lengths[chain]))
            texts.append(
                f"the wall shear on {tag!r} alternates from one wall edge to the next over {last - first + 1} edges between "
                f"({a[0]:.4g}, {a[1]:.4g}) and ({b[0]:.4g}, {b[1]:.4g}) m ({share:.2g} % of that wall), by up to "
                f"{50 * float(d.max()):.2g} % (median {50 * float(np.median(d)):.2g} %) of its local value (of half the "
                "wall's median where the shear is smaller than that, such as near separation): the value of a single edge "
                "there (wall_shear_stress, skin_friction_coefficient) is not usable, nor is a mean over neighbouring edges "
                "(on the flat plate at nu = 5e-8 the 1-2-1 mean was 4 to 18 % off a boundary-layer reference, and on that "
                "plate the mesh twice as coarse was smooth); solve on a second mesh and compare before using the wall shear")
    return texts


def wall_y_plus(problem, shear, wall_tags):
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


def barycentric(p, x):
    d1, d2 = p[1] - p[0], p[2] - p[0]
    det = d1[0] * d2[1] - d1[1] * d2[0]
    r = x - p[0]
    l1 = (r[0] * d2[1] - r[1] * d2[0]) / det
    l2 = (d1[0] * r[1] - d1[1] * r[0]) / det
    return np.array([1 - l1 - l2, l1, l2])


def positive_scalar(value, name):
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


class StepControl:
    """The pseudo time step's CFL number of ``march``, without a mesh: ``accepted(step, res, control)`` after an
    accepted step (the residual did not rise more than ``reject`` times), ``rejected()`` after an undone one.

    Switched evolution relaxation multiplies the CFL by growth * previous / control (between 0.1 and CFL_GROWTH, at most
    CFL_MAX); an undone step divides it by 10 (at least CFL_FLOOR). With ``stall`` the stall rule acts as STALL_STEPS
    to STALL_ACTS say: the rise count is set to 0 by an act, by an undone step and by an accepted step that does not
    rise (the first accepted step after an undone one is compared with the control saved before it); an act raises
    the CFL to ``floor`` = max(largest CFL of an accepted step, CFL_STALL) and the relaxation does not lower it below
    ``floor`` until a step is undone, which removes it. ``acts`` holds the steps at which the rule acted."""

    def __init__(self, *, growth=1.0, reject=REJECT, stall=False):
        self.growth, self.reject, self.stall = growth, reject, stall
        self.cfl, self.previous = CFL_START, None
        self.rises, self.floor, self.largest, self.acts = 0, 0.0, 0.0, []

    def undoes(self, control):
        """Whether a step whose controlling residual is ``control`` is undone (it is not finite, or it rose more
        than ``reject`` times over the last accepted one)."""
        return not np.isfinite(control) or (self.previous is not None and control > self.reject * self.previous)

    def rejected(self):
        self.cfl = max(self.cfl / 10.0, CFL_FLOOR)
        self.rises, self.floor = 0, 0.0

    def accepted(self, step, res, control):
        used = self.cfl                              # the CFL of the step just accepted
        self.largest = max(self.largest, used)
        if self.previous is not None:
            self.cfl = min(CFL_MAX, self.cfl * min(max(self.growth * self.previous / control, 0.1), CFL_GROWTH))
            if self.stall:
                self.rises = self.rises + 1 if control > self.previous else 0
                if self.rises >= STALL_STEPS and res <= STALL_RESIDUAL and len(self.acts) < STALL_ACTS:
                    self.floor, self.rises = max(self.largest, CFL_STALL), 0
                    self.acts.append(step)
                self.cfl = max(self.cfl, self.floor)
        self.previous = control


def stall_text(steps, R, scale, parts, problem, dofs):
    """What a Spalart-Allmaras solve that reached max_steps says besides its last residual: whether the stall rule
    acted, each block's residual over its largest term with the place of its largest entry, and what to change."""
    names = ["momentum", "continuity"] + [f"transport field {k + 1}" for k in range(max(len(parts) - 2, 0))]
    if len(parts) == 3:
        names[2] = "nt"
    nodes, cells = np.asarray(problem.mesh.nodes, dtype=float), np.asarray(problem.mesh.triangles)
    blocks = []
    for name, part in zip(names, parts):
        rows = np.flatnonzero(part)
        worst = rows[int(np.argmax(np.abs(R[rows])))]
        value = float(abs(R[worst])) / max(float(np.max(scale[part])), np.finfo(float).tiny)
        where = nodes[cells[int(np.argwhere(dofs == worst)[0, 0])]].mean(axis=0)
        blocks.append(f"{name} {value:.2e} at ({where[0]:.4g}, {where[1]:.4g}) m")
    acted = (f"the stall rule acted at steps {', '.join(map(str, steps.acts))}" if steps.acts else
             "the stall rule did not act")
    return (f"; {acted}; last residual by block: {'; '.join(blocks)}; no result is returned: start from the solution "
            "on a coarser mesh (initial_velocity and initial_spalart_allmaras_working_variable), raise max_steps, or "
            "refine the mesh where the largest entry lies")


def march(problem, x, held, *, label, max_steps, stokes_start, growth=1.0, watch_scalars=False, reject=REJECT, advice="",
          dissection=False, stall_rule=False):
    """(unknowns, residual history) of the pseudo-transient Newton iteration from ``x`` (from the Stokes flow of the held
    velocities with ``stokes_start``). The unknowns are u, v (N + E each), p (N), the scalar transport fields of the
    problem (N + E each, starting at 2 (N + E) + N) and, with a gauge, its multiplier; ``held`` are the given ones.
    ``growth`` is the factor of the pseudo time step at an unchanged residual; ``watch_scalars`` lets the scalars' residuals
    control that step too, each over its largest term at the first assembly. A step that raises the controlling residual by more
    than ``reject`` is undone. ``advice`` ends the text of the error. ``dissection`` factors the larger systems by nested
    dissection with diagonal pivots, which is measured for the Spalart-Allmaras equations only. ``stall_rule`` turns on
    StepControl's stall rule (registered for the Spalart-Allmaras equations only)."""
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
        if CIP_GAMMA:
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
    block_sizes = np.bincount(blocks)
    # the elimination order: with a gauge, which couples every pressure, one pressure and the gauge itself go last
    nodes = np.concatenate([np.arange(n2), np.arange(n2), np.arange(n1), *(np.arange(n2) for _start in scalars)])
    kept = np.arange(base)
    if problem.gauge:
        kept = np.delete(kept, 2 * n2)
    elimination = Elimination(problem.coords[nodes[kept]], nodes[kept], blocks[kept] == 2, pivot=PIVOT, kept=kept,
                              tail=[size - 1, 2 * n2] if problem.gauge else [])

    def solve_scaled(system, b):
        """``system`` x = b of ``factor_solve``: by nested dissection with diagonal pivots and one step of iterative
        refinement for the larger meshes with ``dissection``; with partial pivoting for the others, and when that
        solution leaves more than 1e-10 of a block's terms."""
        if dissection and elimination.pays(system):
            try:
                with np.errstate(all="ignore"):                # a wrong factor may overflow
                    if elimination.order is None:              # the held unknowns' rows are empty, their columns not
                        elimination.order_from((abs(system) + abs(system.T)).tocsc())
                    lu = elimination.factor(splu, system)
                    y = lu.solve(b)
                    y += lu.solve(b - system @ y)
                    if balanced(system, y, b, block_sizes):
                        return y
            except RuntimeError:
                pass
            elimination.failed = True
            y = splu(system).solve(b)
            elimination.pivoted()
            return y
        return splu(system).solve(b)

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
        return c * solve_scaled((sp.diags(1.0 / rowmax) @ S).tocsc(), rhs * r / rowmax)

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
    steps = StepControl(growth=growth, reject=reject, stall=stall_rule)
    saved = None
    for step in range(max_steps + 1):
        R, scale = assemble(x)
        res = normalized(R, scale)
        control = control_norm(R, scale)
        if not np.isfinite(res) or steps.undoes(control):
            if saved is None:
                raise RansConvergenceError(f"the {label} residual is not finite at step {step}{advice}", history + [res])
            history.append(res)
            x = saved.copy()
            steps.rejected()
            R, scale = assemble(x)
            res = normalized(R, scale)
        else:
            history.append(res)
            steps.accepted(step, res, control)
            saved = x.copy()
        if res <= TOLERANCE:
            break
        if step == max_steps:
            raise RansConvergenceError(f"the {label} iteration did not reach {TOLERANCE:g} in {max_steps} steps "
                                       f"(last residual {res:.3e}){stall_text(steps, R, scale, parts, problem, dofs) if stall_rule else ''}"
                                       f"{advice}", history)
        cfl = steps.cfl
        Je = problem.jacobian(x[dofs])
        J = sp.csr_matrix((Je.ravel(), (cell_rows, cell_cols)), (size, size))
        if CIP_GAMMA:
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
