# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 2D incompressible RANS with Menter's k-omega SST model (1994, form "SSTm"), per metre of depth.

Experimental: for verification and method development only (docs/packages/galerkin/rans_sst.md).

Reference: F. R. Menter, AIAA Journal 32(8), 1994, as stated by the NASA Turbulence Modeling Resource. In the form
SSTm the production is P = nu_t S^2 with S^2 = 2 S_ij S_ij, and 2k/3 is left out of the momentum equation, so the
pressure of a flow computed with it is p + (2/3) rho k. nu_t uses the vorticity magnitude Omega; the limiter
min(P, 20 beta* k omega) acts in the k equation only.

The second unknown is g = omega^(-1/2) (s^(1/2)), which is zero at a no-slip wall and linear next to it:
omega -> 6 nu/(beta_1 y^2) is g -> sqrt(beta_1/(6 nu)) y. With D = nu + sigma_omega nu_t the omega equation becomes

    u.grad g = div(D grad g) - 3 D |grad g|^2/g + beta/(2 g) - gamma g^3 S^2/2
               + 2 (1 - F1) sigma_omega2 g^2 grad k.grad g.
"""
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from dataclasses import dataclass
from types import MappingProxyType
from typing import NamedTuple
import warnings

import numpy as np

from . import _p2_geometry as _p2
from . import _rans_common as _common
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh
from .rans import (WALL_Y_PLUS_LIMIT, RansConvergenceError, RansExperimentalWarning, RansInflowWarning,
                   RansResolutionWarning)

__all__ = ["CONSTANTS", "RansConvergenceError", "RansExperimentalWarning", "RansInflowWarning", "RansKOmegaSstResult",
           "RansResolutionWarning", "solve_rans_k_omega_sst_2d"]

BETA_STAR, KAPPA, A1 = 0.09, 0.41, 0.31
SIGMA_K1, SIGMA_K2 = 0.85, 1.0
SIGMA_W1, SIGMA_W2 = 0.5, 0.856
BETA_1, BETA_2 = 0.075, 0.0828
GAMMA_1 = BETA_1 / BETA_STAR - SIGMA_W1 * KAPPA ** 2 / np.sqrt(BETA_STAR)
GAMMA_2 = BETA_2 / BETA_STAR - SIGMA_W2 * KAPPA ** 2 / np.sqrt(BETA_STAR)
PRODUCTION_LIMIT = 20.0
CONSTANTS = MappingProxyType({
    "beta_star": BETA_STAR, "kappa": KAPPA, "a_1": A1, "sigma_k1": SIGMA_K1, "sigma_k2": SIGMA_K2,
    "sigma_omega1": SIGMA_W1, "sigma_omega2": SIGMA_W2, "beta_1": BETA_1, "beta_2": BETA_2,
    "gamma_1": float(GAMMA_1), "gamma_2": float(GAMMA_2), "production_limit": PRODUCTION_LIMIT})

_G_FLOOR = 1e-3                 # the floor of g where the model divides by it, relative to the element's largest |g|
_CFL_FACTOR = 1.5               # the pseudo time step grows by this factor where the momentum residual stays the same
_REJECT = 2.0                   # a step that raises the residual by more than this is undone: at 10 (galerkin.rans) the separated flow behind a
                                # step grew several times in a row and was lost, at 2 and at 3 it converges to the same flow
_ADVICE = (". The iteration depends on its start. Give initial_velocity, initial_turbulent_kinetic_energy and "
           "initial_specific_dissipation_rate from the Spalart-Allmaras flow on the same mesh, as start_from in "
           "docs/packages/galerkin/rans_sst.md#start does. If it started so, refine the mesh at the leading edge and at corners")
_DAMPED_RESIDUAL = 1e-2         # the normalized residual below which the damping of the k equation falls in proportion to it
_PART, _WORKERS = 128, 1        # rows of a Jacobian evaluated together, and threads for them (the result is the same)
_CAPTURING = 1.0                # the coefficient of the discontinuity capturing of k and g across the flow
_LARGEST_RATIO = 3.0            # of g after a step of the iteration to g before it, and its inverse
_SMALLEST_K = 0.01              # a step may take k below 0 by this part of the largest k
_TANH_CAP = 40.0                # tanh is 1 to rounding beyond it, and its slope 4 exp(-80); a slope that underflows would be 0 or
                                # not by the units, and with it an entry of the matrix


class SstTerms(NamedTuple):
    """Point values: eddy_viscosity nu_t (m^2/s), k_production (limited) and k_destruction (m^2/s^3), the blended
    sigma_k, sigma_omega, beta and gamma, the blending functions f1 and f2, g_source (s^(-1/2); every term of the g
    equation without a second derivative, on its right-hand side), and floor_active, true where g was below its
    floor (a negative k is not flagged)."""
    eddy_viscosity: np.ndarray
    k_production: np.ndarray
    k_destruction: np.ndarray
    sigma_k: np.ndarray
    sigma_omega: np.ndarray
    beta: np.ndarray
    gamma: np.ndarray
    f1: np.ndarray
    f2: np.ndarray
    g_source: np.ndarray
    floor_active: np.ndarray


def _larger(a, b):
    return np.where(np.real(a) >= np.real(b), a, b)


def _smaller(a, b):
    return np.where(np.real(a) <= np.real(b), a, b)


def sst_terms(k, g, k_gradient, g_gradient, strain_rate, vorticity, distance, viscosity, g_scale):
    """The SSTm terms at points; real or complex (complex-step safe: branches are taken on real parts).

    k (m^2/s^2) and g (s^(1/2)) of any shape, their gradients with a trailing axis of 2, strain_rate
    S = sqrt(2 S_ij S_ij) and vorticity |Omega| (1/s, >= 0), distance to the wall (m, > 0), viscosity nu (m^2/s), and
    g_scale > 0 (s^(1/2)), the largest |g| of the element that holds the point. Returns :class:`SstTerms`.

    Where the model divides by g it uses max(g, 1e-3 g_scale); a converged flow must not touch that floor
    (``floor_active``). k enters nu_t, the blending and the production as max(k, 0); the destruction
    beta* k omega stays linear in k, which drives a negative k back to zero. Only the third argument of F1, k over the
    cross diffusion, takes |k|: with max(k, 0) it would be 0 for every k <= 0 and F1 would jump between 0 and 1 with
    the sign of the cross diffusion, on which the iteration cycles. The published floor 1e-20 of the cross
    diffusion CD_kw is a number with units; its limit 0 is used, so the terms do not depend on the units.
    """
    floor = _G_FLOOR * g_scale
    active = np.real(g) < np.real(floor)
    gp = np.where(active, floor, g)
    kp = np.where(np.real(k) > 0, k, 0.0)
    omega = 1.0 / gp ** 2
    root_k = np.sqrt(kp)
    turbulent = root_k / (BETA_STAR * omega * distance)
    viscous = 500.0 * viscosity / (distance ** 2 * omega)
    dot = np.sum(k_gradient * g_gradient, axis=-1)
    cross = -4.0 * SIGMA_W2 * dot / gp                                      # 2 sigma_w2 grad k.grad omega / omega
    positive = np.real(cross) > 0
    size = np.where(np.real(k) >= 0, k, -k)                                 # see the docstring
    capped = np.where(positive, 4.0 * SIGMA_W2 * size / (np.where(positive, cross, 1.0) * distance ** 2), np.inf)
    arg1 = _smaller(_smaller(_larger(turbulent, viscous), capped), _TANH_CAP)
    arg2 = _smaller(_larger(2.0 * turbulent, viscous), _TANH_CAP)
    f1, f2 = np.tanh(_smaller(arg1 ** 4, _TANH_CAP)), np.tanh(_smaller(arg2 ** 2, _TANH_CAP))

    def blend(inner, outer):
        return f1 * inner + (1.0 - f1) * outer

    beta, gamma, sigma_omega = blend(BETA_1, BETA_2), blend(GAMMA_1, GAMMA_2), blend(SIGMA_W1, SIGMA_W2)
    nu_t = A1 * kp / _larger(A1 * omega, vorticity * f2)
    production = _smaller(nu_t * strain_rate ** 2, PRODUCTION_LIMIT * BETA_STAR * kp * omega)
    diffusivity = viscosity + sigma_omega * nu_t
    g_source = (0.5 * beta / gp - 3.0 * diffusivity * np.sum(g_gradient * g_gradient, axis=-1) / gp
                - 0.5 * gamma * (gp * gp * gp) * strain_rate ** 2 + 2.0 * (1.0 - f1) * SIGMA_W2 * gp ** 2 * dot)
    return SstTerms(nu_t, production, BETA_STAR * k * omega, blend(SIGMA_K1, SIGMA_K2), sigma_omega, beta, gamma,
                    f1, f2, g_source, active)


# ----------------------------------------------------------------------------- the discrete problem

def _sum_tensors(gradient):
    """(S, |Omega|) of a velocity gradient [component, derivative]; S = sqrt(2 S_ij S_ij), 0 without a complex slope."""
    ux, uy, vx, vy = gradient[..., 0, 0], gradient[..., 0, 1], gradient[..., 1, 0], gradient[..., 1, 1]
    square = 2.0 * (ux ** 2 + vy ** 2) + (uy + vx) ** 2
    omega = vx - uy
    still = np.real(square) <= 0
    return np.where(still, 0.0, np.sqrt(np.where(still, 1.0, square))), np.where(np.real(omega) >= 0, omega, -omega)


def _times(matrix, columns):
    """``matrix`` @ ``columns`` for a real matrix; complex columns as pairs of real ones."""
    if not np.iscomplexobj(columns):
        return matrix @ columns
    pairs = np.ascontiguousarray(columns)
    out = matrix @ pairs.view(float).reshape(*pairs.shape[:-1], 2 * pairs.shape[-1])
    return np.ascontiguousarray(out).view(complex)


def _largest(values):
    """(T, 1) the entry of ``values`` (T, 6) of the largest size, made positive; it keeps its complex part."""
    pick = np.argmax(np.abs(np.real(values)), axis=1)
    top = values[np.arange(len(values)), pick]
    top = np.where(np.real(top) >= 0, top, -top)
    return np.where(np.real(top) > 0, top, np.finfo(float).tiny)[:, None]


class _SstProblem(_common.RansProblem):
    """The geometry and the velocity conditions of the Spalart-Allmaras problem with two scalars, k and g."""

    def __init__(self, mesh, rho, mu, prescribed_velocity, held_k, held_g, wall_tags, wall_distance, force, k_source, g_source):
        super().__init__(mesh, rho, mu, prescribed_velocity, held_k, wall_tags, wall_distance, force, k_source)
        self.held_k, self.held_k_values = self.held_nt, self.held_nt_values
        walls = {tag: 0.0 for tag in self.wall_tags}
        self.held_g, self.held_g_values = self._held_scalar({**walls, **held_g}, first=walls)
        self.g_source = (None if g_source is None else
                         _common.field_values(g_source, self.points[..., 0], self.points[..., 1], (), "g_source"))
        # (Q, Q', 2) in barycentric slopes: the gradient of the P2 projection on a triangle of values at its points
        bary, weights = triangle_symmetric_rule(6)
        N = self.N
        project = np.linalg.solve(np.einsum("q,qi,qj->ij", weights, N, N), (weights[:, None] * N).T)      # (6, Q')
        self._projected = np.stack([np.einsum("qi,ij->qj", d, project) for d in _barycentric_slopes(bary)], axis=-1)
        # the tables as matrices: (T, 2 Q, 6) gradients, (T, 2 Q, Q) gradients of the projection, (T, 3, 6) second derivatives
        self.slopes = np.ascontiguousarray(np.swapaxes(self.G, 2, 3).reshape(len(self.t), -1, 6))
        self.slopes_transposed = np.ascontiguousarray(np.swapaxes(self.slopes, 1, 2))
        self.projected_slopes = np.ascontiguousarray(np.einsum("qpa,tad->tqdp", self._projected, self.lam_grad).reshape(
            len(self.t), -1, len(weights)))
        self.laplacians = np.stack([self.H[:, :, 0, 0], self.H[:, :, 1, 1], self.H[:, :, 0, 1]], axis=1)
        self._positive_scale()
        self._edges()

    def _positive_scale(self):
        """The linear interpolant of the vertices' wall distances in each triangle: at its 6 nodes, at the quadrature points, and its
        gradient. g over it is smooth up to the wall, while ln g varies as ln y in every row of cells near it. A triangle with
        all three vertices on walls takes 1."""
        d = self.dofs_distance
        t = self.t
        largest = d[t].max(axis=1, keepdims=True)
        corner = np.where(d[t] > 1e-9 * largest, d[t], 0.0)                     # a point on a wall may be off by rounding
        corner = np.where(largest > 1e-9 * self.h[:, None], corner, 1.0)
        self.scale_nodes = np.concatenate([corner, *(0.5 * (corner[:, [i]] + corner[:, [j]]) for i, j in _p2.LOCAL_EDGES)], axis=1)
        self.scale_points = corner @ self.P1.T
        self.scale_gradient = np.einsum("ta,tad->td", corner, self.lam_grad)
        self.wall_nodes = self.scale_nodes == 0

    def _log_ratio(self, values, wall=None, scale=None):
        """(size (T, 1), (T, 6)): the largest nodal g/scale of a triangle and ln(g/scale/size) at its nodes, so that a change of units
        does not reach the logarithm. At a wall g/scale has the limit sqrt(beta_1/(6 nu)) in every flow."""
        wall, scale = (self.wall_nodes, self.scale_nodes) if wall is None else (wall, scale)
        limit = np.sqrt(BETA_1 / (6.0 * self.nu))
        ratio = np.where(wall, limit, values / np.where(wall, 1.0, scale))
        size = _largest(ratio)
        ratio = ratio / size
        smallest = 1e-30
        return size, np.log(np.where(np.real(ratio) > smallest, ratio, smallest))

    def positive_g(self, values):
        """(g, grad g) at the quadrature points for the model terms: scale exp(P2 interpolant of ln(g/scale)). It has the nodal
        values of g and its order of accuracy, and is positive wherever they are, which the P2 interpolant of g is not
        where g falls by more than a few times within a triangle, as at a leading edge."""
        size, ratio = self._log_ratio(values)
        g = size * self.scale_points * np.exp(_times(self.N, ratio[..., None])[..., 0])
        slope = _times(self.slopes, ratio[..., None]).reshape(*g.shape, 2) + self.scale_gradient[:, None] / self.scale_points[..., None]
        return g, g[..., None] * slope

    def _held_scalar(self, table, first):
        held, on_wall = {}, set()                                             # at a shared point the wall's 0 holds
        for tag, value in table.items():
            idx, _e = self.tag_edges(tag, "wall_tags" if tag in first else "prescribed_specific_dissipation_rate")
            dofs = sorted({d for k in idx.tolist() for d in self._edge_dofs(k)})
            values = _common.field_values(value, self.coords[dofs, 0], self.coords[dofs, 1], (),
                                         f"prescribed_specific_dissipation_rate[{tag!r}]")
            for dof, v in zip(dofs, values.tolist()):
                if tag in first:
                    on_wall.add(dof)
                if dof in held and dof not in on_wall and abs(held[dof] - v) > 1e-12 * max(abs(v), abs(held[dof])):
                    raise ValueError(f"prescribed_specific_dissipation_rate gives the point {self.coords[dof].tolist()} "
                                     "two values")
                held.setdefault(dof, v)
        return np.array(sorted(held), dtype=int), np.array([held[d] for d in sorted(held)])

    def _edges(self):
        """The full gradients of both triangles' bases at the edge points, their wall distance and the 48 unknowns."""
        gs = np.array([0.5 - np.sqrt(0.15), 0.5, 0.5 + np.sqrt(0.15)])
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        t, cells, n1, n2 = self.t, self.space.cells, self.n1, self.n2
        left, right = self.cip_tri.T
        shared = np.array([[v for v in t[a] if v in t[b]] for a, b in zip(left, right)]).reshape(-1, 2)
        shared.sort(axis=1)
        edge_gradient = []
        for tri in (left, right):
            lam = np.zeros((len(tri), 3, 3))
            at = np.arange(len(tri))[:, None], np.arange(3)[None, :]
            lam[at[0], at[1], np.argmax(t[tri] == shared[:, [0]], axis=1)[:, None]] = 1.0 - gs[None, :]
            lam[at[0], at[1], np.argmax(t[tri] == shared[:, [1]], axis=1)[:, None]] = gs[None, :]
            if tri is left:
                self.edge_bary = lam
            g = self.lam_grad[tri]
            vert = [(4 * lam[:, :, i] - 1)[..., None] * g[:, None, i, :] for i in range(3)]
            edge = [4 * (lam[:, :, j][..., None] * g[:, None, i, :] + lam[:, :, i][..., None] * g[:, None, j, :])
                    for i, j in _p2.LOCAL_EDGES]
            edge_gradient.append(np.stack(vert + edge, axis=2))                       # (E, 3, 6, 2)
        points = nodes[shared[:, 0]][:, None] * (1 - gs)[None, :, None] + nodes[shared[:, 1]][:, None] * gs[None, :, None]
        self.edge_distance = self.distance_at(points)
        self.edge_scale_nodes, self.edge_wall_nodes = self.scale_nodes[left], self.wall_nodes[left]
        self.edge_scale_points = np.einsum("eqv,ev->eq", self.edge_bary, self.edge_scale_nodes[:, :3])
        self.edge_left, self.edge_right = (np.ascontiguousarray(np.swapaxes(table, 2, 3).reshape(len(table), -1, 6))
                                           for table in edge_gradient)
        self.normal_left, self.normal_right = self.cip_dn
        self.normal_left_t, self.normal_right_t = (np.ascontiguousarray(np.swapaxes(table, 1, 2)) for table in self.cip_dn)
        fields = (0, n2, 2 * n2 + n1, 3 * n2 + n1)
        self.cip_dofs = np.concatenate([np.concatenate([cells[tri] + f for f in fields], axis=1)
                                        for tri in (left, right)], axis=1)                 # (E, 48)

    def distance_at(self, points):
        if self.wall_distance_function is not None:
            return _common.field_values(self.wall_distance_function, points[..., 0], points[..., 1], (), "wall_distance")
        segments = _common.wall_segments(self.mesh, self.wall_tags)
        return _common.distance_to_segments(points.reshape(-1, 2), segments).reshape(points.shape[:-1])

    def open_inflow(self, x):
        """(inflow, through) m^2/s: what enters through exterior edges on which k or g is not given, and int |u . n| ds over
        the whole exterior, by Simpson's rule on each edge."""
        nodes, n2 = np.asarray(self.mesh.nodes, dtype=float), self.n2
        dofs = np.array([self._edge_dofs(k) for k in range(len(self.exterior))])
        tangent = nodes[dofs[:, 1]] - nodes[dofs[:, 0]]
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)                         # outward, times the length
        through = np.einsum("kic,kc->ki", np.stack([x[dofs], x[dofs + n2]], axis=-1), normal) * np.array([1.0, 1.0, 4.0]) / 6.0
        given = np.isin(dofs, self.held_k).all(axis=1) & np.isin(dofs, self.held_g).all(axis=1)
        return float(-np.minimum(through[~given], 0.0).sum()), float(np.abs(through).sum())

    def dof_map(self):
        """(T, 27) global unknowns of each element: u (6), v (6), p (3), k (6), g (6)."""
        n1, n2, c = self.n1, self.n2, self.space.cells
        return np.concatenate([c, c + n2, self.t + 2 * n2, c + 2 * n2 + n1, c + 3 * n2 + n1], axis=1)

    def slope(self, values):
        """(T, Q, 2) the gradient of the P2 projection, triangle by triangle, of ``values`` (T, Q)."""
        return _times(self.projected_slopes, values[..., None]).reshape(*values.shape, 2)

    def point_terms(self, L):
        """The fields, their gradients and the model terms at the quadrature points."""
        nodal = np.stack([L[:, 0:6], L[:, 6:12], L[:, 15:21], L[:, 21:27]], axis=-1)              # (T, 6, 4): u, v, k, g
        values = _times(self.N, nodal)
        slopes = _times(self.slopes, nodal).reshape(len(L), -1, 2, 4)                             # (T, Q, derivative, field)
        gu = np.swapaxes(slopes[..., :2], -1, -2)
        S, vorticity = _sum_tensors(gu)
        positive, slope = self.positive_g(L[:, 21:27])
        m = sst_terms(values[..., 2], positive, slopes[..., 2], slope, S, vorticity, self.dq, self.nu, _largest(L[:, 21:27]))
        return nodal, values, gu, slopes[..., 2], slopes[..., 3], positive, m

    def residual(self, L, magnitude=False, stokes=False):
        """Element residuals (T, 27) for local unknowns L (T, 27), as ``_rans_common.RansProblem.residual``. Every term is a source (tested
        with the basis) and a flux (with its gradients) at the quadrature points."""
        rho, mu, nu = self.rho, self.mu, self.nu
        nodal, values, gu, gk, gg, positive, m = self.point_terms(L)
        w = values[..., :2]
        bent = _times(self.laplacians, nodal)                                                     # (T, 3, 4): xx, yy, xy
        p = _times(self.P1, L[:, 12:15, None])[..., 0]
        gp = np.einsum("tad,ta->td", self.lam_grad, L[:, 12:15])
        nu_t = 0 * p if stokes else m.eddy_viscosity
        mu_eff, rho_c = mu + rho * nu_t, 0.0 if stokes else rho
        div = gu[..., 0, 0] + gu[..., 1, 1]
        laplace = np.stack([2 * bent[:, 0, 0] + bent[:, 1, 0] + bent[:, 2, 1], bent[:, 0, 1] + 2 * bent[:, 1, 1] + bent[:, 2, 0]], axis=1)
        sym = gu + np.swapaxes(gu, -1, -2)
        conv = w[..., [0]] * gu[..., 0] + w[..., [1]] * gu[..., 1]
        bend = self.slope(nu_t)
        strong = (rho_c * conv - mu_eff[..., None] * laplace[:, None] - rho * (bend[..., [0]] * sym[..., 0] + bend[..., [1]] * sym[..., 1])
                  + gp[:, None])
        if self.force is not None:
            strong = strong - self.force
        tau = self.tau(w, mu_eff / rho) * (0.0 if stokes else 1.0)
        pressure = np.zeros_like(sym)
        pressure[..., 0, 0] = pressure[..., 1, 1] = -p
        flow = [(rho_c * conv, None), (None, mu_eff[..., None, None] * sym), (None, pressure),
                (None, (tau[..., None] * strong)[..., None] * w[..., None, :])]
        if self.force is not None:
            flow.append((-self.force, None))
        omega = 1.0 / positive ** 2
        speed2 = w[..., 0] ** 2 + w[..., 1] ** 2
        still = np.real(speed2) <= 0
        speed = np.sqrt(np.where(still, 1.0, speed2))
        crosswind = np.stack([np.where(still, 0.0, -w[..., 1] / speed), np.where(still, 0.0, w[..., 0] / speed)], axis=-1)
        scalars = []
        for field, first, gradient, sigma, right, source, rate in (
                (2, 15, gk, m.sigma_k, (m.k_production, -m.k_destruction), self.source, BETA_STAR * omega),
                (3, 21, gg, m.sigma_omega, (m.g_source,), self.g_source, 0.5 * m.beta * omega)):
            if source is not None:
                right = (*right, source)
            D = nu + sigma * nu_t
            bend = self.slope(D)
            convected = w[..., 0] * gradient[..., 0] + w[..., 1] * gradient[..., 1]
            strong_scalar = (convected - D * (bent[:, 0, field] + bent[:, 1, field])[:, None]
                             - (bend[..., 0] * gradient[..., 0] + bend[..., 1] * gradient[..., 1]) - sum(right))
            captured = self.capturing(strong_scalar, _largest(L[:, first:first + 6]), crosswind)
            across = crosswind[..., 0] * gradient[..., 0] + crosswind[..., 1] * gradient[..., 1]
            scalars.append([(convected, None), *((-r, None) for r in right), (None, D[..., None] * gradient),
                            (None, (captured * across)[..., None] * crosswind),
                            (None, (self.tau(w, D, rate) * strong_scalar)[..., None] * w)])
        continuity = -_times(self.P1.T, (self.w * div)[..., None])[..., 0]
        if not magnitude:
            sources = np.concatenate([sum(a for a, _b in flow if a is not None) + 0 * w,
                                      *(sum(a for a, _b in terms if a is not None)[..., None] for terms in scalars)], axis=-1)
            fluxes = np.concatenate([sum(b for _a, b in flow if b is not None),
                                     *(sum(b for _a, b in terms if b is not None)[..., None, :] for terms in scalars)], axis=-2)
            tested = self.tested(sources, fluxes)
            return np.concatenate([tested[..., 0], tested[..., 1], continuity, tested[..., 2], tested[..., 3]], axis=1)
        flow = [self.tested(a, b) for a, b in flow]
        scalars = [[self.tested(None if a is None else a[..., None], None if b is None else b[..., None, :])[..., 0]
                    for a, b in terms] for terms in scalars]
        momentum, am = sum(flow), sum(np.abs(t) for t in flow)
        out = np.concatenate([momentum[..., 0], momentum[..., 1], continuity, *(sum(terms) for terms in scalars)], axis=1)
        # the continuity magnitude as in ``_rans_common.RansProblem.residual``
        size = np.sqrt(np.abs(w[..., 0] ** 2 + w[..., 1] ** 2)) * np.sqrt(np.abs(np.trace(self.metric, axis1=1, axis2=2)))[:, None]
        ac = _times(self.P1.T, (self.w * size)[..., None])[..., 0]
        return out, np.concatenate([am[..., 0], am[..., 1], ac, *(sum(np.abs(t) for t in terms) for terms in scalars)], axis=1)

    def tested(self, source, flux):
        """(T, 6, C): the integrals of ``source`` (T, Q, C) with the basis and of ``flux`` (T, Q, C, 2) with its gradients."""
        out = 0.0
        if source is not None:
            out = _times(self.N.T, self.w[..., None] * source)
        if flux is not None:
            weighted = np.swapaxes(self.w[..., None, None] * flux, -1, -2)                        # (T, Q, 2, C)
            out = out + _times(self.slopes_transposed, weighted.reshape(len(weighted), -1, weighted.shape[-1]))
        return out

    def capturing(self, strong, size, crosswind):
        """(T, Q) the diffusivity C |R| h^2/size of the discontinuity capturing across the flow, for a scalar with the strong
        residual R: h is the triangle's length along ``crosswind`` (1/h^2 = e . G e with the metric G) and ``size`` the
        scalar's largest nodal value. It vanishes with the residual, as h^3 where the solution is smooth. Along the flow
        the streamline stabilization acts."""
        e, G = crosswind, self.metric[:, None]
        across = e[..., 0] ** 2 * G[..., 0, 0] + 2 * e[..., 0] * e[..., 1] * G[..., 0, 1] + e[..., 1] ** 2 * G[..., 1, 1]
        flat = np.real(across) <= 0
        h2 = np.where(flat, 0.0, 1.0 / np.where(flat, 1.0, across))
        return _CAPTURING * np.where(np.real(strong) >= 0, strong, -strong) * h2 / size

    def jacobian(self, L, stokes=False):
        """(T, 27, 27) exact element Jacobians by complex-step differentiation."""
        return _by_parts(self, _CELL_ARRAYS, L, 27, lambda part, values: part.residual(values, stokes=stokes))

    def cip_residual(self, Le):
        """Edge residuals (E, 48) of gamma int_e c D h_perp [d_n phi][d_n psi] for phi = u, v, k, g, as the
        Spalart-Allmaras engine's: D is the field's own diffusivity, at the mean of both sides' gradients, and c = rho
        for u and v."""
        dA, dB = self.normal_left, self.normal_right
        nodal = [np.swapaxes(side.reshape(len(Le), 4, 6), 1, 2) for side in (Le[:, :24], Le[:, 24:])]        # (E, 6, 4)
        mean = 0.5 * (_times(self.edge_left, nodal[0]) + _times(self.edge_right, nodal[1]))
        mean = mean.reshape(len(Le), -1, 2, 4)                                              # (E, 3, derivative, field)
        k = _times(self.cip_basis_a, nodal[0][..., [2]])[..., 0]
        S, vorticity = _sum_tensors(np.swapaxes(mean[..., :2], -1, -2))
        size, ratio = self._log_ratio(nodal[0][..., 3], self.edge_wall_nodes, self.edge_scale_nodes)
        g = size * self.edge_scale_points * np.exp(_times(self.cip_basis_a, ratio[..., None])[..., 0])
        scale = _largest(np.concatenate([nodal[0][..., 3], nodal[1][..., 3]], axis=1))
        m = sst_terms(k, g, mean[..., 2], mean[..., 3], S, vorticity, self.edge_distance, self.nu, scale)
        weight = (_common.CIP_GAMMA * self.cip_length * self.cip_height)[:, None] * self.cip_weights[None, :]
        flow = self.rho * (self.nu + m.eddy_viscosity)
        diffusivities = np.stack([flow, flow, self.nu + m.sigma_k * m.eddy_viscosity, self.nu + m.sigma_omega * m.eddy_viscosity], axis=-1)
        pull = weight[..., None] * diffusivities * (_times(dA, nodal[0]) - _times(dB, nodal[1]))
        parts = [np.swapaxes(_times(table, pull), 1, 2).reshape(len(Le), 24) for table in (self.normal_left_t, self.normal_right_t)]
        return np.concatenate([parts[0], -parts[1]], axis=1)

    def cip_jacobian(self, Le):
        """(E, 48, 48) of ``cip_residual``."""
        return _by_parts(self, _EDGE_ARRAYS, Le, 48, lambda part, values: part.cip_residual(values))

    def damping(self, x, residual):
        """While the state is far from the solution, the k equation gets the rate P/k of its production as an additional pseudo-time
        term: a step longer than 1/(P/k) would otherwise multiply k by a negative number where it still grows. It fades with the
        residual, so that the last steps are Newton's."""
        L = x[self.dof_map()]
        _nodal, values, _gu, _gk, _gg, positive, m = self.point_terms(L)
        k = values[..., 2]
        limit = PRODUCTION_LIMIT * BETA_STAR / positive ** 2
        rate = np.where(k > 0, m.k_production / np.where(k > 0, k, 1.0), 0.0)
        return {0: min(1.0, residual / _DAMPED_RESIDUAL) * np.minimum(rate, limit).max(axis=1)}

    def advanced(self, x, change):
        """A step changes no nodal g by more than a factor of 3, and k by no more than it and the largest k: a state far from
        the solution must not leave the range where the model means anything. Near the solution neither bound is met."""
        n1, n2 = self.n1, self.n2
        out = x + change
        k, g = slice(2 * n2 + n1, 3 * n2 + n1), slice(3 * n2 + n1, 4 * n2 + n1)
        out[g] = np.clip(out[g], x[g] / _LARGEST_RATIO, x[g] * _LARGEST_RATIO)
        top = np.max(x[k])
        out[k] = np.clip(out[k], np.minimum(x[k], 0.0) - _SMALLEST_K * top, np.maximum(x[k], 0.0) * _LARGEST_RATIO + top)
        return out

    def local_dt(self, x, cfl):
        """Pseudo time step per element (T,): cfl over the sum of the local rates, with beta* omega for the turbulence."""
        L = x[self.dof_map()]
        _nodal, values, gu, _gk, _gg, positive, m = self.point_terms(L)
        w = values[..., :2]
        speed = np.sqrt(np.einsum("tqc,tqc->tq", w, w)).max(axis=1)
        shear = np.sqrt(np.einsum("tqcd,tqcd->tq", gu, gu)).max(axis=1)
        turbulent = (BETA_STAR / positive ** 2).min(axis=1)
        rate = speed / self.h + (self.nu + m.eddy_viscosity).max(axis=1) / self.h_min ** 2 + shear + turbulent
        return cfl / (rate + np.finfo(float).tiny)


#: the arrays of the problem with a row for every triangle, and those with a row for every interior edge
_CELL_ARRAYS = ("slopes", "slopes_transposed", "projected_slopes", "laplacians", "w", "lam_grad", "metric", "metric_norm2", "dq", "scale_nodes", "scale_points", "scale_gradient",
                "wall_nodes", "force", "source", "g_source")
_EDGE_ARRAYS = ("edge_left", "edge_right", "normal_left", "normal_right", "normal_left_t",
                "normal_right_t", "cip_basis_a", "cip_length", "cip_height", "edge_distance",
                "edge_scale_points", "edge_scale_nodes", "edge_wall_nodes")


def _by_parts(problem, names, values, width, residual):
    """(M, width, width): the complex-step derivatives of ``residual`` in all ``width`` unknowns of every row, a few rows at a time
    so that the arrays stay in the processor's cache."""
    out = np.empty((len(values), width, width))

    def fill(begin):
        rows = slice(begin, begin + _PART)
        part = copy(problem)
        for name in names:
            array = getattr(problem, name)
            if array is not None:
                setattr(part, name, array[rows])
        base = values[rows].astype(complex)
        for j in range(width):
            step = base.copy()
            step[:, j] += 1j * _common.COMPLEX_STEP
            out[rows, :, j] = residual(part, step).imag / _common.COMPLEX_STEP
    begins = range(0, len(values), _PART)
    if _WORKERS > 1:
        with ThreadPoolExecutor(_WORKERS) as pool:
            list(pool.map(fill, begins))
    else:
        for begin in begins:
            fill(begin)
    return out


def _barycentric_slopes(bary):
    """Three (Q, 6): the derivatives of the P2 basis along each barycentric coordinate."""
    out = np.zeros((3, len(bary), 6))
    for i in range(3):
        out[i, :, i] = 4 * bary[:, i] - 1
    for e, (i, j) in enumerate(_p2.LOCAL_EDGES):
        out[i, :, 3 + e] += 4 * bary[:, j]
        out[j, :, 3 + e] += 4 * bary[:, i]
    return out


# ----------------------------------------------------------------------------- the solver

#: the share of the flow through the boundary that may enter without given k and omega before the solve warns
OPEN_INFLOW_LIMIT = 1e-3
EXPERIMENTAL_NOTE = ("galerkin.rans_sst is experimental: use it for verification and method development, not for engineering "
                     "results (docs/packages/galerkin/rans_sst.md#validation)")


@dataclass(frozen=True, eq=False)
class RansKOmegaSstResult(ResultSurface):
    """A steady RANS flow with the k-omega SST model (SSTm), per metre of depth.

    At the P2 degrees of freedom (the nodes, then the midpoints of ``edges``): velocity (N + E, 2) m/s,
    turbulent_kinetic_energy k m^2/s^2, inverse_root_dissipation_rate g = omega^(-1/2) s^(1/2) (the solved unknown, 0 on a
    wall), specific_dissipation_rate omega 1/s (infinite on a wall), eddy_viscosity Pa s (the area mean of the adjacent
    triangles' projections) and wall_distance m. **pressure (N,) Pa is p + (2/3) rho k**: the SSTm form leaves 2k/3 out of
    the momentum equation. The wall quantities, residual_history and iteration_count are those of
    ``galerkin.rans.RansSpalartAllmarasResult``. minimum_k_ratio is the smallest over the largest k and minimum_g_ratio the
    smallest g over the largest of its triangle, both at the quadrature points; floor_active_points counts the points where
    the floor of g was in use, which must be none.
    """
    mesh: Mesh
    edges: np.ndarray
    velocity: np.ndarray
    pressure: np.ndarray
    turbulent_kinetic_energy: np.ndarray
    inverse_root_dissipation_rate: np.ndarray
    specific_dissipation_rate: np.ndarray
    eddy_viscosity: np.ndarray
    wall_distance: np.ndarray
    wall_points: dict
    wall_shear_stress: dict
    skin_friction_coefficient: dict
    wall_y_plus: dict
    minimum_k_ratio: float
    minimum_g_ratio: float
    floor_active_points: int
    residual_history: tuple
    iteration_count: int

    BASIS = "planar"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "turbulent_kinetic_energy": "m^2/s^2", "inverse_root_dissipation_rate": "s^(1/2)",
        "specific_dissipation_rate": "1/s", "eddy_viscosity": "Pa s", "wall_distance": "m", "wall_points": "m",
        "wall_shear_stress": "Pa", "skin_friction_coefficient": "1", "wall_y_plus": "1", "minimum_k_ratio": "1",
        "minimum_g_ratio": "1", "floor_active_points": "1", "iteration_count": "1"})

    def evaluate(self, points):
        """{"velocity": (M, 2), "pressure": (M,), "turbulent_kinetic_energy": (M,), "inverse_root_dissipation_rate": (M,)}
        at points (M, 2) in the mesh; a point outside every triangle raises ValueError."""
        tri, bary = _common.locate(self.mesh, np.asarray(points, dtype=float).reshape(-1, 2))
        cells, basis = _p2.space(self.mesh).cells[tri], _p2.basis(bary)
        return {"velocity": np.einsum("mi,mic->mc", basis, self.velocity[cells]),
                "pressure": np.einsum("mi,mi->m", bary, self.pressure[np.asarray(self.mesh.triangles)[tri]]),
                **{name: np.einsum("mi,mi->m", basis, getattr(self, name)[cells])
                   for name in ("turbulent_kinetic_energy", "inverse_root_dissipation_rate")}}


def _inverse_root(value, name):
    """omega (1/s) as g = omega^(-1/2), with its refusals."""
    def convert(omega):
        omega = np.asarray(omega, dtype=float)
        if not np.all(np.isfinite(omega) & (omega > 0)):
            raise ValueError(f"{name} must be > 0 (1/s)")
        return 1.0 / np.sqrt(omega)                                         # rounded exactly, so that units of powers of 4 are exact
    return (lambda x, y: convert(value(x, y))) if callable(value) else float(convert(value))


def solve_rans_k_omega_sst_2d(mesh, *, mass_density, dynamic_viscosity, wall_tags, prescribed_velocity=None,
                              prescribed_turbulent_kinetic_energy=None, prescribed_specific_dissipation_rate=None,
                              body_force_density=None, wall_distance=None, initial_velocity=None,
                              initial_turbulent_kinetic_energy=None, initial_specific_dissipation_rate=None,
                              characteristic_velocity=None, max_steps=_common.MAX_STEPS):
    """Steady 2D RANS with Menter's k-omega SST model (1994, SSTm); returns a :class:`RansKOmegaSstResult`.

    Experimental: use for verification and method development only. mesh, mass_density, dynamic_viscosity, wall_tags,
    prescribed_velocity, body_force_density, wall_distance, initial_velocity, characteristic_velocity and max_steps are those of
    ``galerkin.rans.solve_rans_spalart_allmaras_2d``. On the walls u = k = 0 and omega is infinite; the solved unknown
    omega^(-1/2) is 0 there, so no wall value depends on the mesh.

    prescribed_turbulent_kinetic_energy {tag: value or callable} (m^2/s^2, >= 0) and prescribed_specific_dissipation_rate
    {tag: value or callable} (1/s, > 0) are both needed on every tag through which the velocity enters. Other boundaries
    are natural. initial_turbulent_kinetic_energy and initial_specific_dissipation_rate (constants or callables) start
    the iteration, by default from the largest prescribed k and the smallest prescribed omega; without prescribed values
    they must be given. Raises RansConvergenceError when the normalized residual does not reach 1e-8 in ``max_steps``.
    """
    warnings.warn(EXPERIMENTAL_NOTE, RansExperimentalWarning, stacklevel=2)
    return _solve(mesh, mass_density, dynamic_viscosity, wall_tags, prescribed_velocity, prescribed_turbulent_kinetic_energy,
                  prescribed_specific_dissipation_rate, body_force_density, wall_distance, initial_velocity,
                  initial_turbulent_kinetic_energy, initial_specific_dissipation_rate, characteristic_velocity, max_steps)


def _solve(mesh, mass_density, dynamic_viscosity, wall_tags, prescribed_velocity, prescribed_k, prescribed_omega, force,
           wall_distance, initial_velocity, initial_k, initial_omega, characteristic_velocity, max_steps, *, k_source=None,
           g_source=None, start=None, stacklevel=3):
    """The solve; ``k_source`` (m^2/s^3) and ``g_source`` (s^(-1/2)) are for manufactured solutions, and ``start`` for a
    result on a coarser mesh to start from."""
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("initial_specific_dissipation_rate", initial_omega)):
        refuse_text(name, value)
    rho, mu = _common.positive_scalar(mass_density, "mass_density"), _common.positive_scalar(dynamic_viscosity, "dynamic_viscosity")
    if characteristic_velocity is not None:
        characteristic_velocity = _common.positive_scalar(characteristic_velocity, "characteristic_velocity")
    tables = {"prescribed_velocity": prescribed_velocity, "prescribed_turbulent_kinetic_energy": prescribed_k,
              "prescribed_specific_dissipation_rate": prescribed_omega}
    for name, table in tables.items():
        refuse_tagged_text(name, table)
        if table is not None and not hasattr(table, "items"):
            raise ValueError(f"{name} must map boundary tags to values")
        for tag in table or {}:
            if tag not in getattr(mesh, "boundary_edges", {tag: None}):
                raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges")
    held_k, held_omega = dict(prescribed_k or {}), dict(prescribed_omega or {})
    wall_tags = (wall_tags,) if isinstance(wall_tags, str) else tuple(wall_tags)
    if not wall_tags and wall_distance is None:
        raise ValueError("wall_tags must name at least one boundary_edges tag (or give a wall_distance callable)")
    for tag in wall_tags:
        if tag in held_k or tag in held_omega:
            raise ValueError(f"{tag!r} is a wall: k is 0 and omega infinite there, give it no other value")
    held_g = {tag: _inverse_root(value, f"prescribed_specific_dissipation_rate[{tag!r}]") if k_source is None else value
              for tag, value in held_omega.items()}
    problem = _SstProblem(mesh, rho, mu, prescribed_velocity, held_k, held_g, wall_tags, wall_distance, force, k_source, g_source)
    if len(problem.held_k_values) and np.any(problem.held_k_values < 0):
        raise ValueError("prescribed_turbulent_kinetic_energy must be >= 0")
    entering = problem.inflow_without_nt({tag: 0 for tag in held_k if tag in held_omega})
    if entering:
        raise ValueError(f"the velocity enters through {sorted(entering)}: give prescribed_turbulent_kinetic_energy and "
                         "prescribed_specific_dissipation_rate there")
    if problem.gauge:
        problem.refuse_net_flux()
    n1, n2 = problem.n1, problem.n2
    base = 4 * n2 + n1
    x = np.zeros(base + (1 if problem.gauge else 0))
    X, Y = problem.coords.T
    k_part, g_part = slice(2 * n2 + n1, 3 * n2 + n1), slice(3 * n2 + n1, base)
    if start is not None:
        old = start.evaluate(problem.coords)
        x[:n2], x[n2:2 * n2] = old["velocity"].T
        x[2 * n2:2 * n2 + n1] = old["pressure"][:n1]
        g = old["inverse_root_dissipation_rate"]                             # its interpolant may fall below 0 between nodes
        least = np.minimum(np.sqrt(BETA_1 / (6.0 * mu / rho)) * problem.dofs_distance, np.max(g)) / 20.0
        x[k_part], x[g_part] = np.maximum(old["turbulent_kinetic_energy"], 0.0), np.maximum(g, least)
    else:
        if initial_velocity is not None:
            v0 = _common.field_values(initial_velocity, X, Y, (2,), "initial_velocity")
            x[:n2], x[n2:2 * n2] = v0[:, 0], v0[:, 1]
        for given, held, part, name in ((initial_k, held_k, k_part, "initial_turbulent_kinetic_energy"),
                                        (initial_omega, held_omega, g_part, "initial_specific_dissipation_rate")):
            if given is None and not held:
                raise ValueError(f"give {name}: no boundary prescribes a value to start from")
        x[k_part] = (float(np.max(problem.held_k_values)) if initial_k is None else
                     _common.field_values(initial_k, X, Y, (), "initial_turbulent_kinetic_energy"))
        x[g_part] = (float(np.max(problem.held_g_values)) if initial_omega is None else
                     _common.field_values(_inverse_root(initial_omega, "initial_specific_dissipation_rate"), X, Y, (),
                                         "initial_specific_dissipation_rate"))
        if initial_omega is None and wall_tags:
            # next to a wall g = sqrt(beta_1/(6 nu)) d whatever the flow
            x[g_part] = np.minimum(x[g_part], np.sqrt(BETA_1 / (6.0 * mu / rho)) * problem.dofs_distance)
        if np.any(x[k_part] < 0):
            raise ValueError("initial_turbulent_kinetic_energy must be >= 0")
    held = np.concatenate([problem.held_u[0], problem.held_u[1] + n2, problem.held_k + 2 * n2 + n1,
                           problem.held_g + 3 * n2 + n1])
    x[held] = np.concatenate([*problem.held_u_values, problem.held_k_values, problem.held_g_values])
    x, history = _common.march(problem, x, held, label="RANS-SST", max_steps=max_steps,
                              stokes_start=initial_velocity is None and start is None, growth=_CFL_FACTOR,
                              watch_scalars=True, reject=_REJECT, advice=_ADVICE)
    return _result(problem, x, history, wall_tags, characteristic_velocity, stacklevel + 1)


def _result(problem, x, history, wall_tags, characteristic_velocity, stacklevel):
    n1, n2, rho = problem.n1, problem.n2, problem.rho
    L = x[problem.dof_map()]
    _nodal, values, _gu, _gk, _gg, _positive, m = problem.point_terms(L)
    k_points, g_points = values[..., 2], values[..., 3]
    k, g = x[2 * n2 + n1:3 * n2 + n1], x[3 * n2 + n1:4 * n2 + n1]
    # the triangles' P2 projections of nu_t at their six nodes, averaged by area
    bary, weights = triangle_symmetric_rule(6)
    N = problem.N
    nodal = m.eddy_viscosity @ np.linalg.solve(np.einsum("q,qi,qj->ij", weights, N, N), (weights[:, None] * N).T).T
    cells, area = problem.space.cells, np.repeat(problem.area[:, None], 6, axis=1)
    nu_t = (np.bincount(cells.ravel(), (area * nodal).ravel(), n2) / np.bincount(cells.ravel(), area.ravel(), n2))
    active = int(np.count_nonzero(m.floor_active))
    if active:
        warnings.warn(f"the converged solution uses the floor of omega^(-1/2) at {active} quadrature points: it is not a "
                      "solution of the model there; refine the mesh", RansResolutionWarning, stacklevel=stacklevel)
    inflow, through = problem.open_inflow(x)
    if inflow > OPEN_INFLOW_LIMIT * through:
        warnings.warn(f"{inflow:.3g} m^2/s per metre of depth, {100 * inflow / through:.2g} % of what crosses the boundary, enters where k and "
                      "omega are not given: the flow carries no value in there and its profile is not determined (a channel strip open "
                      "at both ends was 2 % off in the flow rate); give the inflow velocity, k and omega, or move the boundary to "
                      "where the flow leaves", RansInflowWarning, stacklevel=stacklevel)
    points, shear, cf = _common.wall_shear(problem, x[:2 * n2], wall_tags, rho, characteristic_velocity)
    for text in _common.alternating_wall_shear(problem.mesh, points, shear, wall_tags):
        warnings.warn(text, RansResolutionWarning, stacklevel=stacklevel)
    y_plus = _common.wall_y_plus(problem, shear, wall_tags)
    largest = max((float(np.max(v)) for v in y_plus.values() if len(v)), default=0.0)
    if largest > WALL_Y_PLUS_LIMIT:
        warnings.warn(f"the first wall vertex lies at y+ up to {largest:.3g}, above {WALL_Y_PLUS_LIMIT:g}: the wall is "
                      "resolved, not modelled; refine the mesh at the wall (wall_y_plus gives y+ per wall edge)",
                      RansResolutionWarning, stacklevel=stacklevel)
    with np.errstate(divide="ignore"):
        omega = np.where(g > 0, 1.0 / np.where(g > 0, g, 1.0) ** 2, np.inf)
    peak = float(np.max(k_points))
    return RansKOmegaSstResult(
        mesh=problem.mesh, edges=readonly_copy(problem.space.edges),
        velocity=readonly_copy(np.stack([x[:n2], x[n2:2 * n2]], axis=1)), pressure=readonly_copy(x[2 * n2:2 * n2 + n1]),
        turbulent_kinetic_energy=readonly_copy(k), inverse_root_dissipation_rate=readonly_copy(g),
        specific_dissipation_rate=readonly_copy(omega), eddy_viscosity=readonly_copy(rho * nu_t),
        wall_distance=readonly_copy(problem.dofs_distance), wall_points=MappingProxyType(points),
        wall_shear_stress=MappingProxyType(shear), skin_friction_coefficient=MappingProxyType(cf),
        wall_y_plus=MappingProxyType(y_plus), minimum_k_ratio=float(np.min(k_points)) / peak if peak > 0 else 0.0,
        minimum_g_ratio=float(np.min(g_points / _largest(L[:, 21:27]))), floor_active_points=active,
        residual_history=tuple(history), iteration_count=len(history) - 1)
