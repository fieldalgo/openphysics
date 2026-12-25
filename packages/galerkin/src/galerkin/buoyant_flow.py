# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady laminar buoyant flow: Boussinesq natural convection in fluid regions, conduction in solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0      in the fluid,
    rho_c u . grad T - div(k grad T) = Q                                                      everywhere,

with u = 0 in the solids and on the fluid–solid interface (no slip), and T continuous across it. The velocity
is Taylor–Hood P2 and the pressure P1 on the fluid regions' sub-mesh (``galerkin.conjugate_heat.region_submesh``);
the temperature is P2 on the whole mesh. The heat terms, their SUPG stabilization and the boundary conditions are
``galerkin.conjugate_heat``'s; the flow terms are ``galerkin.navier_stokes``'s. rho, mu and beta are constant per
fluid region, k and rho_c per region (Boussinesq: the density varies only in the buoyancy term).

Temperature-dependent properties: ``dynamic_viscosity`` (fluid regions) and ``thermal_conductivity`` (any region) may
be a temperature law (``galerkin.property_laws.SutherlandLaw`` or ``TemperatureLaw``, or a
``galerkin.thermal.ThermalConductivityModel``) in place of a constant, alone or per region, and ``prandtl_number``
may give the fluid's conductivity as k(T) = mu(T) c_p / Pr with c_p = rho_c / rho. A law is evaluated at every
quadrature point from the P2 temperature, and its derivative enters the Jacobian (the viscous term's dmu/dT and the
conduction's dk/dT), so without SUPG Newton stays quadratic. The density stays constant except in the buoyancy.

The coupled system in (u, p, T) is solved by Newton's method with the full Jacobian (the convection, the
buoyancy's dependence on T and the heat advection's dependence on u), except that the SUPG parameter tau is
evaluated at the current iterate and not differentiated: with ``stabilization="none"`` the Jacobian is exact.
When Newton does not reach the tolerance, gravity is ramped (continuation): g/2^k, ..., g, each step started
from the last. The result keeps the path.

The fluid may fall into parts that share no edge (two air gaps with a pane between them): each part gets its own
Navier–Stokes block in the one Newton system, with its own pressure gauge and its own residual scale; parts that
share only a vertex are refused.

The returned temperature and heat rates are those of ``galerkin.conjugate_heat.solve_conjugate_heat`` called
with the converged velocity (so its heat-rate identities hold as documented there); they agree with the coupled
solution's temperature to the Newton tolerance (``temperature_agreement``). With a temperature law they are those of
the same heat rows with k (and the SUPG strong form) frozen at the converged temperature, solved once more for T.
NumPy and SciPy only. See docs/packages/galerkin/buoyant_flow.md.
"""
import warnings as _python_warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2

from . import _buoyant_flow_common as _common
from ._buoyant_flow_common import (TOLERANCE, NavierStokes, flow_warnings as _warnings, fluid_parts as _fluid_parts,
                                   refuse_two_conditions as _refuse_two_conditions, vector2 as _vector2)
# the shared pieces under the names this module had (the tests of the steady engine replace or reuse them here)
from ._buoyant_flow_common import INTERFACE, Part as _Part, part_mesh as _part_mesh  # noqa: F401
from ._buoyant_flow_field import MagneticForce, field_inputs
from ._buoyant_flow_stop import Settled
from ._mhd_layers import warn_layers
from . import _conjugate_resolution as _resolution
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import STOP_NOISE, STOP_ROUNDING, rounding_stop
from .conjugate_heat import AdvectedRegionsWarning, ConjugateHeatResolutionWarning, ConjugateHeatResult
from .mhd import plane_layers
from ._rounding_floor import FACTOR, at_rounding, floor_excess, floored_ratio, rounding_multiple
from ._conjugate_heat_common import enthalpy_terms, exterior_mask, local_edges, supg_tau, tag_edges
from ._heat_newton import MAX_HALVINGS
from .conjugate_heat import solve_conjugate_heat as _solve_heat   # renamed: the conjugation scan matches the word
from .core.checks import finite_scalar, readonly_copy
from .mesh import Mesh
from .property_laws import as_law, refuse_mismatch

__all__ = ["BuoyantFlowConvergenceError", "BuoyantFlowResult", "solve_buoyant_flow"]

NEWTON_ITERATIONS = 30            # per continuation step
STALL_AFTER, STALL_DROP = 10, 1e-3  # a step stops early when, after 10 iterations, the residual has not fallen 1e3-fold
CONTINUATION_STEPS = 8            # default largest number of gravity steps
#: what a failure advises a Python caller (simcase.buoyant2d replaces it: a document takes other names)
ADVICE = ("; raise continuation_steps or newton_iterations, start from a solution at lower gravity (initial=...), or "
          "the flow may have no steady solution here")


class BuoyantFlowConvergenceError(RuntimeError):
    """Newton with continuation did not reach the tolerance; no result is returned.

    ``fraction`` is the largest fraction of g at which the coupled system converged (0.0 if none), ``residual``
    the normalized residual of the last attempt and ``path`` the steps tried (fraction, iterations, residual,
    converged). ``last`` is the last attempt's last iterate on the fluid sub-mesh, a read-only mapping with
    ``velocity`` (n_f + e_f, 2) m/s, ``velocity_edges``, ``pressure`` (n_f,) Pa and ``temperature`` (N + E,) K, for
    a diagnosis of why it failed (it is not a solution), or None."""

    def __init__(self, message, fraction, residual, path):
        super().__init__(message)
        self.fraction, self.residual, self.path = fraction, residual, tuple(path)
        self.last = None                                 # set by the solver (not a constructor keyword)


@dataclass(frozen=True)
class BuoyantFlowResult(ResultSurface):
    """A steady buoyant flow, per metre of depth. Arrays are read-only.

    fluid_mesh: the fluid regions' sub-mesh (``region_submesh``; its interface tag is ``"interface"``);
    fluid_nodes (n_f,) the index in ``mesh`` of each fluid_mesh node. velocity (n_f + e_f, 2) m/s at the
    fluid_mesh's P2 dofs (its nodes, then the midpoints of ``velocity_edges``); pressure (n_f,) Pa at its nodes
    (the dynamic pressure: the hydrostatic rho g . x at T_ref is not included). fluid_parts: one entry per
    edge-connected part of the fluid, in the order of its first fluid triangle, each a mapping with ``regions`` (its
    fluid region names), ``nodes`` (its fluid_mesh node indices) and ``enclosed`` (the velocity is prescribed on its
    whole boundary: its pressure then has zero mean over the part, a zero of its own). temperature (N + E,) K at the P2 dofs of ``mesh`` (nodes, then
    the midpoints of ``edges``) and ``heat``, the galerkin.conjugate_heat result for the converged velocity, with
    its heat rates per dof and per tag. relative_energy_balance: |heat in - enthalpy out| over the largest term
    (heat in = generated + prescribed-temperature reactions - outward flux - outward convection; the terms include
    the gross enthalpy flow through the boundary and the gross convective heat; Taylor–Hood's discrete divergence makes it nonzero). newton_residuals: the normalized residual after every Newton step of
    the last continuation step; continuation: one entry per step tried, (fraction of g, Newton iterations,
    final residual, converged); continuation_requested: the step limit asked for. rayleigh_number: the estimate
    g beta dT L^3 / (nu alpha) per fluid region (dT the region's temperature range, L its extent along g);
    warnings: strings. dynamic_viscosity {fluid region: (min, max)} Pa s and thermal_conductivity {region: (min, max)}
    W/(m K): the properties over the quadrature points at the solution (a constant gives (value, value)); with a
    temperature law ``heat`` is the heat rows with k (and the SUPG strong form) frozen at the converged temperature,
    solved once more for T, so temperature_agreement is, as with constants, the Newton tolerance's effect and not 0
    (4.4e-15 to 1.8e-10 of the temperature range on the validation cases). stopped_at_rounding: whether the last Newton stopped at the rounding level of its terms (its
    residual in the rows' own scale still above the tolerance, the floored one below it, and stalled) rather than at
    the tolerance itself.
    With a magnetic field ``spanwise_electric_field`` holds E in V/m of each of ``fluid_parts`` and
    ``joule_power_per_depth`` is the W/m that the current makes in the liquid, which is not in the temperature.
    """
    mesh: Mesh
    fluid_mesh: Mesh
    fluid_nodes: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
    fluid_parts: tuple
    pressure: np.ndarray
    temperature: np.ndarray
    edges: np.ndarray
    heat: ConjugateHeatResult
    temperature_agreement: float
    relative_energy_balance: float
    newton_residuals: tuple
    continuation: tuple
    continuation_requested: int
    rayleigh_number: Mapping
    peclet_number: np.ndarray
    warnings: tuple
    stopped_at_rounding: bool
    dynamic_viscosity: Mapping
    thermal_conductivity: Mapping
    spanwise_electric_field: tuple = ()
    joule_power_per_depth: float = 0.0

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1",
                              "dynamic_viscosity": "Pa s", "thermal_conductivity": "W/(m K)",
                              "spanwise_electric_field": "V/m", "joule_power_per_depth": "W/m"})


# -- the coupled system ----------------------------------------------------------------------

class _Coupled(_common.CoupledSystem):
    """The coupled system of galerkin._buoyant_flow_common, its fluid parts from this module's ``_fluid_parts``."""

    variable = False                      # constant properties (temperature laws: _VariableCoupled)

    @staticmethod
    def fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class):
        if flow_class is NavierStokes:
            return _fluid_parts(fluid, rho, mu, prescribed, traction, force)
        return _fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class)

    def advance(self, u, pressure, multiplier, temperature, step):
        """The next Newton iterate: the full step (a temperature law halves it, _VariableCoupled)."""
        return self.update(u, pressure, multiplier, temperature, step)


class _FieldCoupled(MagneticForce, _Coupled):
    """The same with the force of a uniform magnetic field in the plane."""


# -- temperature-dependent properties ----------------------------------------------------------

class _LawRefusal(Exception):
    """A temperature law refused an iterate, or a step stayed outside a law's range after the halvings."""


#: the unit each slot takes a law in (a law from a table carries its table's unit and property key)
_LAW_UNITS = {"dynamic_viscosity": "Pa s", "thermal_conductivity": "W/(m K)"}


def _split_laws(value, name):
    """(value with every law replaced by 1.0, {region name or None (every region): law}); a law from a table in
    another unit or of another property than ``name`` is refused."""
    law = as_law(value)
    if law is not None:
        refuse_mismatch(law, name, _LAW_UNITS[name], name)
        return 1.0, {None: law}
    if isinstance(value, Mapping):
        laws = {region: as_law(v) for region, v in value.items()}
        laws = {region: law for region, law in laws.items() if law is not None}
        for region, law in laws.items():
            refuse_mismatch(law, name, _LAW_UNITS[name], f"{name}[{region!r}]")
        if laws:
            return {region: (1.0 if region in laws else v) for region, v in value.items()}, laws
    return value, {}


def _viscous_blocks(gradients, wmu):
    """The blocks (c, d) of int 2 mu eps(u) : eps(v) per triangle, for the weights w_q mu_q ``wmu`` (T, Q):
    mu (grad u : grad v + grad u^T : grad v), as galerkin._stokes_common assembles it with a constant mu."""
    weighted = gradients * wmu[..., None, None]
    part = {(d, c): np.matmul(np.swapaxes(weighted[..., d], 1, 2), gradients[..., c]) for d in range(2)
            for c in range(2)}                                    # sum_q w_q mu_q dN_i/dx_d dN_j/dx_c
    gg = part[0, 0] + part[1, 1]
    return {(c, d): (gg if c == d else 0.0) + part[d, c] for c in range(2) for d in range(2)}


def _viscous_flux(grad_u):
    """The viscous term's flux per unit mu, grad u + grad u^T (T, Q, 2, 2) [component, derivative]."""
    return grad_u + np.swapaxes(grad_u, 2, 3)


class _VariableCoupled(_Coupled):
    """The coupled system with temperature laws for mu (fluid regions) and k (any region) at the quadrature points:
    the residual's viscous and conduction terms take mu(T_q) and k(T_q), and the Jacobian their derivatives."""

    variable = True

    def set_laws(self, mu_laws, k_laws, prandtl):
        """mu_laws, k_laws: {region name or None: law}; prandtl: (Tf,) Pr per fluid triangle or None."""
        fl, mesh = self.fluid, self.mesh
        regions_f, regions = np.asarray(fl.regions), np.asarray(mesh.regions)
        self.mu_groups = []                             # (label, fluid triangle mask, law)
        for r, name in enumerate(fl.region_names):
            law = mu_laws.get(name, mu_laws.get(None))
            if law is not None:
                self.mu_groups.append((f"the dynamic_viscosity law of fluid region {name!r}", regions_f == r, law))
        fluid_names = set(fl.region_names)
        self.k_groups = []                              # (label, triangle mask on the whole mesh, law)
        for r, name in enumerate(mesh.region_names):
            if prandtl is not None and name in fluid_names:
                continue
            law = k_laws.get(name, k_laws.get(None))
            if law is not None:
                self.k_groups.append((f"the thermal_conductivity law of region {name!r}", regions == r, law))
        self.prandtl = prandtl
        if prandtl is not None:                          # k = mu c_p / Pr, c_p = rho_c / rho
            self.k_factor = (self.rho_c[self.chosen] / self.rho_f / prandtl)[:, None]

    # properties at the quadrature points ---------------------------------------------------------
    def _point_basis(self):
        """d T_q / d T_j: the P2 basis at the quadrature points (Q, 6)."""
        return self.phi

    def _at_points(self, temperature):
        """The temperature at every triangle's quadrature points (T, Q), from its P2 dofs."""
        return np.einsum("qi,ti->tq", self.phi, temperature[self.cells])

    @staticmethod
    def _law(label, law, temperature):
        try:
            return law.values(temperature=temperature), law.slopes(temperature=temperature)
        except ValueError as exc:
            raise _LawRefusal(f"{label} refused an iterate: {exc}") from exc

    def _viscosity(self, T_f):
        """mu and dmu/dT at the fluid triangles' points (Tf, Q)."""
        mu = np.broadcast_to(self.mu_f[:, None], T_f.shape).copy()
        dmu = np.zeros(T_f.shape)
        for label, mask, law in self.mu_groups:
            if mask.any():
                mu[mask], dmu[mask] = self._law(label, law, T_f[mask])
        return mu, dmu

    def _conductivity(self, T_q):
        """k and dk/dT at every triangle's points (T, Q)."""
        k = np.broadcast_to(self.k[:, None], T_q.shape).copy()
        dk = np.zeros(T_q.shape)
        for label, mask, law in self.k_groups:
            if mask.any():
                k[mask], dk[mask] = self._law(label, law, T_q[mask])
        if self.prandtl is not None:
            mu, dmu = self._viscosity(T_q[self.chosen])
            k[self.chosen], dk[self.chosen] = mu * self.k_factor, dmu * self.k_factor
        return k, dk

    def properties(self, temperature):
        """(T_q, mu_q (Tf, Q), dmu_q, k_q (T, Q), dk_q) at the temperature."""
        T_q = self._at_points(temperature)
        mu, dmu = self._viscosity(T_q[self.chosen])
        k, dk = self._conductivity(T_q)
        return T_q, mu, dmu, k, dk

    def _law_triangles(self):
        """(label, law, triangle mask on the whole mesh) of every law, the conductivity from Pr included."""
        out = []
        for label, mask, law in self.mu_groups:
            whole = np.zeros(len(self.t), dtype=bool)
            whole[self.chosen[mask]] = True
            out.append((label, law, whole))
        out += [(label, law, mask) for label, mask, law in self.k_groups]
        return out

    def outside(self, temperature):
        """None when every law triangle's dofs and points lie inside its law's range and above 0 K; else
        (label, law, the offending temperature)."""
        T_q = self._at_points(temperature)
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            for values in (temperature[self.cells[mask]], T_q[mask]):
                bad = ~np.isfinite(values) | (values <= 0) | (values < lo) | (values > hi)
                if np.any(bad):
                    return label, law, float(values[bad].flat[0])
        return None

    def refuse_prescribed(self, prescribed_temperature):
        """ValueError before any solve when a prescribed temperature on a triangle that uses a law lies outside that
        law's range or at or below 0 K, naming the tag (or dof) and the law."""
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            dofs = set(np.unique(self.cells[mask]).tolist())
            for dof, value in self.fixed_t.items():
                if dof in dofs and not (value > 0 and lo <= value <= hi):
                    tags = sorted((repr(k) for k, v in prescribed_temperature.items()
                                   if np.ndim(v) == 0 and float(v) == float(value)), key=str)
                    raise ValueError(f"prescribed_temperature {', '.join(tags) or dof} = {value!r} K is outside the "
                                     f"range [{lo!r}, {hi!r}] K of {label}" + (" (at or below 0 K)" if value <= 0
                                                                               else ""))

    # residual and Jacobian -------------------------------------------------------------------------
    def _viscous_matrix(self, part, mu_q):
        """The part's viscous matrix with mu at its quadrature points (Tf_k, Q)."""
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        rows, cols, vals = [], [], []
        for (c, d), block in _viscous_blocks(fl.gradients, fl.weights * mu_q).items():
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(np.broadcast_to(block, (len(cells), 6, 6)).ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))

    def _viscosity_tangent(self, part, u_k, dmu_q):
        """d/dT of the part's viscous rows, int dmu/dT phi_j (grad u + grad u^T) : grad v, (2 n2, n_t)."""
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        uc = np.stack([u_k[:n2][cells], u_k[n2:][cells]], axis=-1)                  # (T, 6, 2)
        grad_u = np.einsum("tqid,tic->tqcd", fl.gradients, uc)
        flux = _viscous_flux(grad_u)
        basis = self._point_basis()
        rows, cols, vals = [], [], []
        for c in range(2):
            local = np.einsum("tq,tqe,tqie,qj->tij", fl.weights * dmu_q, flux[:, :, c, :], fl.gradients, basis, optimize=True)
            rows.append(np.repeat(cells + c * n2, 6, axis=1).ravel())
            cols.append(np.tile(part.cells_t, (1, 6)).ravel())
            vals.append(local.ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, self.n_t))

    def _conductivity_tangent(self, temperature, dk_q):
        """d/dT of int k grad T . grad w through k: int dk/dT phi_j grad T . grad phi_i, (n_t, n_t)."""
        dT = np.einsum("tqjd,tj->tqd", self.dphi, temperature[self.cells])
        local = np.einsum("tq,tqd,tqid,qj->tij", self.w * dk_q, dT, self.dphi, self._point_basis(), optimize=True)
        return self._matrix(local)

    def heat_terms(self, u, temperature, k_q, dk_q):
        """The heat pieces with k at the points: (K, C, S, F_supg, J_TT without H, dR_T/du, k at the centroids)."""
        u_local = self._velocity_local(u)
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        stream = np.einsum("tqc,tqjc->tqj", u_q, self.dphi)
        T_local = temperature[self.cells]
        dT = np.einsum("tqjd,tj->tqd", self.dphi, T_local)
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)
        rc = self.rho_c
        K = self._matrix(np.einsum("tq,tq,tqid,tqjd->tij", k_q, self.w, self.dphi, self.dphi, optimize=True))
        advection = np.einsum("t,tq,qi,tqj->tij", rc, self.w, self.phi, stream, optimize=True)
        d_adv = [np.einsum("t,tq,qi,qj,tq->tij", rc, self.w, self.phi, self.phi, dT[..., c], optimize=True) for c in range(2)]
        basis = self._point_basis()
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc, k_q.mean(axis=1), 2)              # lagged: not differentiated
            grad_dot = np.einsum("tqd,tqjd->tqj", dT, self.dphi)                    # grad T . grad phi_j
            # the strong form rho_c u.grad T - k lap T - k' |grad T|^2 - Q, linear in T for the residual
            operator = (rc[:, None, None] * stream - k_q[..., None] * self.lap[:, None, :]
                        - dk_q[..., None] * grad_dot)
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator, optimize=True)
            # its T-derivative with tau and d2k/dT2 not differentiated
            operator_j = (rc[:, None, None] * stream - k_q[..., None] * self.lap[:, None, :]
                          - (dk_q * lap_T[:, None])[..., None] * basis[None] - 2 * dk_q[..., None] * grad_dot)
            supg_j = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator_j, optimize=True)
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q, optimize=True)
            strong = (rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - k_q * lap_T[:, None]
                      - dk_q * np.einsum("tqd,tqd->tq", dT, dT) - self.q)
            d_supg = [np.einsum("t,tq,qj,tqi,tq->tij", tau, self.w, self.phi, self.dphi[..., c], strong, optimize=True)
                      + np.einsum("t,tq,tqi,qj,tq->tij", tau * rc, self.w, stream, self.phi, dT[..., c], optimize=True)
                      for c in range(2)]
        else:
            supg = supg_j = np.zeros_like(advection)
            supg_load = np.zeros((len(self.t), 6))
            d_supg = [0.0, 0.0]
        C, S, S_j = self._matrix(advection), self._matrix(supg), self._matrix(supg_j)
        F_supg = np.bincount(self.cells.ravel(), weights=supg_load.ravel(), minlength=self.n_t)
        J_TT = (K + self._conductivity_tangent(temperature, dk_q) + C + S_j).tocsr()
        D = sp.hstack([self._matrix(d_adv[c] + d_supg[c]) for c in range(2)]).tocsr()
        return K, C, S, F_supg, J_TT, (D @ self.P).tocsr()

    def residual(self, u, pressure, multiplier, temperature, s, jacobian=False):
        """As _Coupled.residual, with mu and k at the quadrature points and their derivatives in the Jacobian."""
        _T_q, mu_q, dmu_q, k_q, dk_q = self.properties(temperature)
        f_b, df_b = self.buoyancy(temperature, s)
        flows = []
        for part in self.parts:
            fl = part.flow
            u_k, p_k = u[self.velocity_slice(part)], pressure[self.pressure_slice(part)]
            f_k = f_b[self.velocity_slice(part)]
            A = self._viscous_matrix(part, mu_q[part.triangles])
            Cu = fl.oseen(u_k)
            r_u = A @ u_k + Cu @ u_k + fl.B.T @ p_k - fl.load - f_k
            s_u = abs(A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k) + abs(fl.B.T) @ np.abs(p_k) + np.abs(fl.load) \
                + np.abs(f_k)
            r_p = (fl.B @ u_k)[part.free_p]
            s_p = (abs(fl.B) @ np.abs(u_k))[part.free_p]
            flows.append((r_u[part.free_u], s_u[part.free_u], r_p, s_p, Cu, A))
        K, C, S, F_supg, J_TT, dT_du = self.heat_terms(u, temperature, k_q, dk_q)
        A_T = (K + C + S + self.H).tocsr()
        rhs = self.F + F_supg + self.Bc - self.G
        anchor = self.anchor
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        norm = self._judged(flows, r_t, s_t, A_T, rhs, held, df_b, temperature)
        vector = np.concatenate([f[0] for f in flows] + [f[2] for f in flows] + [r_t[self.free_t]])
        if not jacobian:
            return norm, vector
        J_uu, B, J_ut = [], [], []
        for part, f in zip(self.parts, flows):
            fl, u_k = part.flow, u[self.velocity_slice(part)]
            J = (f[5] + f[4] + fl.newton_part(u_k)).tocsr()
            J_uu.append(J[part.free_u][:, part.free_u])
            B.append(fl.B.tocsr()[part.free_p][:, part.free_u])
            J_ut.append(self._viscosity_tangent(part, u_k, dmu_q[part.triangles]))
        J_uu, B = _common.diagonal(J_uu), _common.diagonal(B)
        J_ut = (_common.stacked(J_ut) - df_b).tocsr()
        fu, ft = self.free_u, self.free_t
        blocks = [[J_uu, B.T, J_ut[fu][:, ft]],
                  [B, None, None],
                  [dT_du[ft][:, fu], None, (J_TT + self.H).tocsr()[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

    def _judged(self, flows, r_t, s_t, A_T, rhs, held, df_b, temperature):
        """The normalized residual and the rounding-stop state of the residual groups.

        A copy of galerkin._buoyant_flow_common.CoupledSystem.residual from ``absolute_t = ...`` to
        ``self.part_norms = ...`` (the law path assembles its own A, A_T and rhs, so it cannot call it): a change of the
        steady engine's scales, rounding floor or stop state there must be made here too."""
        absolute_t = abs(A_T) @ np.abs(temperature) + np.abs(rhs) + np.abs(held)
        self.heat_absolute = float(np.sum(absolute_t))
        absolute_t = absolute_t[self.free_t]
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        least = [self.velocity_floor(part) for part in self.parts]
        absolute_u = [np.append(absolute_b[self.velocity_slice(part)][part.free_u], m) if m else
                      absolute_b[self.velocity_slice(part)][part.free_u] for part, (m, _c) in zip(self.parts, least)]
        absolute_p = [np.append(np.abs(f[3]), c) if c else np.abs(f[3]) for f, (_m, c) in zip(flows, least)]
        self.terms = np.concatenate([f[1] + absolute_b[self.velocity_slice(part)][part.free_u]
                                     for part, f in zip(self.parts, flows)] + [f[3] for f in flows] + [absolute_t])
        tolerance = max(self.tolerance, FACTOR * float(np.finfo(float).eps))
        groups = []
        for f, a_u, a_p in zip(flows, absolute_u, absolute_p):
            groups += [(f[0], f[1], a_u), (f[2], f[3], a_p)]
        groups.append((r_t[self.free_t], s_t[self.free_t], absolute_t))
        norm = max(floored_ratio(r, sc, a, tolerance) for r, sc, a in groups)
        own = [floored_ratio(r, sc, np.zeros(1), tolerance) for r, sc, _a in groups]
        self.own_norm = max(own)
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > tolerance],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        self.heat_floor_excess = floor_excess(s_t[self.free_t], absolute_t, TOLERANCE)
        self.part_norms = [max(floored_ratio(f[0], f[1], a_u, tolerance), floored_ratio(f[2], f[3], a_p, tolerance))
                           for f, a_u, a_p in zip(flows, absolute_u, absolute_p)]
        return norm

    def advance(self, u, pressure, multiplier, temperature, step):
        """The full step, halved (at most MAX_HALVINGS times) while the trial temperature leaves a law's range or
        reaches 0 K at a law triangle's dof or point; then the solve's convergence error, naming the law."""
        fraction = 1.0
        for _ in range(MAX_HALVINGS + 1):
            trial = self.update(u, pressure, multiplier, temperature, fraction * step)
            bad = self.outside(trial[3])
            if bad is None:
                return trial
            self.halved = bad                       # the last step halved for a law's range, for the error message
            fraction /= 2
        label, law, value = bad
        lo, hi = law.temperature_range
        raise _LawRefusal(f"a Newton step left the range [{lo!r}, {hi!r}] K of {label} after {MAX_HALVINGS} "
                          f"halvings (a trial temperature of {value!r} K)")

    # results ---------------------------------------------------------------------------------------
    def property_ranges(self, temperature):
        """({fluid region: (min, max) mu at the points}, {region: (min, max) k at the points})."""
        _T_q, mu_q, _dmu, k_q, _dk = self.properties(temperature)
        fl, mesh = self.fluid, self.mesh
        mu = {name: (float(mu_q[fl.regions == r].min()), float(mu_q[fl.regions == r].max()))
              for r, name in enumerate(fl.region_names) if np.any(np.asarray(fl.regions) == r)}
        k = {name: (float(k_q[mesh.regions == r].min()), float(k_q[mesh.regions == r].max()))
             for r, name in enumerate(mesh.region_names) if np.any(np.asarray(mesh.regions) == r)}
        return mu, k

    def at_region_means(self, temperature):
        """Set mu_f and k per triangle to the laws at each region's area-mean temperature (the Rayleigh estimate and
        the warnings read them)."""
        T_q = self._at_points(temperature)
        mean_t = np.empty(len(self.t))
        regions = np.asarray(self.mesh.regions)
        for r in range(len(self.mesh.region_names)):
            tri = regions == r
            if tri.any():
                mean_t[tri] = float(np.sum(self.w[tri] * T_q[tri]) / np.sum(self.w[tri]))
        level = np.broadcast_to(mean_t[:, None], T_q.shape).copy()
        mu, _dmu = self._viscosity(level[self.chosen])
        k, _dk = self._conductivity(level)
        self.mu_f, self.k = mu[:, 0].copy(), k[:, 0].copy()

    def law_heat(self, u, temperature):
        """As galerkin.conjugate_heat for the converged velocity (a ConjugateHeatResult): the heat rows with k (and the
        SUPG strong form) frozen at the converged temperature are solved once more for T, and the heat rates are that
        linear system's consistent reactions, so its identities hold as there."""
        _T_q, _mu, _dmu, k_q, dk_q = self.properties(temperature)
        K, C, S, F_supg, _J, _D = self.heat_terms(u, temperature, k_q, dk_q)
        A = (K + C + S + self.H).tocsr()
        anchor = self.anchor
        held = self.H @ np.full(self.n_t, anchor)
        with_convection = self.convection_input is not None
        rhs = self.F + F_supg + ((self.Bc - held) if with_convection else 0.0) - (
            self.G if self.flux_input is not None else 0.0)
        fixed, free = self.fixed_tt, self.free_t
        increment = np.zeros(self.n_t)
        increment[fixed] = temperature[fixed] - anchor
        if len(free):
            increment[free] = splu(A[free][:, free].tocsc()).solve(rhs[free] - A[free][:, fixed] @ increment[fixed])
        temperature = increment + anchor
        residual = A @ increment - rhs
        reaction = np.zeros(self.n_t)
        reaction[self.fixed_tt] = residual[self.fixed_tt]
        advective = (C + S) @ increment - F_supg
        convective = self.H @ increment - (self.Bc - held) if with_convection else None
        u_local = self._velocity_local(u)
        div_u = np.einsum("tqid,tid->tq", self.dphi, u_local)
        exterior_local = exterior_mask(self.t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = local_edges(self.t)[tri_index, local_index]
        exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

        def tagged(tag, name):
            return tag_edges(self.mesh, exterior_oriented, exterior_key, tag, name)
        T_local = temperature[self.cells]
        divergence, exterior_total, jump, by_tag = enthalpy_terms(self.mesh, self.p, self.t, self.rho_c, self.w,
                                                                  div_u, self.phi, T_local, u_local, 2, tagged)
        centre = np.full((1, 3), 1 / 3)
        gradient = np.einsum("tad,ta->td", _p2.basis_gradients(self.grad, centre)[:, 0], T_local)
        T_c = np.einsum("i,ti->t", _p2.basis(centre)[0], T_local)
        k_c, _dk = self._conductivity(T_c[:, None])
        centroid = _p2.basis(centre)[0]
        u_c = np.einsum("i,tic->tc", centroid, u_local)
        speed = np.linalg.norm(u_c, axis=1)
        projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
        h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
        peclet = self.rho_c * speed * h_stream / (2 * k_c[:, 0])

        def ro(a):
            return None if a is None else readonly_copy(a)
        return ConjugateHeatResult(
            temperature=ro(temperature), edges=ro(self.space.edges), element_order=2, stabilization=self.stabilization,
            heat_flux=ro(-k_c[:, 0][:, None] * gradient), generated_heat_rate_per_depth=ro(self.F),
            residual_heat_rate_per_depth=ro(residual), reaction_heat_rate_per_depth=ro(reaction),
            outward_prescribed_heat_rate_per_depth=ro(self.G) if self.flux_input is not None else None,
            ambient_convective_heat_rate_per_depth=ro(self.Bc) if with_convection else None,
            outward_convective_heat_rate_per_depth=ro(convective), advective_heat_rate_per_depth=ro(advective),
            outward_enthalpy_flow_per_depth=MappingProxyType(by_tag),
            exterior_enthalpy_outflow_per_depth=exterior_total,
            velocity_divergence_heat_rate_per_depth=divergence, interior_jump_heat_rate_per_depth=jump,
            peclet_number=ro(peclet))


def _newton(system, state, s, iterations):
    u, pressure, multiplier, temperature = state
    history = []
    norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
    history.append(norm)
    own = [system.own_norm]                       # the same residuals in the rows' own scale (no rounding floor)

    def at_its_rounding():
        # the floor's test, and the residual at the rounding of its terms (not only within the floor's FACTOR eps)
        return norm <= TOLERANCE and system.rounding_multiple <= STOP_NOISE
    stop, lu, settled = None, None, Settled(system)
    system.shortfall = ""

    def converged():
        # the velocity and the temperature too, at full gravity (a smaller fraction is only the next one's start)
        nonlocal lu
        if s != 1.0:
            return True
        if lu is None:                            # the start itself meets the residual's test (initial=): judged alike
            try:
                lu = system.factor(J)
            except RuntimeError:
                return True
        return settled(lu, vector, (u, pressure, temperature, len(history), stop))
    for it in range(iterations):
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())
        if stop is not None:                      # the floor accepts a stalled iteration at rounding only
            if converged():
                break
            stop = None
            if settled.idle:
                break
        if it >= STALL_AFTER and norm > STALL_DROP * history[0]:
            break                                                  # stalled: the caller ramps gravity instead
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            factors = system.factor(J)
        except RuntimeError:
            break
        lu = factors
        step = lu.solve(-vector)
        step += lu.solve(-vector - J @ step)                       # one refinement step
        u, pressure, multiplier, temperature = system.advance(u, pressure, multiplier, temperature, step)
        u, pressure = system.without_flow_forcing(u, pressure, s)   # g = 0: the exact u = 0, p = 0
        norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
        history.append(norm)
        own.append(system.own_norm)
    if stop is None and not settled.idle:         # no iteration left (or none possible): the same test, stall included;
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())   # a state still falling is not at rounding
        if stop is not None and not converged():
            stop = None
    if stop is None and settled.best is not None:
        if settled.usable:                        # the best state that met the residual's test (later solves dropped)
            u, pressure, temperature, count, stop = settled.best
            norm, vector = system.residual(u, pressure, multiplier, temperature, s)
            del history[count:]
        else:
            system.shortfall = settled.shortfall
    system.stopped_at_rounding = stop == STOP_ROUNDING
    system.stop_rounding_multiple = system.rounding_multiple if system.stopped_at_rounding else 0.0
    return (u, pressure, multiplier, temperature), history, stop is not None


def solve_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity,
                       isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration,
                       thermal_conductivity=None, prandtl_number=None,
                       prescribed_velocity=None, traction=None, prescribed_temperature=None,
                       inward_heat_flux=None, convection=None, heat_source_density=None, body_force_density=None,
                       stabilization="supg", initial=None, continuation_steps=None, newton_iterations=NEWTON_ITERATIONS,
                       magnetic_flux_density=None, electrical_conductivity=None, spanwise_electric_field=None):
    """Solve 2D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, isobaric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}; mu may also be a temperature law (galerkin.property_laws.SutherlandLaw or
        TemperatureLaw, or a galerkin.thermal.ThermalConductivityModel), alone or per fluid region.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0); k may also be a
        temperature law, alone or per region.
    prandtl_number Pr > 0 (scalar or {fluid region: value}; None is none): the fluid's conductivity as
        k(T) = mu(T) c_p / Pr with c_p = rho_c / rho; thermal_conductivity then names the solid regions only (None
        without solids). A law is evaluated at the quadrature points from the P2 temperature and refused outside its
        range and at or below 0 K: a prescribed temperature outside it is refused before the solve, and a Newton step
        that leaves it is halved (at most 30 times).
    reference_temperature T_ref (K) and gravitational_acceleration g (m/s^2, a 2-vector such as (0, -9.81)).
    prescribed_velocity, traction: as galerkin.navier_stokes, on the fluid sub-mesh's tags. A fluid edge with neither
        is open (zero traction), not a wall: name every wall with (0, 0). The fluid–solid interface is
        no-slip (the tag "interface" is reserved). A fluid triangle with three vertices on prescribed edges
        is refused (split it).
    prescribed_temperature, inward_heat_flux, convection, heat_source_density, stabilization: as
        galerkin.conjugate_heat (element_order 2), on the whole mesh.
    body_force_density: an extra force N/m^3 on the fluid besides the buoyancy, as galerkin.navier_stokes (a
        constant 2-vector or a callback (x, y) -> (..., 2)); None is none.
    initial: an earlier BuoyantFlowResult on the same mesh to start from (for example at a lower Rayleigh number).
    continuation_steps: the largest number of gravity steps (default 8): Newton is tried at full gravity first, then
        from g/2^(n-1) upward, each step started from the last; newton_iterations per step (default 30).

    magnetic_flux_density: a uniform field (Bx, By) in T in the plane, for a liquid metal at low magnetic Reynolds
        number; with it electrical_conductivity in S/m > 0, a scalar or {fluid region: value}. The current runs out of
        the plane and every wall and solid region insulates. spanwise_electric_field: E in V/m out of the plane; None
        (the default) finds that of no net current in each connected part of the liquid. The Joule heat is not in the
        temperature: compare ``joule_power_per_depth`` with the heat rates. ``MhdLayerWarning`` names walls whose
        magnetic layers have too few cells. Not with a temperature law.

    Raises BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 and a converged velocity
    and temperature (galerkin._buoyant_flow_stop) at full gravity (and when
    a law refuses an iterate, with the law's refusal as its cause, or a step stays outside a law's range after the
    halvings), and ValueError for invalid input.
    """
    system, start, steps_limit = _prepared(
        mesh, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity, isobaric_expansion_coefficient,
        reference_temperature, gravitational_acceleration, thermal_conductivity, prandtl_number, prescribed_velocity,
        traction, prescribed_temperature, inward_heat_flux, convection, heat_source_density, body_force_density,
        stabilization, initial, continuation_steps, newton_iterations,
        field_inputs(magnetic_flux_density, electrical_conductivity, spanwise_electric_field))
    try:
        return _solved(system, start, steps_limit, newton_iterations)
    except _LawRefusal as exc:
        raise BuoyantFlowConvergenceError(f"Newton stopped: {exc}", 0.0, float("nan"), ()) from (exc.__cause__ or exc)


def _prepared(mesh, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity,
              isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration, thermal_conductivity,
              prandtl_number, prescribed_velocity, traction, prescribed_temperature, inward_heat_flux, convection,
              heat_source_density, body_force_density, stabilization, initial, continuation_steps, newton_iterations,
              field=None):
    """(system, start state, continuation step limit) of solve_buoyant_flow's validated inputs."""
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity), ("prandtl_number", prandtl_number),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh) or mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must be a galerkin.mesh.Mesh with named regions")
    for name, value, what in (("prescribed_velocity", prescribed_velocity, "velocities (m/s)"),
                              ("traction", traction, "tractions (Pa)"),
                              ("prescribed_temperature", prescribed_temperature, "temperatures (K)"),
                              ("inward_heat_flux", inward_heat_flux, "inward heat fluxes (W/m^2)"),
                              ("convection", convection, "(heat_transfer_coefficient, ambient_temperature) pairs")):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary tags to {what}, such as {{'left': ...}}; got "
                             f"{type(value).__name__}")
    _refuse_two_conditions("prescribed_velocity", prescribed_velocity, "traction", traction)
    for other, value in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        _refuse_two_conditions("prescribed_temperature", prescribed_temperature, other, value)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if prescribed_temperature is None:
        prescribed_temperature = {}
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    g = _vector2(gravitational_acceleration, "gravitational_acceleration")
    steps_limit = CONTINUATION_STEPS if continuation_steps is None else continuation_steps
    if isinstance(steps_limit, (bool, np.bool_)) or not isinstance(steps_limit, (int, np.integer)) or steps_limit < 1:
        raise ValueError("continuation_steps must be an int >= 1 (the largest number of gravity steps)")
    if isinstance(newton_iterations, (bool, np.bool_)) or not isinstance(newton_iterations, (int, np.integer)) \
            or newton_iterations < 1:
        raise ValueError("newton_iterations must be an int >= 1")
    mu_input, mu_laws = _split_laws(dynamic_viscosity, "dynamic_viscosity")
    k_input, k_laws = _split_laws(thermal_conductivity, "thermal_conductivity")
    if prandtl_number is not None:
        k_input = _without_fluid_conductivity(mesh, fluid_regions, k_input, k_laws)
    elif thermal_conductivity is None:
        raise ValueError("thermal_conductivity is required (or prandtl_number for the fluid regions, with "
                         "thermal_conductivity for the solid regions)")
    variable = bool(mu_laws or k_laws or prandtl_number is not None)
    if field is not None and variable:
        raise ValueError("magnetic_flux_density with a temperature law is not covered: give constant properties")
    system = (_VariableCoupled if variable else _Coupled if field is None else _FieldCoupled)(
        mesh, fluid_regions, mass_density, mu_input, isobaric_expansion_coefficient, k_input,
        volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction, prescribed_temperature,
        heat_source_density, inward_heat_flux, convection, stabilization, body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    if field is not None:
        system.set_field(*field)
        for part in system.parts:
            warn_layers(plane_layers(part.flow.mesh, part.flow, lambda points: np.broadcast_to(
                [*field[0], 0.0], (*points.shape[:-1], 3)), system.conductivity[part.triangles]), stacklevel=3)
    if variable:
        prandtl = None if prandtl_number is None else _common.fluid_property(system.fluid, prandtl_number, "prandtl_number",
                                                                     positive=True)
        system.set_laws(mu_laws, k_laws, prandtl)
        system.refuse_prescribed(prescribed_temperature)
    start = system.held_state()
    if initial is not None:
        if not isinstance(initial, BuoyantFlowResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.n_fluid_dofs, 2):
            raise ValueError("initial must be a BuoyantFlowResult of the same mesh and fluid regions")
        u0, _p0, _m0, t0 = start
        u, pressure = system.from_fluid(np.asarray(initial.velocity, dtype=float),
                                        np.asarray(initial.pressure, dtype=float))
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        start = (u, pressure, 0.0, temperature)
    if variable:
        bad = system.outside(start[3])
        if bad is not None:
            raise ValueError(f"the start temperature {bad[2]!r} K (the mean prescribed or ambient temperature, or "
                             f"initial=) lies outside the range {bad[1].temperature_range} K of {bad[0]}")
    return system, start, steps_limit


def _without_fluid_conductivity(mesh, fluid_regions, k_input, k_laws):
    """thermal_conductivity with prandtl_number: it may name the solid regions only; the fluid's entries are
    placeholders (k comes from mu c_p / Pr)."""
    names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
    solids = [n for n in mesh.region_names if n not in names]
    if k_input is None:
        if solids:
            raise ValueError(f"thermal_conductivity is required for the solid regions {solids} (prandtl_number gives "
                             "the fluid's only)")
        return 1.0
    if not isinstance(k_input, Mapping) or any(n in k_input for n in names):
        raise ValueError("prandtl_number and a thermal_conductivity for a fluid region are both given: give the "
                         "fluid's conductivity once (thermal_conductivity then maps the solid regions only)")
    return {**{n: 1.0 for n in names}, **dict(k_input)}


def _solved(system, start, steps_limit, newton_iterations):
    path, part_norms = [], None
    state, history, ok = _newton(system, start, 1.0, newton_iterations)
    part_norms = list(system.part_norms)
    path.append((1.0, len(history) - 1, history[-1], ok))
    reached = 1.0 if ok else 0.0
    last = state                                         # the last attempt's last iterate, for the error
    if not ok and steps_limit > 1:
        fractions = [2.0 ** -(steps_limit - 1 - i) for i in range(steps_limit)]
        state, reached = start, 0.0
        for fraction in fractions:
            trial, history, ok = _newton(system, state, fraction, newton_iterations)
            last = trial
            path.append((fraction, len(history) - 1, history[-1], ok))
            part_norms = list(system.part_norms)
            if not ok:
                break
            state, reached = trial, fraction
        ok = ok and reached == 1.0
    if not ok:
        where = ""
        if len(system.parts) > 1:
            worst = int(np.argmax(part_norms))
            where = (f"; of the flow rows, {system.parts[worst].label(worst)} has the largest residual "
                     f"{part_norms[worst]:.3e}")
        error = BuoyantFlowConvergenceError(
            f"Newton did not reach the normalized residual {TOLERANCE:g} at full gravity: the largest fraction of g "
            f"reached is {reached:g}, the last residual {path[-1][2]:.3e} after {path[-1][1]} iterations at "
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}){where}"
            + (f"; {system.shortfall}" if system.shortfall else "") + ADVICE
            + ("; the residual is at the rounding level of its terms (eps |A| |x|), which no iteration lowers"
               if getattr(system, "at_rounding", False) else "") + _halving_note(system), reached, path[-1][2], path)
        error.last = _last_iterate(system, last)
        raise error
    u, pressure, _multiplier, temperature = state
    if system.gauge:                                     # zero mean over each enclosed part, as galerkin.navier_stokes
        pressure = system.zero_mean(pressure)
    return _result(system, u, pressure, temperature, history, path, steps_limit)


def _halving_note(system):
    """The error's note when a Newton step was halved because a trial temperature left a law's range."""
    halved = getattr(system, "halved", None)
    if halved is None:
        return ""
    label, law, value = halved
    lo, hi = law.temperature_range
    return (f"; Newton steps were halved because a trial temperature ({value!r} K) left the range [{lo!r}, {hi!r}] K "
            f"of {label}: the solution may lie outside that range (widen the law's range or check the boundary data)")


def _last_iterate(system, state):
    """A failed attempt's last iterate on the fluid sub-mesh (BuoyantFlowConvergenceError.last)."""
    u, pressure, _multiplier, temperature = state
    velocity, p_fluid, edges = system.to_fluid(u, pressure)
    return MappingProxyType({"velocity": readonly_copy(velocity), "velocity_edges": readonly_copy(edges),
                             "pressure": readonly_copy(p_fluid), "temperature": readonly_copy(temperature)})


def _result(system, u, pressure, temperature, history, path, steps_limit):
    mesh = system.mesh
    whole = system.P @ u
    velocity_whole = np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1)
    if system.variable:                   # the coupled solution's own heat rates, with k at the points
        heat = system.law_heat(u, temperature)
        outside = _outside_data(system, np.asarray(heat.temperature))
        mu_range, k_range = system.property_ranges(temperature)
        system.at_region_means(temperature)
    else:
        heat, outside = _heat_result(system, velocity_whole)
        mu_range, k_range = _constant_ranges(system)
    agreement = float(np.max(np.abs(np.asarray(heat.temperature) - temperature))
                      / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    gen = float(np.sum(heat.generated_heat_rate_per_depth))
    reaction = float(np.sum(heat.reaction_heat_rate_per_depth))
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else float(
        np.sum(heat.outward_prescribed_heat_rate_per_depth))
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(heat.outward_convective_heat_rate_per_depth))
    outflow = float(heat.exterior_enthalpy_outflow_per_depth)
    # the scale also holds the gross enthalpy flow through the boundary (half the sum of |int rho_c T u . n| per tag),
    # so a through-flow whose net enthalpy flow is round-off is not measured against round-off
    gross = sum(abs(float(v)) for v in heat.outward_enthalpy_flow_per_depth.values()) / 2
    # and the gross convective heat (half the sum of |per dof|): heat in through one convecting wall and out through
    # another has a net convective term of round-off
    gross_conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(np.abs(heat.outward_convective_heat_rate_per_depth))) / 2
    terms = [gen, reaction, flux, conv, outflow,
             float(np.sum(np.abs(heat.reaction_heat_rate_per_depth))) / 2, gross, gross_conv]
    balance = abs(gen + reaction - flux - conv - outflow) / max(max(abs(x) for x in terms), np.finfo(float).tiny)
    warnings, rayleigh = _warnings(system, np.asarray(heat.temperature), velocity_whole)
    warnings += [f"temperature outside its data: {text}" for text in outside]
    velocity, pressure, velocity_edges = system.to_fluid(u, pressure)
    electric = {}
    if isinstance(system, _FieldCoupled):
        fields, joule, _net = system.currents(u)
        electric = dict(spanwise_electric_field=tuple(fields), joule_power_per_depth=joule)
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.nodes),
                                    "enclosed": bool(part.gauge)}) for part in system.parts)
    return BuoyantFlowResult(
        mesh=mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(velocity), velocity_edges=readonly_copy(velocity_edges), fluid_parts=parts,
        pressure=readonly_copy(pressure), temperature=readonly_copy(np.asarray(heat.temperature)),
        edges=readonly_copy(system.space.edges), heat=heat, temperature_agreement=agreement,
        relative_energy_balance=balance, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, warnings=tuple(warnings),
        stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)),
        dynamic_viscosity=MappingProxyType(mu_range), thermal_conductivity=MappingProxyType(k_range), **electric)


def _constant_ranges(system):
    """({fluid region: (min, max) mu}, {region: (min, max) k}) of constant properties."""
    fl, mesh = system.fluid, system.mesh
    regions_f, regions = np.asarray(fl.regions), np.asarray(mesh.regions)
    mu = {name: (float(system.mu_f[regions_f == r].min()), float(system.mu_f[regions_f == r].max()))
          for r, name in enumerate(fl.region_names) if np.any(regions_f == r)}
    k = {name: (float(system.k[regions == r].min()), float(system.k[regions == r].max()))
         for r, name in enumerate(mesh.region_names) if np.any(regions == r)}
    return mu, k


def _outside_data(system, temperature):
    """[what galerkin.conjugate_heat says about a temperature outside its data] for the coupled solution's own heat."""
    ambient = [float(pair[1]) for pair in (system.convection_input or {}).values() if pair[0] > 0]
    sources = [float(system.q.min()), float(system.q.max())] + [float(q) for q in (system.flux_input or {}).values()]
    text = _resolution.finding(system.cells, temperature, 2, None, None, temperature[system.fixed_tt].tolist() + ambient,
                               (min(sources), max(sources)))[1]
    return [text] if text else []


def _heat_result(system, velocity_whole):
    """(galerkin.conjugate_heat for the converged velocity, with the same per-triangle data; what it says about a
    temperature outside its data). The velocity was solved on the fluid regions and is zero elsewhere, so the heat
    solve's AdvectedRegionsWarning (one velocity over more than one region with rho_c > 0, as two gaps are) does not
    apply to it and is dropped."""
    with _python_warnings.catch_warnings(record=True) as caught:
        _python_warnings.simplefilter("always")
        heat = _solve_heat(system.mesh, thermal_conductivity=system.k_input,
                           volumetric_heat_capacity=system.rho_c_input, prescribed_velocity=velocity_whole,
                           prescribed_temperature=system.temperature_input, heat_source_density=system.source_input,
                           inward_heat_flux=system.flux_input, convection=system.convection_input, element_order=2,
                           stabilization=system.stabilization)
    outside = []
    for w in caught:
        if issubclass(w.category, AdvectedRegionsWarning):
            continue
        if issubclass(w.category, ConjugateHeatResolutionWarning):
            outside.append(w.message.outside)
        else:
            _python_warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return heat, outside
