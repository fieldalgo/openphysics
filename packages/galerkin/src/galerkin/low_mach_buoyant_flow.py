# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady laminar low-Mach buoyant flow of an ideal gas in enclosed fluid parts, conduction in solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres, in each enclosed fluid part k with its own
thermodynamic pressure P_k (uniform over the part),

    rho = P_k / (R T),                                   div(rho u) = 0,
    rho (u . grad) u - div tau + grad p = (rho - rho_ref) g + f,
        tau = mu(T) (grad u + grad u^T - (2/3)(div u) I),   rho_ref = P_k / (R T_ref),
    rho c_p u . grad T - div(k(T) grad T) = Q               (the fluid),     -div(k grad T) = Q   (the solids),
    int over part k of rho dA = m_k,   m_k = P_fill |Omega_k| / (R T_fill)        (the part's mass),

with u = 0 on the whole boundary of every fluid part (walls, lids and the fluid–solid interface: the part is
enclosed) and T continuous across the interface. p is the hydrodynamic pressure (zero mean over each part); the full
pressure is P_k + p + rho_ref g . x (at rest grad p = (rho - rho_ref) g, so its gradient is rho g). Neglected, as in
the low-Mach form: p in the equation of state, viscous dissipation, bulk viscosity and dP_k/dt (steady). A part named in ``thermodynamic_pressure`` (vented) takes its P_k
as given and drops its mass row; its mass is then a result.

Taylor–Hood P2/P1 velocity and pressure on the fluid regions' sub-mesh, P2 temperature on the whole mesh, as
galerkin.buoyant_flow. The continuity is weak, -int rho u . grad q dA = 0 for every P1 q (no boundary term: the part
is enclosed); the energy advection is the non-conservative rho c_p u . grad T. mu(T) and k(T) (a constant, a
galerkin.property_laws.SutherlandLaw or TemperatureLaw, or k = mu c_p / Pr from ``prandtl_number``) and rho are
evaluated at every quadrature point from the P2 temperature. The integral of the mass row uses the same triangle
rule on P_k / (R T_h).

Newton's method with the full Jacobian in (u, p, T, P_k): the derivatives of rho in T and P_k in the inertia, the
buoyancy, the continuity, the energy advection and the mass rows, mu' and k', and the -(2/3) mu div u term; the
P_k unknowns are ordered last, each with its dense row and column over its part (a bordered system factored with
the rest as galerkin.buoyant_flow factors its own: a nested-dissection order for the larger systems, else COLAMD).
With ``stabilization="supg"`` the SUPG parameter tau is lagged (not
differentiated); with ``"none"`` the Jacobian is exact. A trial step whose temperature leaves a law's range or
reaches 0 K, or whose P_k reaches 0, is halved (at most 30 times). When Newton does not reach the tolerance, gravity
is ramped (continuation) as in galerkin.buoyant_flow.

The heat rates are the consistent reactions of the coupled system's own heat rows, with k and rho c_p frozen at the
converged state and solved once more for T. Open boundaries, c_p(T) and transient low Mach are not supported.
NumPy and SciPy only. See docs/packages/galerkin/low_mach_buoyant_flow.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _buoyant_flow_common as _common
from . import _electrostatics_p2 as _p2
from ._buoyant_flow_common import TOLERANCE, vector2 as _vector2
from ._conjugate_heat_common import enthalpy_terms, exterior_mask, local_edges, supg_tau, tag_edges
from ._heat_newton import MAX_HALVINGS
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import (FACTOR, STOP_NOISE, STOP_ROUNDING, at_rounding, floor_excess, floored_ratio,
                              rounding_multiple, rounding_stop)
from .buoyant_flow import BuoyantFlowConvergenceError
from .conjugate_heat import ConjugateHeatResult
from .core.checks import finite_scalar, readonly_copy
from .mesh import Mesh
from .property_laws import as_law, refuse_mismatch

__all__ = ["LowMachBuoyantFlowResult", "solve_low_mach_buoyant_flow"]

NEWTON_ITERATIONS = 30            # per continuation step
STALL_AFTER, STALL_DROP = 10, 1e-3  # a step stops early when, after 10 iterations, the residual has not fallen 1e3-fold
CONTINUATION_STEPS = 8            # default largest number of gravity steps
MACH_LIMIT = 0.1                  # the largest Mach number |u| / sqrt(gamma R T) of a part above this: warned
HYDROSTATIC_LIMIT = 1e-2          # rho g H / P_k of a part above this: warned
VALIDATED_EPSILON = 0.6           # (T_max - T_min) / (T_max + T_min) over a part above this: warned
GAS_DENSITY = (0.01, 100.0)       # the ideal-gas density at the fill (or given) state outside this, kg/m^3: warned
HEAT_BALANCE = 1e-3               # relative_energy_balance above this: warned (the mesh does not resolve the flow)
OPEN = "open boundaries are not supported by the low-Mach solver yet"


@dataclass(frozen=True)
class LowMachBuoyantFlowResult(ResultSurface):
    """A steady low-Mach buoyant flow of an ideal gas, per metre of depth. Arrays are read-only.

    fluid_mesh, fluid_nodes, velocity (n_f + e_f, 2) m/s, velocity_edges, fluid_parts, pressure (n_f,) Pa (the
    hydrodynamic pressure, zero mean over each part), temperature (N + E,) K, edges: as galerkin.buoyant_flow's
    BuoyantFlowResult. density (n_f + e_f,) kg/m^3: P_k / (R T) at the fluid's P2 dofs (the velocity's).
    thermodynamic_pressure: P_k (Pa) per fluid part, in the order of ``fluid_parts``; mass: int rho dA (kg per
    metre of depth) per part at the solution, and fill_mass the part's prescribed mass m_k (None for a part whose
    P_k was given). heat: the heat rates of the coupled system's heat rows (a galerkin.conjugate_heat
    ConjugateHeatResult; k and rho c_p frozen at the converged state), and heat_rate_per_depth {prescribed
    temperature tag: inward heat rate W/m} their consistent reactions summed per tag (a dof on two tags counts for
    the first in ``prescribed_temperature``'s order). relative_energy_balance, temperature_agreement,
    newton_residuals, continuation, continuation_requested, rayleigh_number, peclet_number, warnings,
    stopped_at_rounding: as BuoyantFlowResult (the Rayleigh estimate and the turbulence and at-rest warnings with
    nu and alpha at each part's mean temperature and density, beta = 1 / T_mean). mach_number: the largest
    |u| / sqrt(gamma R T) per part (gamma = c_p / (c_p - R)); hydrostatic_ratio: rho_mean |g| H / P_k per part (H its
    extent along g). dynamic_viscosity {fluid region: (min, max)} Pa s and thermal_conductivity {region: (min, max)}
    W/(m K) over the quadrature points at the solution. factor_fill: the last Newton factorization's
    nnz(L + U) / nnz(J).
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
    density: np.ndarray
    thermodynamic_pressure: tuple
    mass: tuple
    fill_mass: tuple
    heat: ConjugateHeatResult
    heat_rate_per_depth: Mapping
    temperature_agreement: float
    relative_energy_balance: float
    newton_residuals: tuple
    continuation: tuple
    continuation_requested: int
    rayleigh_number: Mapping
    peclet_number: np.ndarray
    mach_number: tuple
    hydrostatic_ratio: tuple
    warnings: tuple
    stopped_at_rounding: bool
    dynamic_viscosity: Mapping
    thermal_conductivity: Mapping
    factor_fill: float

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "density": "kg/m^3",
                              "thermodynamic_pressure": "Pa", "mass": "kg/m", "fill_mass": "kg/m",
                              "heat_rate_per_depth": "W/m", "peclet_number": "1", "rayleigh_number": "1",
                              "relative_energy_balance": "1", "mach_number": "1", "hydrostatic_ratio": "1",
                              "dynamic_viscosity": "Pa s", "thermal_conductivity": "W/(m K)"})


class _LawRefusal(Exception):
    """A temperature law refused an iterate, or a step stayed outside the admissible states after the halvings."""


# -- element pieces (the fault-injection tests replace them) -------------------------------------

def _viscous_blocks(gradients, wmu):
    """The blocks (c, d) of int mu (grad u + grad u^T - (2/3) div u I) : grad v per triangle, for the weights
    w_q mu_q ``wmu`` (T, Q): mu (delta_cd grad N_i . grad N_j + dN_i/dx_d dN_j/dx_c - (2/3) dN_i/dx_c dN_j/dx_d)."""
    weighted = gradients * wmu[..., None, None]
    part = {(a, b): np.matmul(np.swapaxes(weighted[..., a], 1, 2), gradients[..., b]) for a in range(2)
            for b in range(2)}                                    # sum_q w_q mu_q dN_i/dx_a dN_j/dx_b
    gg = part[0, 0] + part[1, 1]
    return {(c, d): (gg if c == d else 0.0) + part[d, c] - (2.0 / 3.0) * part[c, d] for c in range(2)
            for d in range(2)}


def _viscous_flux(grad_u):
    """tau / mu = grad u + grad u^T - (2/3)(div u) I, (T, Q, 2, 2) [component, derivative]."""
    div = grad_u[..., 0, 0] + grad_u[..., 1, 1]
    return grad_u + np.swapaxes(grad_u, 2, 3) - (2.0 / 3.0) * div[..., None, None] * np.eye(2)


def _density(pressure, gas_constant, temperature):
    """rho = P / (R T) at the points."""
    return pressure / (gas_constant * temperature)


def _pressure_plan(count, fill, given):
    """The P_k unknowns: (owner per part: an unknown's index or None for a given P_k, [(parts, fill per part)] per
    unknown). ``fill`` {part: (P_fill, T_fill)} and ``given`` {part: P_k}."""
    owner, unknowns = [None] * count, []
    for k in range(count):
        if k not in given:
            owner[k] = len(unknowns)
            unknowns.append(((k,), {k: fill[k]}))
    return owner, unknowns


# -- the coupled system -------------------------------------------------------------------------------

class _System(_common.CoupledSystem):
    """The coupled (u, p, T, P_k) system: the parts and the heat of galerkin._buoyant_flow_common, the low-Mach terms
    at the quadrature points."""

    variable = True

    def setup(self, mu_laws, k_laws, prandtl, cp, gas, t_ref, fill, given):
        fl, mesh = self.fluid, self.mesh
        regions_f, regions = np.asarray(fl.regions), np.asarray(mesh.regions)
        self.cp_f, self.gas_f, self.t_ref = cp, gas, t_ref
        self.mu_groups = []
        for r, name in enumerate(fl.region_names):
            law = mu_laws.get(name, mu_laws.get(None))
            if law is not None:
                self.mu_groups.append((f"the dynamic_viscosity law of fluid region {name!r}", regions_f == r, law))
        fluid_names = set(fl.region_names)
        self.k_groups = []
        for r, name in enumerate(mesh.region_names):
            if prandtl is not None and name in fluid_names:
                continue
            law = k_laws.get(name, k_laws.get(None))
            if law is not None:
                self.k_groups.append((f"the thermal_conductivity law of region {name!r}", regions == r, law))
        self.prandtl = prandtl
        if prandtl is not None:
            self.k_factor = (cp / prandtl)[:, None]
        self.part_of = np.empty(len(fl.triangles), dtype=int)
        for k, part in enumerate(self.parts):
            fl_k = part.flow
            self.part_of[part.triangles] = k
            part.grad1 = _p2.affine_geometry(fl_k.mesh)[0]                    # P1 basis gradients (Tf_k, 3, 2)
            part.area = float(fl_k.weights.sum())
            part.gas, part.cp = gas[part.triangles], cp[part.triangles]
        self.fill, self.given = fill, given
        self.owner, self.unknowns = _pressure_plan(len(self.parts), fill, given)
        self.fill_mass = []
        for parts, states in self.unknowns:
            self.fill_mass.append(sum(states[k][0] * float(np.sum(self.parts[k].flow.weights
                                                                  / self.parts[k].gas[:, None])) / states[k][1]
                                      for k in parts))
        self.n_pk = len(self.unknowns)

    # unknowns ----------------------------------------------------------------------------------
    def start_pressures(self):
        return np.array([self.fill[parts[0]][0] for parts, _states in self.unknowns], dtype=float)

    def part_pressure(self, k, unknowns):
        j = self.owner[k]
        return float(self.given[k]) if j is None else float(unknowns[j])

    def update(self, u, pressure, unknowns, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        unknowns = np.array(unknowns, dtype=float, copy=True)
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        c = b + len(ft)
        temperature[ft] += step[b:c]
        unknowns += step[c:]
        return u, pressure, unknowns, temperature

    # properties at the points ----------------------------------------------------------------------
    def _at_points(self, temperature):
        return np.einsum("qi,ti->tq", self.phi, temperature[self.cells])

    @staticmethod
    def _law(label, law, temperature):
        try:
            return law.values(temperature=temperature), law.slopes(temperature=temperature)
        except ValueError as exc:
            raise _LawRefusal(f"{label} refused an iterate: {exc}") from exc

    def viscosity(self, T_f):
        mu = np.broadcast_to(self.mu_f[:, None], T_f.shape).copy()
        dmu = np.zeros(T_f.shape)
        for label, mask, law in self.mu_groups:
            if mask.any():
                mu[mask], dmu[mask] = self._law(label, law, T_f[mask])
        return mu, dmu

    def conductivity(self, T_q):
        k = np.broadcast_to(self.k[:, None], T_q.shape).copy()
        dk = np.zeros(T_q.shape)
        for label, mask, law in self.k_groups:
            if mask.any():
                k[mask], dk[mask] = self._law(label, law, T_q[mask])
        if self.prandtl is not None:
            mu, dmu = self.viscosity(T_q[self.chosen])
            k[self.chosen], dk[self.chosen] = mu * self.k_factor, dmu * self.k_factor
        return k, dk

    def density_slope(self, rho, T):
        """d rho / d T = -rho / T in the inertia, continuity and energy rows (injection f replaces it)."""
        return -rho / T

    def reference_density(self, P, part):
        """(rho_ref per part triangle (Tf_k, 1), d rho_ref / d P_k): P_k / (R T_ref)."""
        return P / (part.gas[:, None] * self.t_ref), 1.0 / (part.gas[:, None] * self.t_ref)

    def energy_density(self, rho, drho_dT, drho_dP, part):
        """(rho, d rho / d T, d rho / d P_k) in the energy advection (injection n replaces it)."""
        return rho, drho_dT, drho_dP

    def evaluate(self, unknowns, temperature):
        """The properties at the points: T_q (T, Q), mu, dmu (Tf, Q), k, dk (T, Q), and per part
        (P_k, rho, d rho/d T, d rho/d P_k) on its triangles."""
        T_q = self._at_points(temperature)
        mu, dmu = self.viscosity(T_q[self.chosen])
        k, dk = self.conductivity(T_q)
        per_part = []
        for i, part in enumerate(self.parts):
            P = self.part_pressure(i, unknowns)
            T_k = T_q[self.chosen[part.triangles]]
            rho = _density(P, part.gas[:, None], T_k)
            per_part.append((P, T_k, rho, rho / P))
        return T_q, mu, dmu, k, dk, per_part

    def _law_triangles(self):
        out = []
        for label, mask, law in self.mu_groups:
            whole = np.zeros(len(self.t), dtype=bool)
            whole[self.chosen[mask]] = True
            out.append((label, law, whole))
        out += [(label, law, mask) for label, mask, law in self.k_groups]
        return out

    def outside(self, temperature, unknowns):
        """None when every fluid dof and point lies above 0 K, every law triangle's dofs and points inside its law's
        range, and every P_k above 0; else (label, range or None, the offending value)."""
        T_q = self._at_points(temperature)
        fluid = self.chosen
        for values in (temperature[self.cells[fluid]], T_q[fluid]):
            bad = ~np.isfinite(values) | (values <= 0)
            if np.any(bad):
                return "the ideal gas (T > 0 K)", None, float(values[bad].flat[0])
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            for values in (temperature[self.cells[mask]], T_q[mask]):
                bad = ~np.isfinite(values) | (values <= 0) | (values < lo) | (values > hi)
                if np.any(bad):
                    return label, law.temperature_range, float(values[bad].flat[0])
        unknowns = np.asarray(unknowns, dtype=float)
        if np.any(~np.isfinite(unknowns) | (unknowns <= 0)):
            return "the thermodynamic pressure (P > 0)", None, float(unknowns[~(unknowns > 0)][0])
        return None

    def refuse_prescribed(self, prescribed_temperature):
        """ValueError before any solve for a prescribed temperature at or below 0 K, or outside the range of a law
        on a triangle that uses it, naming the tag (or dof) and the law."""
        def tags_of(value):
            tags = sorted((repr(k) for k, v in prescribed_temperature.items()
                           if np.ndim(v) == 0 and float(v) == float(value)), key=str)
            return ", ".join(tags)
        for dof, value in self.fixed_t.items():
            if not value > 0:
                raise ValueError(f"prescribed_temperature {tags_of(value) or dof} = {value!r} K is at or below 0 K: "
                                 "the ideal gas of the low-Mach solver needs absolute temperatures")
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            dofs = set(np.unique(self.cells[mask]).tolist())
            for dof, value in self.fixed_t.items():
                if dof in dofs and not (lo <= value <= hi):
                    raise ValueError(f"prescribed_temperature {tags_of(value) or dof} = {value!r} K is outside the "
                                     f"range [{lo!r}, {hi!r}] K of {label}")

    # the flow rows -----------------------------------------------------------------------------------
    def _viscous_matrix(self, part, mu_q):
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        rows, cols, vals = [], [], []
        for (c, d), block in _viscous_blocks(fl.gradients, fl.weights * mu_q).items():
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(np.broadcast_to(block, (len(cells), 6, 6)).ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))

    @staticmethod
    def _velocity_fields(part, u_k):
        """u (Tf, Q, 2) and grad u (Tf, Q, 2, 2) [component, derivative] at the part's points."""
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        uc = np.stack([u_k[:n2][cells], u_k[n2:][cells]], axis=-1)
        u_q = np.einsum("qi,tic->tqc", fl.p2_values, uc)
        grad_u = np.einsum("tqid,tic->tqcd", fl.gradients, uc)
        return u_q, grad_u

    def buoyancy_terms(self, part, P, T_k, rho, drho_dP, s):
        """The buoyancy (rho - rho_ref) s g at the part's points (Tf, Q, 2), its T-derivative (Tf, Q, 2) and its
        P_k-derivative (Tf, Q, 2)."""
        g = s * self.g
        rho_ref, drho_ref = self.reference_density(P, part)
        force = (rho - rho_ref)[..., None] * g
        d_t = (-rho / T_k)[..., None] * g
        d_p = (drho_dP - drho_ref)[..., None] * g
        return force, d_t, d_p

    def continuity(self, part, u_q, rho, drho_dT, drho_dP):
        """The weights of the continuity rows int rho u . grad q: (rho, d rho/d T, d rho/d P_k) at the points
        (injection h replaces it)."""
        return rho, drho_dT, drho_dP

    def flow_part(self, part, u_k, p_k, mu, dmu, P, T_k, rho, drho_dP, s, jacobian):
        """The part's momentum and continuity rows, their scales and absolute sizes, and with ``jacobian`` their
        blocks: (d/du, d/dT on the whole T numbering, d/dP_k) of the momentum and of the continuity."""
        fl = part.flow
        cells, n2, n1 = fl.space.cells, fl.n2, fl.n1
        w, N = fl.weights, fl.p2_values
        drho_dT = self.density_slope(rho, T_k)
        u_q, grad_u = self._velocity_fields(part, u_k)
        A = self._viscous_matrix(part, mu)
        fl.weights_rho = w * rho                                   # the inertia rho w_q (oseen and its Newton part)
        Cu = fl.oseen(u_k)
        force, dforce_t, dforce_p = self.buoyancy_terms(part, P, T_k, rho, drho_dP, s)
        f_b = np.zeros(2 * n2)
        size_b = np.zeros(2 * n2)
        rho_ref, _d = self.reference_density(P, part)
        for c in range(2):
            f_b += np.bincount((cells + c * n2).ravel(), weights=np.einsum("tq,qi,tq->ti", w, N, force[..., c]).ravel(),
                               minlength=2 * n2)
            size = np.einsum("tq,qi->ti", w * (np.abs(rho) + np.abs(rho_ref)) * abs(s * self.g[c]), np.abs(N))
            size_b += np.bincount((cells + c * n2).ravel(), weights=size.ravel(), minlength=2 * n2)
        r_u = A @ u_k + Cu @ u_k + fl.B.T @ p_k - fl.load - f_b
        s_u = abs(A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k) + abs(fl.B.T) @ np.abs(p_k) + np.abs(fl.load) \
            + np.abs(f_b)
        c_rho, c_dT, c_dP = self.continuity(part, u_q, rho, drho_dT, drho_dP)
        rows_p, cols_p, vals_p = [], [], []
        for d in range(2):
            local = np.einsum("tq,qi,ta->tai", w * c_rho, N, part.grad1[..., d])      # (Tf, 3, 6)
            rows_p.append(np.repeat(fl.t, 6, axis=1).ravel())
            cols_p.append((np.tile(cells, (1, 3)) + d * n2).ravel())
            vals_p.append(local.ravel())
        D = sp.csr_matrix((np.concatenate(vals_p), (np.concatenate(rows_p), np.concatenate(cols_p))), (n1, 2 * n2))
        r_p = (D @ u_k)[part.free_p]
        s_p = (abs(D) @ np.abs(u_k))[part.free_p]
        out = dict(r_u=r_u[part.free_u], s_u=s_u[part.free_u], a_u=size_b[part.free_u], r_p=r_p, s_p=s_p)
        if not jacobian:
            return out
        J_uu = (A + Cu + fl.newton_part(u_k)).tocsr()
        conv = np.einsum("tqcd,tqd->tqc", grad_u, u_q)                                # (u . grad) u
        flux = _viscous_flux(grad_u)
        rows, cols, vals = [], [], []
        column = np.zeros(2 * n2)
        for c in range(2):
            viscous = np.einsum("tq,tqe,tqie->tqi", w * dmu, flux[:, :, c, :], fl.gradients)
            inertia = np.einsum("tq,qi->tqi", w * drho_dT * conv[..., c], N)
            buoyancy = np.einsum("tq,qi->tqi", w * dforce_t[..., c], N)
            local = np.einsum("tqi,qj->tij", viscous + inertia - buoyancy, N)
            rows.append(np.repeat(cells + c * n2, 6, axis=1).ravel())
            cols.append(np.tile(part.cells_t, (1, 6)).ravel())
            vals.append(local.ravel())
            col = np.einsum("tq,qi->ti", w * (drho_dP * conv[..., c] - dforce_p[..., c]), N)
            column += np.bincount((cells + c * n2).ravel(), weights=col.ravel(), minlength=2 * n2)
        J_ut = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, self.n_t))
        along = np.einsum("tqc,tac->tqa", u_q, part.grad1)                            # u . grad q_a
        local = np.einsum("tq,tqa,qj->taj", w * c_dT, along, N)
        D_t = sp.csr_matrix((local.ravel(), (np.repeat(fl.t, 6, axis=1).ravel(),
                                             np.tile(part.cells_t, (1, 3)).ravel())),
                            (n1, self.n_t))
        d_p = np.bincount(fl.t.ravel(), weights=np.einsum("tq,tqa->ta", w * c_dP, along).ravel(), minlength=n1)
        out.update(J_uu=J_uu, J_ut=J_ut, J_up=column, D=D, D_t=D_t, D_p=d_p)
        return out

    # the heat rows ----------------------------------------------------------------------------------
    def heat_capacity(self, per_part):
        """rho c_p at every point (T, Q) (0 in the solids), its T-derivative, and per part its P_k-derivative
        (Tf_k, Q)."""
        rc = np.zeros(self.w.shape)
        drc = np.zeros(self.w.shape)
        drc_p = []
        for part, (P, T_k, rho, drho_dP) in zip(self.parts, per_part):
            e_rho, e_dT, e_dP = self.energy_density(rho, self.density_slope(rho, T_k), drho_dP, part)
            whole = self.chosen[part.triangles]
            rc[whole] = part.cp[:, None] * e_rho
            drc[whole] = part.cp[:, None] * e_dT
            drc_p.append(part.cp[:, None] * e_dP)
        return rc, drc, drc_p

    def _conductivity_tangent(self, temperature, dk_q):
        dT = np.einsum("tqjd,tj->tqd", self.dphi, temperature[self.cells])
        local = np.einsum("tq,tqd,tqid,qj->tij", self.w * dk_q, dT, self.dphi, self.phi, optimize=True)
        return self._matrix(local)

    def heat_terms(self, u, temperature, k_q, dk_q, rc, drc, drc_p, jacobian=True):
        """(K, C, S, F_supg[, J_TT without H, dR_T/du, dR_T/dP_k per part (n_t,)]) with k and rho c_p at the points."""
        u_local = self._velocity_local(u)
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        stream = np.einsum("tqc,tqjc->tqj", u_q, self.dphi)
        T_local = temperature[self.cells]
        dT = np.einsum("tqjd,tj->tqd", self.dphi, T_local)
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)
        u_grad_T = np.einsum("tqc,tqc->tq", u_q, dT)
        K = self._matrix(np.einsum("tq,tq,tqid,tqjd->tij", k_q, self.w, self.dphi, self.dphi, optimize=True))
        advection = np.einsum("tq,qi,tqj->tij", self.w * rc, self.phi, stream, optimize=True)
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc.mean(axis=1), k_q.mean(axis=1), 2)       # lagged: not differentiated
            grad_dot = np.einsum("tqd,tqjd->tqj", dT, self.dphi)
            operator = rc[..., None] * stream - k_q[..., None] * self.lap[:, None, :] - dk_q[..., None] * grad_dot
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator, optimize=True)
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q, optimize=True)
        else:
            tau = None
            supg = np.zeros_like(advection)
            supg_load = np.zeros((len(self.t), 6))
        C, S = self._matrix(advection), self._matrix(supg)
        F_supg = np.bincount(self.cells.ravel(), weights=supg_load.ravel(), minlength=self.n_t)
        if not jacobian:
            return K, C, S, F_supg
        basis = self.phi
        # d/dT of the advection through rho c_p: int d(rho c_p)/dT phi_j (u . grad T) phi_i
        d_rc = np.einsum("tq,qi,qj->tij", self.w * drc * u_grad_T, self.phi, self.phi, optimize=True)
        d_adv = [np.einsum("tq,qi,qj,tq->tij", self.w * rc, self.phi, self.phi, dT[..., c], optimize=True)
                 for c in range(2)]
        if tau is not None:
            operator_j = (rc[..., None] * stream - k_q[..., None] * self.lap[:, None, :]
                          - (dk_q * lap_T[:, None])[..., None] * basis[None] - 2 * dk_q[..., None] * grad_dot
                          + (drc * u_grad_T)[..., None] * basis[None])
            supg_j = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator_j, optimize=True)
            strong = rc * u_grad_T - k_q * lap_T[:, None] - dk_q * np.einsum("tqd,tqd->tq", dT, dT) - self.q
            d_supg = [np.einsum("t,tq,qj,tqi,tq->tij", tau, self.w, self.phi, self.dphi[..., c], strong, optimize=True)
                      + np.einsum("t,tq,tqi,qj,tq->tij", tau, self.w * rc, stream, self.phi, dT[..., c], optimize=True)
                      for c in range(2)]
        else:
            supg_j = np.zeros_like(advection)
            d_supg = [0.0, 0.0]
        J_TT = (K + self._conductivity_tangent(temperature, dk_q) + C + self._matrix(supg_j + d_rc)).tocsr()
        D = sp.hstack([self._matrix(d_adv[c] + d_supg[c]) for c in range(2)]).tocsr()
        columns = []
        for part, dcp in zip(self.parts, drc_p):
            whole = self.chosen[part.triangles]
            weight = self.w[whole] * dcp * u_grad_T[whole]
            local = np.einsum("tq,qi->ti", weight, self.phi)
            if tau is not None:
                local = local + np.einsum("t,tq,tqi->ti", tau[whole], weight, stream[whole])
            columns.append(np.bincount(self.cells[whole].ravel(), weights=local.ravel(), minlength=self.n_t))
        return K, C, S, F_supg, J_TT, (D @ self.P).tocsr(), columns

    # the residual -----------------------------------------------------------------------------------
    def residual(self, u, pressure, unknowns, temperature, s, jacobian=False):
        """(normalized residual, residual vector[, Jacobian]) at the fraction s of gravity: rows momentum (per part),
        continuity (per part), heat, mass (per P_k unknown); columns u, p, T, P_k."""
        T_q, mu_q, dmu_q, k_q, dk_q, per_part = self.evaluate(unknowns, temperature)
        flows = []
        for part, (P, T_k, rho, drho_dP) in zip(self.parts, per_part):
            u_k, p_k = u[self.velocity_slice(part)], pressure[self.pressure_slice(part)]
            flows.append(self.flow_part(part, u_k, p_k, mu_q[part.triangles], dmu_q[part.triangles], P, T_k, rho,
                                        drho_dP, s, jacobian))
        rc, drc, drc_p = self.heat_capacity(per_part)
        heat = self.heat_terms(u, temperature, k_q, dk_q, rc, drc, drc_p, jacobian)
        K, C, S, F_supg = heat[:4]
        A_T = (K + C + S + self.H).tocsr()
        rhs = self.F + F_supg + self.Bc - self.G
        anchor = self.anchor
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        absolute_t = abs(A_T) @ np.abs(temperature) + np.abs(rhs) + np.abs(held)
        self.heat_absolute = float(np.sum(absolute_t))
        absolute_t = absolute_t[self.free_t]
        # the mass rows, one per P_k unknown, relative to the prescribed mass
        r_m, s_m, mass_t, mass_p = [], [], [], []
        for j, (parts, _states) in enumerate(self.unknowns):
            total = sum(float(np.sum(self.parts[k].flow.weights * per_part[k][2])) for k in parts)
            r_m.append(total - self.fill_mass[j])
            s_m.append(self.fill_mass[j])
            if jacobian:
                row = np.zeros(self.n_t)
                dp = 0.0
                for k in parts:
                    part, (P, T_k, rho, drho_dP) = self.parts[k], per_part[k]
                    w = part.flow.weights
                    row += np.bincount(part.cells_t.ravel(), weights=np.einsum("tq,qj->tj", w * (-rho / T_k),
                                                                                  self.phi).ravel(), minlength=self.n_t)
                    dp += float(np.sum(w * drho_dP))
                mass_t.append(row)
                mass_p.append(dp)
        tolerance = max(self.tolerance, FACTOR * float(np.finfo(float).eps))
        groups = []
        for f in flows:
            groups += [(f["r_u"], f["s_u"], f["a_u"]), (f["r_p"], f["s_p"], np.abs(f["s_p"]))]
        groups.append((r_t[self.free_t], s_t[self.free_t], absolute_t))
        for r, m in zip(r_m, s_m):
            groups.append((np.array([r]), np.array([m]), np.array([m])))
        norm = max(floored_ratio(r, sc, a, tolerance) for r, sc, a in groups)
        own = [floored_ratio(r, sc, np.zeros(1), tolerance) for r, sc, _a in groups]
        self.own_norm = max(own)
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > tolerance],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        self.heat_floor_excess = floor_excess(s_t[self.free_t], absolute_t, TOLERANCE)
        self.part_norms = [max(floored_ratio(f["r_u"], f["s_u"], f["a_u"], tolerance),
                               floored_ratio(f["r_p"], f["s_p"], np.abs(f["s_p"]), tolerance)) for f in flows]
        self.mass_norms = [abs(r) / m for r, m in zip(r_m, s_m)]
        vector = np.concatenate([f["r_u"] for f in flows] + [f["r_p"] for f in flows] + [r_t[self.free_t]]
                                + [np.array(r_m, dtype=float)])
        if not jacobian:
            return norm, vector
        J_TT, dT_du, heat_columns = heat[4:]
        fu, ft = self.free_u, self.free_t
        J_uu = _common.diagonal([f["J_uu"][part.free_u][:, part.free_u] for part, f in zip(self.parts, flows)])
        B = _common.diagonal([part.flow.B.tocsr()[part.free_p][:, part.free_u] for part in self.parts])
        D = _common.diagonal([f["D"][part.free_p][:, part.free_u] for part, f in zip(self.parts, flows)])
        J_ut = _common.stacked([f["J_ut"] for f in flows]).tocsr()[fu][:, ft]
        D_t = _common.stacked([f["D_t"][part.free_p] for part, f in zip(self.parts, flows)]).tocsr()[:, ft]
        n_pk = self.n_pk
        blocks = [[J_uu, B.T, J_ut], [D, None, D_t],
                  [dT_du[ft][:, fu], None, (J_TT + self.H).tocsr()[ft][:, ft]]]
        if n_pk:
            u_cols = np.zeros((len(fu), n_pk))
            p_cols = np.zeros((len(self.free_p), n_pk))
            t_cols = np.zeros((len(ft), n_pk))
            for k, (part, f) in enumerate(zip(self.parts, flows)):
                j = self.owner[k]
                if j is None:
                    continue
                full_u = np.zeros(self.n_u)
                full_u[self.velocity_slice(part)] = f["J_up"]
                u_cols[:, j] += full_u[fu]
                full_p = np.zeros(self.n_p)
                full_p[self.pressure_slice(part)] = f["D_p"]
                p_cols[:, j] += full_p[self.free_p]
                t_cols[:, j] += heat_columns[k][ft]
            rows_t = sp.csr_matrix(np.array(mass_t)[:, ft])
            blocks[0].append(sp.csr_matrix(u_cols))
            blocks[1].append(sp.csr_matrix(p_cols))
            blocks[2].append(sp.csr_matrix(t_cols))
            blocks.append([None, None, rows_t, sp.csr_matrix(np.diag(mass_p))])
        return norm, vector, sp.bmat(blocks, format="csc")

    def advance(self, u, pressure, unknowns, temperature, step):
        """The full step, halved (at most MAX_HALVINGS times) while the trial state is not admissible."""
        fraction = 1.0
        for _ in range(MAX_HALVINGS + 1):
            trial = self.update(u, pressure, unknowns, temperature, fraction * step)
            bad = self.outside(trial[3], trial[2])
            if bad is None:
                return trial
            self.halved = bad                       # the last step halved, for the error message
            fraction /= 2
        label, bounds, value = bad
        where = "" if bounds is None else f" [{bounds[0]!r}, {bounds[1]!r}] K"
        raise _LawRefusal(f"a Newton step left the admissible states{where} of {label} after {MAX_HALVINGS} "
                          f"halvings (a trial value of {value!r})")

    # results ----------------------------------------------------------------------------------------
    def heat_result(self, u, unknowns, temperature):
        """The heat rows with k and rho c_p frozen at the converged state, solved once more for T, and their
        consistent reactions (a ConjugateHeatResult)."""
        _T_q, _mu, _dmu, k_q, dk_q, per_part = self.evaluate(unknowns, temperature)
        rc, drc, drc_p = self.heat_capacity(per_part)
        K, C, S, F_supg = self.heat_terms(u, temperature, k_q, dk_q, rc, drc, drc_p, jacobian=False)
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
        solved = increment + anchor
        residual = A @ increment - rhs
        reaction = np.zeros(self.n_t)
        reaction[fixed] = residual[fixed]
        advective = (C + S) @ increment - F_supg
        convective = self.H @ increment - (self.Bc - held) if with_convection else None
        u_local = self._velocity_local(u)
        # int rho c_p u . grad T = exterior + divergence + interior jump, exactly at the points: rho c_p T = c_p P / R
        # is constant over a part, so the edge terms are (c_p P / R) int u . n and the divergence term
        # -int T div(rho c_p u), with div(rho c_p u) = rho c_p (div u - u . grad T / T)
        level = np.zeros(len(self.t))
        for part, (P, _T_k, _rho, _d) in zip(self.parts, per_part):
            level[self.chosen[part.triangles]] = part.cp * P / part.gas
        exterior_local = exterior_mask(self.t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = local_edges(self.t)[tri_index, local_index]
        exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

        def tagged(tag, name):
            return tag_edges(self.mesh, exterior_oriented, exterior_key, tag, name)
        div_u = np.einsum("tqid,tid->tq", self.dphi, u_local)
        T_local = solved[self.cells]
        T_pt = np.einsum("qi,ti->tq", self.phi, T_local)
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        grad_T = np.einsum("tqjd,tj->tqd", self.dphi, T_local)
        safe = np.where(T_pt > 0, T_pt, 1.0)
        rc_s = np.zeros(self.w.shape)
        rc_s[self.chosen] = level[self.chosen, None] / safe[self.chosen]        # rho c_p at the solved temperature
        divergence = -float(np.sum(self.w * T_pt * rc_s * (div_u - np.einsum("tqc,tqc->tq", u_q, grad_T) / safe)))
        _div, exterior_total, jump, by_tag = enthalpy_terms(self.mesh, self.p, self.t, level, self.w, div_u, self.phi,
                                                            np.ones_like(T_local), u_local, 2, tagged)
        centre = np.full((1, 3), 1 / 3)
        gradient = np.einsum("tad,ta->td", _p2.basis_gradients(self.grad, centre)[:, 0], T_local)
        T_c = np.einsum("i,ti->t", _p2.basis(centre)[0], T_local)
        k_c, _dk = self.conductivity(T_c[:, None])
        u_c = np.einsum("i,tic->tc", _p2.basis(centre)[0], u_local)
        speed = np.linalg.norm(u_c, axis=1)
        projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
        h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
        rc_c = np.zeros(len(self.t))
        fluid = self.chosen
        rc_c[fluid] = level[fluid] / np.where(T_c[fluid] > 0, T_c[fluid], 1.0)
        peclet = rc_c * speed * h_stream / (2 * k_c[:, 0])

        def ro(a):
            return None if a is None else readonly_copy(a)
        return ConjugateHeatResult(
            temperature=ro(solved), edges=ro(self.space.edges), element_order=2, stabilization=self.stabilization,
            heat_flux=ro(-k_c[:, 0][:, None] * gradient), generated_heat_rate_per_depth=ro(self.F),
            residual_heat_rate_per_depth=ro(residual), reaction_heat_rate_per_depth=ro(reaction),
            outward_prescribed_heat_rate_per_depth=ro(self.G) if self.flux_input is not None else None,
            ambient_convective_heat_rate_per_depth=ro(self.Bc) if with_convection else None,
            outward_convective_heat_rate_per_depth=ro(convective), advective_heat_rate_per_depth=ro(advective),
            outward_enthalpy_flow_per_depth=MappingProxyType(by_tag),
            exterior_enthalpy_outflow_per_depth=exterior_total,
            velocity_divergence_heat_rate_per_depth=divergence, interior_jump_heat_rate_per_depth=jump,
            peclet_number=ro(peclet))

    def property_ranges(self, temperature, unknowns):
        _T_q, mu_q, _dmu, k_q, _dk, _pp = self.evaluate(unknowns, temperature)
        fl, mesh = self.fluid, self.mesh
        mu = {name: (float(mu_q[fl.regions == r].min()), float(mu_q[fl.regions == r].max()))
              for r, name in enumerate(fl.region_names) if np.any(np.asarray(fl.regions) == r)}
        k = {name: (float(k_q[mesh.regions == r].min()), float(k_q[mesh.regions == r].max()))
             for r, name in enumerate(mesh.region_names) if np.any(np.asarray(mesh.regions) == r)}
        return mu, k

    def at_part_means(self, unknowns, temperature):
        """Set rho, mu, k, rho_c and beta per fluid triangle to each part's mean density and the laws at its mean
        temperature (the Rayleigh estimate and the turbulence and at-rest warnings read them); (mean T, mean rho)
        per part."""
        T_q = self._at_points(temperature)
        level = T_q.copy()
        means = []
        rho_f = np.empty(len(self.fluid.triangles))
        for k, part in enumerate(self.parts):
            whole = self.chosen[part.triangles]
            w = self.w[whole]
            t_mean = float(np.sum(w * T_q[whole]) / np.sum(w))
            P = self.part_pressure(k, unknowns)
            rho_mean = float(np.sum(w * _density(P, part.gas[:, None], T_q[whole])) / np.sum(w))
            level[whole] = t_mean
            rho_f[part.triangles] = rho_mean
            means.append((t_mean, rho_mean))
        regions = np.asarray(self.mesh.regions)
        for r in range(len(self.mesh.region_names)):
            tri = np.setdiff1d(np.flatnonzero(regions == r), self.chosen)
            if len(tri):
                level[tri] = float(np.sum(self.w[tri] * T_q[tri]) / np.sum(self.w[tri]))
        mu, _dmu = self.viscosity(level[self.chosen])
        k, _dk = self.conductivity(level)
        self.mu_f, self.k = mu[:, 0].copy(), k[:, 0].copy()
        self.rho_f = rho_f
        self.rho_c = self.rho_c.copy()
        self.rho_c[self.chosen] = rho_f * self.cp_f
        self.beta = 1.0 / level[self.chosen, 0]
        return means


# -- Newton and continuation ------------------------------------------------------------------------

def _newton(system, state, s, iterations):
    u, pressure, unknowns, temperature = state
    history = []
    norm, vector, J = system.residual(u, pressure, unknowns, temperature, s, jacobian=True)
    history.append(norm)
    own = [system.own_norm]

    def at_its_rounding():
        return norm <= TOLERANCE and system.rounding_multiple <= STOP_NOISE
    stop, lu = None, None
    for it in range(iterations):
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())
        if stop is not None:
            break
        if it >= STALL_AFTER and norm > STALL_DROP * history[0]:
            break
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            step, lu = system.newton_step(splu, J, vector)
            entries = J.nnz                              # of the factored J: a sum that cancels leaves the next one without it
        except RuntimeError:
            break
        u, pressure, unknowns, temperature = system.advance(u, pressure, unknowns, temperature, step)
        u, pressure = system.without_flow_forcing(u, pressure, s)   # g = 0: the exact u = 0, p = 0
        norm, vector, J = system.residual(u, pressure, unknowns, temperature, s, jacobian=True)
        history.append(norm)
        own.append(system.own_norm)
    if stop is None:
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())
    if lu is not None:
        system.factor_fill = float(lu.L.nnz + lu.U.nnz) / max(entries, 1)
    system.stopped_at_rounding = stop == STOP_ROUNDING
    system.stop_rounding_multiple = system.rounding_multiple if system.stopped_at_rounding else 0.0
    return (u, pressure, unknowns, temperature), history, stop is not None


def _solved(system, start, steps_limit, newton_iterations):
    path = []
    state, history, ok = _newton(system, start, 1.0, newton_iterations)
    part_norms = list(system.part_norms)
    path.append((1.0, len(history) - 1, history[-1], ok))
    reached = 1.0 if ok else 0.0
    last = state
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
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}){where}; raise "
            "continuation_steps or newton_iterations, start from a solution at lower gravity (initial=...), or the "
            "flow may have no steady solution here" + _halving_note(system), reached, path[-1][2], path)
        u, pressure, unknowns, temperature = last
        velocity, p_fluid, edges = system.to_fluid(u, pressure)
        error.last = MappingProxyType({"velocity": readonly_copy(velocity), "velocity_edges": readonly_copy(edges),
                                       "pressure": readonly_copy(p_fluid), "temperature": readonly_copy(temperature),
                                       "thermodynamic_pressure": tuple(system.part_pressure(k, unknowns)
                                                                       for k in range(len(system.parts)))})
        raise error
    u, pressure, unknowns, temperature = state
    pressure = system.zero_mean(pressure)
    return _result(system, u, pressure, unknowns, temperature, history, path, steps_limit)


def _halving_note(system):
    """The error's note when a Newton step was halved because a trial state was not admissible."""
    halved = getattr(system, "halved", None)
    if halved is None:
        return ""
    label, bounds, value = halved
    where = "" if bounds is None else f" the range [{bounds[0]!r}, {bounds[1]!r}] K of"
    return (f"; Newton steps were halved because a trial value ({value!r}) left{where} {label}: the solution may lie "
            "outside it (widen the law's range or check the boundary data)")


# -- inputs ------------------------------------------------------------------------------------------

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


def _per_part(parts, value, name, positive=True):
    """{part index: value} of a scalar (every part) or a {fluid region: value} mapping (the parts holding those
    regions; the regions of one part must agree); None is {}."""
    if value is None:
        return {}
    if isinstance(value, Mapping):
        out = {}
        named = set()
        for k, part in enumerate(parts):
            values = {r: value[r] for r in part.region_names if r in value}
            named.update(values)
            if not values:
                continue
            numbers = {finite_scalar(v, f"{name}[{r!r}]") for r, v in values.items()}
            if len(numbers) > 1:
                raise ValueError(f"{name}: the regions of {part.label(k)} are one enclosed part with one value; got "
                                 f"{sorted(numbers)}")
            out[k] = numbers.pop()
        unknown = sorted(set(value) - named, key=str)
        if unknown:
            raise ValueError(f"{name}: {unknown} are not fluid regions")
    else:
        number = finite_scalar(value, name)
        out = {k: number for k in range(len(parts))}
    for k, v in out.items():
        if positive and not v > 0:
            raise ValueError(f"{name} must be > 0 (of {parts[k].label(k)}: {v!r})")
    return out


def _refuse_through_flow(system, prescribed_velocity):
    """ValueError for a prescribed velocity with a normal component on any fluid edge (an inlet or an outlet), naming
    its tag: the weak continuity -int rho u . grad q has no boundary term, which is exact only when u . n = 0 on the
    whole boundary, so a prescribed through-flow would be forced to zero mass flux inside. A tangential wall velocity
    (a moving lid) is allowed."""
    for k, part in enumerate(system.parts):
        fl = part.flow
        u = np.zeros(2 * fl.n2)
        if len(fl.fixed):
            values = np.array([fl.held[d] for d in fl.fixed.tolist()], dtype=float)
            u[fl.fixed], u[fl.fixed + fl.n2] = values[:, 0], values[:, 1]
        swept = fl.swept(u)
        if not swept > 0:
            continue
        for tag in prescribed_velocity:
            if tag not in fl.mesh.boundary_edges and tag not in fl.mesh.boundary:
                continue
            edges = fl.tag_edges(tag, "prescribed_velocity")
            if not len(edges):
                continue
            crossing = fl.boundary_flux(u, edges, absolute=True)
            if crossing > 1e-9 * swept:
                raise ValueError(f"prescribed_velocity {tag!r} of {part.label(k)} crosses the boundary (int |u . n| ds "
                                 f"= {crossing:.3e} m^2/s per metre of depth): an inlet or outlet is an open boundary, "
                                 f"and {OPEN}. The weak continuity has no boundary term, so a prescribed through-flow "
                                 "would be forced to zero mass flux; a wall may move only along itself")


def _without_fluid_conductivity(mesh, names, k_input):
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


def solve_low_mach_buoyant_flow(mesh, *, fluid_regions, dynamic_viscosity, specific_heat_capacity,
                                specific_gas_constant, reference_temperature, gravitational_acceleration,
                                thermal_conductivity=None, prandtl_number=None, fill_absolute_pressure=None,
                                fill_temperature=None, thermodynamic_pressure=None, prescribed_velocity=None,
                                prescribed_temperature=None, inward_heat_flux=None, convection=None,
                                heat_source_density=None, body_force_density=None, stabilization="supg", initial=None,
                                continuation_steps=None, newton_iterations=NEWTON_ITERATIONS, **unsupported):
    """Solve 2D steady laminar low-Mach convection of an ideal gas in enclosed fluid parts, with conduction in the
    solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s). Each
        edge-connected part of the fluid must be enclosed: prescribed_velocity on its whole boundary (walls (0, 0),
        tangential lids); the fluid–solid interface is no-slip. An open boundary is refused, and so is a prescribed
        velocity with a normal component (an inlet or an outlet).
    dynamic_viscosity mu (Pa s): a constant, a galerkin.property_laws.SutherlandLaw or TemperatureLaw (or a
        galerkin.thermal.ThermalConductivityModel), alone or {fluid region: ...}.
    thermal_conductivity k (W/(m K)): the same forms, alone or {region: ...}; or prandtl_number Pr > 0 (scalar or
        {fluid region: value}) for the fluid's k(T) = mu(T) c_p / Pr, thermal_conductivity then naming the solid
        regions only.
    specific_heat_capacity c_p and specific_gas_constant R (J/(kg K), c_p > R; scalars or {fluid region: value}):
        rho = P_k / (R T), and gamma = c_p / (c_p - R) enters only the Mach number.
    fill_absolute_pressure (Pa) and fill_temperature (K): the state at which each part was sealed, its mass
        m_k = P_fill |Omega_k| / (R T_fill); scalars (every part not vented) or {fluid region: value}.
    thermodynamic_pressure (Pa): P_k given for the parts it names ({fluid region: value}, or a scalar for every
        part): a vented part, without fill data and without a mass row.
    reference_temperature T_ref (K): rho_ref = P_k / (R T_ref) of the buoyancy (rho - rho_ref) g, which in an
        enclosed part shifts only p. gravitational_acceleration g (m/s^2, a 2-vector).
    prescribed_temperature, inward_heat_flux, convection, heat_source_density, stabilization ("supg" or "none"):
        as galerkin.conjugate_heat (element_order 2); temperatures in K, above 0. body_force_density: an extra force
        N/m^3 on the fluid, as galerkin.buoyant_flow.
    initial: an earlier LowMachBuoyantFlowResult on the same mesh to start from. continuation_steps (default 8) and
        newton_iterations (default 30): as galerkin.buoyant_flow.

    mass_density and isobaric_expansion_coefficient are refused (TypeError): the ideal gas fixes both. Raises
    galerkin.buoyant_flow.BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 at full
    gravity (also when a law refuses an iterate, with the law's refusal as its cause, or a step stays outside the
    admissible states after 30 halvings), and ValueError for invalid input.
    """
    for name in ("mass_density", "isobaric_expansion_coefficient"):
        if name in unsupported:
            raise TypeError(f"{name} is not an input of the low-Mach solver: the ideal gas fixes both the density "
                            "(P / (R T)) and the expansion coefficient (1 / T)")
    if unsupported:
        raise TypeError(f"solve_low_mach_buoyant_flow() got an unexpected keyword argument {sorted(unsupported)[0]!r}")
    system, start, steps_limit = _prepared(
        mesh, fluid_regions, dynamic_viscosity, specific_heat_capacity, specific_gas_constant, reference_temperature,
        gravitational_acceleration, thermal_conductivity, prandtl_number, fill_absolute_pressure, fill_temperature,
        thermodynamic_pressure, prescribed_velocity, prescribed_temperature, inward_heat_flux, convection,
        heat_source_density, body_force_density, stabilization, initial, continuation_steps, newton_iterations)
    try:
        return _solved(system, start, steps_limit, newton_iterations)
    except _LawRefusal as exc:
        raise BuoyantFlowConvergenceError(f"Newton stopped: {exc}", 0.0, float("nan"), ()) from (exc.__cause__ or exc)


def _prepared(mesh, fluid_regions, dynamic_viscosity, specific_heat_capacity, specific_gas_constant,
              reference_temperature, gravitational_acceleration, thermal_conductivity, prandtl_number,
              fill_absolute_pressure, fill_temperature, thermodynamic_pressure, prescribed_velocity,
              prescribed_temperature, inward_heat_flux, convection, heat_source_density, body_force_density,
              stabilization, initial, continuation_steps, newton_iterations):
    """(system, start state, continuation step limit) of solve_low_mach_buoyant_flow's validated inputs."""
    for name, value in (("dynamic_viscosity", dynamic_viscosity), ("thermal_conductivity", thermal_conductivity),
                        ("prandtl_number", prandtl_number), ("specific_heat_capacity", specific_heat_capacity),
                        ("specific_gas_constant", specific_gas_constant),
                        ("fill_absolute_pressure", fill_absolute_pressure), ("fill_temperature", fill_temperature),
                        ("thermodynamic_pressure", thermodynamic_pressure),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh) or mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must be a galerkin.mesh.Mesh with named regions")
    for name, value, what in (("prescribed_velocity", prescribed_velocity, "velocities (m/s)"),
                              ("prescribed_temperature", prescribed_temperature, "temperatures (K)"),
                              ("inward_heat_flux", inward_heat_flux, "inward heat fluxes (W/m^2)"),
                              ("convection", convection, "(heat_transfer_coefficient, ambient_temperature) pairs")):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary tags to {what}, such as {{'left': ...}}; got "
                             f"{type(value).__name__}")
    for other, value in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        _common.refuse_two_conditions("prescribed_temperature", prescribed_temperature, other, value)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if prescribed_temperature is None:
        prescribed_temperature = {}
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    if not t_ref > 0:
        raise ValueError("reference_temperature must be > 0 K (an absolute temperature)")
    g = _vector2(gravitational_acceleration, "gravitational_acceleration")
    steps_limit = CONTINUATION_STEPS if continuation_steps is None else continuation_steps
    if isinstance(steps_limit, (bool, np.bool_)) or not isinstance(steps_limit, (int, np.integer)) or steps_limit < 1:
        raise ValueError("continuation_steps must be an int >= 1 (the largest number of gravity steps)")
    if isinstance(newton_iterations, (bool, np.bool_)) or not isinstance(newton_iterations, (int, np.integer)) \
            or newton_iterations < 1:
        raise ValueError("newton_iterations must be an int >= 1")
    names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
    mu_input, mu_laws = _split_laws(dynamic_viscosity, "dynamic_viscosity")
    k_input, k_laws = _split_laws(thermal_conductivity, "thermal_conductivity")
    if prandtl_number is not None:
        k_input = _without_fluid_conductivity(mesh, names, k_input)
    elif thermal_conductivity is None:
        raise ValueError("thermal_conductivity is required (or prandtl_number for the fluid regions, with "
                         "thermal_conductivity for the solid regions)")
    rho_c = {n: (1.0 if n in names else 0.0) for n in mesh.region_names}      # placeholders: rho c_p is at the points
    system = _System(mesh, fluid_regions, 1.0, mu_input, 0.0, k_input, rho_c, t_ref, g, prescribed_velocity, None,
                     prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                     body_force_density)
    for k, part in enumerate(system.parts):
        if not part.gauge:
            raise ValueError(f"{part.label(k)} has an edge with no prescribed velocity: {OPEN} (prescribe the "
                             "velocity on the whole boundary of every fluid part)")
    _refuse_through_flow(system, prescribed_velocity or {})
    gas = _common.fluid_property(system.fluid, specific_gas_constant, "specific_gas_constant", positive=True)
    cp = _common.fluid_property(system.fluid, specific_heat_capacity, "specific_heat_capacity", positive=True)
    if np.any(cp <= gas):
        raise ValueError("specific_heat_capacity must exceed specific_gas_constant (gamma = c_p / (c_p - R) > 1)")
    prandtl = None if prandtl_number is None else _common.fluid_property(system.fluid, prandtl_number,
                                                                         "prandtl_number", positive=True)
    given = _per_part(system.parts, thermodynamic_pressure, "thermodynamic_pressure")
    fill_p = _per_part(system.parts, fill_absolute_pressure, "fill_absolute_pressure")
    fill_t = _per_part(system.parts, fill_temperature, "fill_temperature")
    for k in given:
        for name, value, fill in (("fill_absolute_pressure", fill_absolute_pressure, fill_p),
                                  ("fill_temperature", fill_temperature, fill_t)):
            if k in fill and (isinstance(value, Mapping) or len(given) == len(system.parts)):
                raise ValueError(f"{system.parts[k].label(k)} is named in thermodynamic_pressure and has {name}: a "
                                 "part's P is either given (vented) or fixed by its fill state, not both")
    fill = {}
    for k, part in enumerate(system.parts):
        if k in given:
            continue
        if k not in fill_p or k not in fill_t:
            raise ValueError(f"{part.label(k)} needs fill_absolute_pressure and fill_temperature (the state at which "
                             "it was sealed, which fixes its mass), or thermodynamic_pressure for a vented part")
        fill[k] = (fill_p[k], fill_t[k])
    system.setup(mu_laws, k_laws, prandtl, cp, gas, t_ref, fill, given)
    system.refuse_prescribed(prescribed_temperature)
    u0, p0, _m0, t0 = system.held_state()
    start = (u0, p0, system.start_pressures(), t0)
    if initial is not None:
        if not isinstance(initial, LowMachBuoyantFlowResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.n_fluid_dofs, 2):
            raise ValueError("initial must be a LowMachBuoyantFlowResult of the same mesh and fluid regions")
        u, pressure = system.from_fluid(np.asarray(initial.velocity, dtype=float),
                                        np.asarray(initial.pressure, dtype=float))
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        unknowns = np.array([initial.thermodynamic_pressure[parts[0]] for parts, _s in system.unknowns], dtype=float)
        start = (u, pressure, unknowns, temperature)
    bad = system.outside(start[3], start[2])
    if bad is not None:
        raise ValueError(f"the start state {bad[2]!r} (the mean prescribed or ambient temperature, the fill "
                         f"pressure, or initial=) is not admissible for {bad[0]}")
    system.factor_fill = float("nan")
    return system, start, steps_limit


# -- results -----------------------------------------------------------------------------------------

def _tag_heat_rates(system, prescribed_temperature, reaction):
    """{prescribed temperature tag: the sum of its dofs' reactions} (a dof on two tags counts for the first)."""
    exterior_local = exterior_mask(system.t)
    tri_index, local_index = np.nonzero(exterior_local)
    ab = local_edges(system.t)[tri_index, local_index]
    exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
    exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}
    seen, out = set(), {}
    for tag in prescribed_temperature:
        if not isinstance(tag, str) or tag not in system.mesh.boundary_edges:
            continue
        rows = tag_edges(system.mesh, exterior_oriented, exterior_key, tag, "prescribed_temperature")
        dofs = set(rows[:, :2].ravel().tolist())
        dofs.update(system.space.edge_dof[(min(a, b), max(a, b))] for a, b in rows[:, :2].tolist())
        dofs = sorted(d for d in dofs if d in system.fixed_t and d not in seen)
        seen.update(dofs)
        out[tag] = float(np.sum(reaction[dofs])) if dofs else 0.0
    return out


def _result(system, u, pressure, unknowns, temperature, history, path, steps_limit):
    mesh = system.mesh
    whole = system.P @ u
    velocity_whole = np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1)
    heat = system.heat_result(u, unknowns, temperature)
    mu_range, k_range = system.property_ranges(temperature, unknowns)
    _T_q, _mu, _dmu, _k, _dk, per_part = system.evaluate(unknowns, temperature)
    masses = tuple(float(np.sum(part.flow.weights * rho)) for part, (_P, _T, rho, _d) in zip(system.parts, per_part))
    pressures = tuple(system.part_pressure(k, unknowns) for k in range(len(system.parts)))
    fill_mass = []
    for k in range(len(system.parts)):
        j = system.owner[k]
        fill_mass.append(None if j is None or len(system.unknowns[j][0]) != 1 else float(system.fill_mass[j]))
    agreement = float(np.max(np.abs(np.asarray(heat.temperature) - temperature))
                      / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    gen = float(np.sum(heat.generated_heat_rate_per_depth))
    reaction = float(np.sum(heat.reaction_heat_rate_per_depth))
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else float(
        np.sum(heat.outward_prescribed_heat_rate_per_depth))
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(heat.outward_convective_heat_rate_per_depth))
    outflow = float(heat.exterior_enthalpy_outflow_per_depth)
    gross_conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(np.abs(heat.outward_convective_heat_rate_per_depth))) / 2
    terms = [gen, reaction, flux, conv, outflow, float(np.sum(np.abs(heat.reaction_heat_rate_per_depth))) / 2,
             gross_conv]
    # and the heat rows' rounding (BALANCE_ROUNDING): water or air at one temperature has every term at rounding
    terms.append(np.finfo(float).eps * system.heat_absolute / _common.BALANCE_ROUNDING)
    balance = abs(gen + reaction - flux - conv - outflow) / max(max(abs(x) for x in terms), np.finfo(float).tiny)
    # the fluid's state at its P2 dofs (the velocity's): density and Mach number
    velocity, pressure_f, velocity_edges = system.to_fluid(u, pressure)
    density = np.zeros(system.n_fluid_dofs)
    mach, hydrostatic, warnings = [], [], []
    g_abs = float(np.linalg.norm(system.g))
    direction = system.g / g_abs if g_abs > 0 else np.array([0.0, -1.0])
    T_solved = np.asarray(heat.temperature)
    for k, part in enumerate(system.parts):
        fl = part.flow
        T_dofs = T_solved[part.dof_map]
        gas = np.zeros(fl.n2)
        cp = np.zeros(fl.n2)
        for c in range(6):
            gas[fl.space.cells[:, c]] = part.gas
            cp[fl.space.cells[:, c]] = part.cp
        rho = _density(pressures[k], gas, T_dofs)
        density[system.fluid_dofs(part)] = rho
        speed = np.linalg.norm(velocity[system.fluid_dofs(part)], axis=1)
        gamma = cp / (cp - gas)
        mach.append(float(np.max(speed / np.sqrt(gamma * gas * T_dofs))))
        extent = float(np.ptp(fl.mesh.nodes @ direction))
        hydrostatic.append(masses[k] / part.area * g_abs * extent / pressures[k])
        label = part.label(k)
        if mach[-1] > MACH_LIMIT:
            warnings.append(f"low-Mach assumption: the largest Mach number |u| / sqrt(gamma R T) of {label} is "
                            f"{mach[-1]:.3g} (above {MACH_LIMIT:g}); the low-Mach model neglects the hydrodynamic "
                            "pressure in the equation of state, which is then no longer small")
        if hydrostatic[-1] > HYDROSTATIC_LIMIT:
            warnings.append(f"hydrostatic compressibility: rho g H / P of {label} is {hydrostatic[-1]:.3g} (above "
                            f"{HYDROSTATIC_LIMIT:g}, H its extent along g); the model's uniform thermodynamic "
                            "pressure leaves out the hydrostatic change of the density over the part")
        t_max, t_min = float(np.max(T_dofs)), float(np.min(T_dofs))
        epsilon = (t_max - t_min) / (t_max + t_min)
        if epsilon > VALIDATED_EPSILON:
            warnings.append(f"beyond the validated range: (T_max - T_min) / (T_max + T_min) over {label} is "
                            f"{epsilon:.3g} (above {VALIDATED_EPSILON:g}, the largest validated); the result is "
                            "solved but not checked against a reference there")
    for k, part in enumerate(system.parts):
        if k in system.fill:
            p_state, t_state, what = system.fill[k][0], system.fill[k][1], "fill state"
        else:
            p_state, t_state, what = system.given[k], system.t_ref, "given pressure at reference_temperature"
        highest = float(np.max(p_state / (part.gas * t_state)))
        lowest = float(np.min(p_state / (part.gas * t_state)))
        if lowest < GAS_DENSITY[0] or highest > GAS_DENSITY[1]:
            value = lowest if lowest < GAS_DENSITY[0] else highest
            warnings.append(f"gas density: the ideal-gas density P / (R T) of {part.label(k)} at its {what} "
                            f"({p_state:.6g} Pa, {t_state:.6g} K) is {value:.3g} kg/m^3, outside "
                            f"{GAS_DENSITY[0]:g} to {GAS_DENSITY[1]:g} kg/m^3 for a gas: check the units of the "
                            "pressure (Pa, not kPa or bar) and of specific_gas_constant, and that the fluid is a gas "
                            "(a liquid is not an ideal gas)")
    if balance > HEAT_BALANCE:
        warnings.append(f"heat balance: the heat crossing the boundary misses {balance:.3g} of the largest heat term "
                        f"(above {HEAT_BALANCE:g}). The Taylor–Hood velocity is divergence-free against P1 functions "
                        "only, and its defect -int T div(rho c_p u) is "
                        f"{float(heat.velocity_divergence_heat_rate_per_depth):.3e} W/m; on so coarse a mesh the "
                        "flow, the heat rates and P_k carry errors of that size or more: refine the mesh, grading it "
                        "towards the walls")
    system.at_part_means(unknowns, T_solved)
    common, rayleigh = _common.flow_warnings(system, T_solved, velocity_whole)
    warnings += [w for w in common if not w.startswith("non-Boussinesq")]   # the density is not Boussinesq here
    warnings += [f"temperature outside its data: {text}" for text in _common.outside_data(system, T_solved)]
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.nodes),
                                    "enclosed": bool(part.gauge)}) for part in system.parts)
    tag_rates = _tag_heat_rates(system, system.temperature_input, np.asarray(heat.reaction_heat_rate_per_depth))
    return LowMachBuoyantFlowResult(
        mesh=mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(velocity), velocity_edges=readonly_copy(velocity_edges), fluid_parts=parts,
        pressure=readonly_copy(pressure_f), temperature=readonly_copy(T_solved),
        edges=readonly_copy(system.space.edges),
        density=readonly_copy(density), thermodynamic_pressure=pressures, mass=masses, fill_mass=tuple(fill_mass),
        heat=heat, heat_rate_per_depth=MappingProxyType(tag_rates), temperature_agreement=agreement,
        relative_energy_balance=balance, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, mach_number=tuple(mach), hydrostatic_ratio=tuple(hydrostatic),
        warnings=tuple(warnings), stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)),
        dynamic_viscosity=MappingProxyType(mu_range), thermal_conductivity=MappingProxyType(k_range),
        factor_fill=float(system.factor_fill))
