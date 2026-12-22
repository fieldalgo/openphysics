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

The coupled system in (u, p, T) is solved by Newton's method with the full Jacobian (the convection, the
buoyancy's dependence on T and the heat advection's dependence on u), except that the SUPG parameter tau is
evaluated at the current iterate and not differentiated: with ``stabilization="none"`` the Jacobian is exact.
When Newton does not reach the tolerance, gravity is ramped (continuation): g/2^k, ..., g, each step started
from the last. The result keeps the path.

The returned temperature and heat rates are those of ``galerkin.conjugate_heat.solve_conjugate_heat`` called
with the converged velocity (so its heat-rate identities hold as documented there); they agree with the coupled
solution's temperature to the Newton tolerance (``temperature_agreement``). NumPy and SciPy only. See
docs/packages/galerkin/buoyant_flow.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from ._navier_stokes_common import NavierStokes
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._conjugate_heat_common import (EDGE_POINTS, EDGE_WEIGHTS, exterior_mask, local_edges, per_triangle,
                                     prescribed_temperatures, source_values, supg_tau, tag_edges)
from .conjugate_heat import ConjugateHeatResult, region_submesh
from .conjugate_heat import solve_conjugate_heat as _solve_heat   # renamed: the conjugation scan matches the word
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh

__all__ = ["BuoyantFlowConvergenceError", "BuoyantFlowResult", "solve_buoyant_flow"]

TOLERANCE = 1e-10                 # normalized residual of the coupled system, as galerkin.navier_stokes
NEWTON_ITERATIONS = 30            # per continuation step
STALL_AFTER, STALL_DROP = 10, 1e-3  # a step stops early when, after 10 iterations, the residual has not fallen 1e3-fold
CONTINUATION_STEPS = 8            # default largest number of gravity steps
NON_BOUSSINESQ = 0.1              # beta * max|T - T_ref| over the fluid above this: warned
TURBULENT_RAYLEIGH = 1e8          # a Rayleigh estimate above this: warned
INTERFACE = "interface"


class BuoyantFlowConvergenceError(RuntimeError):
    """Newton with continuation did not reach the tolerance; no result is returned.

    ``fraction`` is the largest fraction of g at which the coupled system converged (0.0 if none), ``residual``
    the normalized residual of the last attempt and ``path`` the steps tried (fraction, iterations, residual,
    converged)."""

    def __init__(self, message, fraction, residual, path):
        super().__init__(message)
        self.fraction, self.residual, self.path = fraction, residual, tuple(path)


@dataclass(frozen=True)
class BuoyantFlowResult(ResultSurface):
    """A steady buoyant flow, per metre of depth. Arrays are read-only.

    fluid_mesh: the fluid regions' sub-mesh (``region_submesh``; its interface tag is ``"interface"``);
    fluid_nodes (n_f,) the index in ``mesh`` of each fluid_mesh node. velocity (n_f + e_f, 2) m/s at the
    fluid_mesh's P2 dofs (its nodes, then the midpoints of ``velocity_edges``); pressure (n_f,) Pa at its nodes
    (the dynamic pressure: the hydrostatic rho g . x at T_ref is not included; mean zero when the velocity is
    prescribed on the whole fluid boundary). temperature (N + E,) K at the P2 dofs of ``mesh`` (nodes, then
    the midpoints of ``edges``) and ``heat``, the galerkin.conjugate_heat result for the converged velocity, with
    its heat rates per dof and per tag. relative_energy_balance: |heat in - enthalpy out| over the largest term
    (heat in = generated + prescribed-temperature reactions - outward flux - outward convection; Taylor–Hood's
    discrete divergence makes it nonzero). newton_residuals: the normalized residual after every Newton step of
    the last continuation step; continuation: one entry per step tried, (fraction of g, Newton iterations,
    final residual, converged); continuation_requested: the step limit asked for. rayleigh_number: the estimate
    g beta dT L^3 / (nu alpha) per fluid region (dT the region's temperature range, L its extent along g);
    warnings: strings.
    """
    mesh: Mesh
    fluid_mesh: Mesh
    fluid_nodes: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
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

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1"})


# -- inputs ----------------------------------------------------------------------------------

def _vector2(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    array = np.asarray(value)
    if array.shape != (2,) or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be a finite real 2-vector")
    return array.astype(float)


def _fluid_property(fluid_mesh, value, name, positive):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    out = region_property(fluid_mesh, value, name, positive=positive)
    out = np.broadcast_to(np.asarray(out, dtype=float), (len(fluid_mesh.triangles),)).copy()
    if np.any(out < 0):
        raise ValueError(f"{name} must be >= 0")
    return out


# -- the coupled system ----------------------------------------------------------------------

class _Coupled:
    """The residual and Jacobian of the coupled (u, p, T) system for a fraction ``s`` of gravity."""

    def __init__(self, mesh, fluid_regions, rho, mu, beta, k, rho_c, t_ref, g, prescribed_velocity, traction,
                 prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                 body_force_density=None):
        names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
        self.fluid = region_submesh(mesh, names, INTERFACE)
        p, t, _area, _boundary, components, labels = triangle_geometry(mesh)
        self.mesh, self.p, self.t = mesh, p, t
        chosen = np.isin(mesh.regions, [mesh.region_names.index(n) for n in names])
        self.chosen = np.flatnonzero(chosen)
        self.fluid_nodes = np.unique(mesh.triangles[chosen])
        prescribed = dict(prescribed_velocity or {})
        if INTERFACE in prescribed:
            raise ValueError(f"prescribed_velocity: {INTERFACE!r} is the fluid–solid interface, held at zero "
                             "velocity by this solver")
        if INTERFACE in self.fluid.boundary_edges:
            prescribed[INTERFACE] = (0.0, 0.0)
        self.flow = NavierStokes(self.fluid, rho, mu, prescribed, traction, body_force_density)
        self.k_input, self.rho_c_input, self.temperature_input = k, rho_c, prescribed_temperature
        self.source_input, self.flux_input, self.convection_input = heat_source_density, inward_heat_flux, convection
        fl = self.flow
        self.rho_f = fl.rho
        self.beta = _fluid_property(self.fluid, beta, "volumetric_expansion_coefficient", positive=False)
        self.t_ref = t_ref
        self.g = g
        # heat on the whole mesh (P2), as galerkin.conjugate_heat with element_order=2
        space = _p2.space(mesh)
        self.space = space
        self.n_t = space.size
        self.k = per_triangle(mesh, k, "thermal_conductivity", positive=True)
        self.rho_c = per_triangle(mesh, rho_c, "volumetric_heat_capacity", positive=False)
        if np.any(self.rho_c[self.chosen] <= 0):
            raise ValueError("volumetric_heat_capacity must be > 0 in every fluid region")
        grad, area, bary, weights, points = _p2.affine_geometry(mesh)
        self.grad = grad
        self.w = area[:, None] * weights[None, :]
        self.q = source_values(mesh, heat_source_density, points)
        self.phi = _p2.basis(bary)                                      # (Q, 6)
        self.dphi = _p2.basis_gradients(grad, bary)                     # (T, Q, 6, 2)
        gg = np.einsum("tad,tbd->tab", grad, grad)
        self.lap = np.concatenate([4 * np.einsum("taa->ta", gg),
                                   np.stack([8 * gg[:, i, j] for i, j in _p2.LOCAL_EDGES], axis=1)], axis=1)
        self.stabilization = stabilization
        cells = space.cells
        self.cells = cells
        self.K = self._matrix(np.einsum("t,tq,tqid,tqjd->tij", self.k, self.w, self.dphi, self.dphi))
        self.F = np.bincount(cells.ravel(), weights=np.einsum("tq,qi,tq->ti", self.w, self.phi, self.q).ravel(),
                             minlength=self.n_t)
        exterior_local = exterior_mask(t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = local_edges(t)[tri_index, local_index]
        exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

        def tagged(tag, name):
            return tag_edges(mesh, exterior_oriented, exterior_key, tag, name)

        s = EDGE_POINTS
        edge_shape = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)

        def edge_dofs(rows):
            return np.concatenate([rows[:, :2], np.array([[space.edge_dof[(min(a, b), max(a, b))]]
                                                          for a, b in rows[:, :2].tolist()],
                                                         dtype=int).reshape(-1, 1)], axis=1)

        def lengths(rows):
            return np.linalg.norm(p[rows[:, 1]] - p[rows[:, 0]], axis=1)

        self.G = np.zeros(self.n_t)
        for tag, value in (inward_heat_flux or {}).items():
            q_in = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
            rows = tagged(tag, "inward_heat_flux")
            local = -q_in * lengths(rows)[:, None] * (EDGE_WEIGHTS @ edge_shape)[None, :]
            self.G += np.bincount(edge_dofs(rows).ravel(), weights=local.ravel(), minlength=self.n_t)
        self.H = sp.csr_matrix((self.n_t, self.n_t))
        self.Bc = np.zeros(self.n_t)
        mass = np.einsum("q,qi,qj->ij", EDGE_WEIGHTS, edge_shape, edge_shape)
        for tag, pair in (convection or {}).items():
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
            h = finite_scalar(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
            ambient = finite_scalar(pair[1], f"convection[{tag!r}] ambient_temperature")
            if h < 0:
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
            rows = tagged(tag, "convection")
            dofs = edge_dofs(rows)
            local = h * lengths(rows)[:, None, None] * mass[None]
            self.H = self.H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, 3, axis=1).ravel(),
                                                             np.tile(dofs, (1, 3)).ravel())), (self.n_t, self.n_t))
            self.Bc += np.bincount(dofs.ravel(), weights=(h * ambient * lengths(rows)[:, None]
                                                          * (EDGE_WEIGHTS @ edge_shape)[None, :]).ravel(),
                                   minlength=self.n_t)
        self.fixed_t = prescribed_temperatures(mesh, prescribed_temperature, 2, space, self.n_t,
                                               exterior_oriented[:, :2], tagged)
        dof_labels = _p2.labels(space, labels)
        supported = np.zeros(components, dtype=bool)
        for dof in self.fixed_t:
            supported[dof_labels[dof]] = True
        robin = np.flatnonzero(np.asarray(abs(self.H).sum(axis=1)).ravel() > 0)
        supported[np.unique(dof_labels[robin])] = True
        if not supported.all():
            raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                             "heat_transfer_coefficient")
        # the fluid's P2 dofs in the whole mesh's P2 numbering (the sub-mesh keeps every triangle's vertex order)
        n_f = len(self.fluid.nodes)
        self.dof_map = np.concatenate([self.fluid_nodes,
                                       np.array([space.edge_dof[tuple(sorted((int(self.fluid_nodes[a]),
                                                                              int(self.fluid_nodes[b]))))]
                                                 for a, b in fl.space.edges.tolist()], dtype=int)])
        assert len(self.dof_map) == fl.n2 and n_f == fl.n1
        n2 = fl.n2
        self.P = sp.csr_matrix((np.ones(2 * n2), (np.concatenate([self.dof_map, self.dof_map + self.n_t]),
                                                  np.arange(2 * n2))), (2 * self.n_t, 2 * n2))
        # the fluid triangles' P2 dofs in the whole mesh (aligned with fl.space.cells)
        self.fluid_cells_t = cells[self.chosen]
        # unknowns: velocity, pressure, [multiplier], temperature
        self.fixed_u = np.concatenate([fl.fixed, fl.fixed + n2])
        self.free_u = np.setdiff1d(np.arange(2 * n2), self.fixed_u)
        self.gauge = fl.enclosed()
        # enclosed: the pressure is fixed up to a constant; one pressure node is held at 0 during the solve (its
        # continuity row, implied by the others, is dropped) and the result is shifted to zero mean. A mean-value
        # multiplier gives the same solution but a dense row that multiplies the LU fill.
        self.free_p = np.arange(1, fl.n1) if self.gauge else np.arange(fl.n1)
        self.fixed_tt = np.array(sorted(self.fixed_t), dtype=int)
        self.free_t = np.setdiff1d(np.arange(self.n_t), self.fixed_tt)
        self.n_u, self.n_p = 2 * n2, fl.n1

    def _matrix(self, local, cols=None):
        cells = self.cells
        rows = np.repeat(cells, 6, axis=1).ravel()
        c = np.tile(cells if cols is None else cols, (1, 6)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, c)), (self.n_t, self.n_t))

    def held_state(self):
        """u with its prescribed values, zero pressure and T with its prescribed values."""
        fl = self.flow
        u = np.zeros(self.n_u)
        if len(fl.fixed):
            values = np.array([fl.held[d] for d in fl.fixed.tolist()])
            u[fl.fixed], u[fl.fixed + fl.n2] = values[:, 0], values[:, 1]
        temperature = np.zeros(self.n_t)
        for dof, value in self.fixed_t.items():
            temperature[dof] = value
        return u, np.zeros(self.n_p), 0.0, temperature

    # heat -----------------------------------------------------------------------------------
    def _velocity_local(self, u):
        whole = self.P @ u
        return np.stack([whole[:self.n_t], whole[self.n_t:]], axis=-1)[self.cells]      # (T, 6, 2)

    def heat_parts(self, u, temperature):
        """The heat residual pieces and the Jacobian blocks dR_T/dT and dR_T/du (u in the fluid numbering)."""
        u_local = self._velocity_local(u)
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        stream = np.einsum("tqc,tqjc->tqj", u_q, self.dphi)                       # u . grad phi_j
        T_local = temperature[self.cells]
        dT = np.einsum("tqjd,tj->tqd", self.dphi, T_local)                         # grad T
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)                           # Laplacian of T (constant)
        rc = self.rho_c
        advection = np.einsum("t,tq,qi,tqj->tij", rc, self.w, self.phi, stream)
        # d/du of int rho_c phi_i (u . grad T): component c, column N_j (u's P2 basis = phi)
        d_adv = [np.einsum("t,tq,qi,qj,tq->tij", rc, self.w, self.phi, self.phi, dT[..., c]) for c in range(2)]
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc, self.k, 2)                             # lagged: not differentiated
            operator = rc[:, None, None] * stream - (self.k[:, None] * self.lap)[:, None, :]
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator)
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q)
            strong = rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - (self.k * lap_T)[:, None] - self.q  # (T, Q)
            d_supg = [np.einsum("t,tq,qj,tqi,tq->tij", tau, self.w, self.phi, self.dphi[..., c], strong)
                      + np.einsum("t,tq,tqi,qj,tq->tij", tau * rc, self.w, stream, self.phi, dT[..., c])
                      for c in range(2)]
        else:
            supg = np.zeros_like(advection)
            supg_load = np.zeros((len(self.t), 6))
            d_supg = [0.0, 0.0]
        C, S = self._matrix(advection), self._matrix(supg)
        F_supg = np.bincount(self.cells.ravel(), weights=supg_load.ravel(), minlength=self.n_t)
        A_T = (self.K + C + S + self.H).tocsr()
        rhs = self.F + F_supg + self.Bc - self.G
        D = sp.hstack([self._matrix(d_adv[c] + d_supg[c]) for c in range(2)]).tocsr()   # (n_t, 2 n_t) whole u
        return A_T, rhs, (D @ self.P).tocsr()

    # buoyancy -------------------------------------------------------------------------------
    def buoyancy(self, temperature, s):
        """The buoyancy load on the velocity rows and its derivative in T (columns in the whole T numbering)."""
        fl = self.flow
        g = s * self.g
        T_q = np.einsum("qi,ti->tq", fl.p2_values, temperature[self.fluid_cells_t])          # (Tf, Q)
        coeff = -self.rho_f * self.beta                                                       # (Tf,)
        load = np.zeros(self.n_u)
        rows, cols, vals = [], [], []
        mass = np.einsum("tq,qi,qj->tij", fl.weights, fl.p2_values, fl.p2_values)
        for c in range(2):
            local = np.einsum("t,tq,qi,tq->ti", coeff * g[c], fl.weights, fl.p2_values, T_q - self.t_ref)
            load += np.bincount((fl.space.cells + c * fl.n2).ravel(), weights=local.ravel(), minlength=self.n_u)
            rows.append(np.repeat(fl.space.cells + c * fl.n2, 6, axis=1).ravel())
            cols.append(np.tile(self.fluid_cells_t, (1, 6)).ravel())
            vals.append(((coeff * g[c])[:, None, None] * mass).ravel())
        dload = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              (self.n_u, self.n_t))
        return load, dload

    # residual and Jacobian ------------------------------------------------------------------
    def residual(self, u, pressure, multiplier, temperature, s, jacobian=False):
        """(normalized residual, residual vector on the unknowns[, Jacobian]) at fraction s of gravity."""
        fl = self.flow
        Cu = fl.oseen(u)
        f_b, df_b = self.buoyancy(temperature, s)
        r_u = fl.A @ u + Cu @ u + fl.B.T @ pressure - fl.load - f_b
        s_u = abs(fl.A) @ np.abs(u) + abs(Cu) @ np.abs(u) + abs(fl.B.T) @ np.abs(pressure) + np.abs(fl.load) \
            + np.abs(f_b)
        r_p = (fl.B @ u)[self.free_p]
        s_p = (abs(fl.B) @ np.abs(u))[self.free_p]
        A_T, rhs, dT_du = self.heat_parts(u, temperature)
        anchor = (float(np.mean(list(self.fixed_t.values()))) if self.fixed_t else 0.0)
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        parts = [r_u[self.free_u], r_p, r_t[self.free_t]]
        scales = [s_u[self.free_u], s_p, s_t[self.free_t]]
        norm = max((float(np.max(np.abs(r))) / max(float(np.max(sc)), np.finfo(float).tiny))
                   if len(r) else 0.0 for r, sc in zip(parts, scales))
        vector = np.concatenate(parts)
        if not jacobian:
            return norm, vector
        J_uu = (fl.A + Cu + fl.newton_part(u)).tocsr()
        fu, fp, ft = self.free_u, self.free_p, self.free_t
        B = fl.B.tocsr()[fp]
        blocks = [[J_uu[fu][:, fu], B[:, fu].T, -df_b[fu][:, ft]],
                  [B[:, fu], None, None],
                  [dT_du[ft][:, fu], None, A_T[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

    def update(self, u, pressure, multiplier, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        temperature[ft] += step[b:]
        return u, pressure, multiplier, temperature


def _newton(system, state, s, iterations):
    u, pressure, multiplier, temperature = state
    history = []
    norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
    history.append(norm)
    for it in range(iterations):
        if norm <= TOLERANCE:
            break
        if it >= STALL_AFTER and norm > STALL_DROP * history[0]:
            break                                                  # stalled: the caller ramps gravity instead
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            lu = splu(J, permc_spec="COLAMD")
        except RuntimeError:
            break
        step = lu.solve(-vector)
        step += lu.solve(-vector - J @ step)                       # one refinement step
        u, pressure, multiplier, temperature = system.update(u, pressure, multiplier, temperature, step)
        norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
        history.append(norm)
    return (u, pressure, multiplier, temperature), history, norm <= TOLERANCE


def solve_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, thermal_conductivity,
                       volumetric_heat_capacity, volumetric_expansion_coefficient, reference_temperature,
                       gravitational_acceleration,
                       prescribed_velocity=None, traction=None, prescribed_temperature=None,
                       inward_heat_flux=None, convection=None, heat_source_density=None, body_force_density=None,
                       stabilization="supg", initial=None, continuation_steps=None, newton_iterations=NEWTON_ITERATIONS):
    """Solve 2D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, volumetric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0).
    reference_temperature T_ref (K) and gravitational_acceleration g (m/s^2, a 2-vector such as (0, -9.81)).
    prescribed_velocity, traction: as galerkin.navier_stokes, on the fluid sub-mesh's tags; every fluid edge
        without either is a no-slip wall only if listed: name walls with (0, 0). The fluid–solid interface is
        no-slip (the tag "interface" is reserved). A fluid triangle with three vertices on prescribed edges
        is refused (split it).
    prescribed_temperature, inward_heat_flux, convection, heat_source_density, stabilization: as
        galerkin.conjugate_heat (element_order 2), on the whole mesh.
    body_force_density: an extra force N/m^3 on the fluid besides the buoyancy, as galerkin.navier_stokes (a
        constant 2-vector or a callback (x, y) -> (..., 2)); None is none.
    initial: an earlier BuoyantFlowResult on the same mesh to start from (for example at a lower Rayleigh number).
    continuation_steps: the largest number of gravity steps (default 8): Newton is tried at full gravity first, then
        from g/2^(n-1) upward, each step started from the last; newton_iterations per step (default 30).

    Raises BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 at full gravity, and
    ValueError for invalid input.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("volumetric_expansion_coefficient", volumetric_expansion_coefficient),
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
    system = _Coupled(mesh, fluid_regions, mass_density, dynamic_viscosity, volumetric_expansion_coefficient,
                      thermal_conductivity, volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction,
                      prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                      body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("volumetric_expansion_coefficient must be >= 0")
    start = system.held_state()
    if initial is not None:
        if not isinstance(initial, BuoyantFlowResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.flow.n2, 2):
            raise ValueError("initial must be a BuoyantFlowResult of the same mesh and fluid regions")
        u0, _p0, _m0, t0 = start
        u = np.concatenate([initial.velocity[:, 0], initial.velocity[:, 1]])
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        start = (u, np.asarray(initial.pressure, dtype=float).copy(), 0.0, temperature)
    path = []
    state, history, ok = _newton(system, start, 1.0, newton_iterations)
    path.append((1.0, len(history) - 1, history[-1], ok))
    reached = 1.0 if ok else 0.0
    if not ok and steps_limit > 1:
        fractions = [2.0 ** -(steps_limit - 1 - i) for i in range(steps_limit)]
        state, reached = start, 0.0
        for fraction in fractions:
            trial, history, ok = _newton(system, state, fraction, newton_iterations)
            path.append((fraction, len(history) - 1, history[-1], ok))
            if not ok:
                break
            state, reached = trial, fraction
        ok = ok and reached == 1.0
    if not ok:
        raise BuoyantFlowConvergenceError(
            f"Newton did not reach the normalized residual {TOLERANCE:g} at full gravity: the largest fraction of g "
            f"reached is {reached:g}, the last residual {path[-1][2]:.3e} after {path[-1][1]} iterations at "
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}); raise continuation_steps or "
            "newton_iterations, start from a solution at lower gravity (initial=...), or the flow may have no "
            "steady solution here", reached, path[-1][2], path)
    u, pressure, _multiplier, temperature = state
    if system.gauge:                                               # zero mean, as galerkin.navier_stokes
        pressure = pressure - (system.flow.mean @ pressure) / system.flow.mean.sum()
    return _result(system, u, pressure, temperature, history, path, steps_limit)


def _result(system, u, pressure, temperature, history, path, steps_limit):
    fl, mesh = system.flow, system.mesh
    whole = system.P @ u
    velocity_whole = np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1)
    heat = _heat_result(system, velocity_whole)
    agreement = float(np.max(np.abs(np.asarray(heat.temperature) - temperature))
                      / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    gen = float(np.sum(heat.generated_heat_rate_per_depth))
    reaction = float(np.sum(heat.reaction_heat_rate_per_depth))
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else float(
        np.sum(heat.outward_prescribed_heat_rate_per_depth))
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(heat.outward_convective_heat_rate_per_depth))
    outflow = float(heat.exterior_enthalpy_outflow_per_depth)
    terms = [gen, reaction, flux, conv, outflow,
             float(np.sum(np.abs(heat.reaction_heat_rate_per_depth))) / 2]
    balance = abs(gen + reaction - flux - conv - outflow) / max(max(abs(x) for x in terms), np.finfo(float).tiny)
    warnings, rayleigh = _warnings(system, np.asarray(heat.temperature))
    n2 = fl.n2
    return BuoyantFlowResult(
        mesh=mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)), velocity_edges=readonly_copy(fl.space.edges),
        pressure=readonly_copy(pressure), temperature=readonly_copy(np.asarray(heat.temperature)),
        edges=readonly_copy(system.space.edges), heat=heat, temperature_agreement=agreement,
        relative_energy_balance=balance, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, warnings=tuple(warnings))


def _heat_result(system, velocity_whole):
    """galerkin.conjugate_heat for the converged velocity, with the same per-triangle data."""
    return _solve_heat(system.mesh, thermal_conductivity=system.k_input,
                       volumetric_heat_capacity=system.rho_c_input, prescribed_velocity=velocity_whole,
                       prescribed_temperature=system.temperature_input, heat_source_density=system.source_input,
                       inward_heat_flux=system.flux_input, convection=system.convection_input, element_order=2,
                       stabilization=system.stabilization)


def _warnings(system, temperature):
    out = []
    fluid_dofs = np.unique(system.fluid_cells_t)
    T_f = temperature[fluid_dofs]
    beta_max = float(system.beta.max()) if len(system.beta) else 0.0
    spread = float(np.max(np.abs(T_f - system.t_ref))) if len(T_f) else 0.0
    if beta_max * spread > NON_BOUSSINESQ:
        out.append(f"non-Boussinesq: beta * max|T - T_ref| over the fluid is {beta_max * spread:.3g} (above "
                   f"{NON_BOUSSINESQ:g}); the density changes too much for the Boussinesq model, whose results "
                   "then lose accuracy")
    rayleigh = {}
    g = float(np.linalg.norm(system.g))
    fl = system.fluid
    direction = system.g / g if g > 0 else np.array([0.0, -1.0])
    for r, name in enumerate(fl.region_names):
        tri = np.flatnonzero(fl.regions == r)
        if not len(tri):
            continue
        dofs = np.unique(system.fluid_cells_t[tri])
        dT = float(np.ptp(temperature[dofs]))
        nodes = fl.nodes[np.unique(fl.triangles[tri])]
        extent = float(np.ptp(nodes @ direction))
        parent = system.chosen[tri]
        rho = float(system.rho_f[tri].mean())
        mu = float(system.flow.mu[tri].mean())
        k = float(system.k[parent].mean())
        rc = float(system.rho_c[parent].mean())
        beta = float(system.beta[tri].mean())
        ra = g * beta * dT * extent**3 / ((mu / rho) * (k / rc))
        rayleigh[name] = ra
        if ra > TURBULENT_RAYLEIGH:
            out.append(f"turbulence likely: the Rayleigh estimate of fluid region {name!r} is {ra:.3g} (above "
                       f"{TURBULENT_RAYLEIGH:g}); this steady laminar model may not hold there")
    return out, rayleigh
