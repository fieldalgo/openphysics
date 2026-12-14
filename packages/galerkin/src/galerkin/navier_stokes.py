# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady incompressible Navier–Stokes flow on Taylor–Hood (P2 velocity, P1 pressure) triangles.

Solves, per metre of depth,

    rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0,

on a conforming triangle mesh in metres, for the velocity u (m/s) and the pressure p (Pa), with the
boundary conditions, pressure gauge, element and quadrature of galerkin.stokes. The convective term is
taken in the convective form ``c(w; u, v) = int rho (w . grad) u . v``; the natural boundary condition is
the traction ``sigma n`` (do-nothing), without backflow stabilization. The nonlinear system is solved
from the Stokes solution (or ``initial_velocity``) by Picard (Oseen) steps, until the update is below
1e-2 of the velocity or for at most 5 steps, then by Newton's method with the exact Jacobian until the
normalized residual is at most 1e-10 (at most 25 steps). No convergence raises
NavierStokesConvergenceError with the residual history. NumPy only. See
docs/packages/galerkin/navier_stokes.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from . import _flow_coordinates
from . import _stokes_common as _stokes
from .core.checks import readonly_copy
from .core.materials import region_property
from .mesh import Mesh
from ._public import ResultSurface

__all__ = ["AxisymmetricNavierStokesResult", "NavierStokesConvergenceError", "NavierStokesResult",
           "solve_navier_stokes"]

_PICARD_STEPS = 5               # at most; Picard stops earlier once the update is below _PICARD_UPDATE
_PICARD_UPDATE = 1e-2           # relative (max norm) velocity update that ends the Picard phase
_NEWTON_STEPS = 25              # at most
_TOLERANCE = 1e-10              # normalized residual
_STAGNATION = (5, 0.9)          # this many consecutive Newton steps each reducing the residual by less than this


class NavierStokesConvergenceError(RuntimeError):
    """The nonlinear iteration did not converge; ``history`` holds the normalized residuals of every step
    (Picard, then Newton), in order."""

    def __init__(self, message, history):
        super().__init__(message)
        self.history = tuple(float(r) for r in history)


@dataclass(frozen=True)
class NavierStokesResult(ResultSurface):
    """A steady Navier–Stokes flow, per metre of depth.

    The fields of galerkin.stokes.StokesResult: velocity (N + E, 2) m/s at the P2 degrees of freedom (the
    nodes, then the midpoints of ``edges``), pressure (N,) Pa, volumetric_flow_rate_per_depth {tag: m^2/s},
    wall_shear_stress {tag: (E_tag,) Pa} and viscous_dissipation_per_depth (W/m, ``int 2 mu eps:eps``);
    plus newton_residuals, the normalized residuals after every nonlinear step (Picard, then Newton), and
    iteration_count, the number of those steps. Arrays are read-only.
    """
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate_per_depth: dict
    wall_shear_stress: dict
    viscous_dissipation_per_depth: float
    newton_residuals: tuple
    iteration_count: int

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and powers"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate_per_depth": "m^2/s", "wall_shear_stress": "Pa",
        "viscous_dissipation_per_depth": "W/m", "iteration_count": "1"})


@dataclass(frozen=True)
class AxisymmetricNavierStokesResult(ResultSurface):
    """An axisymmetric steady Navier–Stokes flow over the full revolution, in (r, z) coordinates: the fields of
    galerkin.stokes.AxisymmetricStokesResult (velocity (u_r, u_z), edges, pressure, volumetric_flow_rate in m^3/s,
    wall_shear_stress, viscous_dissipation in W, reaction_force in N), plus newton_residuals and
    iteration_count. Arrays are read-only."""
    mesh: Mesh
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    reaction_force: dict
    newton_residuals: tuple
    iteration_count: int

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "flow rates, powers and forces"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s", "wall_shear_stress": "Pa",
        "viscous_dissipation": "W", "reaction_force": "N", "iteration_count": "1"})


class _NavierStokes(_stokes.Stokes):
    def __init__(self, mesh, density, viscosity, prescribed, traction, force, axisymmetric=False):
        super().__init__(mesh, viscosity, prescribed, traction, force, axisymmetric)
        rho = region_property(mesh, density, "mass_density")
        rho = np.broadcast_to(np.asarray(rho, dtype=float), (len(self.t),)).copy()
        if np.any(rho < 0):
            raise ValueError("mass_density must be >= 0 (0 is Stokes flow)")
        self.rho = rho
        self.weights_rho = self.weights * rho[:, None]                   # (T, Q)

    def _fields(self, u):
        """Velocity (T, Q, 2) and its gradient (T, Q, 2, 2) [component, derivative] at the quadrature points."""
        cells = self.space.cells
        uc = np.stack([u[:self.n2][cells], u[self.n2:][cells]], axis=-1)   # (T, 6, 2)
        w = np.einsum("qi,tic->tqc", self.p2_values, uc)
        grad = np.einsum("tqid,tic->tqcd", self.gradients, uc)
        return w, grad

    def _matrix(self, blocks):
        cells, n2 = self.space.cells, self.n2
        rows, cols, vals = [], [], []
        for (c, d), block in blocks.items():
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(block.ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))

    def oseen(self, u):
        """C(w) with w = u: entries int rho N_i (w . grad N_j), the same on both velocity components."""
        w, _grad = self._fields(u)
        local = np.einsum("tq,qi,tqd,tqjd->tij", self.weights_rho, self.p2_values, w, self.gradients)
        return self._matrix({(0, 0): local, (1, 1): local})

    def newton_part(self, u):
        """N(u): the derivative of c(w; u, v) in w at w = u, entries int rho N_i N_j du_c/dx_d."""
        _w, grad = self._fields(u)
        nn = np.einsum("tq,qi,qj->tqij", self.weights_rho, self.p2_values, self.p2_values)
        return self._matrix({(c, d): np.einsum("tqij,tq->tij", nn, grad[..., c, d]) for c in range(2) for d in range(2)})

    def residual(self, u, pressure, multiplier, gauge, free):
        """The normalized residual of the nonlinear system at the free velocity dofs, continuity and gauge."""
        C = self.oseen(u)
        momentum = self.A @ u + C @ u + self.B.T @ pressure - self.load
        scale = (abs(self.A) @ np.abs(u) + abs(C) @ np.abs(u) + abs(self.B.T) @ np.abs(pressure) + np.abs(self.load))
        parts = [momentum[free], self.B @ u + (multiplier * self.mean if gauge else 0.0)]
        scales = [scale[free], abs(self.B) @ np.abs(u) + (abs(multiplier) * self.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        bound = max(max(float(np.max(s)) if len(s) else 0.0 for s in scales), np.finfo(float).tiny)
        return max(float(np.max(np.abs(r))) if len(r) else 0.0 for r in parts) / bound


def _solve(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
           initial_velocity=None, element_order=2, coordinate_system="cartesian"):
    """The problem, velocity, pressure, multiplier, reactions and the residual history, for the tests."""
    _stokes.refuse(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
                    prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
                    initial_velocity=initial_velocity)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    problem = _NavierStokes(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
                            _flow_coordinates.is_axisymmetric(coordinate_system))
    n_u = 2 * problem.n2
    fixed = np.concatenate([problem.fixed, problem.fixed + problem.n2, problem.axis_radial])     # axis: u_r = 0
    free = np.setdiff1d(np.arange(n_u), fixed)
    gauge = problem.enclosed()
    if initial_velocity is None:
        u, pressure, multiplier, reaction = problem.solve()
    else:
        start = np.asarray(initial_velocity, dtype=float)
        if start.shape != (problem.n2, 2) or not np.all(np.isfinite(start)):
            raise ValueError(f"initial_velocity must be a finite ({problem.n2}, 2) array at the P2 degrees of freedom "
                             "(the nodes, then the edge midpoints), as NavierStokesResult.velocity")
        u = np.concatenate([start[:, 0], start[:, 1]])
        if len(problem.fixed):                                 # the prescribed values replace the start's
            values = np.array([problem.held[d] for d in problem.fixed.tolist()])
            u[problem.fixed], u[problem.fixed + problem.n2] = values[:, 0], values[:, 1]
        u[problem.axis_radial] = 0.0
        pressure, multiplier = np.zeros(problem.n1), 0.0
        reaction = None
    history = []
    r = problem.residual(u, pressure, multiplier, gauge, free)
    if initial_velocity is None and r <= _TOLERANCE:
        reaction = problem.A @ u + problem.oseen(u) @ u + problem.B.T @ pressure - problem.load
        return problem, u, pressure, multiplier, reaction, history
    for _ in range(_PICARD_STEPS):
        u_next, pressure, multiplier, reaction = problem.solve(problem.A + problem.oseen(u))
        update = np.max(np.abs(u_next - u)) / max(np.max(np.abs(u_next)), np.finfo(float).tiny)
        u = u_next
        r = problem.residual(u, pressure, multiplier, gauge, free)
        history.append(r)
        if r <= _TOLERANCE or update < _PICARD_UPDATE:
            break
    slow = 0
    for _ in range(_NEWTON_STEPS):
        if r <= _TOLERANCE:
            break
        C = problem.oseen(u)
        u_next, pressure, multiplier, reaction = problem.solve(problem.A + C + problem.newton_part(u),
                                                               problem.load + C @ u)
        u = u_next
        r_next = problem.residual(u, pressure, multiplier, gauge, free)
        history.append(r_next)
        slow = slow + 1 if r_next > _STAGNATION[1] * r else 0
        r = r_next
        if slow >= _STAGNATION[0]:
            raise NavierStokesConvergenceError(
                f"Newton stagnated: {_STAGNATION[0]} consecutive steps each reduced the residual by less than "
                f"{_STAGNATION[1]} (last normalized residual {r:.3e})", history)
    if r > _TOLERANCE:
        raise NavierStokesConvergenceError(
            f"no convergence in {_PICARD_STEPS} Picard and {_NEWTON_STEPS} Newton steps (normalized residual "
            f"{r:.3e} > {_TOLERANCE:g}); a Reynolds-number continuation through initial_velocity may help", history)
    reaction = problem.A @ u + problem.oseen(u) @ u + problem.B.T @ pressure - problem.load
    return problem, u, pressure, multiplier, reaction, history


def solve_navier_stokes(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None,
                        body_force_density=None, initial_velocity=None, element_order=2, coordinate_system="cartesian"):
    """Solve 2D steady incompressible Navier–Stokes flow on Taylor–Hood triangles; returns a NavierStokesResult.

    mass_density: rho in kg/m^3, a real scalar >= 0 or an exact region table (0 is Stokes flow).
    dynamic_viscosity, prescribed_velocity, traction, body_force_density, element_order: as in
        galerkin.stokes.solve_stokes (traction is sigma n, the do-nothing condition of the convective form).
    initial_velocity: None (start from the Stokes solution) or a (N + E, 2) array at the P2 degrees of
        freedom, as NavierStokesResult.velocity (for example the solution at a lower Reynolds number); its
        values at prescribed degrees of freedom are replaced by the prescribed ones.
    coordinate_system: "cartesian" (a NavierStokesResult per metre of depth) or "axisymmetric" ((r, z), no
        swirl, as galerkin.stokes.solve_stokes; an AxisymmetricNavierStokesResult over the full revolution).

    Raises NavierStokesConvergenceError when Picard then Newton do not reach a normalized residual of 1e-10.
    """
    problem, u, pressure, _multiplier, _reaction, history = _solve(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity,
        traction=traction, body_force_density=body_force_density, initial_velocity=initial_velocity,
        element_order=element_order, coordinate_system=coordinate_system)
    flow, shear = _stokes.boundary_summaries(problem, mesh, u)
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    n2 = problem.n2
    if problem.axisymmetric:
        return AxisymmetricNavierStokesResult(
            snapshot, readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)), readonly_copy(problem.space.edges),
            readonly_copy(pressure), flow, shear, problem.dissipation(u),
            problem.axial_reactions(_reaction), tuple(history), len(history))
    return NavierStokesResult(snapshot, readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)),
                              readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear,
                              problem.dissipation(u), tuple(history), len(history))
