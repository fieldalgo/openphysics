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
normalized residual is at most 1e-10 (at most 25 steps); the momentum part is measured against the pressure
from its reference (the median), with the rows' rounding floor (galerkin._flow_residual), so a large constant
pressure does not end the iteration early. No convergence raises NavierStokesConvergenceError with the residual
history. Where rounding at the absolute pressure level limits the stop by more than 100 (rounding_level) a
FlowRoundingWarning is raised, above 1e4 ValueError. NumPy only. See docs/packages/galerkin/navier_stokes.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _flow_coordinates
from . import _flow_residual
from . import _navier_stokes_common as _ns_common
from . import _stokes_common as _stokes
from .core.checks import readonly_copy
from .mesh import Mesh
from ._public import ResultSurface

__all__ = ["AxisymmetricNavierStokesResult", "FlowRoundingWarning", "NavierStokesConvergenceError",
           "NavierStokesResult", "solve_navier_stokes"]

FlowRoundingWarning = _flow_residual.FlowRoundingWarning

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
    plus newton_residuals, the normalized residuals after every nonlinear step (Picard, then Newton),
    iteration_count, the number of those steps, and rounding_level (dimensionless), the factor by which rounding
    at the absolute pressure level limited the stop at the accepted iterate (F / (1e-10 S_dyn), galerkin._flow_residual;
    0.0 when there is nothing to round). Arrays are read-only.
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
    rounding_level: float = 0.0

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
    wall_shear_stress, viscous_dissipation in W, reaction_force in N), plus newton_residuals, iteration_count and
    rounding_level, as NavierStokesResult. Arrays are read-only."""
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
    rounding_level: float = 0.0

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "flow rates, powers and forces"
    UNITS = MappingProxyType({
        "velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s", "wall_shear_stress": "Pa",
        "viscous_dissipation": "W", "reaction_force": "N", "iteration_count": "1"})


def _solve(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None, body_force_density=None,
           initial_velocity=None, element_order=2, coordinate_system="cartesian"):
    """The problem, velocity, pressure, multiplier, reactions and the residual history, for the tests; the
    accepted iterate's rounding level is problem.rounding_level (refused above 1e4, warned above 1e2)."""
    _stokes.refuse(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
                    prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
                    initial_velocity=initial_velocity)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    problem = _ns_common.NavierStokes(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction,
                                      body_force_density, _flow_coordinates.is_axisymmetric(coordinate_system))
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
        problem.rounding_level = _flow_residual.check(problem.rounding, _TOLERANCE, _unit(problem))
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
    problem.rounding_level = _flow_residual.check(problem.rounding, _TOLERANCE, _unit(problem))
    reaction = problem.A @ u + problem.oseen(u) @ u + problem.B.T @ pressure - problem.load
    return problem, u, pressure, multiplier, reaction, history


def _unit(problem):
    """The unit of the momentum rows: N/m per metre of depth, N over the full revolution."""
    return "N" if problem.axisymmetric else "N/m"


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

    Raises NavierStokesConvergenceError when Picard then Newton do not reach a normalized residual of 1e-10. Warns
    (FlowRoundingWarning) when rounding at the absolute pressure level limits the stop by more than 100
    (rounding_level), and raises ValueError above 1e4 unless the flow is at rest; solve in gauge pressure then.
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
            problem.axial_reactions(_reaction), tuple(history), len(history), problem.rounding_level)
    return NavierStokesResult(snapshot, readonly_copy(np.stack([u[:n2], u[n2:]], axis=1)),
                              readonly_copy(problem.space.edges), readonly_copy(pressure), flow, shear,
                              problem.dissipation(u), tuple(history), len(history), problem.rounding_level)
