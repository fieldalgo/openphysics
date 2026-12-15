# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady incompressible Navier-Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra.

Solves

    rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0,

on a conforming straight-sided tetrahedral mesh in metres, for the velocity u (m/s) and the pressure p (Pa), with
the element, boundary conditions, pressure gauge and refusals of galerkin.stokes3d. The convective term is taken
in the convective form ``c(w; u, v) = int rho (w . grad) u . v``, integrated exactly (degree 5) by the collapsed
4 x 4 x 4 Gauss rule; the natural boundary condition is the traction ``sigma n`` (do-nothing), without backflow
stabilization. The nonlinear system is solved as galerkin.navier_stokes does in 2D: from the Stokes solution
(or ``initial_velocity``) by Picard (Oseen) steps, until the update is below 1e-2 of the velocity or for at most
5 steps, then by Newton's method with the exact Jacobian until the normalized residual is at most 1e-10 (at most
25 steps). No convergence raises galerkin.navier_stokes.NavierStokesConvergenceError with the residual history.
Every linear system (non-symmetric) is solved by sparse LU, refused above 300,000 unknowns. See
docs/packages/galerkin/navier_stokes3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _navier_stokes3d_common as ns_common
from . import _stokes3d_common as common
from ._public import ResultSurface, refuse_text
from .navier_stokes import NavierStokesConvergenceError
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["NavierStokes3DResult", "solve_navier_stokes_3d"]

MAX_UNKNOWNS = 300_000
_PICARD_STEPS = 5               # at most; Picard stops earlier once the update is below _PICARD_UPDATE
_PICARD_UPDATE = 1e-2           # relative (max norm) velocity update that ends the Picard phase
_NEWTON_STEPS = 25              # at most
_TOLERANCE = 1e-10              # normalized residual
_STAGNATION = (5, 0.9)          # this many consecutive Newton steps each reducing the residual by less than this


#: test hook for the registered discrimination check: False drops the Newton part from the Jacobian
INJECT = {"newton_part": True}
#: the last solve's number of Picard steps (read by tests)
LAST = {}


@dataclass(frozen=True, eq=False)
class NavierStokes3DResult(ResultSurface):
    """A 3D steady Navier-Stokes solution.

    The fields of galerkin.stokes3d.Stokes3DResult: velocity (N + E, 3) m/s at the P2 nodes of ``mesh``
    (vertices, then edge midpoints in the order of ``edges``), edges (E, 2), pressure (N,) Pa at the vertices,
    volumetric_flow_rate {tag: m^3/s} (outward flux), wall_shear_stress {tag: (F_tag, 3) Pa} and
    viscous_dissipation (W, ``int 2 mu eps:eps``); plus newton_residuals, the normalized residuals after every
    nonlinear step (Picard, then Newton), and iteration_count, the number of those steps. Arrays are read-only.
    """

    mesh: QuadraticMesh3D
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    volumetric_flow_rate: dict
    wall_shear_stress: dict
    viscous_dissipation: float
    newton_residuals: tuple
    iteration_count: int

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "volumetric_flow_rate": "m^3/s",
                              "wall_shear_stress": "Pa", "viscous_dissipation": "W", "iteration_count": "1"})


def _iterate(system, initial_velocity):
    """Picard then Newton; the velocity, pressure, multiplier and residual history."""
    setup, problem = system.setup, system.problem
    A, load = problem.A, setup.load
    if initial_velocity is None:
        u, pressure, multiplier = system.solve(A, load)
    else:
        start = np.asarray(initial_velocity, dtype=float)
        if start.shape != (system.n2, 3) or not np.all(np.isfinite(start)):
            raise ValueError(f"initial_velocity must be a finite ({system.n2}, 3) array at the P2 nodes (vertices, "
                             "then edge midpoints), as NavierStokes3DResult.velocity")
        u = start.ravel().copy()
        u[setup.keys] = setup.u[setup.keys]                    # the prescribed values replace the start's
        pressure, multiplier = np.zeros(system.nv), 0.0
    history = []
    r = system.residual(u, pressure, multiplier)
    if initial_velocity is None and r <= _TOLERANCE:
        LAST["picard_steps"] = 0
        return u, pressure, history
    for _ in range(_PICARD_STEPS):
        u_next, pressure, multiplier = system.solve(A + system.oseen(u), load)
        update = np.max(np.abs(u_next - u))/max(np.max(np.abs(u_next)), np.finfo(float).tiny)
        u = u_next
        r = system.residual(u, pressure, multiplier)
        history.append(r)
        if r <= _TOLERANCE or update < _PICARD_UPDATE:
            break
    LAST["picard_steps"] = len(history)
    slow = 0
    for _ in range(_NEWTON_STEPS):
        if r <= _TOLERANCE:
            break
        C = system.oseen(u)
        jacobian = A + C + system.newton_part(u) if INJECT["newton_part"] else A + C
        rhs = load + C @ u if INJECT["newton_part"] else load
        u, pressure, multiplier = system.solve(jacobian, rhs)
        r_next = system.residual(u, pressure, multiplier)
        history.append(r_next)
        slow = slow + 1 if r_next > _STAGNATION[1]*r else 0
        r = r_next
        if slow >= _STAGNATION[0]:
            raise NavierStokesConvergenceError(
                f"Newton stagnated: {_STAGNATION[0]} consecutive steps each reduced the residual by less than "
                f"{_STAGNATION[1]} (last normalized residual {r:.3e})", history)
    if r > _TOLERANCE:
        raise NavierStokesConvergenceError(
            f"no convergence in {_PICARD_STEPS} Picard and {_NEWTON_STEPS} Newton steps (normalized residual "
            f"{r:.3e} > {_TOLERANCE:g}); a Reynolds-number continuation through initial_velocity may help", history)
    return u, pressure, history


def solve_navier_stokes_3d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity=None, traction=None,
                           body_force_density=None, initial_velocity=None,
                           element_order=2) -> NavierStokes3DResult:
    """Steady incompressible Navier-Stokes flow on a Mesh3D (lifted to P2) or a QuadraticMesh3D, in SI.

    mass_density: rho >= 0 in kg/m^3, or {region: rho} (0 is Stokes flow).
    dynamic_viscosity, prescribed_velocity, traction, body_force_density, element_order: as in
        galerkin.stokes3d.solve_stokes_3d (traction is sigma n, the do-nothing condition of the convective form).
    initial_velocity: None (start from the Stokes solution) or an (N + E, 3) array at the P2 nodes, as
        NavierStokes3DResult.velocity (for example the solution at a lower Reynolds number); its values at
        prescribed components are replaced by the prescribed ones.

    Returns a NavierStokes3DResult. Raises galerkin.navier_stokes.NavierStokesConvergenceError when Picard then
    Newton do not reach a normalized residual of 1e-10. Refuses what solve_stokes_3d refuses (direct solve), a
    negative mass density, and an initial_velocity of the wrong shape.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity)):
        if not callable(value):
            refuse_text(name, value)
    if element_order != 2 or isinstance(element_order, (bool, np.bool_)):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure): equal-order P1-P1 "
                         "fails the discrete inf-sup condition")
    mesh = common.quadratic(mesh, "solve_navier_stokes_3d")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    density = ns_common.density(mesh, mass_density)
    setup = common.Setup(mesh, dynamic_viscosity, prescribed_velocity, traction, body_force_density)
    system = ns_common.System(setup, density)
    u, pressure, history = _iterate(system, initial_velocity)
    pressure = np.array(pressure)
    velocity, flow, shear, dissipation = common.summaries(system.problem, mesh, u, pressure)
    for array in (velocity, pressure, *shear.values()):
        array.setflags(write=False)
    return NavierStokes3DResult(mesh, velocity, mesh.edges, pressure, MappingProxyType(flow),
                                MappingProxyType(shear), dissipation, tuple(float(r) for r in history), len(history))
