# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D transient incompressible Navier-Stokes flow on Taylor-Hood (P2 velocity, P1 pressure) tetrahedra.

Solves

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0,

on a conforming straight-sided tetrahedral mesh in metres, from an initial velocity, with the space discretization
of galerkin.navier_stokes3d (Taylor-Hood, convective form integrated exactly, the boundary conditions, pressure
gauge and refusals of galerkin.stokes3d) and the time discretization of galerkin.transient_navier_stokes: BDF2,
``rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)``, on a uniform grid after one backward Euler start step. Every step
is solved by Newton's method with the exact Jacobian (mass term included), starting from the extrapolation
``2 u^n - u^{n-1}`` (``u^0`` for the first step); every step takes at least one Newton solve and stops at a
normalized residual of at most 1e-10 (at most 10 solves), else TransientNavierStokes3DConvergenceError names the
step. The initial velocity is used as given (not projected onto discretely divergence-free fields). Every linear
system is solved by sparse LU, refused above 300,000 unknowns, or with solver="gmres" by the block-preconditioned GMRES
of galerkin.navier_stokes3d (galerkin._navier_stokes3d_krylov) with the mass term in the velocity block. Each Newton
solve is for the correction from the current iterate (velocity and pressure; for a step's first solve the start
velocity with the previous step's pressure, zero before the first step), to the relative residual
max(1e-12, min(1e-4, 1e-2 r)) of that correction system, r the normalized residual of the iterate. See
docs/packages/galerkin/transient_navier_stokes3d.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from . import _blocked_passages
from . import _flow_residual
from . import _navier_stokes3d_common as ns_common
from . import _navier_stokes3d_krylov as _krylov
from . import _stokes3d_common as common
from ._flow_residual import OpenBalanceWarning
from ._public import ResultSurface, refuse_text
from .core.checks import uniform_step
from .navier_stokes3d import MAX_UNKNOWNS
from .quadratic_mesh3d import QuadraticMesh3D
from .stokes3d import CellsAcrossWarning

__all__ = ["OpenBalanceWarning", "TransientNavierStokes3DConvergenceError", "TransientNavierStokes3DResult",
           "solve_transient_navier_stokes_3d"]

_NEWTON_STEPS = 10              # Newton solves per time step, at most (at least one is always taken)
_TOLERANCE = 1e-10              # normalized residual
MAX_GMRES_UNKNOWNS = 470_799    # solver="gmres": the largest size measured within 13 GiB and 3,600 s (channel K, n = 26)
_SCHUR = ("lsc", "pressure_mass")

#: test hook for the registered effect check: False solves each Newton system for the whole iterate from zero (the
#: form before the fix, whose tolerance was relative to the full right side)
INJECT = {"correction": True}
#: with solver="gmres", the GMRES iteration count of every linear solve of the last call (read by tests)
LAST = {}


def _forcing(r):
    """The relative residual asked of a GMRES solve that starts from an iterate of normalized residual r."""
    return max(1e-12, min(1e-4, 1e-2*r))


class TransientNavierStokes3DConvergenceError(RuntimeError):
    """Newton's method did not converge in a time step; ``time_index`` is the index into ``time`` of the instant
    that step reaches (1 for the first step) and ``history`` the normalized residuals after each Newton solve of
    that step."""

    def __init__(self, message, time_index, history):
        super().__init__(message)
        self.time_index = int(time_index)
        self.history = tuple(float(r) for r in history)


@dataclass(frozen=True, eq=False)
class TransientNavierStokes3DResult(ResultSurface):
    """A 3D transient Navier-Stokes flow.

    time (S+1,) s; velocity (S+1, N+E, 3) m/s at the P2 nodes of ``mesh`` (vertices, then edge midpoints in the
    order of ``edges``), velocity[0] the initial velocity as used; pressure (S, N) Pa at the vertices, where
    **pressure[k] is the pressure at time[k+1]** (no pressure is defined at time[0]: only a velocity is given
    there); wall_force {tag: (S, 3) N} for every prescribed_velocity tag, the force the fluid exerts on that part
    of the boundary at time[k+1], from the consistent reactions of its prescribed velocity components (a node
    shared by two tags counts in both); newton_residuals (S,) the final normalized residual of every step;
    iteration_count the number of Newton solves over all steps; volumetric_flow_rate {tag: (S+1,) m^3/s} for every
    nonempty face tag, int u . n dS with n outward (positive leaving the domain), at every instant;
    linear_iterations, with solver="gmres", the GMRES iteration count of every linear solve in order over all steps,
    None for "direct". Arrays are read-only.
    """

    mesh: QuadraticMesh3D
    time: np.ndarray
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    wall_force: dict
    newton_residuals: tuple
    iteration_count: int
    volumetric_flow_rate: Mapping = MappingProxyType({})
    linear_iterations: tuple | None = None

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "velocity": "m/s", "pressure": "Pa", "wall_force": "N",
                              "iteration_count": "1", "volumetric_flow_rate": "m^3/s", "linear_iterations": "1"})


def _at(value, t):
    """A boundary or load value at time t: constants pass through, (points, t) callbacks become points ones."""
    if callable(value):
        return lambda points: value(points, t)
    return value


def _mapping_at(mapping, t):
    if mapping is None or not isinstance(mapping, Mapping):
        return mapping                                  # galerkin._stokes3d_common refuses a non-mapping
    return {tag: _at(value, t) for tag, value in mapping.items()}


def _times(time):
    t = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) else None     # a copy: made read-only
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t, ": BDF2 here has a fixed step")


class _Transient:
    """The steady system of galerkin._navier_stokes3d_common with the rho-weighted P2 mass matrix and the boundary
    data and load of each instant."""

    def __init__(self, mesh, density, viscosity, prescribed, traction, force, t0):
        self.setup = common.Setup(mesh, viscosity, _mapping_at(prescribed, t0), _mapping_at(traction, t0),
                                  _at(force, t0))
        self.system = ns_common.System(self.setup, density)
        self.system.keep_factors = True                  # they estimate the velocity's error at each step
        self.prescribed, self.traction, self.force = prescribed, traction, force
        system = self.system
        local = np.einsum("tq,qa,qb->tab", system.weights, system.values, system.values)     # (T, 10, 10)
        tets = system.tets
        rows = 3*tets[:, :, None, None] + np.arange(3)[None, None, None, :]
        cols = 3*tets[:, None, :, None] + np.arange(3)[None, None, None, :]
        values = np.broadcast_to(local[..., None], local.shape + (3,))
        n = 3*system.n2
        self.M = sp.csr_matrix((values.ravel(), (np.broadcast_to(rows, values.shape).ravel(),
                                                 np.broadcast_to(cols, values.shape).ravel())), shape=(n, n))
        exterior = mesh.lift_faces(mesh.linear_mesh.outward_boundary_faces())
        self.exterior = exterior
        self.tag_keys = {}
        keys = set(self.setup.keys.tolist())
        for tag in (prescribed or {}):
            nodes = np.unique(np.asarray(mesh.tagged_faces[tag]))
            self.tag_keys[tag] = np.array(sorted(k for k in (3*nodes[:, None] + np.arange(3)).ravel().tolist()
                                                 if k in keys), dtype=int)

    def at_time(self, t):
        """Set the prescribed values and the load of instant t."""
        setup, problem = self.setup, self.system.problem
        held = problem.prescribe(_mapping_at(self.prescribed, t))
        keys = np.array(sorted(held), dtype=int)
        if not np.array_equal(keys, setup.keys):
            raise ValueError("prescribed_velocity must hold the same components at every instant")
        u = np.zeros(3*problem.n2)
        u[keys] = [held[k] for k in keys.tolist()]
        if setup.enclosed:
            flux = common.net_flux(problem, self.exterior, u)
            if flux:
                raise ValueError(f"at t = {t:.6g} s the velocity prescribed on the whole boundary carries a net flux "
                                 f"of {flux:.3e} m^3/s: incompressible flow has nowhere to go"
                                 + common.net_flux_hint(problem, self.exterior, u, flux))
        setup.u = u
        setup.load = (problem.body_load(_at(self.force, t)) + problem.traction_load(_mapping_at(self.traction, t)))

    def momentum(self, u, pressure, coefficient, history):
        """The momentum residual (all rows) and the magnitudes of its terms."""
        problem, setup, M = self.system.problem, self.setup, self.M
        C = self.system.oseen(u)
        terms = [coefficient*(M @ u), problem.A @ u, C @ u, problem.B.T @ pressure, -setup.load, -history]
        self.integrals = terms[0] - history, terms[2], terms[4]
        scale = (coefficient*(abs(M) @ np.abs(u)) + abs(problem.A) @ np.abs(u) + abs(C) @ np.abs(u)
                 + abs(problem.B.T) @ np.abs(pressure) + np.abs(setup.load) + np.abs(history))
        return sum(terms), scale

    def residual(self, u, pressure, multiplier, coefficient, history):
        """The normalized residual of one time step's nonlinear system: momentum at the free velocity components,
        continuity and (enclosed) the gauge, each relative to the largest magnitude of the terms that make it up."""
        problem, setup = self.system.problem, self.setup
        momentum, scale = self.momentum(u, pressure, coefficient, history)
        free, gauge = setup.free, setup.enclosed
        parts = [momentum[free], problem.B @ u + (multiplier*problem.mean if gauge else 0.0)]
        scales = [scale[free], abs(problem.B) @ np.abs(u) + (abs(multiplier)*problem.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([problem.mean @ pressure]))
            scales.append(np.array([problem.mean @ np.abs(pressure)]))
        system = self.system
        system.defect, system.estimate = (parts[0], parts[1], float(parts[2][0]) if gauge else 0.0), None
        system.terms = scales[0], scales[1]
        self.sums = momentum, free, self.integrals, scale
        return _flow_residual.normalized(parts, scales)

    def imbalance(self):
        """What the last residual's state leaves of the total momentum balance (galerkin._flow_residual)."""
        return _flow_residual.imbalance(lambda rows: rows.reshape(-1, 3).sum(axis=0), *self.sums)

    def forces(self, u, pressure, coefficient, history):
        """{tag: (3,) N}: minus the sum of the consistent reactions at each tag's prescribed components."""
        momentum, _ = self.momentum(u, pressure, coefficient, history)
        out = {}
        for tag, keys in self.tag_keys.items():
            force = np.zeros(3)
            np.add.at(force, keys % 3, -momentum[keys])
            out[tag] = force
        return out


def _start(mesh, initial_velocity, n2):
    if callable(initial_velocity):
        start = common.field(initial_velocity, mesh.nodes, "initial_velocity")
    else:
        start = np.asarray(initial_velocity, dtype=float)
    if start.shape != (n2, 3) or not np.all(np.isfinite(start)):
        raise ValueError(f"initial_velocity must be a finite ({n2}, 3) array at the P2 nodes (vertices, then edge "
                         "midpoints), or a callback points (n, 3) -> (n, 3)")
    return start.ravel().copy()


def _solve(mesh, *, mass_density, dynamic_viscosity, time, initial_velocity, prescribed_velocity=None, traction=None,
           body_force_density=None, element_order=2, solver="direct", schur_complement=None, velocity_block=None):
    """The problem, time, velocities (S+1, 3 n2), pressures (S, N), forces, final residuals and Newton counts."""
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity), ("time", time),
                        ("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("body_force_density", body_force_density), ("initial_velocity", initial_velocity)):
        if not callable(value):
            refuse_text(name, value)
    if element_order != 2 or isinstance(element_order, (bool, np.bool_)):
        raise ValueError("element_order must be 2 (Taylor-Hood P2 velocity, P1 pressure): equal-order P1-P1 "
                         "fails the discrete inf-sup condition")
    if not isinstance(solver, str) or solver not in ("direct", "gmres"):
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    if schur_complement is not None:
        if solver == "direct":
            raise ValueError("schur_complement applies to solver='gmres' only")
        if not isinstance(schur_complement, str) or schur_complement not in _SCHUR:
            raise ValueError(f"schur_complement must be one of {_SCHUR}, not {schur_complement!r}")
    _krylov.check_velocity_block(velocity_block, solver)
    t, dt = _times(time)
    mesh = common.quadratic(mesh, "solve_transient_navier_stokes_3d")
    unknowns = 3*mesh.num_nodes + mesh.linear_mesh.num_nodes
    if solver == "direct" and unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    if solver == "gmres" and unknowns > MAX_GMRES_UNKNOWNS:
        raise ValueError(f"the system has {unknowns} unknowns, above the gmres limit of {MAX_GMRES_UNKNOWNS}")
    density = ns_common.density(mesh, mass_density)
    problem = _Transient(mesh, density, dynamic_viscosity, prescribed_velocity, traction, body_force_density, t[0])
    system = problem.system
    krylov = None if solver == "direct" else _krylov.Krylov(system, schur_complement or "lsc", velocity_block)
    LAST.clear()
    LAST["gmres_iterations"] = []
    velocities = [_start(mesh, initial_velocity, system.n2)]
    pressures, forces, finals, counts, open_ = [], {tag: [] for tag in problem.tag_keys}, [], [], []
    A = system.problem.A
    for step in range(1, len(t)):
        problem.at_time(t[step])
        if step == 1:                                             # backward Euler start
            coefficient, history = 1.0/dt, problem.M @ velocities[-1]/dt
            u = velocities[-1].copy()
        else:                                                     # BDF2
            coefficient = 1.5/dt
            history = problem.M @ (2.0*velocities[-1] - 0.5*velocities[-2])/dt
            u = 2.0*velocities[-1] - velocities[-2]
        system.earlier_speed = max(float(np.max(np.abs(v))) for v in velocities[-2:])
        residuals = []
        pressure, r = None, np.inf
        if krylov is not None:
            pressure = pressures[-1] if pressures else np.zeros(system.nv)
            r = problem.residual(u, pressure, 0.0, coefficient, history)
        settled = _flow_residual.Settled(system)

        def newton(state):
            u, pressure, _multiplier, r = state
            C = system.oseen(u)
            jacobian = coefficient*problem.M + A + C + system.newton_part(u)
            if krylov is None:
                u, pressure, multiplier = system.solve(jacobian, problem.setup.load + history + C @ u)
            else:
                try:
                    start = (u, pressure) if INJECT["correction"] else None
                    u, pressure, multiplier, count = krylov.solve(jacobian, problem.setup.load + history + C @ u,
                                                                  _forcing(r), start=start)
                except _krylov.LinearStall as exc:
                    advice = _krylov.stall_advice(mesh, _krylov.stall_remedies(
                        velocity_block, bool(np.any(system.density > 0)), "a smaller time step"),
                                                  system.problem.viscosity)
                    raise TransientNavierStokes3DConvergenceError(
                        f"time step {step} (t = {t[step]:.6g} s): the iterative linear solve did not converge: {exc}; "
                        f"{advice}", step, residuals) from exc
                LAST["gmres_iterations"].append(count)
            return u, pressure, multiplier, problem.residual(u, pressure, multiplier, coefficient, history)

        def converged(state):
            return state[-1] <= _TOLERANCE and settled(state[0])
        state = u, pressure, 0.0, r
        for _ in range(_NEWTON_STEPS):
            state = newton(state)
            r = state[-1]
            residuals.append(r)
            if converged(state):
                break
        if r > _TOLERANCE:
            raise TransientNavierStokes3DConvergenceError(
                f"time step {step} (t = {t[step]:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves "
                f"(normalized residual {residuals[-1]:.3e} > {_TOLERANCE:g}); a smaller time step may help",
                step, residuals)
        if not settled.usable:
            raise TransientNavierStokes3DConvergenceError(
                f"time step {step} (t = {t[step]:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves: {settled.shortfall}; a "
                "smaller time step may help", step, residuals)
        (u, pressure, _multiplier, r), further, left = _flow_residual.balanced(state, newton, converged, problem.imbalance,
                                                                               len(residuals) < _NEWTON_STEPS)
        for tag, force in problem.forces(u, pressure, coefficient, history).items():
            forces[tag].append(force)
        velocities.append(u)
        pressures.append(np.array(pressure))
        finals.append(r)
        counts.append(len(residuals) + further)
        open_.append(left)
    _flow_residual.warn_open(open_)
    return mesh, problem, t, np.array(velocities), np.array(pressures), forces, finals, counts


def solve_transient_navier_stokes_3d(mesh, *, mass_density, dynamic_viscosity, time, initial_velocity,
                                     prescribed_velocity=None, traction=None, body_force_density=None,
                                     element_order=2, solver="direct", schur_complement=None,
                                     velocity_block=None) -> TransientNavierStokes3DResult:
    """3D transient incompressible Navier-Stokes flow (BDF2, Newton per step) on a Mesh3D (lifted to P2) or a
    QuadraticMesh3D, in SI; returns a TransientNavierStokes3DResult.

    mass_density: rho >= 0 in kg/m^3, or {region: rho}; dynamic_viscosity: mu in Pa s, or {region: mu}.
    time: (S+1,) instants in s, strictly increasing and uniformly spaced (to rounding), S >= 1.
    initial_velocity: an (N + E, 3) array at the P2 nodes (as the result's velocity[0]) or a callback
        points (n, 3) -> (n, 3) evaluated there; used as given (not projected).
    prescribed_velocity, traction, body_force_density, element_order: as in galerkin.stokes3d.solve_stokes_3d,
        where every callback takes (points, t) (constants are constant in time); the prescribed components must
        be the same at every instant.
    solver: "direct" (sparse LU, the default; up to 300,000 unknowns) or "gmres" (the right-preconditioned GMRES of
        galerkin.navier_stokes3d's solver="gmres" on every Newton system, the mass term in the velocity block; up to
        470,799 unknowns; needs the optional PyAMG extra, otherwise galerkin's AMGUnavailableError).
    schur_complement: with "gmres" only, "lsc" (the default when None) or "pressure_mass".
    velocity_block: with "gmres" only, None (the default, one V-cycle) or "two_level", as in
        galerkin.navier_stokes3d.solve_navier_stokes_3d (advised up to a cell Reynolds number of about 12.5).

    The result's pressure[k] and wall_force[tag][k] belong to time[k+1]. Raises
    TransientNavierStokes3DConvergenceError when a step's Newton iteration does not reach a normalized residual
    of 1e-10 in 10 solves, or (solver="gmres") when a linear solve does not converge. Refuses what
    solve_navier_stokes_3d refuses, and a time grid that is not uniform. Warns (galerkin.stokes3d.CellsAcrossWarning)
    when a passage is blocked by the mesh or has too few cells across.
    """
    mesh, problem, t, velocities, pressures, forces, finals, counts = _solve(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, time=time,
        initial_velocity=initial_velocity, prescribed_velocity=prescribed_velocity, traction=traction,
        body_force_density=body_force_density, element_order=element_order, solver=solver,
        schur_complement=schur_complement, velocity_block=velocity_block)
    found = _blocked_passages.notice(mesh, problem.setup.keys, list(prescribed_velocity or ()), velocities[1:])
    if found:
        warnings.warn(found, CellsAcrossWarning, stacklevel=2)
    velocity = velocities.reshape(len(t), -1, 3)
    wall = {tag: np.array(values).reshape(-1, 3) for tag, values in forces.items()}
    flow = {tag: np.array([common.boundary_flux(problem.system.problem, np.asarray(faces), u)[0] for u in velocities])
            for tag, faces in mesh.tagged_faces.items() if len(faces)}
    for array in (t, velocity, pressures, *wall.values(), *flow.values()):
        array.setflags(write=False)
    return TransientNavierStokes3DResult(mesh, t, velocity, mesh.edges, pressures, MappingProxyType(wall),
                                         tuple(float(r) for r in finals), int(sum(counts)), MappingProxyType(flow),
                                         tuple(int(k) for k in LAST["gmres_iterations"]) if solver == "gmres" else None)
