# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D transient incompressible Navier–Stokes flow on Taylor–Hood (P2 velocity, P1 pressure) triangles.

Solves, per metre of depth,

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0,

on a conforming triangle mesh in metres, from an initial velocity, with the space discretization of
galerkin.navier_stokes (Taylor–Hood, convective form, the Stokes boundary conditions and pressure gauge). Time
is integrated on a uniform grid by BDF2, ``rho (3 u^{n+1} - 4 u^n + u^{n-1}) / (2 dt)``, after one backward
Euler start step. Every step is solved by Newton's method with the exact Jacobian, starting from the
extrapolation ``2 u^n - u^{n-1}`` (``u^0`` for the first step); every step takes at least one Newton solve and
stops at a normalized residual of at most 1e-10 (at most 10 solves), else
TransientNavierStokesConvergenceError names the step. The initial velocity is used as given (it is not
projected onto discretely divergence-free fields), so the pressure of the first steps can carry an initial
layer. NumPy only. See docs/packages/galerkin/transient_navier_stokes.md.

With ``mesh_displacement`` the mesh moves (arbitrary Lagrangian–Eulerian form, non-conservative): node k sits at
X_k + d_k(t), the P2 midpoints follow the straight edges, and every step solves

    rho (du/dt|_mesh + ((u - w) . grad) u) - div(2 mu eps(u)) + grad p = f,     div u = 0

on the configuration of its new time level, where du/dt|_mesh is BDF2 (backward Euler in the first step) of the
nodal values and the mesh velocity w is the same difference of the node positions (consistent with them, so the
scheme reproduces the area change of every triangle exactly for motions linear in time from the second step on).
All matrices are assembled on the new configuration; boundary values and loads are evaluated there. See
docs/packages/galerkin/ale_navier_stokes.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _navier_stokes_common as _ns_common
from . import _stokes_common as _stokes
from .core.checks import readonly_copy
from .mesh import Mesh
from ._public import ResultSurface

__all__ = ["TransientNavierStokesConvergenceError", "TransientNavierStokesResult", "solve_transient_navier_stokes"]

_NEWTON_STEPS = 10              # Newton solves per time step, at most (at least one is always taken)
_TOLERANCE = 1e-10              # normalized residual
_UNIFORM = 1e-12                # relative tolerance on equal time steps


class TransientNavierStokesConvergenceError(RuntimeError):
    """Newton's method did not converge in a time step; ``time_index`` is the index into ``time`` of the instant
    that step reaches (1 for the first step) and ``history`` the normalized residuals after each Newton solve of
    that step."""

    def __init__(self, message, time_index, history):
        super().__init__(message)
        self.time_index = int(time_index)
        self.history = tuple(float(r) for r in history)


@dataclass(frozen=True)
class TransientNavierStokesResult(ResultSurface):
    """A transient Navier–Stokes flow, per metre of depth.

    time (S+1,) s; velocity (S+1, N+E, 2) m/s at the P2 degrees of freedom (the nodes, then the midpoints of
    ``edges``), velocity[0] the initial velocity as used; pressure (S, N) Pa at the nodes, where **pressure[k]
    is the pressure at time[k+1]** (no pressure is defined at time[0]: only a velocity is given there);
    newton_residuals (S,) the final normalized residual of every step; iteration_count the number of Newton
    solves over all steps. With a mesh displacement, node_coordinates (S+1, N, 2) m holds the node positions at every
    instant and mesh_velocity (S+1, N, 2) m/s the mesh velocity the scheme used at every instant (zero at time[0]);
    the velocity and pressure live on the mesh of their instant. Without one both are None. wall_force_per_depth
    {tag: (S, 2)} N/m for every prescribed-velocity tag, the force the fluid exerts on that boundary at time[k+1]:
    minus the consistent reactions (rho-mass term, viscous, convective, pressure and load) of the step's own system
    summed over the velocity dofs on the tag's edges, so a dof shared by two tags counts in both; on a moving mesh the
    system is that of the step's new configuration with the convecting velocity u - w. volumetric_flow_rate_per_depth
    {tag: (S+1,)} m^2/s for every tag of mesh.boundary_edges, int u . n ds with n outward (positive leaving the
    domain), at every instant, on the mesh of that instant. Arrays are read-only.
    """
    mesh: Mesh
    time: np.ndarray
    velocity: np.ndarray
    edges: np.ndarray
    pressure: np.ndarray
    newton_residuals: tuple
    iteration_count: int
    node_coordinates: np.ndarray = None
    mesh_velocity: np.ndarray = None
    wall_force_per_depth: Mapping = MappingProxyType({})
    volumetric_flow_rate_per_depth: Mapping = MappingProxyType({})

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "flow rates and powers"
    UNITS = MappingProxyType({"time": "s", "velocity": "m/s", "pressure": "Pa", "iteration_count": "1",
                              "node_coordinates": "m", "wall_force_per_depth": "N/m",
                              "volumetric_flow_rate_per_depth": "m^2/s"})
    # mesh_velocity (m/s) is not in UNITS: UNITS lists the physmat registry quantities among the fields, and the
    # mesh velocity is a structural field (tests/_support/api_units_structural.json), the motion of the mesh itself;
    # its unit is stated in the docstring above.


def _at(value, t):
    """A boundary or load value at time t: constants pass through, (x, y, t) callbacks become (x, y) ones."""
    if callable(value):
        return lambda x, y: value(x, y, t)
    return value


def _mapping_at(mapping, t):
    if mapping is None:
        return None
    if not isinstance(mapping, Mapping):
        return mapping                                  # galerkin.stokes refuses it with its own message
    return {tag: _at(value, t) for tag, value in mapping.items()}


class _Transient(_ns_common.NavierStokes):
    def __init__(self, mesh, density, viscosity, prescribed, traction, force, t0):
        super().__init__(mesh, density, viscosity, _mapping_at(prescribed, t0), _mapping_at(traction, t0),
                         _at(force, t0))
        self.prescribed_all, self.traction_all, self.force_all = prescribed, traction, force
        nn = np.matmul(np.swapaxes(self._weighted_values(), 1, 2), self.p2_values)  # sum_q rho w_q N_i N_j
        self.M = self._matrix({(0, 0): nn, (1, 1): nn})       # rho-weighted P2 mass, both components
        self.tag_dofs = {}
        for tag in (prescribed or {}):
            edges = self.tag_edges(tag, "prescribed_velocity")
            dofs = {int(d) for a, b in edges.tolist() for d in (a, b, self._edge_dof(a, b))}
            if tag in mesh.boundary and tag not in mesh.boundary_edges:
                dofs.update(int(d) for d in np.asarray(mesh.boundary[tag]).tolist())
            self.tag_dofs[tag] = np.array(sorted(dofs), dtype=int)
        self.flow_edges = {tag: self.tag_edges(tag, "boundary") for tag in mesh.boundary_edges
                           if len(mesh.boundary_edges[tag])}

    def momentum(self, u, pressure, coefficient, history, advecting=None):
        """The momentum residual of a step at every row: coefficient M u + A u + C(a) u + B^T p - load - history,
        with the advecting velocity a = u (a = u - w on a moving mesh)."""
        C = self.oseen(u if advecting is None else advecting)
        return coefficient * (self.M @ u) + self.A @ u + C @ u + self.B.T @ pressure - self.load - history

    def forces(self, u, pressure, coefficient, history, advecting=None):
        """{tag: (2,) N/m}: minus the sum of the consistent reactions at each tag's velocity dofs."""
        momentum = self.momentum(u, pressure, coefficient, history, advecting)
        return {tag: np.array([-momentum[dofs].sum(), -momentum[dofs + self.n2].sum()])
                for tag, dofs in self.tag_dofs.items()}

    def flows(self, u):
        """{tag: m^2/s}: int u . n ds over each boundary tag's edges, n outward, on this problem's mesh."""
        return {tag: self.boundary_flux(u, edges) for tag, edges in self.flow_edges.items()}

    def at_time(self, t):
        """Set the prescribed values and the load at time t."""
        self.fixed = self._dirichlet(_mapping_at(self.prescribed_all, t))
        load = np.zeros(2 * self.n2)
        force = _at(self.force_all, t)
        if force is not None:
            f = _stokes.vector_field(force, self.points[..., 0], self.points[..., 1], "body_force_density")
            for d in range(2):
                local = np.matmul(self.weights * f[..., d], self.p2_values)
                load += np.bincount((self.space.cells + d * self.n2).ravel(), weights=local.ravel(),
                                    minlength=2 * self.n2)
        for tag, (edges, value) in self._traction_tags(_mapping_at(self.traction_all, t)).items():
            load += self._edge_load(edges, value, f"traction[{tag!r}]")
        self.load = load

    def step_residual(self, u, pressure, multiplier, gauge, free, mass_coefficient, history_load, advecting=None):
        """The normalized residual of one time step's nonlinear system:
        mass_coefficient M u + A u + C(a) u + B^T p - load - history_load at the free dofs, continuity, gauge, with
        the advecting velocity a = u (a = u - w on a moving mesh)."""
        C = self.oseen(u if advecting is None else advecting)
        mu_ = mass_coefficient * (self.M @ u)
        momentum = mu_ + self.A @ u + C @ u + self.B.T @ pressure - self.load - history_load
        scale = (mass_coefficient * (abs(self.M) @ np.abs(u)) + abs(self.A) @ np.abs(u) + abs(C) @ np.abs(u)
                 + abs(self.B.T) @ np.abs(pressure) + np.abs(self.load) + np.abs(history_load))
        parts = [momentum[free], self.B @ u + (multiplier * self.mean if gauge else 0.0)]
        scales = [scale[free], abs(self.B) @ np.abs(u) + (abs(multiplier) * self.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        bound = max(max(float(np.max(s)) if len(s) else 0.0 for s in scales), np.finfo(float).tiny)
        return max(float(np.max(np.abs(r))) if len(r) else 0.0 for r in parts) / bound


def _times(time):
    t = np.asarray(time, dtype=float) if not isinstance(time, str) else None
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    dt = np.diff(t)
    if np.any(dt <= 0):
        raise ValueError("time must be strictly increasing")
    if np.max(np.abs(dt - dt[0])) > _UNIFORM * dt[0]:
        raise ValueError("time must be uniformly spaced (to 1e-12 relative): BDF2 here has a fixed step")
    return t, float(dt[0])


def _moved(mesh, nodes):
    return Mesh(nodes, mesh.triangles, {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)


def _node_coordinates(mesh, mesh_displacement, t):
    """(S+1, N, 2) node positions X + d(t_k); refuses inverted triangles."""
    X = np.asarray(mesh.nodes, dtype=float)
    if callable(mesh_displacement):
        d = np.stack([_stokes.vector_field(lambda x, y, tk=tk: mesh_displacement(x, y, tk), X[:, 0], X[:, 1],
                                           "mesh_displacement") for tk in t])
    else:
        d = np.asarray(mesh_displacement, dtype=float)
        if d.shape != (len(t), len(X), 2):
            raise ValueError(f"mesh_displacement must be an ({len(t)}, {len(X)}, 2) array (m) of node displacements "
                             "at every instant, or a callback (X, Y, t) -> (..., 2)")
    if not np.all(np.isfinite(d)):
        raise ValueError("mesh_displacement must be finite")
    x = X[None] + d
    tri = np.asarray(mesh.triangles)
    p0, p1, p2 = x[:, tri[:, 0]], x[:, tri[:, 1]], x[:, tri[:, 2]]
    area2 = ((p1[..., 0] - p0[..., 0]) * (p2[..., 1] - p0[..., 1])
             - (p2[..., 0] - p0[..., 0]) * (p1[..., 1] - p0[..., 1]))
    ref = ((X[tri[:, 1], 0] - X[tri[:, 0], 0]) * (X[tri[:, 2], 1] - X[tri[:, 0], 1])
                                  - (X[tri[:, 2], 0] - X[tri[:, 0], 0]) * (X[tri[:, 1], 1] - X[tri[:, 0], 1]))
    bad = np.argwhere(area2 * np.sign(ref)[None] <= 0)
    if len(bad):
        k, e = bad[0]
        raise ValueError(f"mesh_displacement inverts or collapses triangle {int(e)} at time index {int(k)} "
                         f"(t = {t[k]:.6g} s)")
    return x


def _p2_vector(problem, nodal):
    """(2 n2,) components of a nodal (N, 2) field extended linearly to the P2 midpoints."""
    e = problem.space.edges
    full = np.concatenate([nodal, 0.5 * (nodal[e[:, 0]] + nodal[e[:, 1]])])
    return np.concatenate([full[:, 0], full[:, 1]])


def _solve(mesh, **kwargs):
    """The problem, time, velocities (S+1, 2 n2), pressures (S, N), final residuals and Newton counts per step."""
    return _solve_all(mesh, **kwargs)[:6]


def _solve_all(mesh, *, mass_density, dynamic_viscosity, time, initial_velocity, prescribed_velocity=None,
               traction=None, body_force_density=None, element_order=2):
    """``_solve``'s values, then the wall forces {tag: [(2,)] per step} and flow rates {tag: [per instant]}."""
    _stokes.refuse(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, time=time,
                   prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
                   initial_velocity=initial_velocity)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    t, dt = _times(time)
    problem = _Transient(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density, t[0])
    n2 = problem.n2
    if callable(initial_velocity):
        pts = np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[problem.space.edges[:, 0]]
                                                 + mesh.nodes[problem.space.edges[:, 1]])])
        start = _stokes.vector_field(initial_velocity, pts[:, 0], pts[:, 1], "initial_velocity")
    else:
        start = np.asarray(initial_velocity, dtype=float)
    if start.shape != (n2, 2) or not np.all(np.isfinite(start)):
        raise ValueError(f"initial_velocity must be a finite ({n2}, 2) array at the P2 degrees of freedom (the "
                         "nodes, then the edge midpoints), or a callback (x, y) -> (..., 2)")
    velocities = [np.concatenate([start[:, 0], start[:, 1]])]
    pressures, finals, counts = [], [], []
    forces = {tag: [] for tag in problem.tag_dofs}
    flows = {tag: [value] for tag, value in problem.flows(velocities[0]).items()}
    for step in range(1, len(t)):
        problem.at_time(t[step])
        fixed = np.concatenate([problem.fixed, problem.fixed + n2])
        free = np.setdiff1d(np.arange(2 * n2), fixed)
        gauge = problem.enclosed()
        if step == 1:                                             # backward Euler start
            coefficient, history = 1.0 / dt, problem.M @ velocities[-1] / dt
            u = velocities[-1].copy()
        else:                                                     # BDF2
            coefficient = 1.5 / dt
            history = problem.M @ (2.0 * velocities[-1] - 0.5 * velocities[-2]) / dt
            u = 2.0 * velocities[-1] - velocities[-2]
        residuals = []
        pressure, multiplier = None, 0.0
        for _ in range(_NEWTON_STEPS):
            C = problem.oseen(u)
            matrix = coefficient * problem.M + problem.A + C + problem.newton_part(u)
            u, pressure, multiplier, _reaction = problem.solve(matrix, problem.load + history + C @ u)
            r = problem.step_residual(u, pressure, multiplier, gauge, free, coefficient, history)
            residuals.append(r)
            if r <= _TOLERANCE:
                break
        else:
            raise TransientNavierStokesConvergenceError(
                f"time step {step} (t = {t[step]:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves "
                f"(normalized residual {residuals[-1]:.3e} > {_TOLERANCE:g}); a smaller time step may help",
                step, residuals)
        for tag, force in problem.forces(u, pressure, coefficient, history).items():
            forces[tag].append(force)
        for tag, value in problem.flows(u).items():
            flows[tag].append(value)
        velocities.append(u)
        pressures.append(pressure)
        finals.append(residuals[-1])
        counts.append(len(residuals))
    return problem, t, np.array(velocities), np.array(pressures), finals, counts, forces, flows


class _AleStepper:
    """Moving-mesh steps of the flow (backward Euler first, BDF2 after) with the history kept between steps: the last
    two node positions and velocities. ``trial`` solves one step on given node positions without changing the history
    (prescribed values may be replaced for that step); ``accept`` commits a trial. The moving-mesh solve and the
    transient fluid–structure coupling both step through it."""

    def __init__(self, mesh, density, viscosity, prescribed, traction, force, t0, dt, x0, u0):
        self.mesh, self.density, self.viscosity = mesh, density, viscosity
        self.prescribed, self.traction, self.force = prescribed, traction, force
        self.dt = dt
        self.xs, self.us, self.t = [np.asarray(x0, dtype=float)], [np.asarray(u0, dtype=float)], t0

    def trial(self, t_new, x_new, step, prescribed=None):
        dt = self.dt
        problem = _Transient(_moved(self.mesh, x_new), self.density, self.viscosity,
                             self.prescribed if prescribed is None else prescribed, self.traction, self.force,
                             t_new)                                           # every matrix on the new configuration
        problem.at_time(t_new)
        n2 = problem.n2
        fixed = np.concatenate([problem.fixed, problem.fixed + n2])
        free = np.setdiff1d(np.arange(2 * n2), fixed)
        gauge = problem.enclosed()
        if len(self.us) == 1:                                     # backward Euler start
            coefficient, history = 1.0 / dt, problem.M @ self.us[-1] / dt
            u = self.us[-1].copy()
            w_nodes = (x_new - self.xs[-1]) / dt
            rate = (1.0 / dt, -1.0 / dt, 0.0)
        else:                                                     # BDF2 of the nodal values and of the positions
            coefficient = 1.5 / dt
            history = problem.M @ (2.0 * self.us[-1] - 0.5 * self.us[-2]) / dt
            u = 2.0 * self.us[-1] - self.us[-2]
            w_nodes = (3.0 * x_new - 4.0 * self.xs[-1] + self.xs[-2]) / (2.0 * dt)
            rate = (1.5 / dt, -2.0 / dt, 0.5 / dt)
        w = _p2_vector(problem, w_nodes)
        residuals = []
        pressure, multiplier = None, 0.0
        for _ in range(_NEWTON_STEPS):
            N = problem.newton_part(u)
            matrix = coefficient * problem.M + problem.A + problem.oseen(u - w) + N
            u, pressure, multiplier, _reaction = problem.solve(matrix, problem.load + history + N @ u)
            r = problem.step_residual(u, pressure, multiplier, gauge, free, coefficient, history, advecting=u - w)
            residuals.append(r)
            if r <= _TOLERANCE:
                break
        else:
            raise TransientNavierStokesConvergenceError(
                f"time step {step} (t = {t_new:.6g} s): no convergence in {_NEWTON_STEPS} Newton solves "
                f"(normalized residual {residuals[-1]:.3e} > {_TOLERANCE:g}); a smaller time step may help",
                step, residuals)
        return {"problem": problem, "u": u, "pressure": pressure, "w_nodes": w_nodes, "w": w, "x": x_new,
                "t": t_new, "residuals": residuals, "rate": rate, "coefficient": coefficient, "history": history}

    def mesh_velocity(self, x_new):
        """The scheme's mesh velocity (N, 2) for new node positions (backward Euler of the positions in the first
        step, BDF2 after), written with differences so that a node that does not move has exactly zero velocity; it
        equals the velocity ``trial`` uses up to rounding. The coupling sets the fluid's interface velocity from it, so
        that a corner shared with a no-slip wall gets exactly the wall's zero."""
        step = x_new - self.xs[-1]
        if len(self.xs) == 1:
            return step / self.dt
        return (3.0 * step - (self.xs[-1] - self.xs[-2])) / (2.0 * self.dt)

    def accept(self, state):
        self.xs = (self.xs + [state["x"]])[-2:]
        self.us = (self.us + [state["u"]])[-2:]
        self.t = state["t"]

    def rate_of(self, state):
        """The scheme's discrete time derivative of the nodal velocities in a trial (2 n2,)."""
        c = state["rate"]
        out = c[0] * state["u"] + c[1] * self.us[-1]
        return out + c[2] * self.us[-2] if c[2] else out


def _solve_ale(mesh, *, mass_density, dynamic_viscosity, time, initial_velocity, prescribed_velocity, traction,
               body_force_density, element_order, mesh_displacement):
    """As _solve on the moving mesh; also returns the node positions and mesh velocities (S+1, N, 2)."""
    _stokes.refuse(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, time=time,
                   prescribed_velocity=prescribed_velocity, traction=traction, body_force_density=body_force_density,
                   initial_velocity=initial_velocity, mesh_displacement=mesh_displacement)
    if isinstance(element_order, (bool, np.bool_)) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure): equal-order P1–P1 "
                         "violates the discrete inf-sup condition and is not offered")
    t, dt = _times(time)
    x = _node_coordinates(mesh, mesh_displacement, t)
    problem = _Transient(_moved(mesh, x[0]), mass_density, dynamic_viscosity, prescribed_velocity, traction,
                         body_force_density, t[0])
    n2 = problem.n2
    if callable(initial_velocity):
        e = problem.space.edges
        pts = np.concatenate([x[0], 0.5 * (x[0][e[:, 0]] + x[0][e[:, 1]])])
        start = _stokes.vector_field(initial_velocity, pts[:, 0], pts[:, 1], "initial_velocity")
    else:
        start = np.asarray(initial_velocity, dtype=float)
    if start.shape != (n2, 2) or not np.all(np.isfinite(start)):
        raise ValueError(f"initial_velocity must be a finite ({n2}, 2) array at the P2 degrees of freedom (the "
                         "nodes, then the edge midpoints), or a callback (x, y) -> (..., 2)")
    stepper = _AleStepper(mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density,
                          t[0], dt, x[0], np.concatenate([start[:, 0], start[:, 1]]))
    velocities = [stepper.us[-1]]
    w_nodes = np.zeros_like(x)
    pressures, finals, counts = [], [], []
    forces = {tag: [] for tag in problem.tag_dofs}
    flows = {tag: [value] for tag, value in problem.flows(velocities[0]).items()}     # on the mesh of time[0]
    for step in range(1, len(t)):
        state = stepper.trial(t[step], x[step], step)
        stepper.accept(state)
        problem = state["problem"]
        w_nodes[step] = state["w_nodes"]
        u, pressure = state["u"], state["pressure"]
        # the step's own system on its new configuration, convecting velocity u - w
        for tag, force in problem.forces(u, pressure, state["coefficient"], state["history"],
                                         advecting=u - state["w"]).items():
            forces[tag].append(force)
        for tag, value in problem.flows(u).items():                  # u . n on the moved mesh
            flows[tag].append(value)
        velocities.append(u)
        pressures.append(pressure)
        finals.append(state["residuals"][-1])
        counts.append(len(state["residuals"]))
    return problem, t, np.array(velocities), np.array(pressures), finals, counts, x, w_nodes, forces, flows


def solve_transient_navier_stokes(mesh, *, mass_density, dynamic_viscosity, time, initial_velocity,
                                  prescribed_velocity=None, traction=None, body_force_density=None, element_order=2,
                                  mesh_displacement=None):
    """Solve 2D transient incompressible Navier–Stokes flow (BDF2, Newton per step); returns a
    TransientNavierStokesResult.

    mass_density: rho in kg/m^3, a real scalar >= 0 or an exact region table; dynamic_viscosity: mu in Pa s.
    time: (S+1,) instants in s, strictly increasing and uniformly spaced (1e-12 relative), S >= 1.
    initial_velocity: a (N+E, 2) array at the P2 degrees of freedom (as the result's velocity[0]) or a callback
        (x, y) -> (..., 2) interpolated there; used as given (not projected).
    prescribed_velocity, traction, body_force_density: as in galerkin.stokes.solve_stokes, where every callback
        takes (x, y, t) (constants are constant in time); the prescribed boundary must keep the tags it has.
    element_order: 2, Taylor–Hood.
    mesh_displacement: None (a fixed mesh) or the displacement of the mesh nodes from ``mesh.nodes`` (m), an
        (S+1, N, 2) array or a callback (X, Y, t) -> (..., 2) of the reference node coordinates; the mesh then moves
        (arbitrary Lagrangian–Eulerian form, see the module docstring). Boundary values, loads and the initial
        velocity are evaluated on the moved mesh. A displacement that inverts a triangle raises ValueError.

    The result's pressure[k] belongs to time[k+1]. Raises TransientNavierStokesConvergenceError when a step's
    Newton iteration does not reach a normalized residual of 1e-10 in 10 solves.
    """
    args = dict(mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, time=time,
                initial_velocity=initial_velocity, prescribed_velocity=prescribed_velocity, traction=traction,
                body_force_density=body_force_density, element_order=element_order)
    if mesh_displacement is None:
        problem, t, velocities, pressures, finals, counts, forces, flows = _solve_all(mesh, **args)
        positions = mesh_velocity = None
    else:
        problem, t, velocities, pressures, finals, counts, positions, mesh_velocity, forces, flows = _solve_ale(
            mesh, mesh_displacement=mesh_displacement, **args)
    n2 = problem.n2
    snapshot = Mesh(mesh.nodes.copy(), mesh.triangles.copy(), {k: v.copy() for k, v in mesh.boundary.items()},
                    {k: v.copy() for k, v in mesh.boundary_edges.items()},
                    None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    return TransientNavierStokesResult(
        snapshot, readonly_copy(t), readonly_copy(np.stack([velocities[:, :n2], velocities[:, n2:]], axis=-1)),
        readonly_copy(problem.space.edges), readonly_copy(pressures), tuple(finals), int(sum(counts)),
        None if positions is None else readonly_copy(positions),
        None if mesh_velocity is None else readonly_copy(mesh_velocity),
        MappingProxyType({tag: readonly_copy(np.array(v).reshape(-1, 2)) for tag, v in forces.items()}),
        MappingProxyType({tag: readonly_copy(np.array(v, dtype=float)) for tag, v in flows.items()}))
