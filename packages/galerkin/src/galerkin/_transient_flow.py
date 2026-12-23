# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private time stepping of the 2D transient Navier–Stokes flow (galerkin.transient_navier_stokes): the
per-step problem on a fixed or moved mesh, the uniform time grid, and the moving-mesh stepper that keeps its BDF2
history between steps (also used by galerkin.fsi's transient coupling). The steps' rounding states and the
once-per-solve warning are in ``rounding_level``."""
from collections.abc import Mapping

import numpy as np

from . import _flow_residual
from . import _navier_stokes_common as _ns_common
from . import _stokes_common as _stokes
from .core.checks import uniform_step
from .mesh import Mesh

NEWTON_STEPS = 10              # Newton solves per time step, at most (at least one is always taken)
TOLERANCE = 1e-10              # normalized residual


class TransientNavierStokesConvergenceError(RuntimeError):
    """Newton's method did not converge in a time step; ``time_index`` is the index into ``time`` of the instant
    that step reaches (1 for the first step) and ``history`` the normalized residuals after each Newton solve of
    that step."""
    __module__ = "galerkin.transient_navier_stokes"      # its public home; defined here for the stepper

    def __init__(self, message, time_index, history):
        super().__init__(message)
        self.time_index = int(time_index)
        self.history = tuple(float(r) for r in history)


def at(value, t):
    """A boundary or load value at time t: constants pass through, (x, y, t) callbacks become (x, y) ones."""
    if callable(value):
        return lambda x, y: value(x, y, t)
    return value


def mapping_at(mapping, t):
    if mapping is None:
        return None
    if not isinstance(mapping, Mapping):
        return mapping                                  # galerkin.stokes refuses it with its own message
    return {tag: at(value, t) for tag, value in mapping.items()}


class Transient(_ns_common.NavierStokes):
    def __init__(self, mesh, density, viscosity, prescribed, traction, force, t0):
        super().__init__(mesh, density, viscosity, mapping_at(prescribed, t0), mapping_at(traction, t0),
                         at(force, t0))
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
        self.fixed = self._dirichlet(mapping_at(self.prescribed_all, t))
        load = np.zeros(2 * self.n2)
        force = at(self.force_all, t)
        if force is not None:
            f = _stokes.vector_field(force, self.points[..., 0], self.points[..., 1], "body_force_density")
            for d in range(2):
                local = np.matmul(self.weights * f[..., d], self.p2_values)
                load += np.bincount((self.space.cells + d * self.n2).ravel(), weights=local.ravel(),
                                    minlength=2 * self.n2)
        for tag, (edges, value) in self._traction_tags(mapping_at(self.traction_all, t)).items():
            load += self._edge_load(edges, value, f"traction[{tag!r}]")
        self.load = load

    def step_residual(self, u, pressure, multiplier, gauge, free, mass_coefficient, history_load, advecting=None):
        """The normalized residual of one time step's nonlinear system:
        mass_coefficient M u + A u + C(a) u + B^T p - load - history_load at the free dofs, continuity, gauge, with
        the advecting velocity a = u (a = u - w on a moving mesh), each relative to its own scale; the momentum
        against the pressure measured from its reference, with the rounding floor (galerkin._flow_residual). Sets
        ``rounding``, the state of this iterate."""
        C = self.oseen(u if advecting is None else advecting)
        mu_ = mass_coefficient * (self.M @ u)
        momentum = mu_ + self.A @ u + C @ u + self.B.T @ pressure - self.load - history_load
        terms = (mass_coefficient * (abs(self.M) @ np.abs(u)) + abs(self.A) @ np.abs(u) + abs(C) @ np.abs(u)
                 + np.abs(history_load))
        part = self.momentum_part(momentum, terms, pressure, self.load, free)
        parts = [self.B @ u + (multiplier * self.mean if gauge else 0.0)]
        scales = [abs(self.B) @ np.abs(u) + (abs(multiplier) * self.mean if gauge else 0.0)]
        if gauge:
            parts.append(np.array([self.mean @ pressure]))
            scales.append(np.array([self.mean @ np.abs(pressure)]))
        return max(_flow_residual.ratio(part, _flow_residual.TOLERANCE), _flow_residual.normalized(parts, scales))


def rounding_level(states, unit="N/m"):
    """The largest rounding level over the accepted steps (0.0 for none), after a FlowRoundingWarning once if a step
    not at rest is in the warning band (galerkin._flow_residual; each step was refused above it already)."""
    _flow_residual.check(_flow_residual.worst(states), TOLERANCE, unit)
    return max((float(s.level) for s in states), default=0.0)


def times(time):
    t = np.asarray(time, dtype=float) if not isinstance(time, str) else None
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t, ": BDF2 here has a fixed step")


def moved(mesh, nodes):
    return Mesh(nodes, mesh.triangles, {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)


def p2_vector(problem, nodal):
    """(2 n2,) components of a nodal (N, 2) field extended linearly to the P2 midpoints."""
    e = problem.space.edges
    full = np.concatenate([nodal, 0.5 * (nodal[e[:, 0]] + nodal[e[:, 1]])])
    return np.concatenate([full[:, 0], full[:, 1]])


class AleStepper:
    """Moving-mesh steps of the flow (backward Euler first, BDF2 after) with the history kept between steps: the last
    two node positions and velocities. ``trial`` solves one step on given node positions without changing the history
    (prescribed values may be replaced for that step); ``accept`` commits a trial. The moving-mesh solve and the
    transient fluid–structure coupling both step through it."""

    def __init__(self, mesh, density, viscosity, prescribed, traction, force, t0, dt, x0, u0,
                 newton_steps=NEWTON_STEPS, tolerance=TOLERANCE):
        self.mesh, self.density, self.viscosity = mesh, density, viscosity
        self.newton_steps, self.tolerance = newton_steps, tolerance
        self.prescribed, self.traction, self.force = prescribed, traction, force
        self.dt = dt
        self.xs, self.us, self.t = [np.asarray(x0, dtype=float)], [np.asarray(u0, dtype=float)], t0
        self.roundings = []                       # the accepted steps' rounding states (galerkin._flow_residual)

    def trial(self, t_new, x_new, step, prescribed=None):
        dt = self.dt
        problem = Transient(moved(self.mesh, x_new), self.density, self.viscosity,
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
        w = p2_vector(problem, w_nodes)
        residuals = []
        pressure, multiplier = None, 0.0
        for _ in range(self.newton_steps):
            N = problem.newton_part(u)
            matrix = coefficient * problem.M + problem.A + problem.oseen(u - w) + N
            u, pressure, multiplier, _reaction = problem.solve(matrix, problem.load + history + N @ u)
            r = problem.step_residual(u, pressure, multiplier, gauge, free, coefficient, history, advecting=u - w)
            residuals.append(r)
            if r <= self.tolerance:
                break
        else:
            raise TransientNavierStokesConvergenceError(
                f"time step {step} (t = {t_new:.6g} s): no convergence in {self.newton_steps} Newton solves "
                f"(normalized residual {residuals[-1]:.3e} > {self.tolerance:g}); a smaller time step may help",
                step, residuals)
        return {"problem": problem, "u": u, "pressure": pressure, "w_nodes": w_nodes, "w": w, "x": x_new,
                "t": t_new, "residuals": residuals, "rate": rate, "coefficient": coefficient, "history": history,
                "rounding": problem.rounding}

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
        """Commit a trial; a step whose rounding level is above the refusal band (and not at rest) raises
        ValueError (galerkin._flow_residual.check; the warning is the caller's, once per solve)."""
        _flow_residual.check(state["rounding"], TOLERANCE, "N/m", warn=False)
        self.roundings.append(state["rounding"])
        self.xs = (self.xs + [state["x"]])[-2:]
        self.us = (self.us + [state["u"]])[-2:]
        self.t = state["t"]

    def rate_of(self, state):
        """The scheme's discrete time derivative of the nodal velocities in a trial (2 n2,)."""
        c = state["rate"]
        out = c[0] * state["u"] + c[1] * self.us[-1]
        return out + c[2] * self.us[-2] if c[2] else out
