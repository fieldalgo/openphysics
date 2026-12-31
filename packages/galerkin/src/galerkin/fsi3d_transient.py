# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient fluid–structure interaction in 3D: the moving-mesh flow of the Taylor–Hood tetrahedra of
``galerkin.transient_navier_stokes3d`` around a dynamic St. Venant–Kirchhoff solid on straight-sided P2 tetrahedra,
in SI units. The 3D counterpart of ``galerkin.fsi.solve_transient_fsi_2d``, with the same time integration and
coupling:

- the fluid: BDF2 on the moving mesh (backward Euler in the first step), history kept between steps, the
  non-conservative ALE form with the convecting velocity u - w; the mesh velocity w is the same scheme's difference
  of the node positions, and the fluid's interface velocity is that mesh velocity;
- the solid: Newmark's average acceleration (``spectral_radius=None``) or generalized-alpha (Chung and Hulbert
  1993) with the external force, the fluid's included, mixed at n+1-alpha_f; Newton's method with the exact
  St. Venant–Kirchhoff tangent of ``galerkin.hyperelasticity3d`` in every step;
- the interface force: the step's discrete momentum residual with its inertia at the fluid's interface P2 nodes,
  less the share of a neighbouring face with a prescribed velocity (as ``galerkin.fsi3d``), handed node to node
  to the solid, or (``straight_interface=True``) reduced through the tie of the solid's interface edge midpoints to
  their chords;
- the mesh motion: the steady 3D extension (1/volume by default) from the reference mesh in every iteration;
- the coupling: a partitioned Dirichlet–Neumann iteration on the solid's interface vertex displacement, IQN-ILS with
  the columns of the last ``reuse_steps`` steps or Aitken, restarts on a tenfold residual growth to above the
  attempt's first residual or on a failed trial.

``solve_st_venant_kirchhoff_dynamic_3d`` is the dynamic solid alone. See docs/packages/galerkin/fsi3d_transient.md.
"""
import time as _clock
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _elasticity3d
from . import _flow_residual
from . import _fsi3d_common as _shared
from . import _navier_stokes3d_common as _ns
from . import _quadratic_bulk3d
from . import _stokes3d_common as _common
from ._fsi3d_common import int_at_least as _int_at_least, orientation as _orientation, positive as _positive
from ._public import ResultSurface, refuse_text
from ._solid_operators3d import SolidOperators
from .core.checks import readonly_copy, uniform_step
from .fsi import FsiConvergenceError, SolidConvergenceError
from .fsi3d import SQUEEZE_WARNING
from .hyperelasticity3d import st_venant_kirchhoff_stress
from .mesh3d import Mesh3D
from .navier_stokes3d import MAX_UNKNOWNS
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["EnergyBalanceWarning", "FsiConvergenceError", "SolidConvergenceError", "StVenantKirchhoffDynamic3DResult",
           "TransientFsi3DResult", "solve_st_venant_kirchhoff_dynamic_3d", "solve_transient_fsi_3d"]

#: a run warns (EnergyBalanceWarning) at the first step whose energy excess exceeds this fraction of its reference
#: energy while that reference is the start energy E(0) (the result's ``energy_excess`` is the largest over the run)
ENERGY_EXCESS = 1e-2
#: while the reference is the work of the given loads (a driven run), the bound on the excess: the run warns when the
#: excess has stayed above it for ENERGY_DRIVEN_STEPS steps in a row
ENERGY_EXCESS_DRIVEN = 2e-2
ENERGY_DRIVEN_STEPS = 5
#: a start displacement that the tie changes by more than this (mass norm, relative) warns
TIE_START_CHANGE = 5e-2


class EnergyBalanceWarning(UserWarning):
    """The coupled energy grew beyond what the given loads supplied (W-FSI-ENERGY): E(t) + the fluid's dissipation
    + its outflow - the work of the given loads exceeded E(0) by more than its bound of the reference energy (see
    TransientFsi3DResult.energy_excess)."""


def _interface_work_mismatch(time, solid_power, fluid_power):
    """The largest |int_0^t (P_s - P_f) dt| over the run, relative to the larger of int |P_s| dt and int |P_f| dt
    (trapezoid rule on the instants; 0 when both powers vanish): the rule of the 2D document kind's
    W-FSI-INTERFACE-POWER. A step-to-step alternation that cancels does not count; a drift of the exchanged work does."""
    t = np.asarray(time, dtype=float)

    def cumulative(f):
        f = np.asarray(f, dtype=float)
        return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))])
    ps, pf = np.asarray(solid_power, dtype=float), np.asarray(fluid_power, dtype=float)
    gap = float(np.max(np.abs(cumulative(ps - pf))))
    scale = float(max(cumulative(np.abs(ps))[-1], cumulative(np.abs(pf))[-1]))
    return gap / scale if scale > 0 else 0.0

_NEWTON_MAX = 30                    # solid Newton updates per step
_DYNAMIC_TOL = 1e-10                # a solid step's residual relative to its force magnitudes
_ROUNDING = 1e3 * np.finfo(float).eps
_FLUID_NEWTON = 10                  # fluid Newton solves per trial, at most
_FLUID_TOL = 1e-10                  # the fluid's normalized residual
_ORDERING = "COLAMD"
_IQN_FILTER = 1e-3
_IQN_FIRST_RELAXATION = 0.1
_AITKEN_START = 0.5
_RESTART_GROWTH = 10.0
_RESTART_RELAXATION = 0.1
_TIE_ASPECT = 2.0                   # the tie warns above this longest-over-shortest edge of a wetted solid face
_CHUNK = 512

_update_hook = None                 # tests only: (step, attempt, iteration, d) -> d after every update
_load_hook = None                   # tests only: (step, attempt, iteration, fluid interface force (M, 3)) -> None
#: the fluid part's statistics of the last solve_transient_fsi_3d (wall seconds, factorizations, linear solves)
LAST = {}


# ============================================================================= the dynamic solid

def _generalized_alpha(spectral_radius):
    """(alpha_m, alpha_f, gamma, beta) of generalized-alpha for rho_inf (Chung and Hulbert 1993), as in 2D."""
    r = float(spectral_radius)
    am, af = (2.0 * r - 1.0) / (r + 1.0), r / (r + 1.0)
    gamma = 0.5 - am + af
    return am, af, gamma, 0.25 * (1.0 - am + af) ** 2


def _spectral_radius(value):
    if value is None:
        return None
    if isinstance(value, str):
        refuse_text("spectral_radius", value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
            or not np.isfinite(float(value)) or not 0.0 <= float(value) <= 1.0:
        raise ValueError("spectral_radius must be None (Newmark's average acceleration) or a number in [0, 1]")
    return float(value)


class _Svk:
    """St. Venant–Kirchhoff element forces on a straight-sided QuadraticMesh3D: the four-point degree-two rule (exact
    for the linear part), the displacement gradient from the displacements relative to the first vertex."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio):
        linear = mesh.linear_mesh
        gradients, self.volumes = _elasticity3d.element_geometry(linear)
        _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        self.shear = np.broadcast_to(np.asarray(shear, dtype=float), (linear.num_tets,))
        self.lame = np.broadcast_to(np.asarray(lame, dtype=float), (linear.num_tets,))
        _values, deriv = _quadratic_bulk3d.tet10_basis(_quadratic_bulk3d.STIFFNESS_POINTS)
        self.grad = np.einsum("qak,tkj->tqaj", deriv, gradients)                      # (T, 4, 10, 3)
        self.w = self.volumes[:, None] * np.full(4, 0.25)                             # (T, 4)
        self.tets = mesh.tets
        self.dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), -1)
        self.rows = np.repeat(self.dofs, self.dofs.shape[1], axis=1)
        self.cols = np.tile(self.dofs, (1, self.dofs.shape[1]))

    def parts(self):
        for first in range(0, len(self.tets), _CHUNK):
            yield slice(first, first + _CHUNK)

    def gradient(self, x, part):
        """(t, Q, 3, 3) displacement gradients H of elements ``part``."""
        local = x.reshape(-1, 3)[self.tets[part]]
        return np.einsum("tai,tqaj->tqij", local - local[:, :1], self.grad[part])

    def material(self, x, part, tangent=False):
        h = self.gradient(x, part)
        mu = np.broadcast_to(self.shear[part, None], h.shape[:2])
        lam = np.broadcast_to(self.lame[part, None], h.shape[:2])
        return st_venant_kirchhoff_stress(h, mu, lam, tangent=tangent)


class _Dynamics:
    """The St. Venant–Kirchhoff step on a straight-sided QuadraticMesh3D, in the reduced coordinates x = P q + c of
    the held components (constant) and, optionally, the tied edge midpoints; state u, v, a kept between steps."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, rho, dt, held, initial_displacement, initial_velocity,
                 spectral_radius=None, tie=None, initial_force=None):
        self.mesh, self.dt = mesh, dt
        self.solid = _Svk(mesh, youngs_modulus, poisson_ratio)
        operators = SolidOperators(mesh, youngs_modulus, poisson_ratio, rho)
        self.M = operators.mass.tocsr()
        self.K0 = operators.stiffness.tocsr()
        self.n2 = n2 = mesh.num_nodes
        self.size = size = 3 * n2
        self.P, self.c, self.master = _reduction(n2, held, tie)
        self.PT = self.P.T.tocsr()
        self.absP, self.absPT = abs(self.P), abs(self.PT)
        self.Mr = (self.PT @ self.M @ self.P).tocsc()
        self.absM = abs(self.M)
        self.stiff = self._rounding_forces(youngs_modulus, poisson_ratio)
        u = self._tie_start(self._start(initial_displacement, "initial_displacement"), tie is not None)
        v = self.P @ self._start(initial_velocity, "initial_velocity")[self.master]
        f0 = np.zeros(size) if initial_force is None else np.asarray(initial_force, dtype=float).ravel()
        self.u, self.v, self.t = u, v, None
        self.a = self.dry_acceleration(f0)
        self.alpha = None if spectral_radius is None else _generalized_alpha(spectral_radius)
        self.f_prev = f0

    def _start(self, value, name):
        if value is None:
            return np.zeros(self.size)
        arr = np.asarray(value, dtype=float)
        if arr.shape != (self.n2, 3) or not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} must be a finite ({self.n2}, 3) array at the solid's P2 nodes")
        return arr.ravel().copy()

    def project(self, x):
        """x with its held and tied components replaced by the reduction's (x = P q + c, q the free part of x)."""
        return self.P @ x[self.master] + self.c

    def _tie_start(self, x, tied):
        """The start displacement on the reduction. Without the tie, or when x is already on it, x = P x[master] + c.
        Otherwise the tied state nearest to x in the stiffness norm: P^T (K0 + s M) (P q + c - x) = 0, s = 1e-10 of
        the largest diagonal ratio of K0 to M (it only fixes the motions K0 leaves free). Its elastic force on the
        tied components is that of x, so a static shape of the untied solid becomes the tied one under the same
        load; replacing each midpoint by its chord's mean instead leaves the solid out of its discrete equilibrium,
        and a coupled start from there gained energy (9 times in its first step on a plate under still fluid)."""
        injected = self.project(x)
        self.tie_change = None
        if not tied or np.max(np.abs(injected - x), initial=0.0) <= 1e-12 * max(float(np.max(np.abs(x))),
                                                                                  np.finfo(float).tiny):
            return injected
        Kr = (self.PT @ self.K0 @ self.P).tocsc()
        ratio = self.K0.diagonal()[self.master] / np.maximum(self.M.diagonal()[self.master], np.finfo(float).tiny)
        shift = 1e-10 * float(np.max(ratio))
        rhs = self.PT @ ((self.K0 + shift * self.M) @ (x - self.c))
        tied_x = self.P @ splu((Kr + shift * self.Mr).tocsc()).solve(rhs) + self.c
        change, size = tied_x - x, float(x @ (self.M @ x))
        if size > 0:
            self.tie_change = (float(np.sqrt(change @ (self.M @ change) / size)), float(np.max(np.abs(x))),
                               float(np.max(np.abs(tied_x))))
        return tied_x

    def dry_acceleration(self, force):
        """The acceleration in equilibrium with ``force`` (full, 3 n2) and the internal forces of the state."""
        rhs = self.PT @ (force - self.internal(self.u)[0])
        return self.P @ splu(self.Mr).solve(rhs)

    def _rounding_forces(self, youngs_modulus, poisson_ratio):
        """(lambda + 2 mu) int |grad N_a| at every component: the scale at which the internal force rounds."""
        solid = self.solid
        per = np.einsum("tq,tqa->ta", solid.w, np.linalg.norm(solid.grad, axis=-1))
        out = np.zeros(self.n2)
        np.add.at(out, solid.tets, per * (solid.lame + 2 * solid.shear)[:, None])
        return np.repeat(out, 3)

    def internal(self, x, tangent=False):
        """(internal force (3 n2,), the sum of its element contributions' magnitudes, strain energy[, tangent])."""
        solid = self.solid
        force, magnitude, energy, data = np.zeros(self.size), np.zeros(self.size), 0.0, []
        for part in solid.parts():
            out = solid.material(x, part, tangent)
            w = solid.w[part]
            energy += float(np.sum(w * out[0]))
            local = np.einsum("tq,tqiJ,tqaJ->tai", w, out[1], solid.grad[part]).reshape(-1, solid.dofs.shape[1])
            np.add.at(force, solid.dofs[part], local)
            np.add.at(magnitude, solid.dofs[part], np.abs(local))
            if tangent:
                grad = solid.grad[part]
                left = np.einsum("tqaJ,tqiJkL->tqaikL", grad * w[:, :, None, None], out[2], optimize=True)
                data.append(np.einsum("tqaikL,tqbL->taibk", left, grad, optimize=True).reshape(len(local), -1))
        if not tangent:
            return force, magnitude, energy
        K = sp.coo_matrix((np.concatenate(data).ravel(), (solid.rows.ravel(), solid.cols.ravel())),
                          shape=(self.size, self.size)).tocsr()
        return force, magnitude, energy, K

    def strain_energy(self, x):
        return self.internal(x)[2]

    def kinetic(self, v):
        return 0.5 * float(v @ (self.M @ v))

    def trial(self, t_new, force, step):
        """One step to t_new under the full nodal ``force`` (3 n2,); the new state, not committed."""
        dt, P, PT, c = self.dt, self.P, self.PT, self.c
        u, v, a = self.u, self.v, self.a
        f_new = np.asarray(force, dtype=float).ravel()
        if self.alpha is None:
            am, af, gamma, beta = 0.0, 0.0, 0.5, 0.25
            f_mix = f_new
        else:
            am, af, gamma, beta = self.alpha
            f_mix = (1.0 - af) * f_new + af * self.f_prev
        predictor = u + dt * v + (0.5 - beta) * dt * dt * a
        cb = 1.0 / (beta * dt * dt)
        q = (u + dt * v)[self.master]               # Newton starts without the acceleration (as in 2D)
        history = []
        for _it in range(_NEWTON_MAX):
            x = P @ q + c
            acc = cb * (x - predictor)
            mixed = (1.0 - am) * acc + am * a
            xm = (1.0 - af) * x + af * u
            fi, fi_abs, _energy = self.internal(xm)
            R = PT @ (self.M @ mixed + fi - f_mix)
            forces = float(np.max(self.absPT @ (self.absM @ np.abs(mixed) + fi_abs + np.abs(f_mix)), initial=0.0))
            operands = (1.0 - am) * cb * (np.abs(x) + np.abs(predictor)) + abs(am) * np.abs(a)
            rounding = _ROUNDING * float(np.max(self.absPT @ (self.absM @ operands + self.stiff), initial=0.0))
            largest = float(np.max(np.abs(R), initial=0.0))
            norm = largest / max(forces, np.finfo(float).tiny)
            history.append(norm)
            if not np.isfinite(norm):
                break
            if largest <= _DYNAMIC_TOL * forces or (_it > 0 and largest <= rounding):
                break
            K = self.internal(xm, tangent=True)[3]
            J = (PT @ ((1.0 - af) * K + (1.0 - am) * cb * self.M) @ P).tocsc()
            q = q - splu(J).solve(R)
        else:
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration did not converge in time step {step} "
                                        f"(t = {t_new:.6g} s, last residual {history[-1]:.3e})", history)
        if not np.isfinite(history[-1]):
            raise SolidConvergenceError(f"the St. Venant–Kirchhoff Newton iteration diverged in time step {step} "
                                        f"(t = {t_new:.6g} s)", history)
        x = P @ q + c
        a_new = cb * (x - predictor)
        v_new = v + dt * ((1.0 - gamma) * a + gamma * a_new)
        return {"u": x, "v": v_new, "a": a_new, "t": t_new, "newton": len(history) - 1, "f_ext": f_new}

    def accept(self, state):
        self.u, self.v, self.a, self.t = state["u"], state["v"], state["a"], state["t"]
        self.f_prev = state["f_ext"]


def _reduction(n2, held, tie):
    """(P (3 n2, m) sparse, c (3 n2,), master dofs (m,)) of x = P q + c: held components {(node, i): value} are
    constant; with ``tie`` (midpoints (E,), ends (E, 2)) a free midpoint component is the mean of its ends' (each a
    master or a held value); every other component is a master."""
    size = 3 * n2
    c = np.zeros(size)
    is_held = np.zeros(size, dtype=bool)
    for (node, i), value in held.items():
        is_held[3 * node + i] = True
        c[3 * node + i] = value
    tied = np.zeros(size, dtype=bool)
    ends = {}
    if tie is not None:
        for m, (ea, eb) in zip(np.asarray(tie[0]).tolist(), np.asarray(tie[1]).tolist()):
            for i in range(3):
                dof = 3 * m + i
                if not is_held[dof]:
                    tied[dof] = True
                    ends[dof] = (3 * ea + i, 3 * eb + i)
    master = np.flatnonzero(~is_held & ~tied)
    column = -np.ones(size, dtype=np.int64)
    column[master] = np.arange(len(master))
    rows, cols, vals = list(master), list(range(len(master))), [1.0] * len(master)
    for dof, (ea, eb) in ends.items():
        for e in (ea, eb):
            if is_held[e]:
                c[dof] += 0.5 * c[e]
            else:
                rows.append(dof)
                cols.append(int(column[e]))
                vals.append(0.5)
    P = sp.csr_matrix((vals, (rows, cols)), shape=(size, len(master)))
    return P, c, master


@dataclass(frozen=True, eq=False)
class StVenantKirchhoffDynamic3DResult(ResultSurface):
    """St. Venant–Kirchhoff elastodynamics on a QuadraticMesh3D: time (S+1,) s; displacement and velocity
    (S+1, N+E, 3) at the P2 nodes; kinetic_energy and strain_energy (S+1,) J; quadratic_energy (S+1,) J, the
    linearized energy 1/2 v^T M v + 1/2 u^T K0 u (K0 the stiffness at u = 0); newton_iterations (S,)."""
    mesh: QuadraticMesh3D
    time: np.ndarray
    displacement: np.ndarray
    velocity: np.ndarray
    kinetic_energy: np.ndarray
    strain_energy: np.ndarray
    quadratic_energy: np.ndarray
    newton_iterations: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "displacement": "m", "velocity": "m/s", "kinetic_energy": "J",
                              "strain_energy": "J", "quadratic_energy": "J"})


def _times(time):
    if isinstance(time, (str, bytes)):
        refuse_text("time", time)
    t = np.array(time, dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t, ": the fluid's BDF2 and the solid's scheme have a fixed step")


def solve_st_venant_kirchhoff_dynamic_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, time,
                                         prescribed_displacement, initial_displacement=None, initial_velocity=None,
                                         force=None, spectral_radius=None):
    """St. Venant–Kirchhoff elastodynamics on a straight-sided ``QuadraticMesh3D`` (m), total Lagrangian, P2:
    rho u'' - div P(F) = f. Returns a :class:`StVenantKirchhoffDynamic3DResult`.

    The time integration, Newton iteration and stopping rule of ``galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d``
    in 3D: ``spectral_radius`` None is Newmark's average acceleration, a number in [0, 1] generalized-alpha with the
    external force mixed at n+1-alpha_f; the consistent P2 mass. youngs_modulus (Pa), poisson_ratio and mass_density
    (kg/m^3) are constants. prescribed_displacement {tag: (u_x, u_y, u_z)} on the mesh's face tags, None for a free
    component, constant in time (the held components have zero velocity). force: constant nodal forces (N+E, 3) N or
    None. initial_displacement and initial_velocity: (N+E, 3) arrays (zero by default; their held components are
    replaced by the prescribed values and zero); the initial acceleration is in equilibrium with them and the force.
    time: (S+1,) uniform instants (s)."""
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("time", time), ("initial_displacement", initial_displacement),
                        ("initial_velocity", initial_velocity), ("force", force), ("spectral_radius", spectral_radius)):
        refuse_text(name, value)
    if not isinstance(mesh, QuadraticMesh3D):
        raise ValueError("mesh must be a galerkin.QuadraticMesh3D (straight-sided ten-node tetrahedra)")
    rho = _positive(mass_density, "mass_density")
    t, dt = _times(time)
    held = _shared.solid_constraints(mesh, prescribed_displacement)
    load = None
    if force is not None:
        load = np.asarray(force, dtype=float)
        if load.shape != (mesh.num_nodes, 3) or not np.all(np.isfinite(load)):
            raise ValueError(f"force must be a finite ({mesh.num_nodes}, 3) array of nodal forces (N)")
        load = load.ravel()
    stepper = _Dynamics(mesh, youngs_modulus, poisson_ratio, rho, dt, held, initial_displacement, initial_velocity,
                        _spectral_radius(spectral_radius), initial_force=load)
    full = np.zeros(stepper.size) if load is None else load
    U, V, newton = [stepper.u.copy()], [stepper.v.copy()], []
    for step in range(1, len(t)):
        state = stepper.trial(t[step], full, step)
        stepper.accept(state)
        U.append(stepper.u.copy())
        V.append(stepper.v.copy())
        newton.append(state["newton"])
    U, V = np.array(U), np.array(V)
    kinetic = np.array([stepper.kinetic(v) for v in V])
    strain = np.array([stepper.strain_energy(u) for u in U])
    quadratic = kinetic + 0.5 * np.einsum("si,si->s", U, (stepper.K0 @ U.T).T)
    n2 = stepper.n2
    return StVenantKirchhoffDynamic3DResult(
        mesh=mesh, time=readonly_copy(t), displacement=readonly_copy(U.reshape(-1, n2, 3)),
        velocity=readonly_copy(V.reshape(-1, n2, 3)), kinetic_energy=readonly_copy(kinetic),
        strain_energy=readonly_copy(strain), quadratic_energy=readonly_copy(quadratic), newton_iterations=tuple(newton))


# ============================================================================= the moving-mesh flow

def _at(value, t):
    """A prescribed value at time t: constants pass through, (points, t) callables become points ones."""
    if callable(value):
        return lambda points: value(points, t)
    return value


class _Flow:
    """Moving-mesh flow steps (backward Euler first, BDF2 after), history kept between steps: the last two node
    positions and velocities. ``trial`` solves a step on given node positions with the interface velocity set to the
    mesh velocity, without changing the history; ``accept`` commits it."""

    def __init__(self, problem, dt, x0, u0, bc, traction, t0=0.0):
        self.problem, self.dt, self.bc, self.traction = problem, dt, bc, traction
        self.fluid = problem.fluid
        self.xs, self.us = [np.asarray(x0, dtype=float)], [np.asarray(u0, dtype=float).ravel()]
        self.nodes = problem.interface.nodes
        self.keys = (3 * self.nodes[:, None] + np.arange(3)).ravel()
        q = QuadraticMesh3D(Mesh3D(self.xs[0], self.fluid.tets, tagged_faces=self.fluid.tagged_faces))
        self.edges = q.edges
        self.nv = self.fluid.num_nodes
        held = _common.Problem(q, np.full(q.num_tets, problem.mu)).prescribe(
            {tag: _at(v, t0) for tag, v in bc.items()})
        self.wall_keys = np.array(sorted(k for k in self.keys.tolist() if k in held), dtype=np.int64)
        self.stats = {"seconds": 0.0, "factorizations": 0, "solves": 0}

    def p2(self, nodal):
        """(n2, 3) of a vertex field (N, 3) extended linearly to the edge midpoints."""
        return np.concatenate([nodal, 0.5 * (nodal[self.edges[:, 0]] + nodal[self.edges[:, 1]])])

    def build(self, x, t, interface_values):
        """The flow problem on node positions x at time t with the interface velocity (n2, 3) given."""
        moved = Mesh3D(x, self.fluid.tets, tagged_faces=self.fluid.tagged_faces)
        q = QuadraticMesh3D(moved)
        bc = {tag: _at(v, t) for tag, v in self.bc.items()}
        if "interface" in self.fluid.tagged_faces:
            bc["interface"] = (0.0, 0.0, 0.0)
        traction = None if self.traction is None else {tag: _at(v, t) for tag, v in self.traction.items()}
        setup = _common.Setup(q, self.problem.mu, bc, traction, None)
        density = np.full(q.num_tets, self.problem.rho)
        system = _ns.System(setup, density)
        values = interface_values[self.nodes].ravel()
        wall = np.isin(self.keys, self.wall_keys)
        if np.any(wall):
            own = setup.u[self.keys[wall]]
            scale = max(float(np.max(np.abs(values))), float(np.max(np.abs(own))), np.finfo(float).tiny)
            if np.max(np.abs(values[wall] - own)) > 1e-12 * scale:
                raise ValueError("an interface node on a face with a prescribed velocity moves against that face's "
                                 "velocity, so the face and the interface give the fluid two different velocities "
                                 "there: hold the solid's displacement where it meets that face "
                                 "(prescribed_displacement), or end the interface away from it")
        setup.u[self.keys[~wall]] = values[~wall]
        M = _mass(system)
        return q, setup, system, M

    def mesh_velocity(self, x_new):
        """The scheme's vertex velocity (N, 3), by differences, so that a node that does not move has exactly zero."""
        step = x_new - self.xs[-1]
        if len(self.xs) == 1:
            return step / self.dt
        return (3.0 * step - (self.xs[-1] - self.xs[-2])) / (2.0 * self.dt)

    def _linear(self, system, matrix, rhs, step):
        """The solve of system.solve (a sparse LU and two refinement steps); returns (u, pressure, multiplier)."""
        setup, problem = system.setup, system.problem
        u, free = setup.u.copy(), setup.free
        B = problem.B
        blocks = [[matrix[free][:, free], B[:, free].T], [B[:, free], None]]
        parts = [(rhs - matrix @ u)[free], -(B @ u)]
        if setup.enclosed:
            cm = sp.csr_matrix(problem.mean[None, :])
            blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, cm.T], [None, cm, None]]
            parts.append(np.zeros(1))
        S = sp.bmat(blocks, format="csc")
        b = np.concatenate(parts)
        self.stats["solves"] += 1
        lu = splu(S, permc_spec=_ORDERING)
        self.stats["factorizations"] += 1
        x = lu.solve(b)
        for _ in range(2):
            x += lu.solve(b - S @ x)
        residual = S @ x - b
        scale = max(np.max(abs(S) @ np.abs(x) + np.abs(b)), np.finfo(float).tiny)
        if not np.all(np.isfinite(x)) or np.max(np.abs(residual)) > 1e-10 * scale:
            raise ValueError("Navier-Stokes linear solve failed the normalized residual tolerance (singular or "
                             "ill-conditioned)")
        u[free] = x[:len(free)]
        pressure = x[len(free):len(free) + system.nv]
        multiplier = float(x[-1]) if setup.enclosed else 0.0
        return u, pressure, multiplier

    def trial(self, t_new, x_new, step):
        from .transient_navier_stokes3d import TransientNavierStokes3DConvergenceError as _FluidError
        started = _clock.perf_counter()
        dt = self.dt
        wn = self.mesh_velocity(x_new)
        w_full = self.p2(wn)
        q, setup, system, M = self.build(x_new, t_new, w_full)
        w = w_full.ravel()
        if len(self.us) == 1:
            coefficient, history, u = 1.0 / dt, M @ self.us[-1] / dt, self.us[-1].copy()
            rate = (1.0 / dt, -1.0 / dt, 0.0)
        else:
            coefficient = 1.5 / dt
            history = M @ (2.0 * self.us[-1] - 0.5 * self.us[-2]) / dt
            u = 2.0 * self.us[-1] - self.us[-2]
            rate = (1.5 / dt, -2.0 / dt, 0.5 / dt)
        A = system.problem.A
        residuals, pressure, multiplier = [], None, 0.0
        for _ in range(_FLUID_NEWTON):
            N = system.newton_part(u)
            matrix = coefficient * M + A + system.oseen(u - w) + N
            u, pressure, multiplier = self._linear(system, matrix, setup.load + history + N @ u, step)
            r = _step_residual(system, M, u, pressure, multiplier, coefficient, history, u - w)
            residuals.append(r)
            if r <= _FLUID_TOL:
                break
        else:
            self.stats["seconds"] += _clock.perf_counter() - started
            raise _FluidError(f"time step {step} (t = {t_new:.6g} s): no convergence in {_FLUID_NEWTON} Newton solves "
                              f"(normalized residual {residuals[-1]:.3e} > {_FLUID_TOL:g}); a smaller time step may help",
                              step, residuals)
        self.stats["seconds"] += _clock.perf_counter() - started
        return {"q": q, "setup": setup, "system": system, "M": M, "u": u, "pressure": pressure, "w": w, "w_nodes": wn,
                "x": x_new, "t": t_new, "residuals": residuals, "rate": rate, "coefficient": coefficient,
                "history": history}

    def rate_of(self, state):
        c = state["rate"]
        out = c[0] * state["u"] + c[1] * self.us[-1]
        return out + c[2] * self.us[-2] if c[2] else out

    def accept(self, state):
        self.xs = (self.xs + [state["x"]])[-2:]
        self.us = (self.us + [state["u"]])[-2:]


def _mass(system):
    """The rho-weighted P2 mass matrix (3 n2, 3 n2) of a flow system, node-major."""
    local = np.einsum("tq,qa,qb->tab", system.weights, system.values, system.values)
    tets = system.tets
    rows = 3 * tets[:, :, None, None] + np.arange(3)[None, None, None, :]
    cols = 3 * tets[:, None, :, None] + np.arange(3)[None, None, None, :]
    values = np.broadcast_to(local[..., None], local.shape + (3,))
    n = 3 * system.n2
    return sp.csr_matrix((values.ravel(), (np.broadcast_to(rows, values.shape).ravel(),
                                           np.broadcast_to(cols, values.shape).ravel())), shape=(n, n))


def _step_residual(system, M, u, pressure, multiplier, coefficient, history, advecting):
    """The normalized residual of a step's nonlinear system (momentum at the free components, continuity, gauge)."""
    problem, setup = system.problem, system.setup
    C = system.oseen(advecting)
    momentum = coefficient * (M @ u) + problem.A @ u + C @ u + problem.B.T @ pressure - setup.load - history
    scale = (coefficient * (abs(M) @ np.abs(u)) + abs(problem.A) @ np.abs(u) + abs(C) @ np.abs(u)
             + abs(problem.B.T) @ np.abs(pressure) + np.abs(setup.load) + np.abs(history))
    free, gauge = setup.free, setup.enclosed
    parts = [momentum[free], problem.B @ u + (multiplier * problem.mean if gauge else 0.0)]
    scales = [scale[free], abs(problem.B) @ np.abs(u) + (abs(multiplier) * problem.mean if gauge else 0.0)]
    if gauge:
        parts.append(np.array([problem.mean @ pressure]))
        scales.append(np.array([problem.mean @ np.abs(pressure)]))
    return _flow_residual.normalized(parts, scales)


def _interface_force(problem, state, rate):
    """The force (M, 3) of the fluid on the interface at the fluid's interface P2 nodes: minus the step's momentum
    residual with its inertia (rate: the scheme's time derivative of the nodal velocities, 3 n2), with the convecting
    velocity u - w, less the traction load and, at a node on a face with a prescribed velocity, that face's share."""
    system, M, u, p = state["system"], state["M"], state["u"], state["pressure"]
    sp_ = system.problem
    C = system.oseen(u - state["w"])
    residual = (M @ rate + sp_.A @ u + C @ u + sp_.B.T @ p - state["setup"].load).reshape(-1, 3)
    residual = residual - _shared.wall_share(state["q"], u.reshape(-1, 3), p, problem.mu, problem.share_faces,
                                      problem.share_held)
    return -residual[problem.interface.nodes]


def _load_power(state, rate, interface_keys):
    """The power of the given loads on the fluid (W): the step's momentum residual with its inertia (without the
    traction load, so the reaction where a velocity is prescribed and the traction where one is given) times the
    velocity, over every component but the interface's. With the fluid's kinetic energy, dissipation, outflow and the
    interface power it closes the fluid's balance; it is zero where every prescribed velocity is zero."""
    system, M, u, p = state["system"], state["M"], state["u"], state["pressure"]
    sp_ = system.problem
    C = system.oseen(u - state["w"])
    reaction = M @ rate + sp_.A @ u + C @ u + sp_.B.T @ p
    keep = np.ones(len(u), dtype=bool)
    keep[interface_keys] = False
    return float(u[keep] @ reaction[keep])


def _outward(q, faces):
    """Unit normals (F, 3) of exterior P2 faces, out of the mesh."""
    nodes = np.asarray(q.linear_mesh.nodes)
    corners = nodes[faces[:, :3]]
    cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    tet, _pos = _shared.owning_tets(q, faces)
    inward = nodes[q.linear_mesh.tets[tet]].mean(axis=1) - corners.mean(axis=1)
    sign = np.where(np.einsum("fi,fi->f", cross, inward) > 0, -1.0, 1.0)
    return sign[:, None] * cross / np.linalg.norm(cross, axis=1)[:, None]


def _open_kinetic_flux(q, u, rho, faces, w=None):
    """int 1/2 rho |u|^2 (u - w).n over P2 faces (F, 6), n outward, by the degree-6 face rule; w the mesh velocity
    at the P2 nodes (zero where None): the kinetic energy the flow carries out through a face of the moving mesh."""
    if not len(faces):
        return 0.0
    nodes = np.asarray(q.linear_mesh.nodes)
    corners = nodes[faces[:, :3]]
    area2 = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1)
    values = _common.tri6_basis(_common.FACE_POINTS)
    vel = np.einsum("qn,fnd->fqd", values, u.reshape(-1, 3)[faces])
    rel = vel if w is None else vel - np.einsum("qn,fnd->fqd", values, w.reshape(-1, 3)[faces])
    un = np.einsum("fqd,fd->fq", rel, _outward(q, faces))
    w = area2[:, None] * _common.FACE_WEIGHTS[None, :]
    return float(np.sum(w * 0.5 * rho * np.einsum("fqd,fqd->fq", vel, vel) * un))


# ============================================================================= the coupled problem

@dataclass(frozen=True, eq=False)
class TransientFsi3DResult(ResultSurface):
    """A transient 3D fluid–structure interaction.

    time (S+1,) s. fluid_mesh: the fluid region's Mesh3D in the reference configuration, fluid_edges its P2 edges;
    node_coordinates (S+1, N_f, 3) m and mesh_velocity (S+1, N_f, 3) m/s of its vertices; fluid_velocity
    (S+1, N_f+E_f, 3) m/s at its P2 nodes (on the moved mesh of each instant); pressure (S, N_f) Pa, pressure[k] at
    time[k+1]. solid_mesh: the solid region's straight-sided QuadraticMesh3D; solid_displacement and solid_velocity
    (S+1, N_s+E_s, 3). fluid_node_map, solid_node_map: the parent mesh node of every vertex of the two regions.
    interface_nodes (M,) and fluid_interface_nodes (M,): the solid's and the fluid's interface P2 nodes (one to one);
    interface_force (S, M, 3) N: the fluid's force on them at time[k+1]. coupling_iterations, coupling_histories
    (relative interface changes) and coupling_restarts per step; start_iterations: those of the consistent start (0
    without). Energies and powers at every instant (zero at time[0] except the energies): solid_kinetic_energy,
    solid_strain_energy, fluid_kinetic_energy (J); viscous_dissipation (W, int 2 mu eps:eps); outflow_kinetic_flux
    (W, int 1/2 rho |u|^2 (u - w).n over the fluid faces without a prescribed velocity, w the mesh velocity);
    inflow_kinetic_flux (W, the same over the faces with a prescribed velocity but the interface: negative where the
    flow enters); interface_power_solid (W, the
    interface force times the solid velocity) and interface_power_fluid (W, the same force times the fluid's mesh
    velocity there). smallest_volume_ratio: the smallest moved fluid tetrahedron over its reference volume.
    interface_work_mismatch: the largest |int_0^t (P_s - P_f) dt| over the run relative to the larger of int |P_s| dt
    and int |P_f| dt (the rule of the 2D document kind's W-FSI-INTERFACE-POWER; recorded, not warned on).
    load_power (S+1,) W: the power of the given loads on the fluid (the reaction where a velocity is prescribed and
    the traction where one is given, times the velocity). energy_excess: the largest, over the instants, of
    E(t) + int dissipation + int outflow + int inflow - int load_power - E(0) relative to the larger of E(0) and int |load_power|
    (E = the three energies; trapezoid rule; 0 when both vanish). While that reference is E(0) a run warns
    (EnergyBalanceWarning) at the first step where the excess passes ENERGY_EXCESS (1e-2); while it is the loads' work
    (a driven run) when the excess has stayed above ENERGY_EXCESS_DRIVEN (2e-2) for ENERGY_DRIVEN_STEPS (5) steps."""
    time: np.ndarray
    fluid_mesh: Mesh3D
    fluid_edges: np.ndarray
    node_coordinates: np.ndarray
    mesh_velocity: np.ndarray
    fluid_velocity: np.ndarray
    pressure: np.ndarray
    solid_mesh: QuadraticMesh3D
    solid_displacement: np.ndarray
    solid_velocity: np.ndarray
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    interface_nodes: np.ndarray
    fluid_interface_nodes: np.ndarray
    interface_force: np.ndarray
    coupling_iterations: tuple
    coupling_histories: tuple
    coupling_restarts: tuple
    start_iterations: int
    solid_kinetic_energy: np.ndarray
    solid_strain_energy: np.ndarray
    fluid_kinetic_energy: np.ndarray
    viscous_dissipation: np.ndarray
    outflow_kinetic_flux: np.ndarray
    interface_power_solid: np.ndarray
    interface_power_fluid: np.ndarray
    smallest_volume_ratio: float
    interface_work_mismatch: float = 0.0
    load_power: np.ndarray = None
    energy_excess: float = 0.0
    inflow_kinetic_flux: np.ndarray = None

    BASIS = "3d"
    UNITS = MappingProxyType({"interface_work_mismatch": "1", "load_power": "W", "energy_excess": "1",
                              "time": "s", "node_coordinates": "m", "mesh_velocity": "m/s", "fluid_velocity": "m/s",
                              "pressure": "Pa", "solid_displacement": "m", "solid_velocity": "m/s",
                              "interface_force": "N", "solid_kinetic_energy": "J", "solid_strain_energy": "J",
                              "fluid_kinetic_energy": "J", "viscous_dissipation": "W", "outflow_kinetic_flux": "W", "inflow_kinetic_flux": "W",
                              "interface_power_solid": "W", "interface_power_fluid": "W",
                              "smallest_volume_ratio": "1"})


class _Coupled:
    """The state and one time step of ``solve_transient_fsi_3d``: both steppers, the IQN-ILS columns kept over steps
    and the records."""

    def __init__(self, problem, t, dt, bc, traction, open_faces, inflow_faces, solid_density, initial_velocity,
                 initial_displacement, initial_solid_velocity, coupling, tol, iteration_limit, reuse_steps, restarts,
                 spectral_radius, consistent_start, straight_interface):
        self.problem, self.t, self.dt = problem, t, dt
        self.coupling, self.tol, self.iteration_limit = coupling, tol, iteration_limit
        self.reuse_steps, self.restarts = reuse_steps, restarts
        self.open_faces, self.inflow_faces = open_faces, inflow_faces
        interface = problem.interface
        self.interface = interface
        tie = None
        if straight_interface:
            tie = (interface.solid_midpoints, interface.solid_vertices[interface.ends])
        self.sstep = sstep = _Dynamics(problem.solid_q, problem.youngs_modulus, problem.poisson_ratio, solid_density,
                                       dt, problem.held_solid, initial_displacement, initial_solid_velocity,
                                       spectral_radius, tie)
        self.n2s = sstep.n2
        x0 = self.positions(self.d_of(sstep.u))
        if np.any(_orientation(x0, problem.fluid.tets) * problem.sign <= 0):
            raise ValueError("the initial displacement inverts a tetrahedron of the extended fluid mesh")
        n2f = QuadraticMesh3D(problem.fluid).num_nodes
        if initial_velocity is None:
            U0 = np.zeros((n2f, 3))
        else:
            U0 = np.asarray(initial_velocity, dtype=float)
            if U0.shape != (n2f, 3) or not np.all(np.isfinite(U0)):
                raise ValueError(f"initial_velocity must be a finite ({n2f}, 3) array at the fluid's P2 nodes")
        self.fstep = fstep = _Flow(problem, dt, x0, U0, bc, traction, t[0])
        _q, _s, system0, M0 = fstep.build(x0, t[0], np.zeros((n2f, 3)))
        self.coordinates, self.mesh_vel = [x0], [np.zeros_like(x0)]
        self.velocities, self.pressures = [fstep.us[-1]], []
        self.displacements, self.svel = [sstep.u.copy()], [sstep.v.copy()]
        self.skin, self.sstrain = [sstep.kinetic(sstep.v)], [sstep.strain_energy(sstep.u)]
        self.fke = [0.5 * float(fstep.us[-1] @ (M0 @ fstep.us[-1]))]
        self.diss, self.flux, self.p_solid, self.p_fluid = [0.0], [0.0], [0.0], [0.0]
        self.influx = [0.0]
        self.load = [0.0]
        self.consistent, self.tied = consistent_start, straight_interface
        self.balance = {"dissipated": 0.0, "outflow": 0.0, "inflow": 0.0, "load": 0.0, "load_abs": 0.0}
        self.excess, self.warned, self.above = [0.0], None, 0
        self.forces, self.iterations, self.histories, self.restart_counts = [], [], [], []
        self.old_V, self.old_W, self.v_prev = [], [], None
        self.ratio = 1.0
        self.start_iterations = 0
        if consistent_start:
            if np.any(self.d_of(sstep.v)):
                raise ValueError("consistent_start=True needs the interface at rest at time[0]: initial_solid_velocity "
                                 "moves the interface, and the coupled start on a moving mesh is not implemented; "
                                 "start with the interface at rest or pass consistent_start=False")
            self._consistent_start(x0, bc, traction)

    def d_of(self, flat):
        return np.asarray(flat).reshape(-1, 3)[self.interface.solid_vertices]

    def positions(self, d):
        values = np.zeros((self.problem.fluid.num_nodes, 3))
        values[self.interface.vertices] = d
        return self.problem.X0 + self.problem.extension.motion(values)

    def nodal(self, force):
        out = np.zeros((self.n2s, 3))
        np.add.at(out, self.interface.solid_nodes, force)
        return out.ravel()

    def _consistent_start(self, x0, bc, traction):
        """The coupled accelerations at time[0], as galerkin.fsi's consistent start: the solid's interface vertex
        acceleration alpha is iterated by IQN-ILS; the fluid's acceleration on the start mesh equals T alpha on the
        interface and the time derivative of the prescribed velocity elsewhere, and its force (the step residual
        with that inertia) loads the solid."""
        sstep, fstep, t0 = self.sstep, self.fstep, self.t[0]
        u0 = fstep.us[-1]
        h = 1e-2 * self.dt

        def rate_of_value(value):
            if callable(value):
                return lambda p, t: (np.asarray(value(p, t + h)) - np.asarray(value(p, t - h))) / (2 * h)
            return tuple(None if v is None else 0.0 for v in value)
        rates = {tag: rate_of_value(v) for tag, v in bc.items()}
        f0 = sstep.f_prev
        fi = sstep.internal(sstep.u)[0]
        lu = splu(sstep.Mr)
        saved = fstep.bc
        fstep.bc = rates

        def response(alpha):
            vertex = np.zeros((self.problem.fluid.num_nodes, 3))
            vertex[self.interface.vertices] = alpha
            q, setup, system, M = fstep.build(x0, t0, fstep.p2(vertex))
            C = system.oseen(u0)
            a_f, pressure, _m = system.solve(M, setup.load - (system.problem.A + C) @ u0)
            state = {"q": q, "setup": setup, "system": system, "M": M, "u": u0, "pressure": pressure,
                     "w": np.zeros_like(u0)}
            force = _interface_force(self.problem, state, a_f)
            nodal = self.nodal(force)
            return sstep.P @ lu.solve(sstep.PT @ (f0 + nodal - fi)), nodal
        try:
            alpha = np.zeros((len(self.interface.vertices), 3))
            res_hist, out_hist, change = [], [], []
            for k in range(self.iteration_limit + 1):
                a, nodal = response(alpha)
                out = self.d_of(a)
                r = (out - alpha).ravel()
                size_ = float(np.linalg.norm(out))
                change.append(float(np.linalg.norm(r)) / max(size_, np.finfo(float).tiny))
                if float(np.linalg.norm(r)) <= self.tol * size_ or not np.any(r):
                    break
                if k == self.iteration_limit:
                    raise FsiConvergenceError(f"the consistent start did not converge in {self.iteration_limit} "
                                              f"iterations (last change {change[-1]:.3e}); the fluid is likely too "
                                              "heavy for the solid (its added mass far above the solid's own), "
                                              "which this iteration cannot resolve", change)
                res_hist.append(r)
                out_hist.append(out.ravel())
                alpha = _iqn_update(res_hist, out_hist, [], [], r, out, alpha, _IQN_FIRST_RELAXATION)
        finally:
            fstep.bc = saved
        sstep.a = a
        sstep.f_prev = f0 + nodal
        self.start_iterations = len(change)
        self.start_history = tuple(change)

    def step(self, step):
        t, dt, sstep = self.t, self.dt, self.sstep
        d_n, v_n = self.d_of(sstep.u), self.d_of(sstep.v)
        d0 = d_n + dt * (v_n if self.v_prev is None else 1.5 * v_n - 0.5 * self.v_prev)
        change_hist, restarted = [], 0
        while True:
            first = _AITKEN_START if self.coupling == "aitken" else _IQN_FIRST_RELAXATION
            outcome = self._attempt(step, d0, first if restarted == 0 else _RESTART_RELAXATION, restarted,
                                    change_hist)
            if outcome[0] == "converged":
                break
            if outcome[0] == "limit":
                raise FsiConvergenceError(
                    f"the coupling did not converge in time step {step} (t = {t[step]:.6g} s) within "
                    f"{self.iteration_limit} iterations (last change {change_hist[-1]:.3e}, {restarted} restart"
                    f"{'' if restarted == 1 else 's'})" + self._failure_note(step), change_hist)
            _kind, cause, at_predictor, error = outcome
            if at_predictor or restarted >= self.restarts:
                last = f"last change {change_hist[-1]:.3e}" if change_hist else "no interface change computed"
                where = " at the predictor" if at_predictor else ""
                raise FsiConvergenceError(
                    f"the coupling failed in time step {step} (t = {t[step]:.6g} s){where}: {cause} ({last}, "
                    f"{restarted} restart{'' if restarted == 1 else 's'} of at most {self.restarts})"
                    + self._failure_note(step), change_hist) from error
            restarted += 1
        fs, ss, force, nodal, x_new, res_hist, out_hist = outcome[1]
        fstep, problem = self.fstep, self.problem
        if self.coupling == "iqn-ils" and self.reuse_steps > 0 and len(res_hist) > 1:
            self.old_V = ([[res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)]]
                          + self.old_V)[:self.reuse_steps]
            self.old_W = ([[out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)]]
                          + self.old_W)[:self.reuse_steps]
        self.restart_counts.append(restarted)
        self.v_prev = v_n
        u_new, M = fs["u"], fs["M"]
        self.fke.append(0.5 * float(u_new @ (M @ u_new)))
        self.diss.append(float(u_new @ (fs["system"].problem.A @ u_new)))
        self.flux.append(_open_kinetic_flux(fs["q"], u_new, problem.rho, self.open_faces, fs["w"]))
        self.influx.append(_open_kinetic_flux(fs["q"], u_new, problem.rho, self.inflow_faces, fs["w"]))
        self.load.append(_load_power(fs, fstep.rate_of(fs), fstep.keys))
        self.p_solid.append(float(nodal @ ss["v"]))
        self.p_fluid.append(float(np.sum(force * fs["w"].reshape(-1, 3)[self.interface.nodes])))
        self.forces.append(force)
        ratio = float(np.min(_orientation(x_new, problem.fluid.tets) / _orientation(problem.X0, problem.fluid.tets)))
        self.ratio = min(self.ratio, ratio)
        fstep.accept(fs)
        sstep.accept(ss)
        self.velocities.append(u_new)
        self.pressures.append(fs["pressure"])
        self.coordinates.append(x_new)
        self.mesh_vel.append(fs["w_nodes"])
        self.displacements.append(sstep.u.copy())
        self.svel.append(sstep.v.copy())
        self.skin.append(sstep.kinetic(sstep.v))
        self.sstrain.append(sstep.strain_energy(sstep.u))
        self.iterations.append(len(change_hist))
        self.histories.append(tuple(change_hist))
        self._check_energy(step)

    def energy_state(self):
        """(E/E(0) or None, the excess over the reference energy, the reference energy) at the last instant."""
        e0 = self.skin[0] + self.sstrain[0] + self.fke[0]
        e = self.skin[-1] + self.sstrain[-1] + self.fke[-1]
        b = self.balance
        reference = max(e0, b["load_abs"])
        excess = e + b["dissipated"] + b["outflow"] + b["inflow"] - b["load"] - e0
        return (e / e0 if e0 > 0 else None), (excess / reference if reference > 0 else 0.0), reference

    def driven(self):
        """Whether the reference energy is the work of the given loads (above the start energy) at the last step."""
        return self.balance["load_abs"] > self.skin[0] + self.sstrain[0] + self.fke[0]

    def limit(self):
        return ENERGY_EXCESS_DRIVEN if self.driven() else ENERGY_EXCESS

    def _check_energy(self, step):
        """Adds the step's dissipation, outflow and load work (trapezoid) and warns at the first step whose energy
        excess passes ENERGY_EXCESS."""
        half, b = 0.5 * self.dt, self.balance
        b["dissipated"] += half * (self.diss[-1] + self.diss[-2])
        b["outflow"] += half * (self.flux[-1] + self.flux[-2])
        b["inflow"] += half * (self.influx[-1] + self.influx[-2])
        b["load"] += half * (self.load[-1] + self.load[-2])
        b["load_abs"] += half * (abs(self.load[-1]) + abs(self.load[-2]))
        _ratio, excess, _reference = self.energy_state()
        self.excess.append(excess)
        self.above = self.above + 1 if excess > ENERGY_EXCESS_DRIVEN else 0
        # against the start energy the excess is judged at once; against the loads' work done so far (small early in
        # a driven run, and the balance of a driven run holds to about 1 %) only when it stays above the bound
        if self.warned is None and (excess > ENERGY_EXCESS if not self.driven()
                                    else self.above >= ENERGY_DRIVEN_STEPS):
            self.warn(step, 5)

    def warn(self, step, stacklevel):
        self.warned = step
        held = f"; it has stayed above {ENERGY_EXCESS_DRIVEN:g} for {self.above} steps" if self.driven() else ""
        warnings.warn("W-FSI-ENERGY: " + self.energy_note(step) + held + "; " + self.energy_remedy(step),
                      EnergyBalanceWarning, stacklevel=stacklevel)

    def energy_note(self, step):
        """The energy balance and the interface work mismatch at the last committed step, in words."""
        ratio, excess, _reference = self.energy_state()
        steps = len(self.p_solid)
        mismatch = _interface_work_mismatch(self.t[:steps], self.p_solid, self.p_fluid)
        grown = "" if ratio is None else f", E(t)/E(0) = {ratio:.3g}"
        reference = "the work of the given loads so far" if self.driven() else "the start energy E(0)"
        return (f"by time step {steps - 1} (t = {self.t[steps - 1]:.6g} s) the coupled energy plus the fluid's "
                f"dissipation and outflow, less the work of the given loads and less E(0), is {excess:.3g} of the "
                f"reference energy ({reference}; the bound is {self.limit():g}{grown}); the two interface works "
                f"part by {mismatch:.3g}")

    def energy_remedy(self, step):
        """The likely cause for the options in use."""
        early = len(self.p_solid) - 1 <= 2
        if self.consistent and early:
            return ("with consistent_start=True this is the start force working on the first step's motion, which the "
                    "fluid's first (backward Euler) step does not return: it is large when the start displacement is "
                    "not in the solid's discrete equilibrium (a shape from a formula, not a static solution of this "
                    "discretization); start from such a static shape, or pass consistent_start=False")
        if not self.tied:
            return ("with the default (untied) transfer this is the work of the fluid's midpoint forces on the bowing "
                    "of the solid's interface edges, which grows below a critical time step (the plate cavity at "
                    "0.00125 s, the plug column at 0.002 s): rerun with straight_interface=True or a larger time "
                    "step")
        return ("the transfer is tied (straight_interface=True), so the midpoint work is not the cause: check that "
                "the start is in the solid's discrete equilibrium and rerun with a smaller time step")

    def _failure_note(self, step):
        """For a failing step: the energy balance reached before it, and the likely cause if it had grown."""
        if len(self.p_solid) < 2:
            return ""
        note = "; before it, " + self.energy_note(step)
        if self.warned is not None:
            note += f" (the run warned at step {self.warned}): " + self.energy_remedy(step)
        elif self.energy_state()[1] > self.limit():
            note += ": " + self.energy_remedy(step)
        return note

    def _attempt(self, step, d, omega, attempt, change_hist):
        """One attempt at a step from d: ("converged", states), ("limit",) or ("failed", cause, at_predictor, error)."""
        from .transient_navier_stokes3d import TransientNavierStokes3DConvergenceError as _FluidError
        t, sstep, fstep, problem = self.t, self.sstep, self.fstep, self.problem
        restart = attempt > 0
        old_V, old_W = ([], []) if restart else (self.old_V, self.old_W)
        if restart:
            self.old_V, self.old_W = [], []
        res_hist, out_hist, prev_r, prev_norm = [], [], None, None
        # an attempt without columns makes its first update by the fixed relaxation omega
        relaxed_start = self.coupling == "aitken" or not any(old_V)
        first, slope = None, None
        for k in range(self.iteration_limit + 1):
            x_new = self.positions(d)
            bad = np.flatnonzero(_orientation(x_new, problem.fluid.tets) * problem.sign <= 0)
            if len(bad):
                return ("failed", f"the moved fluid mesh inverts or collapses tetrahedron {int(bad[0])} of the fluid "
                                  f"region ({len(bad)} such)", k == 0, None)
            try:
                fs = fstep.trial(t[step], x_new, step)
            except _FluidError as error:
                return ("failed", f"the fluid step failed ({error})", k == 0, error)
            force = _interface_force(problem, fs, fstep.rate_of(fs))
            if _load_hook is not None:
                _load_hook(step, attempt, k, force)
            nodal = self.nodal(force)
            try:
                ss = sstep.trial(t[step], nodal, step)
            except SolidConvergenceError as error:
                return ("failed", f"the solid step failed ({error})", k == 0, error)
            out = self.d_of(ss["u"])
            r = (out - d).ravel()
            size_ = max(float(np.linalg.norm(out)), 1e-14 * problem.extent)
            norm = float(np.linalg.norm(r))
            change_hist.append(norm / size_)
            if norm / size_ <= self.tol:
                return ("converged", (fs, ss, force, nodal, x_new, res_hist, out_hist))
            if k == 0:
                first = (np.array(d), np.array(out), norm)
            elif k == 1:
                step_d = (d - first[0]).ravel()
                slope = float((out - first[1]).ravel() @ step_d / max(float(step_d @ step_d), np.finfo(float).tiny))
            # growth restarts only above the attempt's first residual, and not right after a relaxed first update:
            # there the residual changes by about |1 + omega (J - 1)| on an interface map of slope J (a heavy fluid
            # against a light solid makes that large), and a restart would repeat the same update bit for bit
            if (self.restarts and prev_norm is not None and norm > _RESTART_GROWTH * prev_norm and norm > first[2]
                    and not (relaxed_start and k == 1)):
                return ("failed", f"the interface residual grew {norm / prev_norm:.3g}-fold in one iteration"
                        + ("" if slope is None else
                           f"; the interface map's slope along the attempt's first update is about {slope:.3g}"),
                        False, None)
            prev_norm = norm
            if k == self.iteration_limit:
                return ("limit",)
            if self.coupling == "aitken":
                if prev_r is not None:
                    dr = r - prev_r
                    den = float(dr @ dr)
                    if den > 0:
                        omega = -omega * float(prev_r @ dr) / den
                prev_r = r
                d = d + omega * (out - d)
            else:
                res_hist.append(r)
                out_hist.append(out.ravel())
                d = _iqn_update(res_hist, out_hist, old_V, old_W, r, out, d, omega)
            if _update_hook is not None:
                d = _update_hook(step, attempt, k, d)

    def result(self):
        problem, n2s = self.problem, self.n2s
        steps = len(self.velocities)
        t = self.t[:steps]
        arr = lambda values: readonly_copy(np.array(values))           # noqa: E731
        return TransientFsi3DResult(
            time=readonly_copy(t), fluid_mesh=problem.fluid, fluid_edges=readonly_copy(self.fstep.edges),
            node_coordinates=arr(self.coordinates), mesh_velocity=arr(self.mesh_vel),
            fluid_velocity=readonly_copy(np.array(self.velocities).reshape(steps, -1, 3)),
            pressure=arr(self.pressures), solid_mesh=problem.solid_q,
            solid_displacement=readonly_copy(np.array(self.displacements).reshape(steps, n2s, 3)),
            solid_velocity=readonly_copy(np.array(self.svel).reshape(steps, n2s, 3)),
            fluid_node_map=readonly_copy(problem.fmap), solid_node_map=readonly_copy(problem.smap),
            interface_nodes=readonly_copy(self.interface.solid_nodes),
            fluid_interface_nodes=readonly_copy(self.interface.nodes),
            interface_force=readonly_copy(np.array(self.forces).reshape(steps - 1, -1, 3)),
            coupling_iterations=tuple(self.iterations), coupling_histories=tuple(self.histories),
            coupling_restarts=tuple(self.restart_counts), start_iterations=int(self.start_iterations),
            solid_kinetic_energy=arr(self.skin), solid_strain_energy=arr(self.sstrain),
            fluid_kinetic_energy=arr(self.fke), viscous_dissipation=arr(self.diss),
            outflow_kinetic_flux=arr(self.flux), interface_power_solid=arr(self.p_solid),
            interface_power_fluid=arr(self.p_fluid), smallest_volume_ratio=float(self.ratio),
            interface_work_mismatch=_interface_work_mismatch(t, self.p_solid, self.p_fluid),
            load_power=arr(self.load), energy_excess=float(max(self.excess)), inflow_kinetic_flux=arr(self.influx))


def _iqn_update(res_hist, out_hist, old_V, old_W, r, out, d, omega):
    """The IQN-ILS update: the columns of this attempt (newest first) and of the kept steps, at most as many as
    unknowns, QR-filtered (the oldest offending column dropped); relaxation omega without columns."""
    V = [res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)]
    W = [out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)]
    V += [col for block in old_V for col in block]
    W += [col for block in old_W for col in block]
    del V[len(r):], W[len(r):]
    while V:
        Q, Rm = np.linalg.qr(np.stack(V, axis=1))
        diag = np.abs(np.diag(Rm))
        bad = np.flatnonzero(diag < _IQN_FILTER * max(float(diag.max()), np.finfo(float).tiny))
        if not len(bad):
            break
        drop = int(bad.max())
        del V[drop], W[drop]
    if V:
        return (out.ravel() + np.stack(W, axis=1) @ np.linalg.solve(Rm, -(Q.T @ r))).reshape(d.shape)
    return d + omega * (out - d)


def _problem(mesh, *, prescribed_velocity, youngs_modulus, poisson_ratio, **kw):
    """The checks and set-up of galerkin._fsi3d_common.prepare, with the reference geometry, the material and the
    faces whose share the interface load leaves out."""
    problem = _shared.prepare(mesh, prescribed_velocity=prescribed_velocity, youngs_modulus=youngs_modulus,
                              poisson_ratio=poisson_ratio, caller="solve_transient_fsi_3d", stacklevel=4, **kw)
    if problem.unknowns > MAX_UNKNOWNS:
        raise ValueError(f"the flow has {problem.unknowns} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    problem.youngs_modulus, problem.poisson_ratio = youngs_modulus, poisson_ratio
    problem.X0 = np.asarray(problem.fluid.nodes, dtype=float)
    problem.sign = np.sign(_orientation(problem.X0, problem.fluid.tets))
    problem.extent = float(np.max(np.ptp(problem.X0, axis=0)))
    problem.share_faces, problem.share_held, _tags = _shared.share_faces(problem.fluid_q, problem.interface,
                                                                         prescribed_velocity)
    return problem


def _wetted_aspect(solid_q):
    """The largest longest-over-shortest edge of the solid's interface faces (the 2D warning's aspect ratio)."""
    faces = np.asarray(solid_q.tagged_faces["interface"])[:, :3]
    p = np.asarray(solid_q.linear_mesh.nodes)[faces]
    edges = np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2)
    return float(np.max(edges.max(axis=1) / edges.min(axis=1)))


def solve_transient_fsi_3d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus,
                           poisson_ratio, solid_mass_density, prescribed_displacement, time, traction=None,
                           initial_velocity=None, initial_displacement=None, initial_solid_velocity=None,
                           fluid_region="fluid", solid_region="solid", coupling="iqn-ils", relative_tolerance=1e-6,
                           iteration_limit=100, reuse_steps=8, mesh_stiffness="volume", restarts=2,
                           spectral_radius=None, consistent_start=False, straight_interface=False):
    """Transient 3D fluid–structure interaction on one conforming ``Mesh3D`` with a fluid and a solid region;
    returns a :class:`TransientFsi3DResult`.

    The fluid is the moving-mesh Taylor–Hood flow (BDF2, backward Euler in the first step, history kept; Newton's
    method to a normalized residual of 1e-10 in at most 10 solves, a sparse LU per solve); the solid is the St.
    Venant–Kirchhoff step of ``solve_st_venant_kirchhoff_dynamic_3d`` on the solid region lifted to straight-sided P2
    tetrahedra. Every time step is a partitioned Dirichlet–Neumann iteration on the displacement d of the solid's
    interface vertices: the fluid mesh follows d by the extension of ``galerkin.fsi3d`` (``mesh_stiffness``
    "volume" or "uniform", from the reference mesh), the fluid's interface velocity is the mesh velocity there, the
    fluid's force on the interface (the step's momentum residual with its inertia, less a neighbouring prescribed
    face's share) loads the solid's P2 node at the same place, and the solid's new d closes the loop.
    ``straight_interface=True`` ties every solid interface edge midpoint to its chord, u_m = (u_a + u_b)/2 in all
    three components (x = P q + c on the mass, the tangent and the loads, the fluid's force through P^T; a start
    displacement off the tie is replaced by the tied state nearest to it in the stiffness norm, so that a static
    shape stays static); it warns when a wetted solid face has an aspect ratio (longest over shortest
    edge) above 2, as in 2D.

    The coupling, the stopping rule, the predictor and the restarts are those of
    ``galerkin.fsi.solve_transient_fsi_2d``: ``coupling`` "iqn-ils" (columns of the last ``reuse_steps`` steps, QR
    filter 1e-3, at most as many as unknowns, relaxation 0.1 without columns) or "aitken" (from 0.5); a step stops
    when the change of d is at most ``relative_tolerance`` (1e-6) of its size or 1e-14 of the fluid's extent; an
    attempt whose interface residual grows more than tenfold between two iterates to above the attempt's first
    residual (not tested at the iterate right after an attempt's first update when that update was the fixed
    relaxation: an attempt without columns), or whose fluid or solid trial
    fails, or whose moved fluid mesh inverts a tetrahedron, restarts from the prediction with no columns and
    relaxation 0.1, at most ``restarts`` (2) times per step; nothing restarted is the same, bit for bit, as
    ``restarts=0``. ``spectral_radius`` and ``consistent_start`` as in the 2D solver (the consistent start needs the
    interface at rest at time[0]).

    mesh, mass_density, dynamic_viscosity, prescribed_velocity, traction, youngs_modulus, poisson_ratio,
    prescribed_displacement, fluid_region, solid_region: as in ``galerkin.fsi3d.solve_fsi_steady_3d``, except that a
    callable prescribed velocity or traction takes (points, t); the solid is St. Venant–Kirchhoff with
    solid_mass_density (kg/m^3) and its prescribed displacements are constant in time. time: (S+1,) uniform
    instants (s). initial_velocity: the fluid's (N_f+E_f, 3) array at its P2 nodes (zero by default);
    initial_displacement and initial_solid_velocity: the solid's (N_s+E_s, 3) arrays at the P2 nodes of the solid
    region's QuadraticMesh3D (``galerkin.fsi3d.region_submesh_3d``'s numbering; zero by default); the fluid mesh
    starts at the extension of the initial interface displacement.

    Refused (ValueError): what ``solve_fsi_steady_3d`` refuses (a third region, a tag "interface", an enclosed fluid),
    a non-uniform time grid, consistent_start with a moving interface. A step that fails after its restarts raises
    FsiConvergenceError naming the step and the cause (an inverted tetrahedron is named), and the energy balance
    reached before it. A run warns (EnergyBalanceWarning, W-FSI-ENERGY) when the coupled energy grows beyond what the
    given loads supplied (see ``TransientFsi3DResult.energy_excess``), naming the likely cause for the options in use;
    with the tie, a start displacement that the tie changes by more than 5 % (mass norm) warns (UserWarning)."""
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("solid_mass_density", solid_mass_density), ("relative_tolerance", relative_tolerance),
                        ("prescribed_velocity", prescribed_velocity), ("prescribed_displacement", prescribed_displacement),
                        ("traction", traction), ("initial_velocity", initial_velocity),
                        ("initial_displacement", initial_displacement), ("initial_solid_velocity", initial_solid_velocity),
                        ("time", time), ("iteration_limit", iteration_limit), ("reuse_steps", reuse_steps),
                        ("restarts", restarts), ("spectral_radius", spectral_radius)):
        refuse_text(name, value)
    t, dt = _times(time)
    if not isinstance(prescribed_velocity, Mapping):
        raise ValueError("prescribed_velocity must map fluid face tags to velocities (m/s)")
    rhos = _positive(solid_mass_density, "solid_mass_density")
    for name in ("consistent_start", "straight_interface"):
        if not isinstance({"consistent_start": consistent_start, "straight_interface": straight_interface}[name],
                          (bool, np.bool_)):
            raise ValueError(f"{name} must be True or False")
    reuse_steps = _int_at_least(reuse_steps, "reuse_steps", 0)
    restarts = _int_at_least(restarts, "restarts", 0)
    problem = _problem(mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
                       prescribed_velocity=prescribed_velocity, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                       prescribed_displacement=prescribed_displacement, fluid_region=fluid_region,
                       solid_region=solid_region, coupling=coupling, relative_tolerance=relative_tolerance,
                       iteration_limit=iteration_limit, mesh_stiffness=mesh_stiffness, traction=traction)
    tol, limit, coupling = problem.tolerance, problem.limit, problem.coupling
    if straight_interface:
        aspect = _wetted_aspect(problem.solid_q)
        if aspect > _TIE_ASPECT:
            warnings.warn(f"straight_interface=True with a wetted solid face of aspect ratio {aspect:.3g} (longest over "
                          f"shortest edge, above {_TIE_ASPECT:g}): the tie stiffens a coarse wetted "
                          "solid (a plate with every edge wetted was 22 % stiffer in 2D); refine the solid there",
                          UserWarning, stacklevel=2)
    lifted = QuadraticMesh3D(problem.fluid).tagged_faces
    open_tags = [tag for tag in problem.fluid.tagged_faces if tag != "interface" and tag not in prescribed_velocity]
    open_faces = (np.concatenate([np.asarray(lifted[tag]) for tag in open_tags])
                  if open_tags else np.zeros((0, 6), dtype=np.int64))
    # the faces with a prescribed velocity: the kinetic energy carried through them is not in the loads' work
    # (the reaction times the velocity), so the balance adds it
    inflow_tags = [tag for tag in problem.fluid.tagged_faces if tag != "interface" and tag in prescribed_velocity]
    inflow_faces = (np.concatenate([np.asarray(lifted[tag]) for tag in inflow_tags])
                    if inflow_tags else np.zeros((0, 6), dtype=np.int64))
    coupled = _Coupled(problem, t, dt, dict(prescribed_velocity), None if traction is None else dict(traction),
                       open_faces, inflow_faces, rhos, initial_velocity, initial_displacement, initial_solid_velocity, coupling, tol,
                       limit, reuse_steps, restarts, _spectral_radius(spectral_radius), bool(consistent_start),
                       bool(straight_interface))
    change = getattr(coupled.sstep, "tie_change", None)
    if change is not None and change[0] > TIE_START_CHANGE:
        warnings.warn(f"straight_interface=True changes the start displacement by {100 * change[0]:.0f} % (mass norm; its "
                      f"largest component {change[1]:.4g} m becomes {change[2]:.4g} m): the tie stiffens this mesh "
                      "(a plate 6 cells long and one thick lost 37 % of its start and gained 26 % in frequency); "
                      "use more cells along the interface", UserWarning, stacklevel=2)
    LAST.clear()
    for step in range(1, len(t)):
        coupled.step(step)
    LAST.update(coupled.fstep.stats)
    result = coupled.result()
    if result.smallest_volume_ratio < SQUEEZE_WARNING:
        warnings.warn(f"the moved fluid mesh squeezed a tetrahedron to {result.smallest_volume_ratio:.3g} of its "
                      f"reference volume (below {SQUEEZE_WARNING:g}); the flow there was computed on badly shaped "
                      "cells: refine near the interface", UserWarning, stacklevel=2)
    return result
