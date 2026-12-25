# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D transient (time-domain) eddy currents: planar A_z and axisymmetric A_phi on P1 triangles, SI units.

Planar, per metre of depth, as galerkin.eddy_current in the time domain:

    -div((1/mu) grad A) + sigma dA/dt = sigma e_k(t)      in conductor k,
    -div((1/mu) grad A)               = 0                 outside the conductors,

with one longitudinal electric field e_k(t) (V/m, the voltage drop per metre) per conductor and either its net
current ``I_k = int_k sigma (e_k - dA/dt) dS`` prescribed (``current``) or e_k itself (``electric_field``). The
return path is flux walls (``prescribed_magnetic_vector_potential``), whose values may vary in time.

Axisymmetric, over the full revolution, as galerkin.eddy_current_axisymmetric in the time domain:

    curl((1/mu) curl(A e_phi)) + sigma dA/dt e_phi = J_s(t) e_phi,

solid conducting bodies of revolution (no cut, E_phi = -dA/dt) and stranded coils of N turns over a cross-section S
(J_s = N I / S), each driven by its current I_k(t) (``current``) or by a terminal voltage
``V_k = R_k I_k + dPsi_k/dt``, ``Psi_k = int_k (N_k/S_k) A 2 pi r dS`` (``electric_potential`` with ``resistance``).

Time integration on a uniform grid from rest (A = 0 at time[0]; sources and wall values act from the first step):
backward Euler, or BDF2 ``(3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt)`` after one backward-Euler step (the default).
dA/dt in the currents, the loss and the coil voltages is the scheme's own difference quotient. Each distinct step
coefficient is factorized once (sparse LU). Displacement current is absent; mu_r and sigma are real, linear and
constant per region. See docs/packages/galerkin/transient_eddy_current.md. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _magnetostatics_common as _common
from . import eddy_current as _planar
from . import eddy_current_axisymmetric as _axisymmetric
from .core.backend import is_live
from .core.checks import readonly_copy, uniform_step
from ._public import ResultSurface, refuse_text

__all__ = ["TransientEddyCurrentResult", "TransientAxisymmetricEddyCurrentResult", "solve_transient_eddy_current",
           "solve_transient_axisymmetric_eddy_current"]

_SCHEMES = ("bdf2", "backward_euler")

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"mass": 1.0, "bdf2": 1.5, "current_sign": 1.0, "resistance": 1.0}


@dataclass(frozen=True, eq=False)
class TransientEddyCurrentResult(ResultSurface):
    """A planar transient eddy-current solve.

    time (S+1,) s; magnetic_vector_potential (S+1, N) A_z in Wb/m at the nodes; magnetic_flux_density (S+1, M, 2) T
    per element, (dA/dy, -dA/dx); current_density (S+1, M) the element mean of J_z = sigma (e_k - dA/dt) in A/m^2
    (zero outside the conductors); current {conductor: (S+1,) A} the net current; electric_field
    {conductor: (S+1,) V/m} the longitudinal field e_k (the voltage drop per metre); joule_power_per_depth (S+1,)
    W/m the instantaneous loss int J^2/sigma; magnetic_energy_per_depth (S+1,) J/m, 1/2 int (1/mu) |grad A|^2.
    Index 0 is the rest state at time[0]. Arrays are read-only.
    """

    time: np.ndarray
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    current: dict
    electric_field: dict
    joule_power_per_depth: np.ndarray
    magnetic_energy_per_depth: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "powers and energies"
    UNITS = MappingProxyType({
        "time": "s", "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "current_density": "A/m^2",
        "current": "A", "electric_field": "V/m", "joule_power_per_depth": "W/m", "magnetic_energy_per_depth": "J/m"})


@dataclass(frozen=True, eq=False)
class TransientAxisymmetricEddyCurrentResult(ResultSurface):
    """An axisymmetric transient eddy-current solve.

    time (S+1,) s; magnetic_vector_potential (S+1, N) A_phi in Wb/m at the nodes; magnetic_flux_density (S+1, M, 2)
    (B_r, B_z) in T per element; current_density (S+1, M) the element mean of the hoop current density in A/m^2
    (coil N I / S plus the induced -sigma dA/dt); current {coil: (S+1,) A}; electric_potential {coil: (S+1,) V} the
    terminal voltage R I + dPsi/dt (dPsi/dt alone for a current-driven coil without a resistance); joule_power
    (S+1,) W, the instantaneous induced loss int sigma (dA/dt)^2 dV (winding losses excluded); magnetic_energy
    (S+1,) J. Index 0 is the rest state at time[0]. Arrays are read-only.
    """

    time: np.ndarray
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    current: dict
    electric_potential: dict
    joule_power: np.ndarray
    magnetic_energy: np.ndarray

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType({
        "time": "s", "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "current_density": "A/m^2",
        "current": "A", "electric_potential": "V", "joule_power": "W", "magnetic_energy": "J"})


# -- inputs ------------------------------------------------------------------------------------------------------

def checked_times(time):
    t = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) and not is_live(time) else None
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t)


def scheme_name(value):
    if not isinstance(value, str) or value not in _SCHEMES:
        raise ValueError(f"time_integration must be one of {_SCHEMES}, not {value!r}")
    return value


def signal_function(value, name):
    """A source of time: a finite real number (constant) or a callback t -> number."""
    if callable(value):
        def at(t):
            out = value(t)
            if is_live(out) or isinstance(out, (str, bytes, bool, np.bool_)) or np.ndim(out) != 0 \
                    or np.asarray(out).dtype.kind not in "iuf" or not np.isfinite(out):
                raise ValueError(f"{name} must return a finite real number at t = {t:.6g} s")
            return float(out)
        return at
    refuse_text(name, value)
    if is_live(value) or isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 \
            or np.asarray(value).dtype.kind not in "iuf" or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number or a callback t -> number")
    constant = float(value)
    return lambda t: constant


def _sources(names, current, other, other_name):
    """{index: signal} for the driven conductors (or coils) and the kind of each: 'current' or other_name."""
    for label, data in (("current", current), (other_name, other)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{label} must map names to numbers or callbacks t -> number")
        if data is not None:
            unknown = [n for n in data if n not in names]
            if unknown:
                raise ValueError(f"{label} names unknown {unknown}")
    both = set(current or {}) & set(other or {})
    if both:
        raise ValueError(f"{sorted(both)} are given both a current and {other_name}")
    kinds, signals = [], []
    for name in names:
        if other is not None and name in other:
            kinds.append(other_name)
            signals.append(signal_function(other[name], f"{other_name}[{name!r}]"))
        else:
            kinds.append("current")
            value = (current or {}).get(name, 0.0)
            signals.append(signal_function(value, f"current[{name!r}]"))
    return kinds, signals


def wall_entries(data):
    """The wall data as zero-valued tags (for the setup) and a function t -> {tag: value or (x, y) callback}."""
    if data is None:
        return None, None
    if not isinstance(data, Mapping):
        raise ValueError("prescribed_magnetic_vector_potential must map boundary edge or node tags to values")
    for tag, value in data.items():
        if not callable(value):
            refuse_text(f"prescribed_magnetic_vector_potential[{tag!r}]", value)
    zero = {tag: 0.0 for tag in data}

    def at(t):
        return {tag: (lambda x, y, f=value: f(x, y, t)) if callable(value) else value for tag, value in data.items()}
    return zero, at


def held_values(mesh, walls_at, t, axisymmetric, dofs):
    """Prescribed values at instant t on the wall dofs (in the order of dofs)."""
    if walls_at is None:
        return np.zeros(len(dofs))
    held = _common.prescribed_potential(mesh, walls_at(t), axisymmetric)
    return np.array([held.get(int(i), 0.0) for i in dofs])


def refuse_live_values(**values):
    for name, value in values.items():
        items = value.values() if isinstance(value, Mapping) else (value,)
        if any(is_live(v) for v in items):
            raise TypeError(f"{name}: galerkin.transient_eddy_current takes NumPy values only")


def refuse_text_values(**values):
    for name, value in values.items():
        if value is not None and not callable(value) and not isinstance(value, Mapping):
            refuse_text(name, value)


# -- the time loop -----------------------------------------------------------------------------------------------

class _Stepper:
    """The coupled step system for one coefficient c: unknowns A on the free dofs and one scalar per driven
    circuit (planar: the field e_k of a current-driven conductor; axisymmetric: the current I_k of a
    voltage-driven coil), [[K + c M, -C], [-c C^T, D]] with C = ``coupling`` (n, m) on the free rows and
    D = diag(``diagonal``)."""

    def __init__(self, stiffness, mass, free, coupling, diagonal, c):
        self.c = c
        kc = (stiffness + c*INJECT["mass"]*mass).tocsr()
        self.kc = kc
        block = kc[free][:, free]
        if coupling.shape[1]:
            q = sp.csr_matrix(coupling[free])
            system = sp.bmat([[block, -q], [-c*INJECT["current_sign"]*q.T, sp.diags(diagonal)]], format="csc")
        else:
            system = block.tocsc()
        if not np.all(np.isfinite(system.data)):
            raise ValueError("transient eddy-current step matrix exceeds floating-point range")
        self.lu = splu(system)


def time_steps(t, dt, scheme):
    """Per step: (coefficient c, history weights on A^n, A^{n-1}) so that dA/dt ~ c A^{n+1} - h."""
    out = []
    for k in range(1, len(t)):
        if scheme == "backward_euler" or k == 1:
            out.append((1.0/dt, (1.0/dt, 0.0)))
        else:
            b = INJECT["bdf2"]
            out.append((b/dt, (2.0/dt, -0.5/dt)))
    return out


# -- planar --------------------------------------------------------------------------------------------------------

def solve_transient_eddy_current(mesh, *, time, electrical_conductivity, conductors, current=None,
                                 electric_field=None, relative_permeability=1.0,
                                 prescribed_magnetic_vector_potential=None,
                                 time_integration="bdf2") -> TransientEddyCurrentResult:
    """Planar transient eddy currents from rest, in SI; returns a TransientEddyCurrentResult.

    time: (S+1,) instants in s, strictly increasing and uniformly spaced (to rounding), S >= 1.
    electrical_conductivity, conductors, relative_permeability: as in galerkin.eddy_current.solve_eddy_current.
    current: {conductor: A, a number or a callback t -> A}; electric_field: {conductor: V/m, a number or a
        callback t -> V/m}, the longitudinal field e_k (the voltage drop per metre); a conductor in neither
        carries 0 A; none may be in both.
    prescribed_magnetic_vector_potential: flux walls {tag: Wb/m, a number or a callback (x, y, t) -> Wb/m}; the
        return path (required; the return conductor ``ground`` of the frequency-domain solver is not offered here).
    time_integration: "bdf2" (one backward-Euler step, then BDF2; the default) or "backward_euler".

    The state at time[0] is rest (A = 0); every source and wall value acts from the first step. Refuses a
    non-uniform time grid, a missing return path and what solve_eddy_current refuses.
    """
    refuse_text_values(time=time, electrical_conductivity=electrical_conductivity,
                       relative_permeability=relative_permeability, current=current, electric_field=electric_field,
                       prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    refuse_live_values(electrical_conductivity=electrical_conductivity, relative_permeability=relative_permeability)
    t, dt = checked_times(time)
    scheme = scheme_name(time_integration)
    zero, walls_at = wall_entries(prescribed_magnetic_vector_potential)
    if zero is None:
        raise ValueError("a return path is required: flux walls (prescribed_magnetic_vector_potential); the return "
                         "conductor (ground) is not offered by the transient solver")
    problem = _planar.Problem(mesh, electrical_conductivity, relative_permeability, conductors, zero, None)
    names = problem.names
    kinds, signals = _sources(names, current, electric_field, "electric_field")
    driven = [k for k, kind in enumerate(kinds) if kind == "current"]       # e_k unknown
    fixed_field = [k for k, kind in enumerate(kinds) if kind != "current"]
    K, M, Q, G = problem.stiffness, problem.mass, problem.load, problem.conductance
    free, fixed = problem.free, problem.fixed
    n = K.shape[0]
    steppers = {}
    A = np.zeros((len(t), n))
    E = np.zeros((len(t), len(names)))
    I = np.zeros((len(t), len(names)))
    rate = np.zeros((len(t), n))                            # the scheme's dA/dt at each instant
    for step, (c, (w1, w2)) in enumerate(time_steps(t, dt, scheme), start=1):
        if c not in steppers:
            steppers[c] = _Stepper(K, M, free, Q[:, driven], G[driven], c)
        stepper = steppers[c]
        history = w1*A[step - 1] + (w2*A[step - 2] if step >= 2 else 0.0)
        a = np.zeros(n)
        a[fixed] = held_values(mesh, walls_at, t[step], False, fixed)
        e = np.zeros(len(names))
        for k in fixed_field:
            e[k] = signals[k](t[step])
        rhs_a = (M @ history - stepper.kc @ a + Q[:, fixed_field] @ e[fixed_field])[free]
        if driven:
            # G e - q^T (c A - h) = I with A = A_f + A_b (a holds A_b here): G e - c q_f^T A_f = I + c q_b^T A_b - q^T h
            currents = np.array([signals[k](t[step]) for k in driven])
            rhs_e = currents + c*(Q[:, driven].T @ a) - Q[:, driven].T @ history
            sol = stepper.lu.solve(np.concatenate([rhs_a, rhs_e]))
            a[free] = sol[:len(free)]
            e[driven] = sol[len(free):]
        else:
            a[free] = stepper.lu.solve(rhs_a)
        if not np.all(np.isfinite(a)):
            raise ValueError(f"time step {step}: the step system is singular or the solution is not finite")
        A[step], E[step] = a, e
        rate[step] = c*a - history
        I[step] = G*e - Q.T @ rate[step]
    return planar_result(problem, t, A, E, I, rate)


#: instants whose element fields are formed together: their arrays then stay in the processor's cache, and few are held at once
_INSTANTS = 16


def _blocks(count):
    return [slice(k, min(k + _INSTANTS, count)) for k in range(0, count, _INSTANTS)]


def _owned(array):
    """``array``, made here and held by nobody else, read-only without a copy."""
    array.flags.writeable = False
    return array


def planar_result(problem, t, A, E, I, rate):
    mesh, tri = problem.mesh, problem.t
    p = mesh.nodes
    x, y = p[tri, 0], p[tri, 1]
    twice = 2*problem.area
    dx = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)/twice[:, None]
    dy = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)/twice[:, None]
    metal = problem.labels >= 0
    labels, corners = problem.labels[metal], tri[metal]
    b, j, loss = np.empty((len(t), len(tri), 2)), np.zeros((len(t), len(tri))), np.empty(len(t))
    for part in _blocks(len(t)):
        # a corner at a time: a sum over an axis of three takes several times as long as the additions
        at = [A[part][:, corner] for corner in tri.T]                  # (instants, M) each
        b[part, :, 0] = sum(d*a for d, a in zip(dy.T, at))
        b[part, :, 1] = -sum(d*a for d, a in zip(dx.T, at))
        field = E[part][:, labels]
        local = [field - rate[part][:, corner] for corner in corners.T]         # e_k - dA/dt at the vertices of the metal
        sums = sum(local)
        j[part][:, metal] = problem.sigma[metal]*(sums/3)
        squares = sum(v**2 for v in local)
        density = np.zeros((len(field), len(tri)))
        density[:, metal] = squares + sums**2
        loss[part] = np.sum(problem.sigma*problem.area/12*density, axis=1)
    k = problem.stiffness
    energy = 0.5*np.einsum("si,si->s", A, (k @ A.T).T)
    names = problem.names
    frozen = readonly_copy
    return TransientEddyCurrentResult(
        frozen(t), _owned(A), _owned(b), _owned(j),
        MappingProxyType({name: frozen(I[:, k]) for k, name in enumerate(names)}),
        MappingProxyType({name: frozen(E[:, k]) for k, name in enumerate(names)}),
        _owned(loss), _owned(energy))


# -- axisymmetric ----------------------------------------------------------------------------------------------------

def solve_transient_axisymmetric_eddy_current(mesh, *, time, electrical_conductivity, coils, current=None,
                                              electric_potential=None, resistance=None, relative_permeability=1.0,
                                              prescribed_magnetic_vector_potential=None,
                                              time_integration="bdf2") -> TransientAxisymmetricEddyCurrentResult:
    """Axisymmetric transient eddy currents from rest, in SI; returns a TransientAxisymmetricEddyCurrentResult.

    time: as in solve_transient_eddy_current. electrical_conductivity, coils, relative_permeability: as in
        galerkin.eddy_current_axisymmetric.solve_axisymmetric_eddy_current (coils may be empty).
    current: {coil: A, a number or a callback t -> A}; electric_potential: {coil: V, a number or a callback t -> V},
        the terminal voltage of a coil with a winding resistance; a coil in neither carries 0 A; none may be in both.
    resistance: {coil: Ohm > 0}, the winding resistance, required for every voltage-driven coil; optional for a
        current-driven one (its reported terminal voltage then includes R I).
    prescribed_magnetic_vector_potential: {tag: Wb/m, a number or a callback (r, z, t) -> Wb/m} on boundaries with
        r > 0; A_phi = 0 on the axis always. time_integration: as in solve_transient_eddy_current.

    The state at time[0] is rest (A = 0); every source and wall value acts from the first step.
    """
    refuse_text_values(time=time, electrical_conductivity=electrical_conductivity,
                       relative_permeability=relative_permeability, current=current,
                       electric_potential=electric_potential, resistance=resistance,
                       prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    t, dt = checked_times(time)
    scheme = scheme_name(time_integration)
    zero, walls_at = wall_entries(prescribed_magnetic_vector_potential)
    problem = _axisymmetric.Problem(mesh, electrical_conductivity, relative_permeability, coils, zero)
    names = problem.names
    kinds, signals = _sources(names, current, electric_potential, "electric_potential")
    ohms = np.full(len(names), np.nan)
    if resistance is not None:
        if not isinstance(resistance, Mapping):
            raise ValueError("resistance must map coil names to winding resistances in Ohm")
        for name, value in resistance.items():
            if name not in names:
                raise ValueError(f"resistance names an unknown coil {name!r}")
            refuse_text(f"resistance[{name!r}]", value)
            if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 or is_live(value) \
                    or np.asarray(value).dtype.kind not in "iuf" or not np.isfinite(value) or value <= 0:
                raise ValueError(f"resistance[{name!r}] must be a finite number > 0 (Ohm)")
            ohms[names.index(name)] = float(value)
    driven = [k for k, kind in enumerate(kinds) if kind == "electric_potential"]       # I_k unknown
    given = [k for k, kind in enumerate(kinds) if kind == "current"]
    missing = [names[k] for k in driven if not np.isfinite(ohms[k])]
    if missing:
        raise ValueError(f"voltage-driven coils {missing} need a resistance > 0")
    K, M, L = problem.system.K, problem.mass, problem.loads
    n = K.shape[0]
    free = problem.free
    walls = np.setdiff1d(np.arange(n), free)                # axis and wall nodes
    on_axis = problem.system.nodes[walls, 0] == 0
    R = np.where(np.isfinite(ohms), ohms, 0.0)*INJECT["resistance"]
    steppers = {}
    A = np.zeros((len(t), n))
    I = np.zeros((len(t), len(names)))
    V = np.zeros((len(t), len(names)))  # terminal voltages
    rate = np.zeros((len(t), n))
    for step, (c, (w1, w2)) in enumerate(time_steps(t, dt, scheme), start=1):
        if c not in steppers:
            steppers[c] = _Stepper(K, M, free, L[:, driven], -R[driven], c)
        stepper = steppers[c]
        history = w1*A[step - 1] + (w2*A[step - 2] if step >= 2 else 0.0)
        a = np.zeros(n)
        values = held_values(mesh, walls_at, t[step], True, walls)
        a[walls] = np.where(on_axis, 0.0, values)
        cur = np.zeros(len(names))
        for k in given:
            cur[k] = signals[k](t[step])
        rhs_a = (M @ history - stepper.kc @ a + L[:, given] @ cur[given])[free]
        if driven:
            # R I + L^T (c A - h) = V, times -1: -c L_f^T A_f - R I = -V + c L_b^T A_b - L^T h (a holds A_b here)
            volts = np.array([signals[k](t[step]) for k in driven])
            rhs_i = -volts + c*(L[:, driven].T @ a) - L[:, driven].T @ history
            sol = stepper.lu.solve(np.concatenate([rhs_a, rhs_i]))
            a[free] = sol[:len(free)]
            cur[driven] = sol[len(free):]
        else:
            a[free] = stepper.lu.solve(rhs_a)
        if not np.all(np.isfinite(a)):
            raise ValueError(f"time step {step}: the step system is singular or the solution is not finite")
        A[step], I[step] = a, cur
        rate[step] = c*a - history
        V[step] = R*cur + L.T @ rate[step]
    return axisymmetric_result(problem, t, A, I, V, rate)


def axisymmetric_result(problem, t, A, I, V, rate):
    system, tri = problem.system, problem.system.triangles
    problem.warn_of_lost_flux(A.T, floor=0.01)         # instants near a zero of the current say little
    b = system.flux_densities(A)
    j, loss = I @ problem.coil_density.T, np.empty(len(t))
    for part in _blocks(len(t)):
        local = rate[part][:, tri]
        j[part] -= problem.sigma*((local[:, :, 0] + local[:, :, 1] + local[:, :, 2])/3)
        loss[part] = np.einsum("sti,tij,stj->s", local, problem.local_mass, local)
    energy = 0.5*np.einsum("si,si->s", A, (system.K @ A.T).T)
    names = problem.names
    frozen = readonly_copy
    return TransientAxisymmetricEddyCurrentResult(
        frozen(t), _owned(A), _owned(b), _owned(j),
        MappingProxyType({name: frozen(I[:, k]) for k, name in enumerate(names)}),
        MappingProxyType({name: frozen(V[:, k]) for k, name in enumerate(names)}),
        _owned(loss), _owned(energy))
