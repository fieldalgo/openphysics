# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrostatic actuation of a stiff elastic structure in 3D: voltage-displacement curves and pull-in, with an initial stress.

A conducting solid at the voltage V faces a grounded electrode across a gap. It is the 3D counterpart of
galerkin.electrostatic_actuation, for structures whose fringe field is three-dimensional, such as a beam narrower than a few
gaps: St. Venant-Kirchhoff solid on straight-sided ten-node tetrahedra, P2 potential on the deformed gap, one discrete
potential whose exact derivative is the force. A uniform initial stress of the solid may be given, such as the residual stress of a
film.

The curve starts at V = 0 and is followed by pseudo-arc-length steps in (surface displacement / gap, V^2). Pull-in is the first
maximum of V on it. At every state the lowest eigenvalues of the solid's stiffness, with the field and the gap condensed, say whether it is
stable. Those are motions of the body that the mesh resolves. **Surface ripples are not judged**, so solids so soft that they could matter
are refused: SoftSolidError when the electric pressure in the narrowest gap exceeds PRESSURE_LIMIT of Young's modulus.

solve_electrostatic_actuation_modes_3d gives the natural frequencies of small vibration about such a state with the voltage held
fixed: the electric field softens the solid, the stress and the deflection stiffen it, and the square of the lowest frequency
reaches zero where stability is lost.

NumPy and SciPy only. The contract is docs/packages/galerkin/electrostatic_actuation3d.md.
"""
import warnings
from copy import copy
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.constants import epsilon_0
from scipy.optimize import brentq

from . import _actuation3d as _model
from . import _actuation_vibration3d as _vibration
from ._public import ResultSurface, refuse_text
from .core.checks import positive_integer, positive_real, readonly_copy
from .electrostatic_actuation import ActuationConvergenceError, PullInError
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["ElectrostaticActuation3DResult", "ElectrostaticActuationModes3DResult", "SoftSolidError", "PRESSURE_LIMIT",
           "RIPPLES_NOTE", "SYMMETRY_NOTE", "electrostatic_actuation_path_3d", "solve_electrostatic_actuation_3d",
           "solve_electrostatic_actuation_modes_3d"]

#: the largest electric pressure eps V^2/(2 gap^2) over Young's modulus, in the narrowest gap of a state, that is taken
PRESSURE_LIMIT = 1e-3
RIPPLES_NOTE = ("surface ripples shorter than the solid is thick are not judged; at sharp edges, where the field is singular, "
                "nothing rules them out")
SYMMETRY_NOTE = ("stable within the symmetry of the model only: a sliding_boundary, or a side of the solid held in some directions only, may be "
                 "a plane of symmetry. Motions that are not symmetric about it, such as tilting, are not judged and may lose their stability "
                 "at a lower voltage; the whole structure shows them")
_NEWTON_STEP = 1e-6                 # the last Newton step, relative: its error is of the order of its square
_NEWTON_MAX = 15
_STEP_MAX = 0.05
_STEP_MIN = 1e-5
_FOLD = 1e-6                        # how closely the maximum of V is located along the curve; V is flat there
_LIMIT_WIDTH = 1e-6
_LEFT = 1e-3                        # a limit whose lowest stiffness ratio is above this is reported as approached, not met
_AT_ZERO = 1e-4                     # an eigenvalue at the located maximum is zero up to this
_STATES_MAX = 400


class SoftSolidError(ValueError):
    """The solid is too soft for this engine: surface ripples, which it does not judge, might give way before pull-in.
    ``path`` holds the curve up to the last state below PRESSURE_LIMIT; it is not a limit of the structure."""

    def __init__(self, message, path=None):
        super().__init__(message)
        self.path = path


@dataclass(frozen=True, eq=False)
class ElectrostaticActuation3DResult(ResultSurface):
    """Equilibria of an electrostatically actuated 3D solid, in the order of the curve.

    mesh: the reference mesh; electric_potential (S,) V: the solid's voltage against the ground (>= 0); displacement (S, N, 3) m
    at the nodes, in the solid the motion of the material and in the gap that of the mesh. It is measured from the given mesh:
    an initial stress that is not in equilibrium by itself deforms the solid at V = 0 already, and every state contains that
    deformation. charge (S,) C on the solid; electric_force (S, 3) N on the solid, without the push against a plane of symmetry;
    travel (S,): the largest displacement of the solid's surface over ``gap`` (m), the smallest distance between it and the ground
    in the given mesh; stable (S,) bool: no motion of the body as it is modelled has lost its stiffness at a fixed voltage
    (false also at the pull-in and stability-limit states); for a model cut at planes of symmetry this means **stable within that symmetry**, and
    symmetry_note says so (None without a sliding_boundary or a side held in some directions only); lowest_stiffness_ratio (S,): the lowest eigenvalue of the stiffness relative to that of
    the solid without a voltage, zero where stability is lost; unstable_modes (S,) int: how many are negative;
    pressure_over_modulus (S,): the electric pressure in the narrowest gap of the state over Young's modulus; pull_in_index: the
    index of the voltage maximum or None; stability_limit_index: the index of the last state before stability is first lost, or None,
    equal to pull_in_index unless another motion, such as lateral buckling, gives way first. ripples_note says what is not
    judged. For such a model charge and force are those of the part."""

    mesh: QuadraticMesh3D
    electric_potential: np.ndarray
    displacement: np.ndarray
    charge: np.ndarray
    electric_force: np.ndarray
    travel: np.ndarray
    gap: float
    stable: np.ndarray
    lowest_stiffness_ratio: np.ndarray
    unstable_modes: np.ndarray
    pressure_over_modulus: np.ndarray
    pull_in_index: object
    stability_limit_index: object
    ripples_note: str = RIPPLES_NOTE
    symmetry_note: object = None

    BASIS = "3d"
    UNITS = MappingProxyType({"electric_potential": "V", "displacement": "m", "charge": "C", "electric_force": "N", "travel": "1",
                              "gap": "m", "lowest_stiffness_ratio": "1", "pressure_over_modulus": "1"})

    @property
    def pull_in_electric_potential(self):
        """The voltage maximum (V), or None when the curve has none up to its end."""
        return None if self.pull_in_index is None else float(self.electric_potential[self.pull_in_index])

    @property
    def stability_limit_electric_potential(self):
        """The voltage (V) up to which the solid is stable, or None when stability was not lost up to the end of the curve."""
        k = self.stability_limit_index
        return None if k is None else float(self.electric_potential[k])

    @property
    def limit_note(self):
        """Says that the limit was approached and not met: its lowest_stiffness_ratio is not zero. None when it is, or without a limit."""
        k = self.stability_limit_index
        if k is None or not self.lowest_stiffness_ratio[k] > _LEFT:
            return None
        return (f"{self.electric_potential[k]:.6g} V is the last stable state that was found, with {self.lowest_stiffness_ratio[k]:.2g} of the lowest "
                "stiffness left: another branch, on which the solid tilts, lies close by. The limit is somewhat low, on the safe side, and depends "
                "on arc_step; frequencies do not reach zero there")


@dataclass(frozen=True, eq=False)
class ElectrostaticActuationModes3DResult(ResultSurface):
    """Small vibration about the static states ``static``, one row per voltage, lowest frequency first.

    frequency (S, m) Hz; mass_normalized_displacement (S, m, N, 3): the modes at the nodes of ``static.mesh`` with unit
    generalized mass, zero in the gap; their sign, and the basis of a repeated frequency, have no meaning. unbiased_frequency (m,) Hz:
    those at zero voltage, with the initial stress. relative_residual (S, m): the norm of phi - (2 pi f)^2 K_c^-1 M phi, for phi
    of unit norm, in the mass norm. A model cut at planes of symmetry has only the modes with that symmetry, and the generalized
    mass is that of the part. ``static.ripples_note`` and ``static.symmetry_note`` hold here too."""
    static: ElectrostaticActuation3DResult
    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    unbiased_frequency: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)", "unbiased_frequency": "Hz",
                              "relative_residual": "1"})


class _State:
    __slots__ = ("u", "beta", "tangent_u", "tangent_b", "gap", "factor", "values", "negative", "bend")

    def __init__(self, u, beta, tangent_u, tangent_b, gap, factor):
        self.u, self.beta, self.tangent_u, self.tangent_b, self.gap, self.factor = u, beta, tangent_u, tangent_b, gap, factor
        self.values = self.negative = None
        self.bend = None                          # change of the tangent per unit of the curve, from the state before

    def release(self):
        """Drop the factors and matrices, by far the largest part of a state; a curve keeps those of one state at a time."""
        self.factor, self.gap = None, self.gap.without_matrices()


class _Curve:
    """The model with the scales of its curve and the solid's stiffness without a voltage."""

    def __init__(self, model):
        self.model = m = model
        u = self._without_voltage()
        self.reference = m.solid_stiffness(u)
        self.reference_factor = m.solid_factor(self.reference)
        if self.reference_factor.negative:
            raise ValueError("initial_stress buckles the solid before any voltage is applied")
        on = np.zeros((m.n, 3))
        on[m.surface] = 1.0
        self.metric = on.ravel()[m.free]/(m.gap**2*len(m.surface))         # mean square surface displacement / gap^2
        gap = m.solve_gap(u)
        push = m.residual(u, 0.0, gap)[1]
        rate = self.reference_factor.solve(push)
        largest = m.travel(m.full(rate))
        if not np.isfinite(largest) or largest <= 0:
            raise ValueError("the electric force does not move the solid's surface")
        self.beta_scale = 1.0/largest
        rate = rate*self.beta_scale
        length = np.sqrt(np.sum(self.metric*rate**2) + 1.0)
        self.start = _State(u, 0.0, rate/length, 1.0/length, gap, self.reference_factor)

    def _without_voltage(self):
        """The equilibrium at V = 0: the given shape, unless the initial stress is out of balance on the free faces."""
        m, u = self.model, np.zeros((self.model.n, 3))
        load = m.solid_force(u).ravel()[m.free]
        if not np.any(np.abs(load) > 1e-13*np.max(np.abs(m.S0), initial=0)*np.max(m.solid.volume)**(2/3)):
            return u
        whole = m.S0
        try:
            for part in np.linspace(0, 1, 9)[1:]:
                m.S0 = part*whole
                for _ in range(_NEWTON_MAX):
                    factor = m.solid_factor(m.solid_stiffness(u))
                    step = m.full(factor.solve(-m.solid_force(u).ravel()[m.free]))
                    u = u + step
                    if np.max(np.abs(step)) <= 1e-13:
                        break
                    if not np.max(np.abs(step)) < 1:
                        raise ActuationConvergenceError("the solid's shape under initial_stress alone was not found")
                else:
                    raise ActuationConvergenceError("the solid's shape under initial_stress alone was not found")
        finally:
            m.S0 = whole
        if m.inverted(u):
            raise ActuationConvergenceError("initial_stress alone folds an element")
        return u

    def advance(self, state, ds, guess=None):
        """The state at arc distance ds along the tangent of ``state``, or None when no state was found there. Nothing that
        has not converged is returned. guess: free displacement and parameter to start from, instead of the tangent's."""
        m, scale = self.model, self.beta_scale
        start = state.u.ravel()[m.free]
        x, b = start + ds*state.tangent_u, state.beta/scale + ds*state.tangent_b
        if guess is not None:
            x, b = guess
        elif state.bend is not None:
            x, b = x + 0.5*ds*ds*state.bend[0], b + 0.5*ds*ds*state.bend[1]
        row = self.metric*state.tangent_u
        try:
            for _ in range(_NEWTON_MAX):
                u = m.full(x)
                if m.inverted(u):
                    return None
                gap = m.solve_gap(u)
                r, push = m.residual(u, b*scale, gap)
                operator = m.coupled(m.solid_stiffness(u), b*scale, gap)
                arc = row @ (x - start) + state.tangent_b*(b - state.beta/scale) - ds
                step, db = _model.bordered_solve(operator, -push*scale, row, state.tangent_b, state.factor, -r, -arc)
                x, b = x + step, b + db
                size = max(np.max(np.abs(step))/m.gap, abs(db))
                if not size < 1e3:
                    return None
                if size <= _NEWTON_STEP:
                    u = m.full(x)
                    if m.inverted(u):
                        return None
                    gap = m.solve_gap(u)
                    push = m.residual(u, b*scale, gap)[1]
                    K = m.solid_stiffness(u)
                    factor = m.solid_factor(K)
                    t, tb = _model.bordered_solve(m.coupled(K, b*scale, gap), -push*scale, row, state.tangent_b, factor,
                                                  np.zeros(len(x)), 1.0)
                    length = np.sqrt(np.sum(self.metric*t**2) + tb**2)
                    return _State(u, b*scale, t/length, tb/length, gap, factor)
        except (_model.KrylovStall, ValueError, np.linalg.LinAlgError):
            return None
        return None

    def between(self, state, ds, function, xtol):
        """The state between ``state`` and arc distance ds where ``function(state)`` is zero (it changes sign)."""
        found = {}

        def near(s):
            """The cubic through the two states around s and their tangents."""
            below, above = max((k for k in found if k < s), default=None), min((k for k in found if k > s), default=None)
            if below is None or above is None:
                return None
            h, t = above - below, (s - below)/(above - below)
            ends = []
            for k in (below, above):
                at = found[k]
                x, b = np.append(at.u.ravel()[free], at.beta/self.beta_scale), np.append(at.tangent_u, at.tangent_b)
                ends.append((x, b*h/(row @ at.tangent_u + state.tangent_b*at.tangent_b)))     # per unit of the arc distance
            (p, dp), (q, dq) = ends
            out = (2*t**3 - 3*t*t + 1)*p + (t**3 - 2*t*t + t)*dp + (3*t*t - 2*t**3)*q + (t**3 - t*t)*dq
            return out[:-1], out[-1]
        free, row = self.model.free, self.metric*state.tangent_u

        def value(s):
            if s not in found:
                found[s] = state if s == 0.0 else self.advance(state, s, near(s))
                if found[s] is None:
                    raise ActuationConvergenceError("Newton's method failed while a point of the curve was located")
                if s > 0.0:
                    found[s].release()
            return function(found[s])
        try:
            root = brentq(value, 0.0, ds, xtol=xtol, rtol=1e-14, maxiter=100)
        except (ActuationConvergenceError, _model.KrylovStall):
            raise
        except (ValueError, RuntimeError) as exc:
            raise ActuationConvergenceError(f"a point of the curve was not located: {exc}") from exc
        value(root)
        return state if found[root] is state else self.complete(found[root])

    def complete(self, state):
        """Make again what ``release`` dropped."""
        state.gap = self.model.solve_gap(state.u)
        state.factor = self.model.solid_factor(self.model.solid_stiffness(state.u))
        return state

    def distance(self, state, other):
        return float(np.sum(self.metric*state.tangent_u*(other.u - state.u).ravel()[self.model.free])
                     + state.tangent_b*(other.beta - state.beta)/self.beta_scale)

    def judge(self, state):
        """The lowest eigenvalues of a state, relative to the solid without a voltage."""
        if state.values is None:
            m = self.model
            operator = m.coupled(m.solid_stiffness(state.u), state.beta, state.gap)
            state.values, state.negative = m.lowest(operator, self.reference, self.reference_factor)
        return state.values[0]

    def soft(self, state):
        return self.model.pressure(state.u, state.beta) > PRESSURE_LIMIT


class _Trace:
    """The curve as it is followed: states in its order, the voltage maximum and the loss of stability among them."""

    def __init__(self, curve):
        self.curve, self.states, self.pull_in, self.limit = curve, [curve.start], None, None
        self.found, self.trouble = [], None

    def follow(self, *, stop_travel=None, stop_beta=None, targets=(), step=_STEP_MAX):
        """Extend the curve to an end; returns why it stopped: travel, voltage, targets, pull-in, soft or failed. A step in which a
        point cannot be located, as beside a branch on which the solid tilts, is taken back and halved."""
        curve, waiting, ds = self.curve, list(targets), step
        state = self.states[0]
        self._judged(state)
        while len(self.states) < _STATES_MAX:
            new = curve.advance(state, ds)
            if new is not None:
                before = list(waiting), len(self.found), len(self.states), self.pull_in, self.limit
                try:
                    end = self._step(state, ds, new, waiting, stop_travel, stop_beta, bool(targets))
                except (ActuationConvergenceError, _model.KrylovStall) as exc:
                    self.trouble = str(exc)
                    waiting, found, states, self.pull_in, self.limit = before
                    del self.found[found:], self.states[states:]
                    new = None
            if new is None:
                ds /= 2.0
                if ds < _STEP_MIN:
                    return "failed"
                continue
            if end is not None:
                return end
            state.release()
            apart = curve.distance(state, new)
            new.bend = (new.tangent_u - state.tangent_u)/apart, (new.tangent_b - state.tangent_b)/apart
            state = new
            ds = min(step, 1.5*ds)
        return "failed"

    def _judged(self, state):
        try:
            self.curve.judge(state)
        except _model.KrylovStall as exc:
            raise ActuationConvergenceError(f"no curve: {exc}") from exc

    def _step(self, state, ds, new, waiting, stop_travel, stop_beta, asked):
        """Take the step from ``state`` to ``new``: add its states, or return why the curve ends in it."""
        curve = self.curve
        fold = None
        if self.pull_in is None and new.tangent_b <= 0.0 < state.tangent_b:
            fold = curve.between(state, ds, lambda s: s.tangent_b, _FOLD)
        upper = fold or new
        last = waiting[-1] if waiting else stop_beta
        if self.limit is None:                                      # up to here the solid was stable
            if last is not None and last < upper.beta:              # what lies past the last voltage asked for does not matter
                upper, fold = self._at_voltage(state, ds, upper, last), None
            if curve.soft(upper):
                return "soft"
            lost = self._loss(state, ds, upper, fold is not None)
            while waiting and (waiting[0] < lost.beta if lost is not None else waiting[0] <= upper.beta):
                target = self._at_voltage(state, ds, upper, waiting[0])
                if not (curve.judge(target) > 0 and target.tangent_b > 0):      # the limit itself, to rounding
                    break
                waiting.pop(0)
                self.found.append(target)
            if lost is not None and lost is not fold:
                self._add(lost)
                self.limit = len(self.states) - 1
            if asked and (lost is not None or not waiting):
                if fold is not None:
                    self._fold(fold)
                return "targets" if not waiting else "pull-in"
            if stop_beta is not None and upper.beta >= stop_beta:
                if lost is None:
                    self._add(upper)
                return "voltage"
        end = None
        if stop_travel is not None and curve.model.travel(new.u) >= stop_travel:
            end = curve.between(state, ds, lambda s: curve.model.travel(s.u) - stop_travel, 1e-12)
            if self.limit is not None and curve.distance(state, end) < curve.distance(state, self.states[self.limit]):
                end = None                                          # the limit just past the end is kept as the last state
        if fold is not None:
            self._fold(fold)
            if end is not None and curve.distance(state, end) < curve.distance(state, fold):
                end = fold
        if stop_travel is not None and curve.model.travel(new.u) >= stop_travel:
            if end is not None and end is not fold:
                self._add(end)
            return "travel"
        self._add(new)
        return None

    def _add(self, state):
        self.curve.judge(state)
        self.states.append(state)

    def _fold(self, fold):
        self._add(fold)
        self.pull_in = len(self.states) - 1
        if self.limit is None:
            self.limit = self.pull_in

    def _loss(self, state, ds, upper, at_fold):
        """The last stable state before ``upper`` when another motion than pull-in gives way in this step; ``upper`` itself at a
        maximum of V where only that happens; else None."""
        curve = self.curve
        low = curve.judge(upper)
        if at_fold and low > -_AT_ZERO:
            return upper
        if low > 0:
            return None
        there, limit = upper, state
        reach = min(curve.distance(state, upper), ds)
        a, b = 0.0, reach
        fa, fb = curve.judge(state), low
        for turn in range(60):
            if b - a <= _LIMIT_WIDTH:
                break
            s = (a*fb - b*fa)/(fb - fa) if turn % 3 < 2 else 0.5*(a + b)
            s = min(max(s + (0.4 if turn % 3 == 0 else -0.4)*_LIMIT_WIDTH, a + 0.1*(b - a)*(turn % 3 == 2) + 0.05*_LIMIT_WIDTH),
                    b - 0.05*_LIMIT_WIDTH)
            there = curve.advance(state, s)
            if there is None:
                raise ActuationConvergenceError("Newton's method failed while the stability limit was located")
            value = curve.judge(there)
            if value > 0:
                a, fa, limit = s, value, there
            else:
                b, fb = s, value
        return limit

    def _at_voltage(self, state, ds, upper, target):
        curve = self.curve
        if target == state.beta:
            return state
        if target == upper.beta:
            return upper
        reach = float(min(curve.distance(state, upper), ds))
        at = curve.between(state, reach, lambda s: (s.beta - target)/curve.beta_scale, 1e-15)
        at = copy(at)
        at.beta = target                                                # met to rounding; the voltage asked for, exactly
        return at

    def result(self, states=None):
        m, curve = self.curve.model, self.curve
        whole = states is None
        states = self.states if whole else states
        beta = np.array([max(s.beta, 0.0) for s in states])
        volts = np.sqrt(beta/epsilon_0*m.E)*m.L
        for s in states:
            curve.judge(s)
        stable = np.array([s.values[0] > 0 and s.tangent_b > 0 for s in states])
        for k in (self.pull_in, self.limit) if whole else ():
            if k is not None:
                stable[k] = False
        displacement = np.stack([m.gap_motion(s.u) for s in states])
        displacement[:, m.solid_nodes] = np.stack([s.u[m.solid_nodes] for s in states])
        return ElectrostaticActuation3DResult(
            mesh=m.mesh, electric_potential=readonly_copy(volts), displacement=readonly_copy(displacement*m.L),
            charge=readonly_copy(np.array([2*m.eps_r*s.gap.energy for s in states])*epsilon_0*volts*m.L),
            electric_force=readonly_copy(np.stack([b*m.electric_force(s.gap) for b, s in zip(beta, states)])*m.E*m.L**2),
            travel=readonly_copy(np.array([m.travel(s.u) for s in states])), gap=m.gap*m.L, stable=readonly_copy(stable),
            lowest_stiffness_ratio=readonly_copy(np.array([s.values[0] for s in states])),
            unstable_modes=readonly_copy(np.array([s.negative for s in states], dtype=int)),
            pressure_over_modulus=readonly_copy(np.array([m.pressure(s.u, b) for b, s in zip(beta, states)])),
            pull_in_index=self.pull_in if whole else None, stability_limit_index=self.limit if whole else None,
            symmetry_note=SYMMETRY_NOTE if m.slides or m.partly_held else None)


def _curve(mesh, keywords):
    return _Trace(_Curve(_model.Model(mesh, **keywords)))


def _step(value):
    refuse_text("arc_step", value)
    if isinstance(value, bool) or not np.isfinite(value) or not _STEP_MIN < value <= 0.2:
        raise ValueError(f"arc_step must lie in ({_STEP_MIN}, 0.2]")
    return float(value)


def _why(trace):
    found = "" if trace.trouble is None else f"; the last failure: {trace.trouble}"
    return f"an element folds, or an iteration fails at the smallest step{found}; a smaller arc_step may help"


def _too_soft(trace):
    path = trace.result()
    return SoftSolidError(
        f"the electric pressure in the gap passes {PRESSURE_LIMIT:g} of Young's modulus above "
        f"{path.electric_potential[-1]:.6g} V, before any limit was found: this solid is so soft that surface ripples could "
        "give way first, and this engine does not judge them (galerkin.electrostatic_actuation does, in 2D)", path)


def _stable_states(mesh, electric_potential, arc_step, keywords):
    """(the trace with one stable state per voltage in ``found``, the voltages)."""
    refuse_text("electric_potential", electric_potential)
    volts = np.atleast_1d(np.asarray(electric_potential, dtype=float))
    if volts.ndim != 1 or not len(volts) or not np.all(np.isfinite(volts)) or volts[0] < 0 or np.any(np.diff(volts) <= 0):
        raise ValueError("electric_potential must be a number >= 0 or an increasing sequence of them")
    trace = _curve(mesh, keywords)
    m = trace.curve.model
    reason = trace.follow(targets=(epsilon_0/m.E*(volts/m.L)**2).tolist(), step=_step(arc_step))
    if reason == "targets":
        return trace, volts
    if reason == "soft":
        raise _too_soft(trace)
    path = trace.result()
    refused = volts[len(trace.found)]
    limit = path.stability_limit_electric_potential
    if reason == "pull-in":
        why = ("no equilibrium exists on this curve" if trace.limit == trace.pull_in else
               "another motion than the one the curve follows has lost its stiffness")
        raise PullInError(f"electric_potential {refused:.6g} V is above the limit {limit:.6g} V: {why}", path)
    raise ActuationConvergenceError(f"the curve stopped at {path.electric_potential[-1]:.6g} V, before electric_potential "
                                    f"{refused:.6g} V ({_why(trace)})", path)


def solve_electrostatic_actuation_3d(mesh, *, youngs_modulus, poisson_ratio, ground, prescribed_displacement, electric_potential,
                                     relative_permittivity=1.0, initial_stress=None, solid_region="solid", gap_region="gap",
                                     sliding_boundary=(), arc_step=_STEP_MAX):
    """The stable equilibria of a stiff conducting elastic solid at the given voltages against a grounded electrode.

    mesh: a galerkin.QuadraticMesh3D (m) with exactly the regions ``solid_region`` and ``gap_region``, which share their
    nodes. youngs_modulus (Pa) and poisson_ratio of the solid. ground: tag or tags of the mesh's tagged_faces that are the
    grounded electrode, on the exterior boundary of the gap. The whole surface of the solid on the gap carries the voltage.
    prescribed_displacement: {tag of tagged_faces: three of 0 (held) or None (free)}; of a tag that also covers the gap, the solid's
    faces count. electric_potential: the voltage of the solid (V), a number or an increasing sequence, >= 0.
    relative_permittivity: of the gap. initial_stress: a uniform symmetric 3 x 3 stress of the solid (Pa, tension positive) in the
    given mesh; where it does not balance on the free faces the solid deforms at V = 0 already. sliding_boundary: tags of gap walls in planes across an
    axis, along which the gap's mesh slides: planes of symmetry, or the walls of a unit cell; the other walls stay in place. Motions without that symmetry are not judged (symmetry_note).
    arc_step: the largest step along the curve, in units of the gap.

    Returns an ElectrostaticActuation3DResult with one stable state per voltage. PullInError when a voltage is at or above the
    limit; SoftSolidError when the solid is too soft for this engine; ActuationConvergenceError when the curve cannot be continued that far."""
    trace, _volts = _stable_states(mesh, electric_potential, arc_step, dict(
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground, prescribed_displacement=prescribed_displacement,
        relative_permittivity=relative_permittivity, initial_stress=initial_stress, solid_region=solid_region, gap_region=gap_region,
        sliding_boundary=sliding_boundary))
    return trace.result(trace.found)


def electrostatic_actuation_path_3d(mesh, *, youngs_modulus, poisson_ratio, ground, prescribed_displacement, maximum_travel=0.6,
                                    electric_potential=None, relative_permittivity=1.0, initial_stress=None, solid_region="solid",
                                    gap_region="gap", sliding_boundary=(), arc_step=_STEP_MAX):
    """The voltage-displacement curve from V = 0, through pull-in when there is one.

    The arguments are those of solve_electrostatic_actuation_3d, with these ends: maximum_travel, the largest surface
    displacement over the smallest initial gap, in (0, 1); a limit found in the step that passes it is kept as the last state. Beams that
    stretch can pull in beyond the default.
    electric_potential (V): a voltage at which the curve ends if it gets there before any limit (None: no such end).

    Returns an ElectrostaticActuation3DResult. ``pull_in_index`` is None when V has no maximum up to the end of the curve: that says
    nothing about what lies beyond. A RuntimeWarning says so when another motion gives way before the voltage maximum. SoftSolidError
    when the solid is too soft for this engine before a limit is found; ActuationConvergenceError when the curve cannot be continued to an
    end, with the converged part in ``path``."""
    refuse_text("electric_potential", electric_potential)
    if isinstance(maximum_travel, bool) or not 0.0 < maximum_travel < 1.0:
        raise ValueError("maximum_travel must lie in (0, 1)")
    trace = _curve(mesh, dict(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground,
                              prescribed_displacement=prescribed_displacement, relative_permittivity=relative_permittivity,
                              initial_stress=initial_stress, solid_region=solid_region, gap_region=gap_region,
                              sliding_boundary=sliding_boundary))
    m = trace.curve.model
    stop = None
    if electric_potential is not None:
        stop = epsilon_0/m.E*(positive_real(electric_potential, "electric_potential")/m.L)**2
    reason = trace.follow(stop_travel=float(maximum_travel), stop_beta=stop, step=_step(arc_step))
    if reason == "soft":
        raise _too_soft(trace)
    result = trace.result()
    if result.stability_limit_index != result.pull_in_index:
        limit, top = result.stability_limit_electric_potential, result.pull_in_electric_potential
        where = "before the voltage has a maximum" if top is None else f"below the voltage maximum {top:.6g} V"
        warnings.warn(f"the solid loses its stability at {limit:.6g} V, {where}: "
                      "use stability_limit_electric_potential as the limit, not the pull-in voltage",
                      RuntimeWarning, stacklevel=2)
    if result.limit_note:
        warnings.warn(result.limit_note, RuntimeWarning, stacklevel=2)
    if reason == "failed":
        raise ActuationConvergenceError(f"the curve stopped at travel {result.travel[-1]:.4g} ({_why(trace)})", result)
    return result


def solve_electrostatic_actuation_modes_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, ground, prescribed_displacement,
                                           electric_potential, mode_count=1, electrical_condition="fixed_voltage",
                                           relative_permittivity=1.0, initial_stress=None, solid_region="solid", gap_region="gap",
                                           sliding_boundary=(), arc_step=_STEP_MAX):
    """The lowest natural frequencies of the solid about its stable static state at each voltage.

    The arguments are those of solve_electrostatic_actuation_3d and: mass_density (kg/m^3) of the solid in the given mesh; mode_count,
    how many frequencies; electrical_condition: only "fixed_voltage" (the source holds the voltage while the solid vibrates).

    Returns an ElectrostaticActuationModes3DResult. The errors are those of the static solve; ActuationConvergenceError also when the
    frequencies of a state were not found to the tolerance."""
    if electrical_condition != "fixed_voltage":
        why = ("at a fixed charge (open circuit) the voltage follows the gap, the electric softening differs and the frequencies "
               "are others" if electrical_condition == "fixed_charge" else "it is not a known condition")
        raise ValueError(f'electrical_condition {electrical_condition!r} is not computed: {why}; only "fixed_voltage" is')
    refuse_text("mode_count", mode_count)
    refuse_text("mass_density", mass_density)
    count, density = positive_integer(mode_count, "mode_count"), positive_real(mass_density, "mass_density")
    trace, volts = _stable_states(mesh, electric_potential, arc_step, dict(
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, ground=ground, prescribed_displacement=prescribed_displacement,
        relative_permittivity=relative_permittivity, initial_stress=initial_stress, solid_region=solid_region, gap_region=gap_region,
        sliding_boundary=sliding_boundary))
    curve, m = trace.curve, trace.curve.model
    problem, solved = _vibration.Vibration(curve), []
    for volt, state in zip((0.0, *volts), (curve.start, *trace.found)):
        try:
            solved.append(problem.modes(curve.complete(state), count))
        except _model.KrylovStall as exc:
            raise ActuationConvergenceError(f"no frequencies at {volt:.6g} V: {exc}", trace.result(trace.found)) from exc
        state.release()
        problem.lowest = problem.lowest or float(solved[0][0][0])
    if any(np.any(values <= 0) for values, _, _ in solved):
        raise ActuationConvergenceError("a stable state gave a frequency whose square is not positive: it is too close to the loss of "
                                        "stability", trace.result(trace.found))
    hertz = np.array([np.sqrt(values) for values, _, _ in solved])*np.sqrt(m.E/density)/m.L/(2*np.pi)
    shapes = np.stack([[m.full(v) for v in vectors.T] for _, vectors, _ in solved[1:]])/np.sqrt(density*m.L**3)
    return ElectrostaticActuationModes3DResult(
        static=trace.result(trace.found), frequency=readonly_copy(hertz[1:]), mass_normalized_displacement=readonly_copy(shapes),
        unbiased_frequency=readonly_copy(hertz[0]), relative_residual=readonly_copy(np.array([r for _, _, r in solved[1:]])))
