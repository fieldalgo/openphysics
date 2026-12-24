# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far a small-strain plastic solution is off because its load factors are few.

The backward Euler update of plastic flow has a first-order error in the step where the direction of flow turns or the hardening
is not linear. ``estimate_load_step_error`` solves the path once more with other steps, starting from the solution it is given, and
takes the error from the change. See docs/packages/galerkin/plastic_steps.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import splu

from ._plastic_body import plastic_body
from ._public import refuse_text

__all__ = ["LoadStepError", "estimate_load_step_error"]


#: a straight part of the path with at least this many plastic steps is solved again with steps of twice the size, others with halves
PAIRED = 4
#: a displacement has settled when its last correction is at most this, over the largest of the path; with a factor used again, a fifth
SETTLED = 5e-3
_ITERATIONS = 30


@dataclass(frozen=True)
class LoadStepError:
    """``displacement``: the largest change of the displacements at the last load factor that finer steps would bring, over the
    largest displacement of the path. ``reaction``: the norm of the change of the reactions, over their largest norm on the path. Both
    are None when the path could not be solved again, as beside a limit load."""

    displacement: float | None
    reaction: float | None

    @property
    def largest(self):
        return None if self.displacement is None else max(self.displacement, self.reaction)


class _Path:
    """The given solution, replayed: the states, the plastic part of every step, and the straight parts of the load path."""

    def __init__(self, body, history, factors, applied, held):
        self.body, self.held, self.free = body, np.flatnonzero(held), np.flatnonzero(~held)
        self.moves = np.vstack([np.zeros(body.size), history])
        self.factors = np.vstack([np.zeros(factors.shape[1]), factors])
        self.applied = applied
        self.size = float(np.abs(history).max())
        steps = np.diff(self.factors, axis=0)
        self.lengths = np.linalg.norm(steps, axis=1)
        ways = steps/np.maximum(self.lengths, np.finfo(float).tiny)[:, None]
        self.starts = np.r_[0, 1 + np.flatnonzero(np.sum(ways[1:]*ways[:-1], axis=1) < 1 - 1e-9)]
        self.states, self.largest = [body.initial_state()], 0.0
        strain = max(float(np.abs(body.strain(u, slice(None))).max()) for u in history)
        self.least = 1e-9*strain                       # plastic strain below this is rounding
        for u in history:
            self.force, state, _ = body.internal(u, self.states[-1])
            self.states.append(state)
            self.largest = max(self.largest, float(np.linalg.norm(self.force[self.held])))
        self.flows = np.array([self.flowed(a, b) for a, b in zip(self.states, self.states[1:])])

    def flowed(self, before, after):
        before, after = (s[0] if isinstance(s, tuple) else s.plastic_strain for s in (before, after))
        return float(np.abs(after - before).max()) > self.least

    def onsets(self):
        """The part of every step that is elastic, and the displacement at its end."""
        body, free, held = self.body, self.free, self.held
        part, ends = np.zeros(len(self.flows)), self.moves[:-1].copy()
        tangent = body.internal(np.zeros(body.size), body.initial_state(), tangent=True)[3].tocsr()[free]
        factor = splu(tangent[:, free].tocsc()) if len(free) else None
        for k in np.flatnonzero(self.flows):
            if k not in self.starts and self.flows[k - 1]:
                continue
            step = np.zeros(body.size)
            step[held] = (self.moves[k + 1] - self.moves[k])[held]
            if len(free):
                load = (self.factors[k + 1] - self.factors[k]) @ self.applied
                step[free] = factor.solve(load[free] - tangent[:, held] @ step[held])
            low, high = 0.0, 1.0
            for _ in range(6):
                middle = (low + high)/2
                _, state, _ = body.internal(self.moves[k] + middle*step, self.states[k])
                low, high = (low, middle) if self.flowed(self.states[k], state) else (middle, high)
            part[k], ends[k] = low, self.moves[k] + low*step
        return part, ends

    def other_steps(self):
        """Targets (displacement to start from, factors, index of the given step that ends there or None) of the second solve, and
        the ratio of its first-order error to that of the given one."""
        elastic, ends = self.onsets()
        plastic = self.lengths*self.flows*(1 - elastic)
        parts = np.split(np.arange(len(plastic)), self.starts[1:])
        if all(np.count_nonzero(plastic[part]) in (0, *range(PAIRED, len(part) + 1)) for part in parts):
            stops = [stop for part in parts for stop in range(part[-1] + 1, part[0], -2)[::-1]]
            size = sum(plastic[a:b].sum()**2 for a, b in zip([0, *stops], stops))
            return [(self.moves[k], self.factors[k], k) for k in stops], size/np.sum(plastic**2)
        targets = []
        for k, flows in enumerate(self.flows):
            if flows:
                targets.append(((ends[k] + self.moves[k + 1])/2,
                                self.factors[k] + (self.factors[k + 1] - self.factors[k])*(1 + elastic[k])/2, None))
            targets.append((self.moves[k + 1], self.factors[k + 1], k + 1))
        return targets, 0.5

    def again(self, targets):
        """The displacement and the internal force at the end of the second solve, or None."""
        body, free = self.body, self.free
        state, drift, factor = self.states[0], np.zeros(body.size), None
        first = int(np.argmax(self.flows))
        for start, factors, index in targets:
            if index is not None and index <= first:
                state = self.states[index]
                continue
            load = factors @ self.applied
            u = start + drift
            force, new, _ = body.internal(u, state)
            left = float(np.linalg.norm((force - load)[free]))
            settled = left <= 1e-7*max(float(np.linalg.norm(load)), float(np.linalg.norm(force[self.held])))
            for _ in range(_ITERATIONS):
                if settled or not len(free):
                    break
                fresh = factor is None
                if fresh:
                    tangent = body.internal(u, state, tangent=True)[3].tocsr()
                    factor = splu(tangent[free][:, free].tocsc())
                step = factor.solve((load - force)[free])
                settled, part = float(np.abs(step).max()) <= (SETTLED if fresh else SETTLED/5)*self.size, 1.0
                while True:
                    trial = u.copy()
                    trial[free] += part*step
                    found = body.internal(trial, state)
                    size = float(np.linalg.norm((found[0] - load)[free]))
                    if size <= (1 if settled else 1 - 1e-4*part if fresh else 0.3)*left:
                        break
                    part /= 2
                    if not fresh or part < 1e-3:
                        part = 0.0
                        break
                if part:
                    u, force, new, left = trial, found[0], found[1], size
                elif fresh:
                    return None
                else:
                    factor, settled = None, False
            else:
                return None
            state, drift = new, u - start
        return u, force


def estimate_load_step_error(mesh, *, displacement, load_factors, youngs_modulus, poisson_ratio, yield_stress=None, isotropic_hardening_modulus=None,
                             kinematic_hardening_modulus=None, back_stress_modulus=None, back_stress_recovery=None,
                             isotropic_saturation_stress=None, isotropic_saturation_rate=None, friction_angle=None,
                             dilation_angle=None, cohesion=None, cohesion_hardening_modulus=None, cone=None,
                             prescribed_displacement, applied_force, load_cases=None, curved_faces=None):
    """The ``LoadStepError`` of a result of ``solve_j2_plasticity_3d``, ``solve_chaboche_plasticity_3d`` or
    ``solve_drucker_prager_3d`` on the ``Mesh3D`` or ``QuadraticMesh3D`` it was solved on.

    displacement (K, N, 3) m, the displacement_history, load_factors (K,), its load_factor, and applied_force (N, 3) N at factor 1 are
    those of the result; with load_cases, load_factors is (K, C) and applied_force (C, N, 3). The materials, the prescribed_displacement
    {(node, component): m}, the load_cases and the curved_faces are those given to the solver.
    """
    for name, value in (("displacement", displacement), ("prescribed_displacement", prescribed_displacement), ("applied_force", applied_force)):
        refuse_text(name, value)
    history = np.asarray(displacement, dtype=float)
    if history.ndim != 3 or not len(history) or history.shape[1:] != (len(mesh.nodes), 3):
        raise ValueError("displacement must hold one (N, 3) displacement per load factor")
    if load_cases is not None and not isinstance(load_cases, Mapping):
        raise ValueError("load_cases must map case names to loads")
    factors = np.asarray(load_factors, dtype=float)
    if factors.shape != ((len(history),) if load_cases is None else (len(history), len(load_cases))):
        raise ValueError("load_factors must be (K,), or (K, C) with one column for each of the load_cases")
    body = plastic_body(mesh, curved_faces=curved_faces, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, yield_stress=yield_stress,
                        isotropic_hardening_modulus=isotropic_hardening_modulus, kinematic_hardening_modulus=kinematic_hardening_modulus,
                        back_stress_modulus=back_stress_modulus, back_stress_recovery=back_stress_recovery,
                        isotropic_saturation_stress=isotropic_saturation_stress, isotropic_saturation_rate=isotropic_saturation_rate,
                        friction_angle=friction_angle, dilation_angle=dilation_angle, cohesion=cohesion,
                        cohesion_hardening_modulus=cohesion_hardening_modulus, cone=cone)
    cases = [case.get("prescribed_displacement") or {} for case in (load_cases or {}).values()]
    is_held = np.zeros(body.size, dtype=bool)
    is_held[[3*int(n) + int(c) for case in (prescribed_displacement or {}, *cases) for n, c in case]] = True
    factors = factors.reshape(len(history), -1)
    path = _Path(body, history.reshape(len(history), -1), factors, np.asarray(applied_force, dtype=float).reshape(factors.shape[1], -1), is_held)
    if not path.flows.any():
        return LoadStepError(0.0, 0.0)
    try:
        targets, ratio = path.other_steps()
        found = path.again(targets)
    except RuntimeError:                               # a singular tangent
        return LoadStepError(None, None)
    if found is None:
        return LoadStepError(None, None)
    move = float(np.abs(found[0] - path.moves[-1]).max())/path.size
    react = float(np.linalg.norm((found[1] - path.force)[path.held]))/path.largest if path.largest else 0.0
    return LoadStepError(float(move/abs(ratio - 1)), float(react/abs(ratio - 1)))
