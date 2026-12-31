# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether a buoyant flow whose normalized residual meets the tolerance also has a converged velocity and temperature.

Where the pressure's terms are far larger than the others, as when a flow is pushed through a long thin channel, the
normalized residual is met before convection is balanced. What the state leaves of the equations, solved with the last
factors, estimates the error that is left. Package-private: the steady and the transient engine share it.
"""
import numpy as np

#: the estimated error of each fluid part's velocity, over its largest speed, and of the temperature, over its range
SETTLED = 1e-8
#: with no Newton solve left, a larger estimate than this is a failure, not a result
USABLE = 1e-4
#: states in a row without a new smallest estimate after which no further solve is taken
PATIENCE = 3
#: a speed or a temperature range below this many times what rounding does to it is itself only rounding
AT_REST = 10.0


class Settled:
    """Call it with the factors of the last solve and each state that meets the residual's test; False asks for
    another Newton solve. An estimate above the bound is accepted only where it no longer halves and is no larger
    than what roundings of the rows' terms do to the solution, so a slowly falling iteration is not ended. ``best`` is
    the state with the smallest estimate judged so far, for when the solves run out or ``idle`` says they gain nothing.

    ``system``: a CoupledSystem whose ``residual`` was evaluated at the state (it keeps the rows' ``terms``). A
    system may also keep ``stored``, the size of every unknown as stored: its rounding is then added to what the
    roundings of the terms do, unchanged by the solve (galerkin.buoyant_flow3d, whose rows are formed from the
    temperature's differences to a reference, so that the absolute level enters through the stored unknowns only).

    ``unsolved``: the exceptions by which ``factors.solve`` says it did not converge (an iterative solve). The
    estimate's own solve failing leaves the state not judged (``unjudged`` counts it, ``best`` is untouched); a solve
    for what rounding does failing leaves the estimate known, and the state is then not accepted but kept for
    ``best``. Empty for direct factors, which do not fail so."""

    def __init__(self, system, bound=SETTLED, unsolved=()):
        self.system, self.bound, self.unsolved = system, bound, tuple(unsolved)
        self.least = {}
        self.relative = 0.0                  # the largest estimate not accepted at the last call
        self.best, self.smallest, self.waited = None, np.inf, 0
        self.unjudged, self.stall = 0, None  # states left unjudged by a failed estimate solve, and its exception

    def __call__(self, factors, vector, state):
        """``state``: (u, pressure, temperature, ...); the rest is the caller's, kept with ``best``."""
        system, u, temperature = self.system, state[0], state[2]
        try:
            estimate = factors.solve(-vector)
        except self.unsolved as exc:         # no estimate: this state is not judged, and another solve is asked
            self.unjudged, self.stall, self.relative = self.unjudged + 1, exc, 0.0
            return False
        self.relative, rounding = 0.0, None
        for name, rows, size in self._groups(u, temperature):
            error = _largest(estimate[rows])
            if error <= self.bound * size:
                continue
            if rounding is None:
                signs = np.random.default_rng(0).choice((-1.0, 1.0), size=(2, len(vector)))
                try:
                    rounding = [factors.solve(np.finfo(float).eps * system.terms * s) for s in signs]
                except self.unsolved as exc:  # the estimate stands; what rounding does is unknown: not accepted
                    self.stall, rounding = exc, False
                if rounding is not False:
                    stored = getattr(system, "stored", None)
                    if stored is not None:   # the unknowns' own rounding, which a solve returns as it is
                        rounding = [r + np.finfo(float).eps * stored * s for r, s in zip(rounding, signs)]
            if rounding is False:
                self.relative = max(self.relative, error / size)
                continue
            by_rounding = max(_largest(r[rows]) for r in rounding)
            if size <= AT_REST * by_rounding:
                continue
            relative = error / size
            falling = relative <= 0.5 * self.least.get(name, np.inf)
            self.least[name] = min(relative, self.least.get(name, np.inf))
            if falling or error > by_rounding:
                self.relative = max(self.relative, relative)
        self.waited += 1
        if self.relative < self.smallest:
            self.best, self.smallest, self.waited = state, self.relative, 0
        return self.relative == 0.0

    def _groups(self, u, temperature):
        """(name, rows of the unknowns, size): each fluid part's free velocities, then the free temperatures."""
        system, at = self.system, 0
        for i, part in enumerate(system.parts):
            n = len(part.free_u)
            yield i, slice(at, at + n), _largest(u[system.velocity_slice(part)])
            at += n
        yield "temperature", slice(at + len(system.free_p), None), float(np.ptp(temperature))

    @property
    def usable(self):
        """Whether ``best`` will do where no further solve is taken."""
        return self.smallest <= USABLE

    @property
    def idle(self):
        """Whether further solves gain nothing on a state that will do."""
        return self.waited >= PATIENCE and self.usable

    @property
    def shortfall(self):
        """Why it will not, for an error message."""
        return (f"the normalized residual is met but the velocity or the temperature is not converged: about "
                f"{self.smallest:.1e} of its size is still uncertain (above {USABLE:g})")


def _largest(values):
    return float(np.max(np.abs(values), initial=0.0))
