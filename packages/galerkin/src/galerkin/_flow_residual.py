# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The normalized residual of a flow solver's nonlinear system, shared by galerkin.navier_stokes,
galerkin.navier_stokes3d, galerkin.transient_navier_stokes, galerkin.transient_navier_stokes3d and
galerkin.level_set.

Each part (momentum at the free velocity components, continuity, the pressure gauge) is divided by its own
scale, the largest magnitude of the terms that make it up, and the largest of these ratios is the residual.
One common bound over all parts would mix units (momentum in N/m or N, continuity in m^2/s or m^3/s): when the
viscosity is small next to the domain size, the continuity scale then hides the momentum residual and the
stop depends on the choice of units.
"""

import warnings

import numpy as np

from ._saddle_point import refusal

#: a steady flow is also asked for a velocity whose estimated error is below this part of its largest speed
VELOCITY = 1e-8
#: at the rounding of the system, where that is out of reach, for the bound of the direct solves
_ROUNDING = 1e-4
#: steps in a row without a new smallest estimate before a larger one is refused as rounding
_PATIENCE = 3
#: a time step whose total momentum balance is open by more than this part of its largest term takes one Newton solve more
BALANCE = 1e-10


def normalized(parts, scales):
    """max over the parts of max |r| / max(max s, tiny); an empty part counts 0."""
    out = 0.0
    for residual, scale in zip(parts, scales):
        if len(residual):
            out = max(out, float(np.max(np.abs(residual))) / max(float(np.max(scale)), np.finfo(float).tiny))
    return out


def imbalance(total, residual, free, terms, scale):
    """What the total momentum balance of a time step leaves, as a part of its largest term.

    The test functions of one velocity component add up to 1, so the rows of ``residual`` at the ``free`` components add up
    to what the balance of the whole fluid leaves, the other rows to the reactions, and those of each of ``terms`` (inertia,
    convection, load) to that term. ``total(rows)`` adds them up by component. ``scale`` has the magnitudes that make up each
    row: a sum within their rounding counts as 0."""
    left = np.zeros(len(residual))
    left[free] = residual[free]
    size = float(np.max(np.abs(total(left))))
    if size <= np.finfo(float).eps*float(np.sum(scale)):
        return 0.0
    largest = max(float(np.max(np.abs(total(term)))) for term in (residual - left, *terms))
    return size/max(largest, np.finfo(float).tiny)


class OpenBalanceWarning(UserWarning):
    """The momentum balance of the whole fluid stayed open by more than 1e-10 of its largest term in some time steps."""


def warn_open(left):
    """Warn once when the balances ``left`` of a run's time steps are not all closed to ``BALANCE``."""
    open_ = [k for k, value in enumerate(left, start=1) if value > BALANCE]
    if open_:
        warnings.warn(f"the momentum balance of the whole fluid stays open by up to {max(left):.1e} of its largest term, in {len(open_)} of "
                      f"{len(left)} time steps (first step {open_[0]}): one Newton solve more did not close it. Every step met the "
                      "solver's own convergence test, but the forces on the fluid do not add up closer than this", OpenBalanceWarning, stacklevel=4)


def balanced(state, newton, converged, imbalance, again):
    """``(state, solves, left)``: the converged ``state`` of a time step, or that of one Newton solve more, the solves taken
    and the imbalance of that state.

    The stop bounds each row of the residual. The balance of the whole fluid adds the rows up, so it can stay open by more
    than ``BALANCE``: then, if ``again``, ``newton(state)`` is taken once more, and kept if it is ``converged`` too and closes
    the balance better. ``imbalance()`` is that of the state whose residual was formed last."""
    left = imbalance()
    if left <= BALANCE or not again:
        return state, 0, left
    closer = left
    try:
        further = newton(state)
        closer = imbalance()
        better = closer < left and converged(further)
    except (ValueError, RuntimeError, MemoryError):                 # the state at hand has converged
        better = False
    return (further, 1, closer) if better else (state, 1, left)


class Settled:
    """Whether a steady flow, or a time step, whose normalized residual meets the tolerance also has a converged velocity.

    Where the pressure's terms are far larger than the others, as when a flow is pushed through a long thin channel, the
    normalized residual meets 1e-10 before convection is balanced: the Stokes velocity passed, off by up to 5e-4 of the
    largest speed. What the state leaves of the equations, solved with the last factors, estimates the velocity's error.
    Call it with each state that meets the tolerance; False asks for another Newton step. Before Newton converges
    quadratically it may shrink the estimate slowly, or raise it for a step or two, so a slow step alone does not mean
    rounding: the estimate must also be no larger than what roundings of the usual size do to the velocity.

    ``problem``: has ``error()``, ``rounding()`` (the errors of such roundings) and ``at_rest``,
    ``solver``, the flow's name in a refusal, and ``earlier_speed``, the largest speed a time step starts from (else 0)."""

    def __init__(self, problem):
        self.problem = problem
        self.judged = None
        self.least, self.idle, self.relative = np.inf, 0, 0.0

    def __call__(self, velocity):
        """Raises ValueError when rounding leaves the velocity uncertain."""
        estimate = self.problem.error()
        if estimate is None:                                        # no factors to estimate it with
            return True
        speed = max(float(np.max(np.abs(velocity), initial=0.0)), self.problem.earlier_speed)
        error = float(np.max(np.abs(estimate[0]), initial=0.0))
        if estimate is not self.judged:                             # else the same state again, before the step it asked for
            relative = error/speed if speed > 0 else np.inf
            halved = relative <= 0.5*self.least
            self.idle = 0 if relative < self.least else self.idle + 1
            self.judged, self.relative, self.least = estimate, relative, min(self.least, relative)
            if error <= VELOCITY*speed or self.problem.at_rest:     # at rest: the speed itself is only rounding
                self.relative = 0.0
            elif not halved and (relative <= _ROUNDING or self.idle >= _PATIENCE):
                rounding = max((float(np.max(np.abs(du), initial=0.0)) for du, _dp in self.problem.rounding()), default=0.0)
                if error <= rounding:
                    if relative > _ROUNDING:
                        raise ValueError(refusal("velocity", self.problem.solver))
                    return True
        return self.relative == 0.0

    @property
    def usable(self):
        """Whether the state judged last will do where no further step can be taken."""
        return self.relative <= _ROUNDING

    @property
    def shortfall(self):
        """Why it will not, for an error message."""
        return (f"the normalized residual is met but the velocity is not converged, uncertain by {self.relative:.1e} of the "
                f"largest speed (above {_ROUNDING:g})")
