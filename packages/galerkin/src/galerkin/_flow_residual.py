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

import numpy as np

from ._saddle_point import refusal

#: a steady flow is also asked for a velocity whose estimated error is below this part of its largest speed
VELOCITY = 1e-8
#: at the rounding of the system, where that is out of reach, for the bound of the direct solves
_ROUNDING = 1e-4


def normalized(parts, scales):
    """max over the parts of max |r| / max(max s, tiny); an empty part counts 0."""
    out = 0.0
    for residual, scale in zip(parts, scales):
        if len(residual):
            out = max(out, float(np.max(np.abs(residual))) / max(float(np.max(scale)), np.finfo(float).tiny))
    return out


class Settled:
    """Whether a steady flow whose normalized residual meets the tolerance also has a converged velocity.

    Where the pressure's terms are far larger than the others, as when a flow is pushed through a long thin channel, the
    normalized residual meets 1e-10 before convection is balanced: the Stokes velocity passed, off by up to 5e-4 of the
    largest speed. What the state leaves of the equations, solved with the last factors, estimates the velocity's error.
    Call it with each state that meets the tolerance; False asks for another Newton step. An estimate that such a step
    no longer halves is at the rounding of the system."""

    def __init__(self):
        self.previous = self.judged = None

    def __call__(self, estimate, velocity, at_rest=False, last=False):
        """``estimate``: the errors (velocity, pressure), or None when there are no factors to estimate them with.
        ``at_rest``: the last solve found the flow at rest, a speed that is only rounding. ``last``: no further step can be
        taken. Raises ValueError when rounding leaves the velocity uncertain."""
        if estimate is None:
            return True
        speed = float(np.max(np.abs(velocity), initial=0.0))
        error = float(np.max(np.abs(estimate[0]), initial=0.0))
        if error <= VELOCITY*speed or at_rest:
            return True
        relative = error/speed if speed > 0 else np.inf
        if estimate is self.judged and not last:                    # the same state again, before the step it asked for
            return False
        self.judged = estimate
        if not last and (self.previous is None or relative <= 0.5*self.previous):
            self.previous = relative
            return False
        if relative <= _ROUNDING:
            return True
        raise ValueError(refusal("velocity"))
