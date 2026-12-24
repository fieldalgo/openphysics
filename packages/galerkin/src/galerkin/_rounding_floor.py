# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A normalized residual whose scale never falls below the rows' own rounding, for Newton solvers whose
unknowns sit at an absolute level (temperatures in kelvin).

A group of rows (a part's momentum rows, its continuity rows, the free temperature rows) is measured as
max|r| / max(scale), the scale being the size of the row's terms around the solution (for the heat rows
|A| |T - anchor| + |b - H anchor|). Near rest or near equilibrium that scale is itself rounding-sized: a
difference of 1e-4 K between walls at 300 K is compared with the rounding eps 300 K of the rows. Here the scale
is at least FACTOR eps / tolerance times ``absolute``, the size of the same terms at the absolute level
(|A| |x| + |b|), so rounding alone reads at most tolerance / FACTOR: the rows' own rounding, with no new number
for the user.

Package-private: the 2D and 3D buoyant flow engines import it so that neither reads the other's private names.
"""
import numpy as np

#: rounding of a row is a few eps |A| |x|; the floor puts it FACTOR times below the tolerance
FACTOR = 100.0
#: a residual below AT_ROUNDING eps max(absolute) is rounding: a stalled Newton there is reported as such
AT_ROUNDING = 1e3
#: a floor above WARN_EXCESS times the rows' own scale is warned: the difference is then resolved to about
#: eps T0 / dT, with or without convection, once the floor accepts only a stalled iteration (rounding_stop;
#: measured at 300 K and Ra 1e5-1e6: the velocity 2e-7 to 5e-7 off at 1e-7 K, 2e-6 to 6e-6 at 1e-8 K, 2e-5 to 6e-5
#: at 1e-9 K; while the floor could end a falling iteration, 2e-6 to 1e-4, 1e-3 to 5e-3 and 5 to 6 %)
WARN_EXCESS = 1e6


def floored_ratio(residual, scale, absolute, tolerance):
    """max|residual| / max(max scale, FACTOR eps max(absolute) / tolerance); 0.0 for an empty group."""
    residual = np.asarray(residual)
    if not residual.size:
        return 0.0
    floor = FACTOR * float(np.finfo(float).eps) / float(tolerance) * float(np.max(absolute))
    return float(np.max(np.abs(residual))) / max(float(np.max(scale)), floor, float(np.finfo(float).tiny))


def at_rounding(residual, absolute, factor=AT_ROUNDING):
    """Whether max|residual| is within ``factor`` eps of the terms' absolute size (True for an empty group)."""
    residual = np.asarray(residual)
    if not residual.size:
        return True
    return float(np.max(np.abs(residual))) <= factor * float(np.finfo(float).eps) * float(np.max(absolute))


def floor_excess(scale, absolute, tolerance):
    """The floor over the rows' own largest scale (0.0 for an empty group): above 1 the floor sets the scale."""
    scale = np.asarray(scale)
    if not scale.size:
        return 0.0
    floor = FACTOR * float(np.finfo(float).eps) / float(tolerance) * float(np.max(absolute))
    return floor / max(float(np.max(scale)), float(np.finfo(float).tiny))


def resolution(level, scale):
    """eps level / scale: the relative resolution of a difference of size ``scale`` among values near ``level``
    (inf for a zero scale)."""
    scale = abs(float(scale))
    return float(np.finfo(float).eps) * abs(float(level)) / scale if scale > 0 else float("inf")


#: a Newton iteration whose own-scale residual falls by less than this factor per iteration has stalled
STALL_RATIO = 0.5
#: a rounding stop needs every group still above the tolerance in its own scale within STOP_NOISE eps of its
#: terms' absolute size (rounding_multiple). The floored norm alone admits FACTOR eps, far above the rows' rounding,
#: and a slow Newton phase there is not rounding. Measured on an air square at 300 K (Ra 3e4-2e5, 1e-4 to 1e-12 K,
#: Newton run on past every stop): the stalled residual is 0.1-0.25 eps of the terms in the momentum and heat rows,
#: while the floored norm let a slow phase stop at 14 to 95 eps, the velocity then 0.13 to 1.4 off (against 1e-4 to
#: 1e-3 at rounding). With heat entering through a wall flux (water and oil, Ra 1e5, 1e-10 K) the stalled residual
#: is 0.17-0.21 eps, and 4 eps let a slow phase stop at 3.9 eps, the velocity then 0.25 off (5e-4 run on), and at
#: 2.7 eps in a transient air square (Ra 1e5, 3e-12 K, dt 100 s: step 1 1.0 off, 5.4e-2 with 1 eps): one eps,
#: 4 times the largest stalled residual measured, separates them
STOP_NOISE = 1.0
#: a rounding stop above this many eps (twice the largest stalled residual measured) is reported as above rounding
STOP_REPORTED = 0.5
#: once converged at rounding the velocity is about eps T0 / dT off; a stop at a residual of x eps leaves it about
#: STOP_ERROR x eps T0 / dT off (measured: 6 to 9 x, for x from 0.4 to 95). Both measured on a side-heated air
#: square only: with heat entering through a wall flux or a volume source the error was 2 to 12 times larger, so the
#: warning says "at least about"
STOP_ERROR = 10.0
#: the outcomes of rounding_stop
STOP_CONVERGED, STOP_ROUNDING = "converged", "rounding"


def rounding_multiple(residual, absolute):
    """max|residual| / (eps max(absolute)): how many roundings of its terms a group's residual is (0.0 for an empty
    group, inf for a nonzero residual of terms that are all zero)."""
    residual = np.asarray(residual)
    if not residual.size:
        return 0.0
    r = float(np.max(np.abs(residual)))
    a = float(np.finfo(float).eps) * float(np.max(absolute))
    return r / a if a > 0 else (0.0 if r == 0 else float("inf"))


def rounding_stop(own_history, tolerance, floored, last=False):
    """Whether a Newton iteration stops: STOP_CONVERGED, STOP_ROUNDING or None (go on).

    ``own_history`` holds the normalized residuals in the rows' own scale (no floor), the current one last;
    ``floored`` whether the current residual is at the rounding of its terms (every group whose own-scale ratio is
    above the tolerance has a rounding_multiple of at most STOP_NOISE; or a solver's own rounding test); ``last``
    that no iteration is left. The floor accepts only a stalled iteration at rounding, never ends a falling one: an
    iteration converges when its own residual reaches the tolerance, and stops at rounding when it is at the
    rounding of its terms and has stalled (the own residual above STALL_RATIO times the previous one) or has no
    iteration left."""
    own = float(own_history[-1])
    if own <= tolerance:
        return STOP_CONVERGED
    stalled = last or (len(own_history) >= 2 and own > STALL_RATIO * float(own_history[-2]))
    return STOP_ROUNDING if stalled and floored else None


#: a Newton iteration whose own-scale residual falls by less than this factor per iteration has stalled
STALL_RATIO = 0.5
#: the outcomes of rounding_stop
STOP_CONVERGED, STOP_ROUNDING = "converged", "rounding"


def rounding_stop(own_history, tolerance, floored, last=False):
    """Whether a Newton iteration stops: STOP_CONVERGED, STOP_ROUNDING or None (go on).

    ``own_history`` holds the normalized residuals in the rows' own scale (no floor), the current one last;
    ``floored`` whether the current residual passes the floor's test (the floored norm at or below the tolerance,
    or a solver's own rounding test); ``last`` that no iteration is left. The floor accepts only a stalled
    iteration, never ends a falling one: an iteration converges when its own residual reaches the tolerance, and
    stops at rounding when it passes the floor's test and has stalled (the own residual above STALL_RATIO times the
    previous one) or has no iteration left."""
    own = float(own_history[-1])
    if own <= tolerance:
        return STOP_CONVERGED
    stalled = last or (len(own_history) >= 2 and own > STALL_RATIO * float(own_history[-2]))
    return STOP_ROUNDING if stalled and floored else None
