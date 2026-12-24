# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Newton's method for the nonlinear 2D heat solves (package-private).

One loop and one convergence judgment for every nonlinear heat term: surface radiation
(``galerkin._radiation``) and a temperature-dependent thermal conductivity. The caller gives the
full residual, its tangent, the residual scale, the linear correction solve and which trial
temperatures are admissible; failures raise ``HeatNewtonError`` (or a subclass the caller names),
which has the form of galerkin.temperature_joule_heating.JouleConvergenceError. Internal,
consistent SI units.
"""
import numpy as np

from ._public import refuse_text
from .core.checks import readonly_copy

__all__ = ["MAX_HALVINGS", "MAX_ITERATIONS", "STAGNATION_ACCEPT", "HeatNewtonError", "MaterialStateError", "newton"]

#: A residual this small that has stopped halving is at its rounding floor: a conductance k
#: times the spacing eps*T of the temperatures themselves, which can exceed 1e-10 of the
#: scale near equilibrium. The solvers' own normalized free-residual and heat-balance checks
#: (1e-10) decide afterwards.
STAGNATION_ACCEPT = 1e-8
MAX_ITERATIONS = 50
MAX_HALVINGS = 30
#: the second try, for a conductivity that changes steeply with the temperature: the solves after which no
#: stage starts (the last one may take MAX_ITERATIONS more: 200 in all), those of one stage, and the smallest advance
SECOND_SOLVES, STAGE_SOLVES, SMALLEST_ADVANCE = 150, 20, 1e-3
TOO_STEEP = "the conductivity changes too steeply with the temperature for these elements"


class HeatNewtonError(RuntimeError):
    """No successful result of a nonlinear heat solve; the Newton residuals and the failed state are retained.

    The form of galerkin.temperature_joule_heating.JouleConvergenceError: ``reason`` is the
    message, ``history`` the normalized free residuals of the completed iterates in order
    (the first is that of the initial field, each divided by its own iterate's scale) and
    ``last_temperature`` a read-only copy of the failed iterate's nodal temperature in K
    (the keyword ``temperature``).
    """

    def __init__(self, reason, history, *, temperature):
        refuse_text("temperature", temperature)
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(float(r) for r in history)
        self.last_temperature = readonly_copy(np.asarray(temperature, dtype=float))


class MaterialStateError(ValueError):
    """A material law refused an iterate (a temperature outside its range, a value that is not finite and
    positive, a derivative of the wrong shape). Raised by the caller's residual or tangent; ``newton``
    turns it into its ``error`` with the history so far and the iterate, the original as the cause."""


def newton(offsets, increment, fixed, free, residual_of, solve_increment, scale_of, *, tangent_of, admissible,
           subject, inadmissible, error=HeatNewtonError, max_iterations=MAX_ITERATIONS, softened=None):
    """``_first_try``; where it fails and ``softened`` is given (a conductivity law's context manager), ``_second_try``
    from the same start. A solve that the first try finishes is returned as it is."""
    arguments = (fixed, free, residual_of, solve_increment, scale_of)
    options = dict(tangent_of=tangent_of, admissible=admissible, subject=subject, inadmissible=inadmissible, error=error)
    start = increment.copy()
    try:
        return _first_try(offsets, increment, *arguments, **options, max_iterations=max_iterations)
    except HeatNewtonError as first:
        if softened is None or not admissible(start+offsets):
            raise
        found = _second_try(offsets, start, arguments, options, softened, max_iterations)
        if found is None:
            raise
        if isinstance(found, HeatNewtonError):
            if first.reason == inadmissible:         # the range is not the cause: say what is
                raise found from None
            raise error(f"{first.reason}; {TOO_STEEP}", first.history, temperature=first.last_temperature) from first.__cause__
        return found


def _second_try(offsets, increment, arguments, options, softened, max_iterations):
    """The solution by way of milder conductivities, or None.

    A conductivity that changes steeply with the temperature sends Newton's step past the law's range or to and fro across
    the change. ``softened(power)`` makes the law k(T)^power k_0^(1 - power), k_0 a constant of each region: at 0 the solve
    is linear, and each stage starts from the solution of the one before. The advance grows after a stage
    that converges and halves after one that does not. The last stage is the law itself with ``_first_try``'s acceptance."""
    power, advance, solves, failure = 0.0, 0.25, 0, None
    state = None
    while solves < SECOND_SOLVES:
        target = 0.0 if state is None else min(1.0, power+advance)
        try:
            with softened(target):
                found, history = _first_try(offsets, (increment if state is None else state).copy(), *arguments, **options,
                                            max_iterations=max_iterations if target == 1.0 else min(STAGE_SOLVES, max_iterations))
        except HeatNewtonError as exc:
            solves, failure = solves+max(len(exc.history), 1), exc
            advance /= 2
            if state is None or advance < SMALLEST_ADVANCE:
                break
            continue
        solves += len(history)
        if target == 1.0:
            return found, history
        state, power = found, target
        advance *= 1.5
    return _not_the_range(failure, options) if state is not None else None


def _not_the_range(failure, options):
    """The failure of the last stage, unless its temperatures are at the end of the law's range."""
    around = failure.last_temperature
    span = float(np.ptp(around))
    if options["admissible"](around-0.02*span) and options["admissible"](around+0.02*span):
        return options["error"](f"{options['subject']} did not converge: {TOO_STEEP}; last normalized free residual "
                                f"{failure.history[-1]:.3e}",
                                failure.history, temperature=around)
    return None


def _first_try(offsets, increment, fixed, free, residual_of, solve_increment, scale_of, *, tangent_of, admissible,
               subject, inadmissible, error, max_iterations):
    """Newton's method for an increment u with absolute temperature u + offsets.

    ``residual_of(u)`` is the full (N,) residual; ``tangent_of(T)`` the derivative of its nonlinear
    part at the absolute temperature T; ``solve_increment(tangent, r)`` returns the correction d with
    (A + tangent) d = -r on the free nodes and d = 0 on ``fixed``; ``scale_of(u)`` the (positive)
    residual scale. A step whose trial temperature is not ``admissible(T)`` is halved (at most
    ``MAX_HALVINGS`` times; then ``inadmissible`` is the error's message). ``subject`` names the
    solve in the messages. Returns (u, history): the largest free residual of every iterate divided
    by the scale of the converged one (one common scale, so the history shows the order of
    convergence), or raises ``error`` with the residuals normalized at each iterate.
    """
    history, raw = [], []
    for iteration in range(max_iterations+1):
        absolute = increment+offsets
        try:
            residual = residual_of(increment)
            scale = scale_of(increment)
        except MaterialStateError as exc:
            raise error(f"{subject}: {exc}", history, temperature=absolute) from exc
        norm = float(np.max(np.abs(residual[free])))/scale if len(free) else 0.0
        if not np.isfinite(norm):
            raise error(f"nonfinite residual in the {subject}", [*history, np.inf], temperature=absolute)
        history.append(norm)
        raw.append(norm*scale)
        # Iterate to the rounding floor: an exact zero, or a residual below the solvers'
        # acceptance that no longer halves (the balance checks that follow are tighter
        # than the free residual scale, which includes |A||u|).
        if norm == 0.0 or (len(history) > 1 and norm <= STAGNATION_ACCEPT and norm > history[-2]/2):
            return increment, [r/scale for r in raw]
        if iteration == max_iterations:
            break
        try:
            tangent = tangent_of(absolute)
        except MaterialStateError as exc:
            raise error(f"{subject}: {exc}", history, temperature=absolute) from exc
        correction = solve_increment(tangent, residual)
        if not np.all(np.isfinite(correction)):
            raise error(f"nonfinite Newton correction in the {subject}", history, temperature=absolute)
        step = 1.0
        for _ in range(MAX_HALVINGS):
            if admissible(absolute+step*correction):
                break
            step /= 2
        else:
            raise error(inadmissible, history, temperature=absolute)
        increment = increment+step*correction
    raise error(f"{subject} did not converge in {max_iterations} iterations; last normalized free residual "
                f"{history[-1]:.3e}", history, temperature=absolute)
