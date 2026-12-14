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
           subject, inadmissible, error=HeatNewtonError, max_iterations=MAX_ITERATIONS):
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
