# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time error of a stored history, estimated from the differences of neighbouring steps, and ``W-TIME-STEP``.

No quantity is named here: any history whose steps are backward Euler, or BDF2 after one backward-Euler step, can be given.
A backward-Euler history y follows y' = f(y) + (h/2) y'' to first order in the step h. Where the drive does not change, y'' obeys
the same linear equation as the error, so the error at a time is y'' there times half the sum of h^2 up to it. BDF2 has (h^2/3) y'''
in place of (h/2) y''. The derivatives come from the history: y'' is the change of the rate between two neighbouring steps.
"""
from __future__ import annotations

import numpy as np

CODE = "W-TIME-STEP"
#: the largest estimate over the history's span above which it is reported: half of the 5 % that must not pass unseen
ERROR_LIMIT = 0.025
#: the largest error of one backward-Euler step of a decay, over the step's change: (1/(1+z) - exp(-z))/(1 - 1/(1+z)), at z = 1.2
ONE_STEP = 0.28
SCHEMES = ("backward_euler", "bdf2")


def isolated_bends(time, bends, gap=3):
    """The ``bends`` strictly inside the run that lie at least ``gap`` of its longest steps from every other bend inside it."""
    t = np.asarray(time, dtype=float)
    if t.ndim != 1 or len(t) < 2:
        return []
    tol = 1e-9 * (t[-1] - t[0])
    inside = sorted({float(b) for b in bends if t[0] + tol < float(b) < t[-1] - tol})
    step = float(np.max(np.diff(t)))
    return [b for b in inside if all(abs(b - c) >= gap * step * (1 - 1e-9) for c in inside if c != b)]


def time_error(time, values, *, scheme="backward_euler", memory=None, exact=None, switches=(), bends=()):
    """The estimated (S, ...) error, computed minus true, of ``values`` (S, ...) at the ``time`` (S,) of every step.

    ``time`` holds every step taken, the start first (where it is 0). ``memory``, s: the slowest decay time of the solved system, if known; without it
    the estimate of a long driven history can be several times too large. ``exact`` marks the entries (of the shape of
    ``values[0]``) that are given and not solved. ``switches``: the times, each the end of a step, at which the drive jumps (backward
    Euler only); the sums start again there, and the error so far stays, or decays with ``memory``. ``bends``: the times at which
    the drive's slope changes, such as a time table's points (BDF2 only); at one that is isolated (``isolated_bends``) the
    differences of the rate that straddle it are held back, set to zero: there the bend of the drive, not the step, changes
    the rate. With a single step the size is an upper bound and its sign that of the lag."""
    if scheme not in SCHEMES:
        raise ValueError(f"scheme must be one of {SCHEMES}, not {scheme!r}")
    t, y = np.asarray(time, dtype=float), np.asarray(values, dtype=float)
    if bends and scheme != "bdf2":
        raise ValueError("bends are for bdf2")
    held = _held(t, isolated_bends(t, bends)) if bends else None
    if len(cuts := _cuts(t, switches)) > 2:
        if scheme != "backward_euler":
            raise ValueError("switches are for backward_euler: BDF2 does not start again at them")
        return _pieces(t, y, cuts, memory, exact)
    if t.ndim == 1 and len(t) > 1 and 0 < t[-1] - t[0] < np.inf:
        # the estimate has no time in it: in a unit near the length of the run no square or cube of a step overflows, and
        # with a power of two the numbers keep every bit
        unit = np.ldexp(1.0, int(np.frexp(t[-1] - t[0])[1]) - 1)
        t, memory = t / unit, None if memory is None else float(memory) / unit
    h = np.diff(t)
    if t.ndim != 1 or len(y) != len(t) or len(t) < 2 or not np.all(h > 0):
        raise ValueError("time must be increasing, with one row of values for each time")
    flat = y.reshape(len(t), -1)
    if len(h) == 1:
        error = np.stack([np.zeros(flat.shape[1]), -ONE_STEP * (flat[1] - flat[0])])
    else:
        rate = np.diff(flat, axis=0) / h[:, None]
        second = _derivative(rate, 0.5 * (h[1:] + h[:-1]))
        if held is not None:
            second = np.where(held[1:len(second) + 1, None], 0.0, second)
        longest = np.maximum.accumulate(h)

        def summed(power, factor):
            """The sum of h^power up to each step, over no more than ``memory``."""
            total = np.cumsum(h ** power)
            return total if memory is None else np.minimum(total, factor * float(memory) * longest ** (power - 1))
        if scheme == "backward_euler":
            error = 0.5 * summed(2, 2.0)[:, None] * second
        else:
            # BDF2 carries the first step's error on as 1, 4/3, 13/9, ... of it, towards 3/2
            carried = 1.5 * (1.0 - 3.0 ** -np.arange(1.0, len(h) + 1))
            error = (0.5 * h[0] ** 2 * carried)[:, None] * second
            if len(h) > 2:
                third = _derivative(np.diff(second[:-1], axis=0) / h[1:-1, None], None, last=2)
                if held is not None:
                    n = len(h)
                    straddle = np.array([held[min(j + 1, n)] or held[min(j + 2, n)] for j in range(len(third))])
                    third = np.where(straddle[:, None], 0.0, third)
                error += summed(3, 3.0)[:, None] / 3.0 * third
        if len(h) > 2:
            # no decay or forced response errs by more than a quarter of the step times the rates' range, rest included
            bound = 0.25 * longest[:, None] * (np.maximum(rate.max(axis=0), 0.0) - np.minimum(rate.min(axis=0), 0.0))
            error = np.clip(error, -bound, bound)
        error = np.concatenate([np.zeros((1, flat.shape[1])), error])
    error = error.reshape(y.shape)
    if exact is not None:
        error[:, np.asarray(exact, dtype=bool)] = 0.0
    return error


def _held(t, bends):
    """(S,) bool: the rate bends at these times because of the drive: the two ends of the step that holds a bend, or the
    times on either side of a bend that falls on a time."""
    n = len(t) - 1
    held = np.zeros(n + 1, dtype=bool)
    tol = 1e-9 * (t[-1] - t[0])
    for b in bends:
        i = int(np.searchsorted(t, b - tol))
        held[max(i - 1, 0):min(i + 1, n) + 1] = True
    return held


def _cuts(t, switches):
    """The indices of the start, of each switch within the run and of the end."""
    inside = [float(s) for s in switches if t[0] < s < t[-1]]
    cuts = [int(np.argmin(np.abs(t - s))) for s in inside]
    if any(abs(t[i] - s) > 1e-9 * (t[-1] - t[0]) for i, s in zip(cuts, inside)):
        raise ValueError("every switch must be one of the times")
    return sorted({0, len(t) - 1, *cuts})


def _pieces(t, y, cuts, memory, exact):
    """The estimate between the ``cuts``, each piece from its own steps, plus what is left of the error at its start."""
    error = np.zeros_like(y)
    for a, b in zip(cuts, cuts[1:]):
        left = np.ones(b - a) if memory is None else np.exp(-(t[a + 1:b + 1] - t[a]) / float(memory))
        error[a + 1:b + 1] = (time_error(t[a:b + 1], y[a:b + 1], memory=memory, exact=exact)[1:]
                              + left.reshape((-1,) + (1,) * (y.ndim - 1)) * error[a])
    return error


def _derivative(rate, spacing, last=1):
    """The rates' change over ``spacing`` (their own values where it is None), the last one repeated for the ``last`` times."""
    change = rate if spacing is None else np.diff(rate, axis=0) / spacing[:, None]
    return np.concatenate([change, np.repeat(change[-1:], last, axis=0)])


def time_step_note(time, values, *, span, path="study.time", what="value", unit="", scheme="backward_euler", memory=None,
                   exact=None, limit=ERROR_LIMIT, changing=False, switches=(), bends=()):
    """The ``Diagnostic`` for a history whose largest estimate exceeds ``limit`` times ``span``, or None. ``changing``: what
    drives the history changes during it, so that the message says that the estimate is
    usually too large. A ``bdf2`` history is one of equal steps, and is told no other."""
    from physmat.units import Diagnostic
    error = np.abs(time_error(time, values, scheme=scheme, memory=memory, exact=exact, switches=switches,
                              bends=bends)).reshape(len(time), -1)
    k = int(np.argmax(error.max(axis=1)))
    worst = float(error[k].max())
    if not worst > limit * span:
        return None
    step = float(time[k] - time[k - 1])
    large = ("The estimate is usually too large where what drives the run changes. " if changing else
             "The estimate is usually too large for a single step. "
             if 1 in np.diff(_cuts(np.asarray(time, dtype=float), switches)) else "")
    order = 1 if scheme == "backward_euler" or k <= 3 else 2       # BDF2's first step is backward Euler, and leads its next few
    start = "" if scheme == "backward_euler" else (" at that time; after a sudden start the first steps are the least accurate ones, "
                                                   "however short")
    advised = step * (0.4 * limit * span / worst) ** (1 / order)
    last = ("Only the steps up to that time have to be so short: let them grow where the change slows down, and shorten them again after a switch."
            if scheme == "backward_euler" else "This kind takes equal steps only, so the whole run needs them.")
    return Diagnostic(CODE, path, (
        f"the time steps are too long: at t = {float(time[k]):.6g} s the {what} is off by about {worst:.3g}{' ' + unit if unit else ''}, "
        f"{100 * worst / span:.3g} % of its range (estimated from the change of the rate between neighbouring steps); the step there is {step:.3g} s. "
        f"{large}Use steps of {advised:.2g} s, which brings the error to about {40 * limit:.2g} %{start}. {last} "
        "To check, run again with steps half as long and compare"))
