# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-step check of the transient fluid–structure runs (2D documents through ``simcase``, and 3D through
``galerkin.fsi3d_transient.check_time_step_3d``): W-FSI-TIME-STEP and its companions.

A run is solved once more on its time list with every other instant dropped (twice the step). When the number of
steps N is odd, the last instant is dropped too (both engines take a uniform step only), and the fine run's peak is
read up to the same instant. The compared quantity is the largest displacement magnitude of the solid's interface
nodes over all instants of the run, w. d = |w(fine) - w(coarse)| / |w(fine)|; d > TIME_STEP_CHANGE warns.

The result at the step is then off by at least this order, unless the structure rings faster than the steps: the
comparison cannot see what neither step resolves. So two things are said besides d:

- an inflow that starts suddenly (at the first instant it differs from the fluid's initial velocity, at rest, by
  more than SUDDEN_START of its peak) cannot be checked by comparing steps: ``W-FSI-TIME-STEP-UNCHECKED``;
- when the solid's first natural period without fluid, T0, has fewer than RING_STEPS steps, one information line
  (``I-FSI-TIME-STEP-RINGING``); the fluid's added mass only makes the real period longer.

The check reads only the largest deflection: not forces and not late times. The coarse run keeps no arrays.
"""
import math
import warnings
from dataclasses import dataclass, field

import numpy as np

#: d above which the run warns (chosen on a stored survey of 214 runs: no settled run within 1 % above it)
TIME_STEP_CHANGE = 0.04
#: the estimated change the recommended step aims at; first order assumed
TIME_STEP_TARGET = 0.015
#: fewer steps than this in the solid's first period without fluid: ringing the comparison cannot see
RING_STEPS = 4
#: an inflow whose first value differs from the fluid's initial velocity by more than this share of its peak
SUDDEN_START = 0.05
#: the fewest instants (N + 1) the check takes: fewer than 4 steps leave too little to halve
FEWEST_STEPS = 4
#: the coarse run grew when its w is more than this many times the fine run's
GROWTH = 2.0


def coarse_times(time):
    """``(coarse time list, last fine index compared)`` of a uniform time list, or ``(None, None)`` when it has fewer
    than FEWEST_STEPS steps. The coarse list keeps every other instant from the first; for an odd number of steps the
    last instant is dropped."""
    t = np.asarray(time, dtype=float)
    n = len(t) - 1
    if n < FEWEST_STEPS:
        return None, None
    end = n if n % 2 == 0 else n - 1
    return t[:end + 1:2].copy(), end


def peak(displacement, nodes, upto):
    """The largest displacement magnitude of ``nodes`` over the instants 0 … ``upto`` of a (S+1, N, d) history."""
    u = np.asarray(displacement)[:upto + 1][:, np.asarray(nodes, dtype=int)]
    return float(np.max(np.sqrt(np.sum(u * u, axis=-1)))) if u.size else 0.0


def recommended_step(step, change):
    """``(recommended step, parts per step)``: the step split into 2^k, k = max(1, ceil(log2(change / target)))."""
    k = max(1, math.ceil(math.log2(change / TIME_STEP_TARGET)))
    return step / 2 ** k, 2 ** k


def sudden_start(first, peak_value, initial=0.0):
    """True when the inflow's first value differs from the fluid's initial velocity by more than SUDDEN_START of the
    inflow's peak (magnitudes, m/s)."""
    return peak_value > 0 and abs(first - initial) > SUDDEN_START * peak_value


def rise_times(times, values):
    """The 10 → 90 % time of every rise of a piecewise-linear table of magnitudes: from a local minimum of the
    breakpoint values to the next local maximum, with an amplitude of at least 10 % of the table's peak."""
    t, v = np.asarray(times, float), np.asarray(values, float)
    if len(t) < 2:
        return []
    top = float(np.max(np.abs(v)))
    out, i = [], 0
    while i < len(v) - 1:
        while i < len(v) - 1 and v[i + 1] <= v[i]:
            i += 1
        lo = i
        while i < len(v) - 1 and v[i + 1] >= v[i]:
            i += 1
        hi = i
        amp = v[hi] - v[lo]
        if hi > lo and top > 0 and amp >= 0.1 * top:
            seg_t, seg_v = t[lo:hi + 1], v[lo:hi + 1]
            a = float(np.interp(v[lo] + 0.1 * amp, seg_v, seg_t))
            b = float(np.interp(v[lo] + 0.9 * amp, seg_v, seg_t))
            out.append(b - a)
        if hi == lo:
            i += 1
    return out


@dataclass
class TimeStepCheck:
    """What the check found. ``status``: "silent", "warn", "failed" (the coarse run failed or grew), "sudden",
    "too few steps" or "no motion"; ``codes`` the (code, text) it reports."""
    status: str
    step: float
    change: float = None
    fine_peak: float = None
    coarse_peak: float = None
    recommended: float = None
    parts: int = None
    first_period: float = None
    reason: str = ""
    codes: list = field(default_factory=list)


def _texts(check, why=""):
    t0 = check.first_period
    ringing = (t0 is not None and t0 / check.step < RING_STEPS)
    out = []
    if check.status == "warn":
        out.append(("W-FSI-TIME-STEP",
                    f"the largest interface displacement changes by {check.change:.1%} when the time step is doubled; "
                    "the result at this step is off by at least this order, unless the structure rings faster than "
                    f"the steps. Use about {check.recommended:.3g} s (split every step into {check.parts}). If a run at "
                    "that step reports W-FSI-ENERGY or fails, go back to the smallest step that did not; if that run "
                    "still reports this warning, no time step may get within 5 % for this case: give the inflow a "
                    "slower, smooth rise or refine the interface mesh. This checks only the largest deflection, not "
                    f"forces or late times{why}"))
    elif check.status == "sudden":
        out.append(("W-FSI-TIME-STEP-UNCHECKED",
                    "an inflow that starts suddenly cannot be checked by comparing time steps; give it a rise (the "
                    "inflow at the first instant differs from the fluid at rest by more than "
                    f"{SUDDEN_START:.0%} of its peak)"))
    elif check.status == "failed":
        out.append(("W-FSI-TIME-STEP-UNCHECKED",
                    f"the time step could not be checked: the same case at twice the step {check.reason}. The result "
                    "at this step is not confirmed"))
    elif check.status == "too few steps":
        out.append(("I-FSI-TIME-STEP-NOT-CHECKED",
                    f"the time step was not checked: fewer than {FEWEST_STEPS} steps are too few to halve"))
    if ringing and check.status in ("silent", "warn"):
        n = t0 / check.step
        out.append(("I-FSI-TIME-STEP-RINGING",
                    f"the structure's first period without fluid, {t0:.3g} s, has only {n:.2g} steps, so ringing is not "
                    "visible to this comparison; no problem if the rise is much slower than that period"))
    return out


def check_time_step(solve, kwargs, fine_peak_of, coarse_peak_of, *, first_period=None, inflow_first=None,
                    inflow_peak=None, why=""):
    """Run the check. ``solve(**kwargs)`` is the engine; ``kwargs["time"]`` the fine run's time list;
    ``fine_peak_of(upto)`` the fine run's w up to instant ``upto``; ``coarse_peak_of(result)`` the coarse run's w.
    ``first_period``: the solid's first period without fluid (s) or None; ``inflow_first`` and ``inflow_peak``: the
    inflow's magnitude at the first instant and its peak (m/s), or None. The coarse run's warnings are dropped, and
    nothing of it is kept but its w."""
    time = np.asarray(kwargs["time"], dtype=float)
    step = float(time[1] - time[0])
    if inflow_first is not None and inflow_peak is not None and sudden_start(inflow_first, inflow_peak):
        check = TimeStepCheck("sudden", step, first_period=first_period)
        check.codes = _texts(check)
        return check
    coarse, end = coarse_times(time)
    if coarse is None:
        check = TimeStepCheck("too few steps", step, first_period=first_period)
        check.codes = _texts(check)
        return check
    fine = fine_peak_of(end)
    if not fine > 0:
        return TimeStepCheck("no motion", step, fine_peak=fine, first_period=first_period)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = solve(**{**kwargs, "time": coarse})
            other = coarse_peak_of(result)
            del result
    except Exception as exc:                               # noqa: BLE001 — any failure of the coarse run is reported
        check = TimeStepCheck("failed", step, fine_peak=fine, first_period=first_period,
                              reason=f"failed ({type(exc).__name__}: {str(exc)[:160]})")
        check.codes = _texts(check)
        return check
    if not np.isfinite(other) or other > GROWTH * fine:
        check = TimeStepCheck("failed", step, fine_peak=fine, coarse_peak=other, first_period=first_period,
                              reason=f"grew (its largest interface displacement is {other / fine:.3g} times this run's)")
        check.codes = _texts(check)
        return check
    change = abs(fine - other) / fine
    check = TimeStepCheck("silent", step, change=change, fine_peak=fine, coarse_peak=other, first_period=first_period)
    if change > TIME_STEP_CHANGE:
        check.status = "warn"
        check.recommended, check.parts = recommended_step(step, change)
    check.codes = _texts(check, why)
    return check
