# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-step check of the phase-change kinds: a second solve with other steps, and ``W-TIME-STEP``.

A run with an even number of steps, whose joined pairs are within a factor of ``UNEVEN`` and whose prescribed lists
lose no value, is solved again with every pair of neighbouring steps joined (the study times of indices 0, 2, 4, ...);
the error of the run is then about d = |V_N - V_half|. Any other run (``split_reason``: a list that joined steps would
skip a value of, an odd number of steps, or uneven pairs) is solved again with every step split in two at its middle,
the middle holding the step's end value (what backward Euler reads for the whole step); the error is then about
d = 2 |V_N - V_2N|. Below the limit, fewer than ``MIN_COMPARED`` compared times with V_N between 5 % and 95 % of M
give no verdict instead of a pass.

V(t) is the volume that changed phase since the first time, melted or frozen, over the melting regions:
sum_i W_i |f_i(t) - f_i(t0)|, W the lumped nodal weights of the melting regions and f the liquid fraction. The scale
is M, the largest V over the run of both solves, and e = max over the common times of d(t) / M. The changed region's
depth in cells is estimated as D = (melting nodes whose liquid fraction crossed 0.5) / (the largest number of front
nodes at one stored time); below ``DEPTH_FLOOR`` there is no verdict. ``W-TIME-STEP`` warns when e > ``LIMIT``.
"""
from __future__ import annotations

import contextlib
import contextvars
import math

import numpy as np

CODE = "W-TIME-STEP"
NO_VERDICT = "I-TIME-STEP-NO-VERDICT"
CHECK_OFF = "I-TIME-STEP-CHECK-OFF"
#: e above which W-TIME-STEP is given
LIMIT = 0.02
#: D below which there is no verdict
DEPTH_FLOOR = 25
#: M below this share of the melting regions' volume gives no verdict
CHANGE_FLOOR = 0.01
#: two steps of a joined pair that differ by more than this factor are split instead (amendment 1, A1)
UNEVEN = 1.5
#: below the limit, fewer compared times than this with V_N between 5 % and 95 % of M give no verdict instead of a
#: pass (amendment 1, A2 as changed on review)
MIN_COMPARED = 3
SPLIT_REASONS = ("list", "odd", "uneven")
METHODS = ("joined", "split")
LIMITS = ("it reads the changed volume, not the largest temperature",
          "with joined steps it compares every second study time",
          "it measures the time error on this mesh; the mesh error is apart",
          "a prescribed list is held as the run holds it, so the error of a coarse list itself is not seen")


#: set while one of many runs is made (a sweep, fit, optimization or uncertainty point): the check is then skipped
#: unless the document asks for it with ``time_step_check: true``
_MANY_RUNS = contextvars.ContextVar("phase_time_check_many_runs", default=False)


@contextlib.contextmanager
def many_runs():
    """The runs inside are points of a sweep, fit, optimization or uncertainty study."""
    token = _MANY_RUNS.set(True)
    try:
        yield
    finally:
        _MANY_RUNS.reset(token)


def enabled(p) -> bool:
    """Whether the physics entry ``p`` (SI) asks for the check: ``time_step_check``, true by default for one run and
    false by default for one of many runs (``many_runs``)."""
    if "time_step_check" in p:
        return p["time_step_check"] is not False
    return not _MANY_RUNS.get()


def off_note(path, p=None):
    """``I-TIME-STEP-CHECK-OFF`` at ``<path>.time_step_check``."""
    from physmat.units import Diagnostic
    if p is not None and "time_step_check" not in p:
        words = ("the time-step check is skipped in one of many runs (a sweep, fit, optimization or uncertainty "
                 "point), as its second solve would add to every point; give time_step_check: true to run it")
    else:
        words = "time_step_check is false: the steps are not checked by a second solve with other steps"
    return Diagnostic(CHECK_OFF, f"{path}.time_step_check", words)


def cost_line(steps, second_steps, split, solve_seconds) -> str:
    """The log line said before the second solve starts: what it is and about how long it adds."""
    share = second_steps / steps if steps else 0.0
    how = "every step split in two" if split else "every two steps joined"
    return (f"time-step check: a second solve with {how} ({second_steps} steps) follows; it adds about "
            f"{share:.2g} x this run's solve time ({solve_seconds:.3g} s), so about {share * solve_seconds:.3g} s. "
            "Give time_step_check: false to skip it")


def has_changing_list(p, times) -> bool:
    """Whether joined steps would skip a given value: a prescribed per-time list of the SI entry ``p`` whose value at
    a skipped study time differs from its value at the end of the joined step that holds it. A list that only steps
    at the first time (the start, then one wall value) skips nothing and is solved with joined steps."""
    kept = joined_indices(len(times))
    for value in (p.get("prescribed_temperature") or {}).values():
        if not isinstance(value, list) or len(value) != len(times):
            continue
        v = [float(x) for x in value]
        for i in range(len(v)):
            if i in kept:
                continue
            end = int(kept[np.searchsorted(kept, i)])
            if v[i] != v[end]:
                return True
    return False


def split_reason(p, times):
    """Why the second solve splits every step, or None when it joins them: ``list`` (joined steps would skip a value
    of a prescribed list), ``odd`` (an odd number of steps leaves the last unjoined) or ``uneven`` (the two steps of a
    joined pair differ by more than ``UNEVEN``, so the joined step is almost the longer one)."""
    if has_changing_list(p, times):
        return "list"
    h = np.diff(np.asarray(times, dtype=float))
    if len(h) % 2:
        return "odd"
    first, second = h[0::2], h[1::2]
    if np.any(np.maximum(first, second) > UNEVEN * np.minimum(first, second)):
        return "uneven"
    return None


def joined_indices(count) -> np.ndarray:
    """The study-time indices of the joined solve: 0, 2, 4, ..., and the last when the number of steps is odd."""
    idx = list(range(0, count, 2))
    if idx[-1] != count - 1:
        idx.append(count - 1)
    return np.asarray(idx, dtype=int)


def split_times(times) -> np.ndarray:
    """The study times with the middle of every step added."""
    t = np.asarray(times, dtype=float)
    out = np.empty(2 * len(t) - 1)
    out[0::2] = t
    out[1::2] = 0.5 * (t[:-1] + t[1:])
    return out


def split_prescribed(prescribed, times) -> dict:
    """The engine's ``prescribed_temperature`` (node -> K or callback(time)) for the split solve: a callback is read at
    the end of the step that holds the time, so the middle of a step holds the step's end value."""
    t = np.asarray(times, dtype=float)
    ends = {float(v): float(v) for v in t}
    ends.update({float(0.5 * (a + b)): float(b) for a, b in zip(t[:-1], t[1:])})
    wrapped = {}
    out = {}
    for node, value in prescribed.items():
        if not callable(value):
            out[node] = value
            continue
        key = id(value)
        if key not in wrapped:
            def held(time, value=value):
                return value(ends.get(float(time), float(time)))
            wrapped[key] = held
        out[node] = wrapped[key]
    return out


def second_inputs(kw, times, split):
    """``(second keyword arguments, common indices of the run, common indices of the second solve)``."""
    t = np.asarray(times, dtype=float)
    second = dict(kw)
    if split:
        second["time"] = split_times(t)
        second["prescribed_temperature"] = split_prescribed(kw["prescribed_temperature"], t)
        return second, np.arange(len(t)), np.arange(0, 2 * len(t) - 1, 2)
    idx = joined_indices(len(t))
    second["time"] = t[idx]
    return second, idx, np.arange(len(idx))


def changed_volume(fraction, weights) -> np.ndarray:
    """V per time: sum_i W_i |f_i(t) - f_i(t0)|."""
    f = np.asarray(fraction, dtype=float)
    return np.abs(f - f[:1]) @ np.asarray(weights, dtype=float)


def edges_of(cells) -> np.ndarray:
    """The unique node pairs (E, 2) of triangles or tetrahedra."""
    c = np.asarray(cells, dtype=np.int64)
    k = c.shape[1]
    pairs = np.concatenate([c[:, [a, b]] for a in range(k) for b in range(a + 1, k)])
    pairs.sort(axis=1)
    return np.unique(pairs, axis=0)


def front_depth(fraction, melting, edges) -> float:
    """D = (melting nodes whose liquid fraction crossed 0.5 since the first time) / (the largest number, at one
    stored time, of front nodes: melting nodes on the far side of 0.5 from an edge neighbour, on the side that has
    changed). 0 when no node crossed."""
    f = np.asarray(fraction, dtype=float)
    melting = np.asarray(melting, dtype=bool)
    side = f >= 0.5
    changed = (side != side[:1]) & melting[None, :]
    crossed = int(np.any(changed, axis=0).sum())
    if not crossed:
        return 0.0
    e = np.asarray(edges, dtype=np.int64)
    e = e[melting[e[:, 0]] & melting[e[:, 1]]]
    largest = 0
    for k in range(len(f)):
        if not changed[k].any():
            continue
        differ = side[k, e[:, 0]] != side[k, e[:, 1]]
        on = np.zeros(f.shape[1], dtype=bool)
        on[e[differ, 0]] = True
        on[e[differ, 1]] = True
        largest = max(largest, int((on & changed[k]).sum()))
    return float(crossed) / max(largest, 1)


def advised_steps(steps, e, at, t0, t_end) -> int:
    """The uniform steps over the span the warning names: N (e / LIMIT)^2 when the time of the largest d/M is in the
    first quarter of the span (after a sudden change at the start it falls about as 1/sqrt(N) there), N e / LIMIT
    otherwise (about as 1/N)."""
    ratio = e / LIMIT
    early = (at - t0) <= 0.25 * (t_end - t0)
    return int(math.ceil(steps * (ratio * ratio if early else ratio)))


def cost(solved, unknowns) -> int:
    """Newton iterations x unknowns of a solve."""
    return int(np.sum(np.asarray(solved.iteration_count))) * int(unknowns)


def judge(*, times, first_fraction, second_fraction, common_first, common_second, weights, melting, edges, split,
          region_volume, first_cost, second_cost, seconds, unit, reason_split=None):
    """The summary's ``time_step_check`` and the diagnostics (``W-TIME-STEP`` or ``I-TIME-STEP-NO-VERDICT``)."""
    from physmat.units import Diagnostic
    t = np.asarray(times, dtype=float)
    steps = len(t) - 1
    v1 = changed_volume(first_fraction, weights)
    v2 = changed_volume(second_fraction, weights)
    a, b = v1[common_first], v2[common_second]
    d = (2.0 if split else 1.0) * np.abs(a - b)
    M = float(max(v1.max(initial=0.0), v2.max(initial=0.0)))
    depth = front_depth(first_fraction, melting, edges)
    tc = t[common_first]
    share = d / M if M > 0 else np.zeros_like(d)
    k = int(np.argmax(share)) if len(share) else 0
    e = float(share[k]) if len(share) else 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        relative = np.where(a > 0, d / np.where(a > 0, a, 1.0), np.nan)
    table = [{"time": float(tc[i]), "changed_volume": float(a[i]), "second_changed_volume": float(b[i]),
              "difference": float(d[i]), "over_largest": float(share[i]),
              "over_changed_now": (None if not math.isfinite(relative[i]) else float(relative[i]))}
             for i in range(len(tc))]
    reason = None
    if not np.any(v1 > 0) and not np.any(v2 > 0):
        reason = "nothing changed phase in either solve"
    elif not M >= CHANGE_FLOOR * region_volume:
        reason = (f"the largest changed {unit[0]}, {M:.3g} {unit[1]}, is below {CHANGE_FLOOR:.0%} of the melting regions' "
                  f"{unit[0]} ({region_volume:.3g} {unit[1]})")
    elif depth < DEPTH_FLOOR:
        reason = (f"the changed region is about {depth:.3g} cells deep (D < {DEPTH_FLOOR}), too few for the check to "
                  "see the step rather than the cells")
    method = "split" if split else "joined"
    out = {"method": method, "split_reason": reason_split if split else None, "steps": steps,
           "second_steps": int(len(second_fraction) - 1),
           "largest_changed_volume": M, "estimate": e, "estimate_time": float(tc[k]) if len(tc) else None,
           "depth_in_cells": float(depth), "limit": LIMIT,
           "verdict": None, "reason": reason, "advised_steps": None, "table": table,
           "cost": {"first": int(first_cost), "second": int(second_cost),
                    "ratio": float(second_cost) / first_cost if first_cost else None,
                    "measure": "Newton iterations x unknowns"},
           "seconds": float(seconds), "limits": list(LIMITS)}
    if reason is not None:
        if e > LIMIT:
            # what the check has seen, said even without a verdict (amendment 1, A7)
            reason += (f"; the two solves differ by an estimated {e:.3g} of the largest changed {unit[0]}, so do not "
                       "trust the steps")
        out["verdict"] = "none"
        out["reason"] = reason
        return out, [Diagnostic(NO_VERDICT, "study.time", f"no verdict on the time steps: {reason}")]
    if not e > LIMIT:
        # a small difference over too few compared times is no evidence of a pass (amendment 1, A2); a large one
        # is evidence of a warning however few they are
        seen = int(np.sum((a >= 0.05 * M) & (a <= 0.95 * M)))
        if seen < MIN_COMPARED:
            out["verdict"] = "none"
            out["reason"] = (f"{seen} of the {len(tc)} compared study times have a changed {unit[0]} between 5 % and "
                             f"95 % of its largest (fewer than {MIN_COMPARED}), and the estimate {e:.3g} is below the "
                             f"limit: too little of the change is compared to call it a pass; give more study times "
                             "while it melts or freezes")
            return out, [Diagnostic(NO_VERDICT, "study.time", f"no verdict on the time steps: {out['reason']}")]
        out["verdict"] = "pass"
        return out, []
    advised = advised_steps(steps, e, float(tc[k]), float(t[0]), float(t[-1]))
    out["verdict"] = "warning"
    out["advised_steps"] = advised
    why = {"list": ", a prescribed list held at each step's end value", "odd": ", as the number of steps is odd",
           "uneven": ", as neighbouring steps differ by more than 1.5 times"}.get(reason_split, "")
    how = f"every step split in two{why}" if split else "every two neighbouring steps joined"
    message = (f"the changed {unit[0]} (melted or frozen) of this run's {steps} steps is off by an estimated {e:.3g} of "
               f"its largest value ({M:.3g} {unit[1]}), at t = {float(tc[k]):.6g} s, judged against a second solve with "
               f"{how}. About {advised} uniform steps over the same span would bring it to about {LIMIT:.0%}. This "
               "estimates the time error alone, on this mesh; the mesh error is apart")
    return out, [Diagnostic(CODE, "study.time", message)]


def without_second(steps, reason="one step only: there is no other step to compare with"):
    """The no-verdict summary and note of a run checked without a second solve (one step, or a second solve that
    did not finish)."""
    from physmat.units import Diagnostic
    out = {"method": None, "steps": int(steps), "verdict": "none", "reason": reason, "estimate": None,
           "limit": LIMIT, "limits": list(LIMITS)}
    return out, [Diagnostic(NO_VERDICT, "study.time", f"no verdict on the time steps: {reason}")]


def check(*, solved, inputs, p, path, solve, failures, cells, weights, melting, unit, say=None, solve_seconds=0.0):
    """``(summary's time_step_check, diagnostics)`` of a run: ``solved`` and its keyword arguments ``inputs``, the SI
    physics entry ``p`` at ``path``, ``solve(**kw)`` the engine call, ``failures`` the exceptions that end the second
    solve without a verdict, ``cells`` the triangles or tetrahedra, ``weights`` the nodal weights within the melting
    regions, ``melting`` the melting regions' nodes and ``unit`` (``("volume", "m^3")`` or the 2D area's). ``say(line)``
    is called with the cost line before the second solve starts; ``solve_seconds`` is the first solve's time."""
    import time as _time
    import warnings as _warnings
    times = np.asarray(solved.time, dtype=float)
    if not enabled(p):
        return {"verdict": "off"}, [off_note(path, p)]
    if len(times) <= 2:
        return without_second(len(times) - 1)
    reason_split = split_reason(p, times)
    split = reason_split is not None
    second_kw, first_idx, second_idx = second_inputs(inputs, times, split)
    if say is not None:
        say(cost_line(len(times) - 1, len(second_kw["time"]) - 1, split, solve_seconds))
    t0 = _time.perf_counter()
    try:
        with _warnings.catch_warnings():
            _warnings.simplefilter("ignore")
            second = solve(**second_kw)
    except failures as exc:
        return without_second(len(times) - 1, f"the second solve with other steps did not finish ({exc})")
    unknowns = len(weights)
    return judge(times=times, first_fraction=solved.liquid_fraction, second_fraction=second.liquid_fraction,
                 common_first=first_idx, common_second=second_idx, weights=weights, melting=melting,
                 edges=edges_of(cells), split=split, region_volume=float(np.sum(weights)),
                 first_cost=cost(solved, unknowns), second_cost=cost(second, unknowns),
                 seconds=_time.perf_counter() - t0, unit=unit, reason_split=reason_split)
