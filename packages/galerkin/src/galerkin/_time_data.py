# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A probe of time-dependent data within a time step, shared by the transient engines.

A step of an implicit scheme sees its data only at its stage times, so a load that switches on and off between two
stage times can be missed or counted whole. The probe samples each time-dependent datum at the fixed irregular
pattern ``SAMPLE_PATTERN`` of the candidate step ``[t, t + h]`` and compares the pattern's own integral of it
(piecewise constant over the Voronoi cells of the samples in [0, 1]) with the scheme's quadrature of it (its stage
times and weights), in the max-norm over the datum's points. The difference is judged against
``DATA_TOLERANCE`` times the datum's own scale and ``h``, the scale kept per group of points (a region index per
point, given by the engine; one group by default):

- rate data (sources, fluxes, velocities, film coefficients): the largest ``|v|`` seen in the run so far;
- level data (temperatures, concentrations, ambients): the range of ``v`` seen in the run so far.

A fixed run is judged at its end, against the datum's scale over the whole run (nothing in a fixed run depends on
the verdict).

A datum the step does not resolve is cut for only if halving resolves it. The probe halves the step itself, down to
``LOCALIZATION_HALVINGS`` levels; the datum *localizes* when at some level ``k`` at most ``LOCALIZED_SHARE * 2**k``
of the sub-steps stay unresolved (a smooth curve, a jump or the edges of pulses). One that does not (noise, or more
than about 256 switches in the step) is not cut for: halving would only shrink the step. Its step is recorded and
warned when its unresolved part exceeds the datum's ``tolerance`` (the integral over a step that changes the
engine's state by its absolute tolerance), and the datum is taken as such for the next ``NOISE_RETEST_STEPS``
steps without the test, unless a step's difference in some group exceeds ``WINDOW_EXIT_RATIO`` times the window's
largest (a real change: the step is judged as outside a window). A change over a window larger than that many times
the noise's own range is counted, and named in one warning per datum. A datum whose
whole contribution over the step is at most ``ROUNDING_ULPS`` ulps of its tolerance is resolved. A datum that is
not finite at a time the probe reads raises ``ValueError``.

An engine makes one ``DataProbe`` per run, with ``{name: (kind, v)}`` of its data that depend on time (``v(t)``
returns the datum's values at its own points as an array), asks ``judge`` of every candidate step, cuts a step it
names (and reports the cut with ``cut``; ``CUT_WARNING_COUNT`` cuts of one datum within one output interval warn
at once), reports every accepted step with ``step_accepted``, records (``flag``) an adaptive step it accepted at
its step floor all the same, appends ``explain(t)`` to a step-floor error, and calls ``warn`` once at the end.
Data without time dependence, and data whose switching times are given as breakpoints, are not given to the probe.

Stated limit: an excursion shorter than the gap between two samples, up to ``ACROSS_EDGE_GAP`` (0.193 h, across a
step edge; ``INSIDE_GAP`` = 0.144 h inside a step), that falls between them can be missed.

This module knows nothing of an engine, a mesh or a dimension.
"""
import warnings

import numpy as np

__all__ = ["LoadResolutionWarning", "SAMPLE_PATTERN", "SAMPLE_WEIGHTS", "DATA_TOLERANCE", "RATE", "LEVEL",
           "INSIDE_GAP", "ACROSS_EDGE_GAP", "LOCALIZATION_HALVINGS", "LOCALIZED_SHARE", "ROUNDING_ULPS",
           "CUT_WARNING_COUNT", "NOISE_RETEST_STEPS", "WINDOW_EXIT_RATIO", "largest_empty_arc", "sampled_mean", "scheme_mean",
           "DataProbe"]

#: the sample points of a step, as shares of it: found by a deterministic search so that, for every period h/m with
#: m = 1..16, the largest phase arc holding no sample is 0.351 of the period (every half-period of a square wave of
#: period h/m holds a sample; for m = 4 and m = 8 exactly half the samples fall in its "on" half). A first pattern
#: with uniform-looking gaps put all 8 phases within 0.23-0.39 of the period at m = 8 and was discarded
SAMPLE_PATTERN = np.array([0.0965, 0.1404, 0.2842, 0.4281, 0.5719, 0.7158, 0.8596, 0.9035])
SAMPLE_PATTERN.setflags(write=False)
#: the pattern's own quadrature weights: the lengths of the Voronoi cells of the samples in [0, 1] (they sum to 1)
_EDGES = np.concatenate([[0.0], 0.5 * (SAMPLE_PATTERN[1:] + SAMPLE_PATTERN[:-1]), [1.0]])
SAMPLE_WEIGHTS = np.diff(_EDGES)
SAMPLE_WEIGHTS.setflags(write=False)
#: a step whose sampled and scheme integrals of a datum differ by more than this share of the datum's scale times
#: the step is cut (adaptive) or flagged (fixed)
DATA_TOLERANCE = 1e-2
RATE = "rate"
LEVEL = "level"
#: the largest gap between two samples inside a step, and across a step edge, as shares of the step
INSIDE_GAP = float(np.max(np.diff(SAMPLE_PATTERN)))
ACROSS_EDGE_GAP = float(1.0 - SAMPLE_PATTERN[-1] + SAMPLE_PATTERN[0])
#: the halvings of an unresolved step the probe tries before it calls a datum not resolvable by halving, and the
#: share of the sub-steps of a level that may stay unresolved for the datum to localize (2^10 / 4 = 256 of 1,024)
LOCALIZATION_HALVINGS = 10
LOCALIZED_SHARE = 0.25
#: a datum whose whole contribution over a step is at most this many ulps of its tolerance is resolved
ROUNDING_ULPS = 8
#: probe cuts of one datum within one output interval after which the probe warns that it switches often
CUT_WARNING_COUNT = 1000
#: steps for which a datum found not to localize is taken as such without the test
NOISE_RETEST_STEPS = 32
#: a datum taken as noise leaves its window when a step's difference in some group exceeds this many times the
#: largest of the window's; and a change over the window counts only above this many times the noise's own range
WINDOW_EXIT_RATIO = 100.0
_EPS = float(np.finfo(float).eps)


class LoadResolutionWarning(UserWarning):
    """Time-dependent data change within a step in a way the step's stage times do not resolve: a fixed step the
    probe flagged, an adaptive step cut down to its floor and accepted there, a datum that halving does not resolve
    (noise, or switching very often) or one cut for very often. The message names the datum."""


def largest_empty_arc(m, pattern=SAMPLE_PATTERN):
    """The largest arc of phase, as a share of the period ``h/m``, that holds no sample of ``pattern``."""
    phase = np.sort(np.mod(m * np.asarray(pattern, dtype=float), 1.0))
    gaps = np.diff(np.concatenate([phase, [phase[0] + 1.0]]))
    return float(gaps.max())


def sampled_mean(values):
    """The pattern's integral over a step divided by the step: ``values`` (8, ...) at the samples."""
    return np.tensordot(SAMPLE_WEIGHTS, np.asarray(values, dtype=float), axes=1)


def scheme_mean(values, weights):
    """The scheme's quadrature over a step divided by the step: ``values`` (k, ...) at its stage times and its
    ``weights`` (k,) as shares of the step."""
    return np.tensordot(np.asarray(weights, dtype=float), np.asarray(values, dtype=float), axes=1)


def _fmt(t):
    return f"{float(t):.6g}"


class DataProbe:
    """The probe of one run: ``data`` is ``{name: (kind, v)}`` with ``kind`` ``RATE`` or ``LEVEL`` and ``v(t)`` the
    datum's values (an array) at time ``t``. ``groups`` is ``{name: integer array}``, broadcast to a datum's value
    shape: each group of points (a region index per point) keeps its own scale. ``tolerance`` is ``{name: float}``,
    the integral of the datum over a step that changes the engine's state by its absolute tolerance. ``fixed``: the
    steps are fixed, and are judged at the end of the run. ``origin`` (s): the engine counts its steps from the start
    of the run, and the data and the messages take ``origin`` plus the time it gives. ``stacklevel``: the frames from the engine function that
    calls the probe to its caller, for the warnings given during the run. ``active`` is false when there is nothing
    to probe."""

    def __init__(self, data, groups=None, tolerance=None, fixed=False, stacklevel=2, origin=0.0):
        self.data = {}
        for name, (kind, value) in dict(data).items():
            if kind not in (RATE, LEVEL):
                raise ValueError(f"{name}: the kind of a probed datum is {RATE!r} or {LEVEL!r}")
            if not callable(value):
                raise TypeError(f"{name}: a probed datum is a callable of time")
            self.data[name] = (kind, value)
        self.groups = {name: np.asarray(g) for name, g in dict(groups or {}).items() if name in self.data}
        self.tolerance = {}
        for name, value in dict(tolerance or {}).items():
            value = float(value)
            if not (np.isfinite(value) and value > 0):
                raise ValueError(f"{name}: a probed datum's tolerance is a positive number")
            self.tolerance[name] = value
        self.fixed = bool(fixed)
        self.origin = float(origin)
        self.stacklevel = int(stacklevel)
        self._labels = {}                       # {name: (points,) group index, 0..G-1}
        self._largest, self._low, self._high = {}, {}, {}
        self.flagged = {}                       # {name: [count, first time]}
        self.noisy = {}                         # {name: [count, first time, largest unresolved integral]}
        self.changed = {}                       # {name: [count, first window start, first window end]}
        self._windows = {}                      # {name: {"t": first time, "v": values there, "steps": n}}
        self._cuts = {}                         # {(name, interval): count}
        self._cut_warned = set()
        self._unresolved = None                 # (name, t, h, localizes) of the last unresolved step
        self._records = []                      # a fixed run's steps, judged at its end
        self._end = None                        # the end of the last accepted step
        self._now = []                          # warnings to give at the end of the current call
        self._finished = False

    @property
    def active(self):
        return bool(self.data)

    # -- values and scales ------------------------------------------------------------------------------------------

    def _values(self, name, times, update=True):
        """``(len(times), points)`` values of ``name``; non-finite values raise ``ValueError``."""
        _, value = self.data[name]
        times = [float(self.origin + s) for s in times]
        rows = [np.asarray(value(now), dtype=float) for now in times]
        v = np.stack(rows)
        if not np.isfinite(v).all():
            now = next(now for now, row in zip(times, rows) if not np.isfinite(row).all())
            raise ValueError(f"{name} is not finite at t = {now:.9g} s: a probed datum must be finite at "
                             "every time of the run")
        if name not in self._labels:
            g = self.groups.get(name)
            labels = np.zeros(v.shape[1:], dtype=int) if g is None else np.broadcast_to(g, v.shape[1:])
            _, inverse = np.unique(np.asarray(labels).ravel(), return_inverse=True)
            self._labels[name] = inverse.ravel()
            count = int(inverse.max()) + 1 if inverse.size else 1
            self._largest[name] = np.zeros(count)
            self._low[name] = np.full(count, np.inf)
            self._high[name] = np.full(count, -np.inf)
        v = v.reshape(len(rows), -1)
        if update and v.size:
            labels = self._labels[name]
            np.maximum.at(self._largest[name], labels, np.abs(v).max(axis=0))
            np.minimum.at(self._low[name], labels, v.min(axis=0))
            np.maximum.at(self._high[name], labels, v.max(axis=0))
        return v

    def _group_scales(self, name):
        kind, _ = self.data[name]
        if name not in self._labels:
            return np.zeros(1)
        if kind == RATE:
            return self._largest[name].copy()
        return np.maximum(self._high[name] - self._low[name], 0.0)

    def scale(self, name):
        """The datum's scale so far: the largest |v| (rate) or the range of v (level), the largest over its groups."""
        return float(np.max(self._group_scales(name), initial=0.0))

    def _group_max(self, name, diff):
        out = np.zeros(self._largest[name].size)
        if diff.size:
            np.maximum.at(out, self._labels[name], diff)
        return out

    @staticmethod
    def _ratio(diff_groups, scales):
        bound = DATA_TOLERANCE * scales
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(bound > 0, diff_groups / np.where(bound > 0, bound, 1.0), np.where(diff_groups > 0, np.inf, 0.0))
        return float(np.max(r, initial=0.0))

    def _step(self, name, t, h, stage_times, stage_weights, update=True):
        """``(group maxima of |sampled - scheme mean|, whole contribution, group maxima of the range of the values
        within the step)`` of one step."""
        at_samples = self._values(name, t + SAMPLE_PATTERN * h, update)
        at_stages = self._values(name, stage_times, update)
        sm = sampled_mean(at_samples)
        sc = scheme_mean(at_stages, stage_weights)
        diff = np.abs(sm - sc)
        contribution = float(np.max(np.maximum(np.abs(sm), np.abs(sc)), initial=0.0)) * h
        both = np.concatenate([at_samples, at_stages])
        spread = both.max(axis=0) - both.min(axis=0)
        return self._group_max(name, diff), contribution, self._group_max(name, spread)

    def excess(self, t, h, stage_times, stage_weights):
        """``{name: difference / (DATA_TOLERANCE * scale)}`` of the step ``[t, t + h]``: the max-norm difference of
        the sampled and scheme means of each datum against its tolerance, each point against its group's scale
        (above 1: the step is not resolved)."""
        out = {}
        for name in self.data:
            diff = self._step(name, t, h, stage_times, stage_weights)[0]
            out[name] = self._ratio(diff, self._group_scales(name))
        return out

    # -- the localization test ----------------------------------------------------------------------------------------

    def localizes(self, name, t, h, shares, weights, scales=None, groups=None):
        """Whether halving ``[t, t + h]`` resolves ``name`` in one of its ``groups`` (default: all of them): at some
        level ``k <= LOCALIZATION_HALVINGS`` at most ``LOCALIZED_SHARE * 2**k`` of the group's sub-steps stay
        unresolved. The sub-steps' stage times are at the step's own ``shares``; the scale is not changed. Each group
        is tested on its own, so noise in one region does not hide a pulse in another."""
        scales = self._group_scales(name) if scales is None else scales
        labels = self._labels[name]
        groups = range(scales.size) if groups is None else groups
        shares = np.asarray(shares, dtype=float)
        offsets = np.concatenate([SAMPLE_PATTERN, shares])
        weights = np.asarray(weights, dtype=float)
        for g in groups:
            points = labels == g
            bound = DATA_TOLERANCE * scales[g]
            level = np.array([float(t)])
            size = float(h)
            for k in range(1, LOCALIZATION_HALVINGS + 1):
                size /= 2.0
                starts = np.concatenate([level, level + size])
                times = (starts[:, None] + offsets[None, :] * size).ravel()
                v = self._values(name, times, update=False).reshape(starts.size, offsets.size, -1)[:, :, points]
                sm = np.tensordot(SAMPLE_WEIGHTS, v[:, :SAMPLE_PATTERN.size], axes=([0], [1]))
                sc = np.tensordot(weights, v[:, SAMPLE_PATTERN.size:], axes=([0], [1]))
                diff = np.abs(sm - sc)                               # (children, points of the group)
                unresolved = np.any(diff > bound, axis=1) if bound > 0 else np.any(diff > 0, axis=1)
                level = starts[unresolved]
                if level.size <= LOCALIZED_SHARE * 2 ** k:
                    return True
        return False

    # -- verdicts ----------------------------------------------------------------------------------------------------

    def _decide(self, name, t, h, shares, weights, diff, contribution, spread, scales):
        """``True`` to cut (or flag) the step for ``name``; records the datum's windows and noise. ``diff`` and
        ``spread`` are the step's group maxima of the difference and of the range of the values."""
        ratio = self._ratio(diff, scales)
        if ratio <= 1.0:
            return False
        bound = DATA_TOLERANCE * scales
        unresolved = np.where(bound > 0, diff > bound, diff > 0)
        # the unresolved part: over the groups the step does not resolve (a resolved group's difference is not part)
        diff_integral = float(diff[unresolved].max(initial=0.0)) * h
        tol = self.tolerance.get(name)
        if tol is not None and contribution <= ROUNDING_ULPS * _EPS * tol:
            return False
        window = self._windows.get(name)
        if window is not None:
            if not np.any(unresolved & (diff > WINDOW_EXIT_RATIO * window["diff"])):
                window["diff"] = np.maximum(window["diff"], diff)
                window["spread"] = np.maximum(window["spread"], spread)
                self._unresolved = (name, float(t), float(h), False)
                return False
            # a difference far above the noise's in some group: a real change, judged as outside a window
            del self._windows[name]
        local = self.localizes(name, t, h, shares, weights, scales, np.flatnonzero(unresolved))
        self._unresolved = (name, float(t), float(h), local)
        # a localizing step after a window is cut as any other: with the window left on the spot for a change inside
        # it (WINDOW_EXIT_RATIO), such a step's change lies after the window, so it is no sign of one inside
        # (addendum 4c: the rule that warned of it is dropped)
        if local:
            return True
        self._windows[name] = {"t": float(t), "v": self._values(name, [t], update=False)[0], "steps": 0,
                               "diff": diff.copy(), "spread": spread.copy()}
        if tol is None or diff_integral > tol:
            entry = self.noisy.setdefault(name, [0, float(t), 0.0])
            entry[0] += 1
            entry[2] = max(entry[2], diff_integral)
        return False

    def _changed(self, name, window):
        entry = self.changed.setdefault(name, [0, window["t"], window["end"]])
        entry[0] += 1

    def _close(self, name, end):
        window = self._windows.pop(name)
        window["end"] = float(end)
        moved = np.abs(self._values(name, [end], update=False)[0] - window["v"])
        labels = self._labels[name]
        tol = self.tolerance.get(name)
        if tol is not None:
            large = moved * (end - window["t"]) > tol
        else:
            large = moved > DATA_TOLERANCE * self._group_scales(name)[labels]
        # a change of the noise's own size is not one: it counts above WINDOW_EXIT_RATIO times its range in a step
        real = bool(np.any(large & (moved > WINDOW_EXIT_RATIO * window["spread"][labels])))
        if real:
            self._changed(name, window)

    def judge(self, t, h, stage_times, stage_weights):
        """``None`` to accept the step ``[t, t + h]``, or the name of the datum it resolves worst, to cut it: the
        step is cut when a datum's sampled and scheme integrals differ by more than ``DATA_TOLERANCE`` times its
        scale times ``h`` and halving the step resolves the datum. A fixed run's steps are recorded and judged at the
        end of the run (``None``)."""
        if not self.data:
            return None
        stage_times = np.asarray(stage_times, dtype=float)
        shares = (stage_times - t) / h
        if self.fixed:
            record = {"t": float(t), "h": float(h), "shares": shares, "weights": np.asarray(stage_weights, dtype=float),
                      "data": {}}
            for name in self.data:
                record["data"][name] = self._step(name, t, h, stage_times, stage_weights)
            self._records.append(record)
            return None
        worst, largest = None, 1.0
        for name in self.data:
            diff, contribution, spread = self._step(name, t, h, stage_times, stage_weights)
            scales = self._group_scales(name)
            ratio = self._ratio(diff, scales)
            if self._decide(name, t, h, shares, stage_weights, diff, contribution, spread, scales) and ratio > largest:
                worst, largest = name, ratio
        self._flush()
        return worst

    def step_accepted(self, t, h):
        """Report the accepted step ``[t, t + h]``: it counts toward the windows of the data taken as noise."""
        self._advance(t, h)
        self._flush()

    def _advance(self, t, h):
        self._end = float(t + h)
        for name in list(self._windows):
            self._windows[name]["steps"] += 1
            if self._windows[name]["steps"] >= NOISE_RETEST_STEPS:
                self._close(name, t + h)

    def cut(self, name, t, interval):
        """Report a step from ``t`` cut for ``name`` within the output interval ``interval`` = ``(start, end)``; at
        ``CUT_WARNING_COUNT`` cuts of one datum within one interval the probe warns once, at once."""
        key = (name, tuple(float(x) for x in interval))
        self._cuts[key] = self._cuts.get(key, 0) + 1
        if self._cuts[key] == CUT_WARNING_COUNT and name not in self._cut_warned:
            self._cut_warned.add(name)
            a, b = key[1]
            self._now.append(f"{name!r} switches often: {CUT_WARNING_COUNT} steps cut by the time-data probe within "
                             f"the output interval [{self._at(a)}, {self._at(b)}] s, the latest from t = {self._at(t)} s; give its "
                             "switching times as breakpoint_times, or its mean (the run goes on)")
        self._flush()

    def flag(self, name, t):
        """Record a step from ``t`` that ``name`` changes within and that was accepted all the same."""
        entry = self.flagged.setdefault(name, [0, float(t)])
        entry[0] += 1

    def explain(self, t):
        """The probe's sentence for a step-floor error at ``t``: the datum it last found unresolved on a step that
        holds ``t`` (a jump, or a datum that does not settle), or ``""``."""
        if self._unresolved is None:
            return ""
        name, t0, h0, local = self._unresolved
        if not (t0 - 1e-12 * max(abs(t0), 1.0) <= t <= t0 + h0):
            return ""
        if local:
            return (f"; the time-data probe found {name!r} changing within the step from t = {self._at(t)} s faster than "
                    "its stage times resolve (a jump at a time that is not a breakpoint): give its switching times as "
                    "breakpoint_times")
        return (f"; the time-data probe found {name!r} not settling under {LOCALIZATION_HALVINGS} halvings of the step "
                f"from t = {self._at(t)} s (noise, or switching very often; a callable that returns random values cannot "
                "converge): give its switching times as breakpoint_times, or its mean")

    def summary(self):
        """``[(name, count, first time)]`` of the flagged steps, in the order they were first flagged."""
        return [(name, count, first) for name, (count, first) in self.flagged.items()]

    def _at(self, t):
        """A time of the run as a message gives it."""
        return _fmt(self.origin + t)

    def _finish(self):
        if self._finished:
            return
        self._finished = True
        for record in self._records:
            t, h = record["t"], record["h"]
            for name, (diff, contribution, spread) in record["data"].items():
                if self._decide(name, t, h, record["shares"], record["weights"], diff, contribution, spread,
                                self._group_scales(name)):
                    self.flag(name, t)
            self._advance(t, h)
        if self._end is not None:
            for name in list(self._windows):
                self._close(name, self._end)

    def _flush(self, stacklevel=None):
        now, self._now = self._now, []
        for text in now:
            warnings.warn(text, LoadResolutionWarning,
                          stacklevel=(self.stacklevel if stacklevel is None else stacklevel) + 2)

    def warn(self, fixed=None, stacklevel=None):
        """The end of the run: a fixed run's steps are judged, the windows of data taken as noise are closed, and one
        ``LoadResolutionWarning`` is given if any step was flagged (``fixed``: the steps were fixed, flagged at the
        end; or adaptive, cut down to the step floor and accepted there), and one for data that halving did not
        resolve."""
        fixed = self.fixed if fixed is None else fixed
        stacklevel = self.stacklevel if stacklevel is None else stacklevel
        self._finish()
        self._flush(stacklevel)
        found = self.summary()
        if found:
            def steps(count):
                plural = "s" if count != 1 else ""
                return f"{count} fixed step{plural}" if fixed else f"{count} step{plural} cut down to the step floor"

            text = "; ".join(f"{name!r} in {steps(count)}, the first from t = {self._at(first)} s"
                             for name, count, first in found)
            advice = (", or take shorter or adaptive steps" if fixed
                      else " (halving a step does not resolve a jump that is not at a breakpoint)")
            warnings.warn("time-dependent data change within a step faster than its stage times see them (the "
                          f"sampled and scheme integrals differ by more than {DATA_TOLERANCE:g} of the datum's "
                          "scale): " + text + "; give the switching times as breakpoints" + advice,
                          LoadResolutionWarning, stacklevel=stacklevel + 1)
        if self.noisy:
            text = "; ".join(f"{name!r} in {count} step{'s' if count != 1 else ''}, the first from t = {self._at(first)} s"
                             f" (unresolved integral up to {largest:.3g})"
                             for name, (count, first, largest) in self.noisy.items())
            warnings.warn(f"time-dependent data do not settle under {LOCALIZATION_HALVINGS} halvings of a step "
                          f"(noise, or more than {int(LOCALIZED_SHARE * 2 ** LOCALIZATION_HALVINGS)} switches in "
                          "a step), so halving would not resolve them and those steps were not cut: " + text
                          + "; give the switching times as breakpoint_times, or the datum's mean",
                          LoadResolutionWarning, stacklevel=stacklevel + 1)
        for name, (count, first, end) in self.changed.items():
            warnings.warn(f"{name!r} changed while the time-data probe took it as noise (it did not settle under "
                          f"{LOCALIZATION_HALVINGS} halvings of a step), in {count} window{'s' if count != 1 else ''} "
                          f"of up to {NOISE_RETEST_STEPS} steps, the first within [{self._at(first)}, {self._at(end)}] s: "
                          "steps there were not cut for it; give its switching times as breakpoint_times",
                          LoadResolutionWarning, stacklevel=stacklevel + 1)
