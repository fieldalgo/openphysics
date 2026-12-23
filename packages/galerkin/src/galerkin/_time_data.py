# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A probe of time-dependent data within a time step, shared by the transient engines.

A step of an implicit scheme sees its data only at its stage times, so a load that switches on and off between two
stage times can be missed or counted whole. The probe samples each time-dependent datum at the fixed irregular
pattern ``SAMPLE_PATTERN`` of the candidate step ``[t, t + h]`` and compares the pattern's own integral of it
(piecewise constant over the Voronoi cells of the samples in [0, 1]) with the scheme's quadrature of it (its stage
times and weights), in the max-norm over the datum's points. The difference is judged against
``DATA_TOLERANCE`` times the datum's own scale and ``h``:

- rate data (sources, fluxes, velocities, film coefficients): the largest ``|v|`` seen in the run so far;
- level data (temperatures, concentrations, ambients): the range of ``v`` seen in the run so far.

An engine makes one ``DataProbe`` per run, with ``{name: (kind, v)}`` of its data that depend on time (``v(t)``
returns the datum's values at its own points as an array), asks ``judge`` of every candidate step, cuts (adaptive) or
records (``flag``: a fixed step, or an adaptive one at its step floor) a step it names, and calls ``warn`` once at
the end. Data without time dependence, and data whose switching times are given as breakpoints, are not given to
the probe.

Stated limit: an excursion shorter than the gap between two samples, up to ``ACROSS_EDGE_GAP`` (0.193 h, across a
step edge; ``INSIDE_GAP`` = 0.144 h inside a step), that falls between them can be missed.

This module knows nothing of an engine, a mesh or a dimension.
"""
import warnings

import numpy as np

__all__ = ["LoadResolutionWarning", "SAMPLE_PATTERN", "SAMPLE_WEIGHTS", "DATA_TOLERANCE", "RATE", "LEVEL",
           "INSIDE_GAP", "ACROSS_EDGE_GAP", "largest_empty_arc", "sampled_mean", "scheme_mean", "DataProbe"]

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


class LoadResolutionWarning(UserWarning):
    """Time-dependent data change within a step in a way the step's stage times do not resolve: a fixed step the
    probe flagged, or an adaptive step cut down to its floor and accepted there. The message names the datum, the
    count of such steps and the first time."""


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


class DataProbe:
    """The probe of one run: ``data`` is ``{name: (kind, v)}`` with ``kind`` ``RATE`` or ``LEVEL`` and ``v(t)`` the
    datum's values (an array) at time ``t``. ``active`` is false when there is nothing to probe."""

    def __init__(self, data):
        self.data = {}
        for name, (kind, value) in dict(data).items():
            if kind not in (RATE, LEVEL):
                raise ValueError(f"{name}: the kind of a probed datum is {RATE!r} or {LEVEL!r}")
            if not callable(value):
                raise TypeError(f"{name}: a probed datum is a callable of time")
            self.data[name] = (kind, value)
        self._largest = {name: 0.0 for name in self.data}
        self._low = {name: np.inf for name in self.data}
        self._high = {name: -np.inf for name in self.data}
        self.flagged = {}                       # {name: [count, first time]}

    @property
    def active(self):
        return bool(self.data)

    def _values(self, name, times):
        _, value = self.data[name]
        v = np.stack([np.asarray(value(float(s)), dtype=float) for s in times])
        finite = v[np.isfinite(v)]
        if finite.size:
            self._largest[name] = max(self._largest[name], float(np.abs(finite).max()))
            self._low[name] = min(self._low[name], float(finite.min()))
            self._high[name] = max(self._high[name], float(finite.max()))
        return v

    def scale(self, name):
        """The datum's scale so far: the largest |v| (rate) or the range of v (level)."""
        kind, _ = self.data[name]
        if kind == RATE:
            return self._largest[name]
        return max(self._high[name] - self._low[name], 0.0)

    def excess(self, t, h, stage_times, stage_weights):
        """``{name: difference / (DATA_TOLERANCE * scale)}`` of the step ``[t, t + h]``: the max-norm difference of
        the sampled and scheme means of each datum against its tolerance (above 1: the step is not resolved)."""
        samples = t + SAMPLE_PATTERN * h
        out = {}
        for name in self.data:
            at_samples = self._values(name, samples)
            at_stages = self._values(name, stage_times)
            diff = sampled_mean(at_samples) - scheme_mean(at_stages, stage_weights)
            diff = float(np.max(np.abs(diff), initial=0.0))
            bound = DATA_TOLERANCE * self.scale(name)
            out[name] = (diff / bound if bound > 0 else (np.inf if diff > 0 else 0.0)) if np.isfinite(diff) else 0.0
        return out

    def judge(self, t, h, stage_times, stage_weights):
        """``None`` to accept the step ``[t, t + h]``, or the name of the datum it resolves worst, to cut it: the
        step is cut when a datum's sampled and scheme integrals differ by more than ``DATA_TOLERANCE`` times its
        scale times ``h``."""
        if not self.data:
            return None
        excess = self.excess(t, h, stage_times, stage_weights)
        worst = max(excess, key=excess.get)
        return worst if excess[worst] > 1.0 else None

    def flag(self, name, t):
        """Record a step from ``t`` that ``name`` changes within and that was accepted all the same."""
        entry = self.flagged.setdefault(name, [0, float(t)])
        entry[0] += 1

    def summary(self):
        """``[(name, count, first time)]`` of the flagged steps, in the order they were first flagged."""
        return [(name, count, first) for name, (count, first) in self.flagged.items()]

    def warn(self, fixed, stacklevel=2):
        """One ``LoadResolutionWarning`` for the run, if any step was flagged: ``fixed`` says whether the steps were
        fixed (flagged as they were taken) or adaptive (cut down to the step floor and accepted there)."""
        found = self.summary()
        if not found:
            return

        def steps(count):
            plural = "s" if count != 1 else ""
            return f"{count} fixed step{plural}" if fixed else f"{count} step{plural} cut down to the step floor"

        text = "; ".join(f"{name!r} in {steps(count)}, the first from t = {first:.6g} s"
                         for name, count, first in found)
        advice = (", or take shorter or adaptive steps" if fixed
                  else " (halving a step does not resolve a jump that is not at a breakpoint)")
        warnings.warn("time-dependent data change within a step faster than its stage times see them (the sampled "
                      f"and scheme integrals differ by more than {DATA_TOLERANCE:g} of the datum's scale): " + text
                      + "; give the switching times as breakpoints" + advice,
                      LoadResolutionWarning, stacklevel=stacklevel + 1)
