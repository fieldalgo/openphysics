# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-data probe on its own: the sample pattern's stated properties and the comparison of the sampled and
scheme integrals of a datum over one step (no engine)."""
import warnings

import numpy as np
import pytest

from galerkin import _time_data as td

# a TR-BDF2 step: stage times 0, gamma, 1 of the step and the weights its balance gives each stage's data
GAMMA = 2.0 - np.sqrt(2.0)
STAGES = np.array([0.0, GAMMA, 1.0])
WEIGHTS = np.array([1.0 / (2.0 * (2.0 - GAMMA)), 1.0 / (2.0 * (2.0 - GAMMA)), GAMMA / 2.0])


def judge(probe, t=0.0, h=1.0):
    return probe.judge(t, h, t + STAGES * h, WEIGHTS)


def test_the_pattern_has_its_registered_properties():
    """For every period h/m, m = 1..16, the largest phase arc without a sample is 0.351 of the period; the largest gap
    is 0.144 h inside a step and 0.193 h across a step edge; for m = 4 and 8 exactly half the samples are "on"."""
    s = td.SAMPLE_PATTERN
    assert s.size == 8 and np.all(np.diff(s) > 0) and np.allclose(s + s[::-1], 1.0, rtol=0, atol=1e-15)
    arcs = [td.largest_empty_arc(m) for m in range(1, 17)]
    assert round(max(arcs), 3) == 0.351 and max(arcs) <= 0.351 + 1e-12 and max(arcs) < 0.5
    assert round(td.INSIDE_GAP, 3) == 0.144 and round(td.ACROSS_EDGE_GAP, 3) == 0.193
    for m in (4, 8):
        assert np.count_nonzero(np.mod(m * s, 1.0) < 0.5) == 4
    assert td.SAMPLE_WEIGHTS.sum() == pytest.approx(1.0, abs=1e-15)
    assert np.all(td.SAMPLE_WEIGHTS > 0) and td.DATA_TOLERANCE == 1e-2


def test_a_linear_ramp_and_constant_data_are_not_cut():
    """The pattern and the scheme integrate a linear datum exactly: a ramp is accepted at any step, and so is a
    datum that is zero throughout (its scale is 0)."""
    probe = td.DataProbe({"ramp": (td.RATE, lambda t: np.array([1.0 + 3.0 * t, -2.0 * t])),
                          "level": (td.LEVEL, lambda t: np.full(3, 300.0 + 0.5 * t)),
                          "zero": (td.RATE, lambda t: np.zeros(4))})
    for t, h in [(0.0, 1.0), (5.0, 0.01), (2.0, 100.0)]:
        assert judge(probe, t, h) is None
        assert max(probe.excess(t, h, t + STAGES * h, WEIGHTS).values()) < 1e-10
    assert not td.DataProbe({}).active and td.DataProbe({}).judge(0.0, 1.0, STAGES, WEIGHTS) is None


@pytest.mark.parametrize("window", [(0.1, 0.4), (0.3, 0.6), (0.7, 0.95), (0.0, 0.25), (0.8, 1.0)])
def test_a_pulse_inside_a_step_is_cut(window):
    """A pulse of 0.25-0.3 of the step, between the stage times or over one of them, is named for a cut."""
    a, b = window
    probe = td.DataProbe({"source": (td.RATE, lambda t: np.array([1.0 if a <= t <= b else 0.0]))})
    assert judge(probe) == "source"
    assert judge(probe, 2.0) is None            # the same probe, a step after the pulse: its scale stays 1


@pytest.mark.parametrize("m", [4, 8])
def test_square_waves_of_period_h_over_4_and_8_are_cut(m):
    """A square wave of period h/m (mean 1/2): half the samples are "on", so the sampled mean is 1/2 to the
    weights, while the scheme's stages see 0.65 or 0.35 of it."""
    wave = lambda t: np.array([1.0 if np.mod(m * t, 1.0) < 0.5 else 0.0])
    probe = td.DataProbe({"wave": (td.RATE, wave)})
    assert td.sampled_mean([wave(s) for s in td.SAMPLE_PATTERN])[0] == pytest.approx(0.5, abs=1e-12)
    assert judge(probe) == "wave"


def test_the_scale_is_per_datum_and_of_its_kind():
    """A rate datum is judged against its largest |v| seen, a level datum against its range: 300 K +/- 1 K with
    a 1 K excursion is cut, and a large steady rate beside a small pulsed one does not hide it."""
    bump = lambda t: 1.0 if 0.3 <= t <= 0.6 else 0.0
    probe = td.DataProbe({"ambient": (td.LEVEL, lambda t: np.array([300.0 + bump(t)])),
                          "big": (td.RATE, lambda t: np.array([1e6])),
                          "small": (td.RATE, lambda t: np.array([1e-3 * bump(t), 1e-4 * t]))})
    excess = probe.excess(0.0, 1.0, STAGES, WEIGHTS)
    assert excess["ambient"] > 1.0 and excess["big"] < 1e-10 and excess["small"] > 1.0
    assert probe.scale("ambient") == pytest.approx(1.0) and probe.scale("big") == 1e6


@pytest.mark.parametrize("fixed", [True, False])
def test_flagged_steps_warn_once_with_count_and_first_time(fixed):
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.ones(1))})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        probe.warn(fixed)                        # nothing flagged: no warning
    for t in (3.0, 1.0, 7.0):
        probe.flag("q", t)
    text = r"'q' in 3 (fixed steps|steps cut down to the step floor), the first from t = 3 s"
    with pytest.warns(td.LoadResolutionWarning, match=text) as record:
        probe.warn(fixed)
    assert len(record) == 1 and probe.summary() == [("q", 3, 3.0)]


def test_a_datum_is_a_callable_of_a_known_kind():
    with pytest.raises(ValueError, match="kind"):
        td.DataProbe({"q": ("flux", lambda t: 0.0)})
    with pytest.raises(TypeError, match="callable"):
        td.DataProbe({"q": (td.RATE, 1.0)})
