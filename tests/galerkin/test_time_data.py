# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time-data probe on its own: the sample pattern's stated properties and the comparison of the sampled and
scheme integrals of a datum over one step (no engine)."""
import re
import struct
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


# --- amendment 1: noise, rounding, non-finite values, groups, frequent cuts, fixed runs judged at the end ---------

def ulps(t):
    """-4 ... 4 ulps of 1, scattered over t by its bits: the same on every CPU, where sin, cos and exp round differently."""
    return ((int.from_bytes(struct.pack("<d", t), "little") * 0x9E3779B97F4A7C15 >> 60) % 9 - 4) * np.finfo(float).eps


NOISE = {"scattered ulps": ulps,
         "sin^2 + cos^2 - 1": lambda t: np.sin(t) ** 2 + np.cos(t) ** 2 - 1,
         "exp(-t) exp(t) - 1": lambda t: np.exp(-t) * np.exp(t) - 1}


def test_the_amendment_constants():
    assert (td.LOCALIZATION_HALVINGS, td.LOCALIZED_SHARE, td.ROUNDING_ULPS, td.CUT_WARNING_COUNT,
            td.NOISE_RETEST_STEPS, td.WINDOW_EXIT_RATIO) == (10, 0.25, 8, 1000, 32, 100.0)


@pytest.mark.parametrize("noise", list(NOISE))
def test_rounding_noise_is_not_cut_for(noise):
    """Values 0 and a few ulps of 1 never resolve against their own scale, and halving does not change that: the
    datum does not localize, so the step is not cut for it, at any size. Below its tolerance it is not warned."""
    f = NOISE[noise]
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([f(t)]))}, tolerance={"q": 1e-12})
    for t, h in [(0.0, 1e-5), (1.0, 0.5), (3.0, 1.25)]:
        excess = probe.excess(t, h, t + STAGES * h, WEIGHTS)["q"]
        assert excess > 1.0 or f is not ulps    # the other two round as the CPU does: mostly to 0 at some steps
        assert not probe.localizes("q", t, h, STAGES, WEIGHTS)
    assert judge(probe, 3.0, 1.25) is None
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        probe.warn()


def test_noise_above_its_tolerance_is_warned_once():
    rng = np.random.default_rng(1)
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([1.0 + 0.2 * rng.standard_normal()]))})
    assert all(judge(probe, float(k)) is None for k in range(5))
    with pytest.warns(td.LoadResolutionWarning, match=r"do not settle under 10 halvings.*'q' in 1 step") as record:
        probe.warn()
    assert len(record) == 1


@pytest.mark.parametrize("edges, local", [(1, True), (2, True), (16, True), (200, True), (2000, False)])
def test_jumps_pulses_and_square_waves_localize_up_to_about_256_edges(edges, local):
    """A square wave with ``edges`` switches in the step: halving localizes it while at most a quarter of the
    sub-steps of some level hold an edge (2^10 / 4 = 256)."""
    m = edges / 2.0
    wave = lambda t: np.array([1.0 if np.mod(m * t + 0.3, 1.0) < 0.5 else 0.0])
    probe = td.DataProbe({"w": (td.RATE, wave)})
    probe.excess(0.0, 1.0, STAGES, WEIGHTS)
    probe._values("w", [0.0, 0.5 / max(m, 1.0) + 0.01])
    assert probe.localizes("w", 0.0, 1.0, STAGES, WEIGHTS) is local


def test_a_smooth_unresolved_curve_localizes_and_is_cut():
    probe = td.DataProbe({"s": (td.RATE, lambda t: np.array([np.sin(3.0 * t) ** 2]))})
    assert judge(probe, 0.0, 2.0) == "s"
    assert probe.localizes("s", 0.0, 2.0, STAGES, WEIGHTS)


def test_a_contribution_below_rounding_of_the_tolerance_is_resolved():
    """8 ulps of the tolerance (1e-12): 1e-30 sin^2 t contributes 1e-30 per step and is resolved; 1e-18 sin^2 t is
    judged as before."""
    for a, expect in [(1e-30, None), (1e-18, "s")]:
        probe = td.DataProbe({"s": (td.RATE, lambda t: np.array([a * np.sin(3.0 * t) ** 2]))}, tolerance={"s": 1e-12})
        assert judge(probe, 0.0, 2.0) == expect


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_a_datum_not_finite_between_the_stage_times_is_refused_by_name_and_time(bad):
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([bad if 0.40 <= t <= 0.45 else 1.0]))})
    with pytest.raises(ValueError, match=r"q is not finite at t = 0\.4\d* s"):
        judge(probe)


def test_the_scale_is_per_group():
    """A pulse of 9 in group 0 beside a steady 1000 in group 1: against the scale of the whole datum (1000) it is
    resolved; against its group's (9) it is cut."""
    pulse = lambda t: 9.0 if 0.27 <= t <= 0.33 else 0.0
    v = lambda t: np.array([[pulse(t), pulse(t)], [1000.0, 1000.0]])
    assert judge(td.DataProbe({"q": (td.RATE, v)})) is None
    probe = td.DataProbe({"q": (td.RATE, v)}, groups={"q": np.array([[0], [1]])})
    assert judge(probe) == "q"
    assert probe.scale("q") == 1000.0 and probe._group_scales("q").tolist() == [9.0, 1000.0]


def test_frequent_cuts_warn_once_at_the_count():
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.ones(1))})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for k in range(td.CUT_WARNING_COUNT - 1):
            probe.cut("q", 0.1 * k, (0.0, 10.0))
            probe.cut("q", 0.1 * k, (10.0, 20.0))
    with pytest.warns(td.LoadResolutionWarning, match=r"'q' switches often: 1000 steps cut .* \[0, 10\] s") as record:
        for k in range(2):
            probe.cut("q", 5.0, (0.0, 10.0))
            probe.cut("q", 15.0, (10.0, 20.0))
    assert len(record) == 1


def test_explain_names_the_datum_of_the_last_unresolved_step():
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([1e4 if t >= 0.5 else 0.0]))})
    assert probe.explain(0.5) == ""
    assert judge(probe, 0.4, 0.2) == "q"
    text = probe.explain(0.45)
    assert "'q'" in text and "t = 0.45 s" in text and "breakpoint_times" in text
    assert probe.explain(2.0) == ""


def _noise_then(jump_at, steps=40, h=0.25, noise=NOISE["sin^2 + cos^2 - 1"], tolerance=1e-12):
    f = lambda t: noise(t) + (1.0 if t >= jump_at else 0.0)
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([f(t)]))}, tolerance={"q": tolerance})
    named = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for k in range(steps):
            named.append(probe.judge(k * h, h, k * h + STAGES * h, WEIGHTS))
            probe.step_accepted(k * h, h)
        probe.warn()
    return named, [w for w in caught if issubclass(w.category, td.LoadResolutionWarning)]


def test_a_real_change_inside_a_noise_window_leaves_it_and_is_cut():
    """Addendum 4: noise opens a window of 32 steps; a jump at t = 3 s inside it was taken as noise and lost. Its
    step's difference is far above 100 times the noise's, so the datum leaves the window and the step is judged
    normally: cut, no warning. Noise alone: no cut, no warning."""
    named, found = _noise_then(np.inf)
    assert not any(named) and not found
    named, found = _noise_then(3.0)
    assert named.count("q") >= 1 and not found


def test_noise_of_its_own_size_is_no_change():
    """Addendum 4 and 4b: rounding noise scaled to 1e-3 (above the tolerance 1e-12) moves by its own size between a
    window's ends, and its sparse values localize in re-tests; neither is a change. It is warned once, as a datum
    that does not settle, and not as changed."""
    noise = lambda t: 1e-3 * NOISE["sin^2 + cos^2 - 1"](t) / 2.220446049250313e-16
    _, found = _noise_then(np.inf, steps=200, noise=noise)
    assert len(found) == 1 and "do not settle" in str(found[0].message)


def test_the_window_is_left_per_group():
    """Addendum 4: noise in group 0, a pulse in group 1 of the same datum: group 1 has no noise of its own, so the
    pulse leaves the window and is cut."""
    pulse = lambda t: 1.0 if 3.30 <= t <= 3.40 else 0.0
    v = lambda t: np.array([NOISE["sin^2 + cos^2 - 1"](t), pulse(t)])
    probe = td.DataProbe({"q": (td.RATE, v)}, groups={"q": np.array([0, 1])}, tolerance={"q": 1e-12})
    named = []
    for k in range(40):
        named.append(probe.judge(k * 0.25, 0.25, k * 0.25 + STAGES * 0.25, WEIGHTS))
        probe.step_accepted(k * 0.25, 0.25)
    assert named[13] == "q"


def test_a_fixed_run_is_judged_at_its_end_against_the_largest_value_of_the_run():
    """sin^2 t near t = 0 against its small values so far is not resolved; against its largest value over the run
    it is. A pulse missed by the stage times is flagged all the same."""
    def run(datum, fixed, h=0.02, n=500):
        probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([datum(t)]))}, fixed=fixed)
        named = [probe.judge(k * h, h, k * h + STAGES * h, WEIGHTS) for k in range(n)]
        for k in range(n):
            probe.step_accepted(k * h, h)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            probe.warn()
        return [n for n in named if n], caught
    named, caught = run(lambda t: np.sin(t) ** 2, fixed=False)
    assert named                                        # the running scale cuts near t = 0
    named, caught = run(lambda t: np.sin(t) ** 2, fixed=True)
    assert not named and not caught
    named, caught = run(lambda t: 1.0 if 5.003 <= t <= 5.010 else 0.0, fixed=True)
    assert not named and len(caught) == 1 and "1 fixed step, the first from t = 5 s" in str(caught[0].message)


def test_explain_says_noise_for_a_datum_that_does_not_settle():
    probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([NOISE["sin^2 + cos^2 - 1"](t)]))})
    assert judge(probe, 1.0, 0.5) is None
    text = probe.explain(1.2)
    assert "'q' not settling under 10 halvings" in text and "random values cannot converge" in text


def test_a_localizing_step_after_a_noise_window_is_cut_without_a_warning():
    """Addenda 3 and 4c (post hoc): rounding noise for 8 s opens a window of 32 steps; after it a spike of 1e-12
    localizes in the re-test and is cut. With a window left on the spot for a change inside it, such a step's change
    lies after the window, so it says nothing of one inside: no warning, with a tolerance or without."""
    def f(t):
        return NOISE["sin^2 + cos^2 - 1"](t) if t < 8.0 else (1e-12 if 9.30 <= t <= 9.35 else 0.0)

    def run(tolerance):
        probe = td.DataProbe({"q": (td.RATE, lambda t: np.array([f(t)]))}, tolerance=tolerance)
        named = []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            for k in range(40):
                named.append(probe.judge(k * 0.25, 0.25, k * 0.25 + STAGES * 0.25, WEIGHTS))
                probe.step_accepted(k * 0.25, 0.25)
            probe.warn()
        assert named[37] == "q"                    # the re-test of [9.25, 9.5] localizes the spike
        return [w for w in caught if "changed while the time-data probe took it as noise" in str(w.message)]
    assert not run({"q": 1e-12}) and not run(None)
