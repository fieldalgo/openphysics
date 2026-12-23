# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.crack_growth: Paris life against closed forms and an independent ODE integration.

Criteria registered before the results (docs/packages/galerkin/crack_growth.md, "Validation").
"""
import warnings

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from galerkin.crack_growth import CrackGrowthScaleWarning, crack_growth_life

MPA = 1e6                          # K_ref = 1 MPa m^(1/2), so the growth rate is the usual coefficient C
C = 5e-12                          # m per cycle at K_ref


def _life(a, k, load, m, **options):
    return crack_growth_life(crack_length=a, stress_intensity_factor=k, load_factor=load, reference_growth_rate=C,
                             reference_stress_intensity_range=MPA, paris_exponent=m, **options)


@pytest.mark.parametrize("scale", [1e-9, 1e-6, 1e-3, 1.0, 1e3])
@pytest.mark.parametrize("m", [2.0, 2.5, 3.0, 4.0])
def test_constant_geometry_factor_is_the_closed_form(m, scale):
    """P1, P5: K = Y S sqrt(pi a), any table; lengths in units of ``scale`` m at the same K."""
    y, stress = 1.12, 100e6
    a = np.array([1e-3, 1.3e-3, 4e-3, 9e-3, 2e-2])
    life = crack_growth_life(crack_length=scale * a, stress_intensity_factor=y * stress * np.sqrt(np.pi * a),
                             load_factor=[0.0, 1.0], reference_growth_rate=scale * C,
                             reference_stress_intensity_range=MPA, paris_exponent=m)

    def passes(end):
        head = C * (y * stress * np.sqrt(np.pi) / MPA) ** m
        if m == 2:
            return np.log(end / a[0]) / head
        return (a[0] ** (1 - m / 2) - end ** (1 - m / 2)) / (head * (m / 2 - 1))
    assert life.status == "final_length" and life.final_crack_length == scale * a[-1]
    assert np.allclose(life.repeats, [passes(v) for v in a], rtol=1e-12, atol=0)
    middle = np.sqrt(a[1:] * a[:-1])
    assert np.allclose(life.crack_length_after(load_repeats=[passes(v) for v in middle]), scale * middle,
                       rtol=1e-11, atol=0)
    assert life.crack_length_after(load_repeats=0.0) == scale * a[0]


A = np.linspace(2e-3, 12e-3, 6)
K = np.array([8.0, 10.5, 13.5, 17.5, 23.0, 31.0]) * MPA       # a K table that is not a power of a
LOAD = np.array([0.1, 1.0, 0.4, 0.8, -0.3, 0.6, 0.2, 0.9, 0.5, 0.7])
#: the rainflow cycles of one repeating pass of LOAD counted by hand: (maximum, minimum), one full cycle each
CYCLES = [(1.0, -0.3), (0.8, 0.4), (0.7, 0.5), (0.6, 0.2), (0.9, 0.1)]


def _reference(m, threshold, gamma, end):
    """Passes to ``end`` by solve_ivp on dB/da, restarted at every table point and threshold crossing."""
    top = np.array([c[0] for c in CYCLES])
    low = np.maximum([c[1] for c in CYCLES], 0.0)

    def k_of(a):
        return np.exp(np.interp(np.log(a), np.log(A), np.log(K)))

    def rate(a, inside):
        grows = k_of(inside) * (top - low) > threshold
        effective = k_of(a) * (top - low) / (1 - low / top) ** (1 - gamma) / MPA
        return C * np.sum(np.where(grows, effective, 0.0) ** m)
    knots = list(A)
    for span in top - low:
        if threshold and K[0] * span < threshold < K[-1] * span:
            knots.append(float(np.exp(np.interp(np.log(threshold / span), np.log(K), np.log(A)))))
    knots = [v for v in sorted(knots) if v < end] + [end]
    total = 0.0
    for a, b in zip(knots[:-1], knots[1:]):
        inside = np.sqrt(a * b)
        total += solve_ivp(lambda x, _: [1 / rate(x, inside)], (a, b), [0.0], method="DOP853", rtol=1e-12,
                           atol=1e-7).y[0, -1]
    return total


@pytest.mark.parametrize("m, threshold, gamma",
                         [(3.0, None, None), (2.7, 5e6, None), (3.4, 5e6, 0.6), (3.0, None, 0.4)])
def test_a_spectrum_agrees_with_an_ode_integration(m, threshold, gamma):
    """P2: many amplitudes, a K table off a power law, threshold, Walker correction and fracture."""
    life = _life(A, K, LOAD, m, threshold_stress_intensity_range=threshold, walker_exponent=gamma)
    pairs = sorted((c + r / 2, c - r / 2) for c, r in zip(life.cycles.mean, life.cycles.range))
    assert np.allclose(pairs, sorted(CYCLES), atol=1e-15) and np.all(life.cycles.count == 1)
    assert life.status == "final_length"
    assert life.repeats_to_end == pytest.approx(_reference(m, threshold or 0.0, gamma or 1.0, A[-1]), rel=1e-8)
    toughness = 20e6
    broken = _life(A, K, LOAD, m, threshold_stress_intensity_range=threshold, walker_exponent=gamma,
                   fracture_toughness=toughness)
    end = float(np.exp(np.interp(np.log(toughness), np.log(K), np.log(A))))
    assert broken.status == "fracture" and broken.final_crack_length == pytest.approx(end, rel=1e-12)
    assert broken.repeats_to_end == pytest.approx(_reference(m, threshold or 0.0, gamma or 1.0, end), rel=1e-8)


def test_the_life_converges_with_the_table():
    """P3: a smooth K(a) sampled at 6, 11, 21 and 41 lengths."""
    k = lambda a: 100e6 * np.sqrt(np.pi * a) * (1.1 + 40 * a + 9000 * a ** 2)
    lives = []
    for points in (6, 11, 21, 41, 1281):
        a = np.linspace(1e-3, 11e-3, points)
        lives.append(_life(a, k(a), [0.0, 1.0], 3.0).repeats_to_end)
    errors = np.abs(np.array(lives[:-1]) / lives[-1] - 1)
    assert np.all(np.log2(errors[:-1] / errors[1:]) >= 1.8), errors


def test_the_end_of_the_growth_is_a_status():
    """N3: reaching the last length, fracture and arrest are told apart by ``status``."""
    assert _life(A, K, [0.0, 1.0], 3.0).status == "final_length"
    start = _life(A, K, [0.0, 1.0], 3.0, fracture_toughness=8e6)
    assert (start.status, start.repeats_to_end, start.final_crack_length) == ("fracture", 0.0, A[0])
    last = _life(A, K, [0.0, 1.0], 3.0, fracture_toughness=K[-1])
    assert last.status == "fracture" and last.final_crack_length == A[-1]
    never = _life(A, K, [0.0, 1.0], 3.0, threshold_stress_intensity_range=8e6)     # Delta K equal to the threshold
    assert (never.status, never.final_crack_length) == ("arrested", A[0])
    still = _life(A, K, [0.0, 1.0], 3.0, threshold_stress_intensity_range=9e6)
    assert (still.status, still.repeats_to_end, still.final_crack_length) == ("arrested", np.inf, A[0])
    assert still.crack_length_after(load_repeats=1e30) == A[0]
    falling = K[::-1]                                                            # K falls as the crack grows
    stop = _life(A, falling, [0.0, 1.0], 3.0, threshold_stress_intensity_range=15e6)
    where = float(np.exp(np.interp(np.log(15e6), np.log(K), np.log(A[::-1]))))
    assert stop.status == "arrested" and stop.repeats_to_end == np.inf
    assert stop.final_crack_length == pytest.approx(where, rel=1e-12)
    assert np.isfinite(stop.repeats).all() and stop.crack_length_after(load_repeats=1e30) == pytest.approx(where)
    assert _life(A, K, [-1.0, 0.0], 3.0).status == "arrested"                    # never open


def test_a_history_counted_once_gives_half_cycles():
    once = _life(A, K, [0.0, 1.0], 3.0, periodic=False)
    assert once.repeats_to_end == pytest.approx(2 * _life(A, K, [0.0, 1.0], 3.0).repeats_to_end, rel=1e-14)


@pytest.mark.parametrize("change, message", [
    (dict(stress_intensity_factor=-K), "must be positive"),
    (dict(stress_intensity_factor=np.where(A > 5e-3, K, 0.0)), "must be positive"),
    (dict(stress_intensity_factor=K[:-1]), "one value per crack length"),
    (dict(crack_length=A[::-1]), "increasing"),
    (dict(load_factor=[]), "one-dimensional"),
    (dict(paris_exponent=0.0), "paris_exponent"),
    (dict(reference_growth_rate=-1.0), "reference_growth_rate"),
    (dict(threshold_stress_intensity_range=0.0), "threshold"),
    (dict(walker_exponent=1.5), "walker_exponent")])
def test_refusals(change, message):
    arguments = dict(crack_length=A, stress_intensity_factor=K, load_factor=[0.0, 1.0], reference_growth_rate=C,
                     reference_stress_intensity_range=MPA, paris_exponent=3.0)
    with pytest.raises(ValueError, match=message):
        crack_growth_life(**{**arguments, **change})


def test_passes_beyond_the_end_are_refused():
    life = _life(A, K, [0.0, 1.0], 3.0)
    with pytest.raises(ValueError, match="load_repeats"):
        life.crack_length_after(load_repeats=1.01 * life.repeats_to_end)


def _warned(**change):
    """The life of a right input with ``change``, and the texts of its scale warnings."""
    arguments = dict(crack_length=A, stress_intensity_factor=K, load_factor=[0.0, 1.0], reference_growth_rate=C,
                     reference_stress_intensity_range=MPA, paris_exponent=3.0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        life = crack_growth_life(**{**arguments, **change})
    assert all(w.category is CrackGrowthScaleWarning and w.filename == __file__ for w in caught) and len(caught) <= 1
    return life, "".join(str(w.message) for w in caught)


TH, KC = "threshold_stress_intensity_range", "fracture_toughness"


@pytest.mark.parametrize("change, words", [
    ({"stress_intensity_factor": K / MPA, TH: 2e6}, "threshold 2e+06"),                        # said "arrested", inf
    ({"stress_intensity_factor": K / MPA, KC: 60e6}, "toughness 6e+07"),
    ({"stress_intensity_factor": K / MPA}, "reference_stress_intensity_range 1e+06"),
    ({"stress_intensity_factor": K / MPA, "reference_stress_intensity_range": 1.0, "reference_growth_rate": C * 1e-18},
     "one cycle grows"),
    ({TH: 2.0}, "threshold 2"), ({KC: 60.0}, "toughness 60"),
    ({"reference_stress_intensity_range": 1.0}, "one cycle grows")])
def test_a_value_in_another_unit_is_told(change, words):
    """The first-user check of 2026-12-23: K in MPa m^(1/2) gave an endless life without a word."""
    text = _warned(**change)[1]
    assert words in text and "1 MPa m^(1/2) is 1e6" in text


@pytest.mark.parametrize("change", [
    {}, {TH: 2e6, KC: 60e6}, {TH: 40e6}, {KC: 8e6}, {"load_factor": [-1.0, 0.0], TH: 2e6},
    {"stress_intensity_factor": K / 100e6, "load_factor": [0.0, 100e6], TH: 2e6, KC: 60e6},         # a table per 1 Pa
    {"reference_stress_intensity_range": 1.0, "reference_growth_rate": C * 1e-18},                  # C for Pa m^(1/2)
    {"stress_intensity_factor": K / MPA, TH: 2.0, KC: 60.0, "reference_stress_intensity_range": 1.0}])  # all alike
def test_right_inputs_are_not_doubted(change):
    assert _warned(**change)[1] == ""


@pytest.mark.parametrize("name, factor", [(TH, 1e3), (TH, 1e-3), (KC, 1e3), (KC, 1e-3)])
def test_the_bounds_of_the_scale_check(name, factor):
    """Just inside a factor of 1000 is silent and just outside warns."""
    inside, outside = (1 / 1.001, 1.001) if factor > 1 else (1.001, 1 / 1.001)
    assert _warned(**{name: K[-1] * factor * inside})[1] == "" != _warned(**{name: K[-1] * factor * outside})[1]


@pytest.mark.parametrize("scale", [1e-9, 1e-3, 1.0, 1e3])
def test_the_scale_check_has_no_scale_of_its_own(scale):
    same = dict(crack_length=scale * A, reference_growth_rate=scale * C, stress_intensity_factor=scale ** 0.5 * K,
                reference_stress_intensity_range=scale ** 0.5 * MPA)
    assert _warned(**same, **{TH: scale ** 0.5 * 2e6})[1] == "" != _warned(**same, **{TH: scale ** 0.5 * 2.0})[1]
    # growth of one cycle over the crack length: too slow at every length, or too fast at one
    rate = lambda f: {**same, "reference_growth_rate": f * scale * C}
    slowest = 1e-16 / np.max(C * (K / MPA) ** 3 / A)
    fastest = 0.1 / np.max(C * (K / MPA) ** 3 / A)
    assert _warned(**rate(1.001 * slowest))[1] == "" != _warned(**rate(slowest / 1.001))[1]
    assert _warned(**rate(fastest / 1.001))[1] == "" != _warned(**rate(1.001 * fastest))[1]


def test_the_growth_of_one_cycle_is_judged_until_the_crack_breaks():
    """A review of 2026-12-23: K_ref 1 for 1e6 gave 1.46 cycles for 5e12 where the first length alone was looked at."""
    fast = 0.1 / (C * (K / MPA) ** 3 / A)                        # the factor on the rate that is just too much, by length
    assert fast[-1] < 0.9 * fast[-2]
    rate = {"reference_growth_rate": 0.5 * (fast[-1] + fast[-2]) * C}
    text = _warned(**rate)[1]
    assert "crack of 0.012 m" in text and "crack_length in m and reference_growth_rate in m per cycle" in text
    assert _warned(**rate, **{KC: K[-1]})[1] == ""               # it breaks before it is that fast
    assert "crack_length" not in _warned(**{TH: 2.0})[1]
