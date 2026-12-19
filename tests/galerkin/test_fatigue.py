# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fatigue: rainflow counting, Basquin and Coffin-Manson damage with Miner's sum.

References (docs/packages/galerkin/fatigue.md, "Validation"):
- C1, C2: the rainflow example of ASTM E1049-85 (reapproved 2017), Fig. 6: history -2, 1, -3, 5, -1, 3,
  -4, 4, -2 and its table of counts (read from a reproduction of the figure, not from the standard).
- C4: an independent brute-force rainflow definition for periodic histories (the toplevel-up-crossing
  definition attributed to Rychlik, 1987), written here without the module's code.
- D1-D6: closed forms of the Basquin, Goodman, Gerber, SWT and Coffin-Manson laws for histories whose
  count is known by hand.
"""
from collections import Counter

import numpy as np
import pytest

from galerkin.fatigue import (FatigueDamage, RainflowCycles, basquin_damage, coffin_manson_damage,
                              equivalent_stress, rainflow_count)

FIG6 = [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0]
SF, B = 900e6, -0.09          # sigma_f' (Pa) and b of a steel-like Basquin curve
EF, C = 0.3, -0.5             # eps_f' and c of a solder-like Coffin-Manson law
SU = 600e6                    # ultimate tensile strength (Pa)


def _random_histories():
    rng = np.random.default_rng(20261219)
    return [rng.normal(size=int(rng.integers(2, 301))) for _ in range(200)]


RANDOM = _random_histories()


def _n_f(amplitude, coefficient=SF, exponent=B):
    """Cycles to failure from the life law, written independently of the module."""
    return 0.5 * (amplitude / coefficient) ** (1.0 / exponent)


def _cycles(c):
    return sorted(zip(c.range.tolist(), c.mean.tolist(), c.count.tolist()))


def _reversal_count(x, periodic):
    """Reversals of a series (independent of the module): sign changes of the nonzero differences."""
    x = np.asarray(x, dtype=float)
    if periodic:
        x = np.concatenate((x, x[:1]))
    d = np.diff(x)
    d = d[d != 0]
    if periodic:
        if d.size == 0:
            return 0
        s = np.sign(d)
        return int(np.sum(s != np.roll(s, 1)))
    if d.size == 0:
        return 1
    return int(np.sum(np.sign(d[1:]) != np.sign(d[:-1]))) + 2


def _rychlik_periodic(x):
    """(max, min) of every cycle of a periodic series with distinct neighbouring values (brute force)."""
    x = list(map(float, x))
    n = len(x)
    out = []
    for k in range(n):
        m = x[k]
        if not (m > x[k - 1] and m > x[(k + 1) % n]):
            continue
        lows = []
        for step in (1, -1):
            low, j = m, k
            for _ in range(n - 1):
                j = (j + step) % n
                if x[j] > m:
                    break
                low = min(low, x[j])
            lows.append(low)
        out.append((m, max(lows)))
    return sorted(out)


def _sine(amplitude, periods, *, mean=0.0, closed):
    """16 samples per period, peaks and zeros exact; closed=True appends the end point (k = 16 n)."""
    k = np.arange(16 * periods + (1 if closed else 0))
    unit = np.sin(2 * np.pi * k / 16)
    q = k % 16
    unit[q == 0] = 0.0
    unit[q == 8] = 0.0
    unit[q == 4] = 1.0
    unit[q == 12] = -1.0
    return mean + amplitude * unit


# ---- counting ---------------------------------------------------------------------------------------------------

def test_c1_c2_astm_figure_6_counts_events_and_means():
    c = rainflow_count(FIG6)
    assert isinstance(c, RainflowCycles) and not c.periodic
    totals = Counter()
    for r, n in zip(c.range, c.count):
        totals[float(r)] += float(n)
    assert dict(totals) == {3.0: 0.5, 4.0: 1.5, 6.0: 0.5, 8.0: 1.0, 9.0: 0.5}
    names = "ABCDEFGHI"
    events = sorted((names[a] + names[b], float(n)) for a, b, n in zip(c.start_index, c.end_index, c.count))
    assert events == sorted([("AB", 0.5), ("BC", 0.5), ("EF", 1.0), ("CD", 0.5), ("DG", 0.5), ("GH", 0.5),
                             ("HI", 0.5)])
    x = np.asarray(FIG6)
    np.testing.assert_array_equal(c.mean, (x[c.start_index] + x[c.end_index]) / 2)
    np.testing.assert_array_equal(c.range, np.abs(x[c.start_index] - x[c.end_index]))


@pytest.mark.parametrize("periodic", [False, True])
def test_c3_total_count_is_set_by_the_reversals(periodic):
    for x in [FIG6] + RANDOM:
        c = rainflow_count(x, periodic=periodic)
        r = _reversal_count(x, periodic)
        if periodic:
            assert np.all(c.count == 1.0)
            assert c.count.sum() == r / 2
        else:
            assert c.count.sum() == (r - 1) / 2


def test_c4_periodic_count_equals_the_brute_force_definition():
    for x in RANDOM:
        c = rainflow_count(x, periodic=True)
        a, b = x[c.start_index], x[c.end_index]
        mine = sorted(zip(np.maximum(a, b).tolist(), np.minimum(a, b).tolist()))
        assert mine == _rychlik_periodic(x)


# ---- invariance -------------------------------------------------------------------------------------------------

def _with_non_extrema(x, rng):
    out = []
    for a, b in zip(x[:-1], x[1:]):
        out.append(a)
        if rng.random() < 0.5:
            out.append(a)                                   # a repeated equal point
        if a != b:
            t = np.sort(rng.uniform(0.05, 0.95, size=int(rng.integers(0, 4))))
            out.extend(a + (b - a) * t)                     # points strictly inside the run
    out.append(x[-1])
    return np.asarray(out)


@pytest.mark.parametrize("periodic", [False, True])
def test_i1_inserting_non_extrema_changes_nothing(periodic):
    rng = np.random.default_rng(7)
    for x in [np.asarray(FIG6)] + RANDOM:
        y = _with_non_extrema(x, rng)
        assert _cycles(rainflow_count(y, periodic=periodic)) == _cycles(rainflow_count(x, periodic=periodic))


def test_i2_periodic_count_is_invariant_under_rotation():
    for x in [np.asarray(FIG6[:-1])] + [h for h in RANDOM if h.size <= 40]:
        c = rainflow_count(x, periodic=True)
        reference = Counter(zip(c.range.tolist(), c.mean.tolist()))
        for shift in range(1, x.size):
            c = rainflow_count(np.roll(x, shift), periodic=True)
            assert Counter(zip(c.range.tolist(), c.mean.tolist())) == reference


@pytest.mark.parametrize("periodic", [False, True])
@pytest.mark.parametrize("scale", [2.0, -0.5])
def test_i3_affine_map(periodic, scale):
    """I3 as registered (relative 1e-14), met for these maps, whose values are exact (power-of-2 scale, no shift).

    Registered, not met for a shifted map: a x + c rounds the input, and on a nearly cancelling range the
    relative error reaches 9.9e-13 (scale 3.7, shift -40). See the post hoc test below.
    """
    for x in [np.asarray(FIG6)] + RANDOM:
        c = rainflow_count(x, periodic=periodic)
        d = rainflow_count(scale * x, periodic=periodic)
        assert sorted(c.count.tolist()) == sorted(d.count.tolist())
        want = sorted(zip((abs(scale) * c.range).tolist(), (scale * c.mean).tolist()))
        got = sorted(zip(d.range.tolist(), d.mean.tolist()))
        np.testing.assert_allclose(np.asarray(got), np.asarray(want), rtol=1e-14, atol=0)


def _pairs(c):
    return {(min(a, b), max(a, b)): (r, m, n) for a, b, r, m, n in
            zip(c.start_index.tolist(), c.end_index.tolist(), c.range.tolist(), c.mean.tolist(), c.count.tolist())}


@pytest.mark.parametrize("periodic", [False, True])
@pytest.mark.parametrize("scale,shift", [(-0.5, 1.25), (3.7, -40.0)])
def test_i3_shifted_map_post_hoc(periodic, scale, shift):
    """Post hoc (not registered): a shifted map counts the same reversal pairs the same number of times, and
    each range and mean differs from the mapped one by at most 1e-15 (|scale| max|x| + |shift|), the rounding
    of the mapped input (measured 2.1e-16)."""
    for x in [np.asarray(FIG6)] + RANDOM:
        c, d = _pairs(rainflow_count(x, periodic=periodic)), _pairs(rainflow_count(scale * x + shift, periodic=periodic))
        assert c.keys() == d.keys()
        bound = 1e-15 * (abs(scale) * np.abs(x).max() + abs(shift))
        for key, (r, m, n) in c.items():
            r2, m2, n2 = d[key]
            assert n2 == n
            assert abs(r2 - abs(scale) * r) <= bound and abs(m2 - (scale * m + shift)) <= bound


# ---- damage closed forms ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("n", [1, 7, 50])
def test_d1_constant_amplitude(n):
    sa = 300e6
    periodic = basquin_damage(stress=_sine(sa, n, closed=False), fatigue_strength_coefficient=SF,
                              fatigue_strength_exponent=B, periodic=True)
    assert isinstance(periodic, FatigueDamage)
    np.testing.assert_allclose(periodic.miner_sum, n / _n_f(sa), rtol=1e-12)
    np.testing.assert_allclose(periodic.repeats_to_failure, _n_f(sa) / n, rtol=1e-12)
    once = basquin_damage(stress=_sine(sa, n, closed=True), fatigue_strength_coefficient=SF,
                          fatigue_strength_exponent=B)
    np.testing.assert_allclose(once.miner_sum, (n - 0.5) / _n_f(sa) + 1.0 / _n_f(sa / 2), rtol=1e-12)


@pytest.mark.parametrize("n1,n2", [(1, 1), (3, 5), (10, 1000)])
def test_d2_block_loading(n1, n2):
    s1, s2 = 400e6, 150e6
    history = np.concatenate((_sine(s1, n1, closed=False), _sine(s2, n2, closed=False)))
    d = basquin_damage(stress=history, fatigue_strength_coefficient=SF, fatigue_strength_exponent=B, periodic=True)
    np.testing.assert_allclose(d.miner_sum, n1 / _n_f(s1) + n2 / _n_f(s2), rtol=1e-12)


def _corrected(sa, sm, correction):
    if correction is None:
        return sa
    if correction == "swt":
        smax = sm + sa
        return np.sqrt(smax * sa) if smax > 0 else 0.0
    if sm < 0:
        return sa
    if sm >= SU:
        return np.inf
    return sa / (1 - sm / SU) if correction == "goodman" else sa / (1 - (sm / SU) ** 2)


@pytest.mark.parametrize("correction", [None, "goodman", "gerber", "swt"])
@pytest.mark.parametrize("mean_fraction", [-0.3, 0.0, 0.2, 0.5])
def test_d3_mean_stress_corrections(correction, mean_fraction):
    sa, n = 200e6, 4
    sm = mean_fraction * SU
    extra = {"ultimate_tensile_strength": SU} if correction in ("goodman", "gerber") else {}
    d = basquin_damage(stress=_sine(sa, n, mean=sm, closed=False), fatigue_strength_coefficient=SF,
                       fatigue_strength_exponent=B, mean_stress_correction=correction, periodic=True, **extra)
    sar = _corrected(sa, sm, correction)
    np.testing.assert_allclose(d.miner_sum, n / _n_f(sar), rtol=1e-12)


@pytest.mark.parametrize("correction", ["goodman", "gerber"])
def test_d3_mean_at_or_above_the_ultimate_strength_is_infinite_damage(correction):
    d = basquin_damage(stress=_sine(100e6, 2, mean=1.2 * SU, closed=False), fatigue_strength_coefficient=SF,
                       fatigue_strength_exponent=B, mean_stress_correction=correction,
                       ultimate_tensile_strength=SU, periodic=True)
    assert d.miner_sum == np.inf and d.repeats_to_failure == 0.0


def test_d3_swt_without_tension_does_no_damage():
    sa = 100e6
    d = basquin_damage(stress=_sine(sa, 3, mean=-2 * sa, closed=False), fatigue_strength_coefficient=SF,
                       fatigue_strength_exponent=B, mean_stress_correction="swt", periodic=True)
    assert d.miner_sum == 0.0 and d.repeats_to_failure == np.inf


@pytest.mark.parametrize("n", [1, 6])
def test_d4_coffin_manson(n):
    ea = 2e-3
    d = coffin_manson_damage(plastic_strain=_sine(ea, n, closed=False), fatigue_ductility_coefficient=EF,
                             fatigue_ductility_exponent=C, periodic=True)
    np.testing.assert_allclose(d.miner_sum, n * 2 * (ea / EF) ** (-1 / C), rtol=1e-12)
    np.testing.assert_allclose(d.miner_sum, n / _n_f(ea, EF, C), rtol=1e-12)


@pytest.mark.parametrize("periodic", [False, True])
def test_d5_columns_are_separate_histories(periodic):
    rng = np.random.default_rng(3)
    history = rng.normal(scale=200e6, size=(80, 5))
    joint = basquin_damage(stress=history, fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           mean_stress_correction="goodman", ultimate_tensile_strength=SU, periodic=periodic)
    assert joint.miner_sum.shape == (5,) and len(joint.cycles) == 5
    for j in range(5):
        one = basquin_damage(stress=history[:, j], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                             mean_stress_correction="goodman", ultimate_tensile_strength=SU, periodic=periodic)
        assert joint.miner_sum[j] == one.miner_sum and joint.repeats_to_failure[j] == one.repeats_to_failure
        np.testing.assert_array_equal(joint.cycle_damage[j], one.cycle_damage)
        np.testing.assert_array_equal(joint.cycles[j].range, one.cycles.range)


def test_d6_thermal_cycling_of_a_restrained_bar():
    from galerkin.mesh3d import box_mesh
    from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
    E, nu, alpha, T0, dT = 200e9, 0.3, 12e-6, 300.0, 80.0
    mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
    fixed = {}
    for tag, axis in (("x0", 0), ("x1", 0), ("y0", 1), ("z0", 2)):
        fixed.update({(int(node), axis): 0.0 for node in mesh.boundary[tag]})
    time = np.arange(33.0)
    temperature_history = T0 + dT * np.sin(2 * np.pi * time / 16)
    temperature_history[[0, 8, 16, 24, 32]] = T0
    temperature_history[[4, 20]] = T0 + dT
    temperature_history[[12, 28]] = T0 - dT
    result = solve_thermoelasticity_history_3d(
        mesh, time=time, temperature=np.repeat(temperature_history[:, None], mesh.num_nodes, axis=1),
        stress_free_temperature=T0, linear_expansion_coefficient=alpha, youngs_modulus=E, poisson_ratio=nu,
        prescribed_displacement=fixed)
    stress = np.stack([step.stress for step in result.steps])          # (S, T, 3, 3)
    exact = -E * alpha * (temperature_history - T0)                    # sigma_xx, the only component
    scale = E * alpha * dT
    signed = equivalent_stress(stress=stress, measure="signed_von_mises")
    principal = equivalent_stress(stress=stress, measure="maximum_principal")
    assert signed.shape == stress.shape[:2]
    np.testing.assert_allclose(signed, np.broadcast_to(exact[:, None], signed.shape), rtol=0, atol=1e-9 * scale)
    np.testing.assert_allclose(principal, np.broadcast_to(np.maximum(exact, 0.0)[:, None], principal.shape),
                               rtol=0, atol=1e-9 * scale)
    d = basquin_damage(stress=signed, fatigue_strength_coefficient=SF, fatigue_strength_exponent=B)
    # two periods from and back to zero: (2 - 1/2) cycles of amplitude E alpha dT and two half cycles of half of it
    want = 1.5 / _n_f(scale) + 1.0 / _n_f(scale / 2)
    np.testing.assert_allclose(d.miner_sum, np.full(stress.shape[1], want), rtol=1e-9)


def test_signed_von_mises_of_simple_states():
    s = np.zeros((4, 3, 3))
    s[0, 0, 0] = 5.0                               # uniaxial tension
    s[1, 0, 0] = -5.0                              # uniaxial compression
    s[2, 0, 1] = s[2, 1, 0] = 2.0                  # pure shear: sqrt(3) tau, zero trace counts positive
    s[3] = -3.0 * np.eye(3)                        # hydrostatic: zero
    np.testing.assert_allclose(equivalent_stress(stress=s, measure="signed_von_mises"),
                               [5.0, -5.0, 2.0 * np.sqrt(3.0), 0.0], rtol=1e-15, atol=1e-15)
    np.testing.assert_allclose(equivalent_stress(stress=s, measure="maximum_principal"),
                               [5.0, 0.0, 2.0, -3.0], rtol=1e-15, atol=1e-15)


# ---- refusals ---------------------------------------------------------------------------------------------------

def test_short_series_count_nothing():
    for x in ([], [1.0], [2.0, 2.0, 2.0]):
        for periodic in (False, True):
            assert rainflow_count(x, periodic=periodic).range.size == 0
    d = basquin_damage(stress=[1e6, 1e6], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B)
    assert d.miner_sum == 0.0 and d.repeats_to_failure == np.inf


@pytest.mark.parametrize("call", [
    lambda: rainflow_count([[1.0, 2.0]]),
    lambda: rainflow_count([1.0, np.nan]),
    lambda: rainflow_count([1.0, np.inf]),
    lambda: rainflow_count([1.0, 2.0], periodic=1),
    lambda: basquin_damage(stress=np.zeros((2, 2, 2)), fatigue_strength_coefficient=SF, fatigue_strength_exponent=B),
    lambda: basquin_damage(stress=[], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=0.0),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=0.1),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=0.0, fatigue_strength_exponent=B),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           mean_stress_correction="morrow"),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           mean_stress_correction="goodman"),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           ultimate_tensile_strength=SU),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           mean_stress_correction="swt", ultimate_tensile_strength=SU),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient=SF, fatigue_strength_exponent=B,
                           mean_stress_correction="gerber", ultimate_tensile_strength=-1.0),
    lambda: coffin_manson_damage(plastic_strain=[0.0, 1e-3], fatigue_ductility_coefficient=EF,
                                 fatigue_ductility_exponent=0.5),
    lambda: coffin_manson_damage(plastic_strain=[0.0, 1e-3], fatigue_ductility_coefficient=-EF,
                                 fatigue_ductility_exponent=C),
    lambda: equivalent_stress(stress=np.zeros((2, 3)), measure="signed_von_mises"),
    lambda: equivalent_stress(stress=np.zeros((2, 3, 3)), measure="tresca"),
    lambda: equivalent_stress(stress=np.full((3, 3), np.nan), measure="maximum_principal"),
])
def test_refusals(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("call", [
    lambda: rainflow_count("1 2 3"),
    lambda: basquin_damage(stress=[1.0, 2.0], fatigue_strength_coefficient="900 MPa", fatigue_strength_exponent=B),
    lambda: basquin_damage(stress="1 MPa", fatigue_strength_coefficient=SF, fatigue_strength_exponent=B),
    lambda: coffin_manson_damage(plastic_strain=[0.0, 1e-3], fatigue_ductility_coefficient="0.3",
                                 fatigue_ductility_exponent=C),
    lambda: equivalent_stress(stress="1 Pa", measure="signed_von_mises"),
    lambda: basquin_damage([1.0, 2.0], SF, B),
])
def test_text_and_positional_quantities_are_type_errors(call):
    with pytest.raises(TypeError):
        call()
