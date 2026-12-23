# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.crack_growth`` of a surface crack, which grows in depth and along the surface. The criteria S1 to S10 were
registered before the results (docs/packages/simcase/crack_life.md, "Surface cracks: validation"); each test names its
row and prints what it measured. ``EQUATION`` is Newman and Raju's K_I in place of the finite-element one."""
import copy
import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from simcase import Document, crack_life, run, surface_crack_life as sl
from simcase.mechanics_crack3d import newman_raju
from test_crack_life import HERE, LAW, refused
from test_mechanics_crack3d import surface

RATIO = 0.9
THICK, WIDE = 1.0, 10.0                                        # thickness and half width of EQUATION's plate
CASES = [(1.0, 0.2, 0.9), (0.4, 0.2, 0.9)]                      # a / c and a / t at the start, beta


def EQUATION(a, c):
    return tuple(1e6 * newman_raju(a, c, THICK, WIDE, np.array([np.pi / 2, 0.0])))


def law(power=3.0, load=(0.0, 1.0)):
    return dict(load_factor=np.array(load), periodic=True, reference_growth_rate=1e-11,
                reference_stress_intensity_range=1e6, paris_exponent=power)


def grown(doc, final="1.1 m", count=3, load=(0, 1), periodic=True, ratio=RATIO, **constants):
    data = copy.deepcopy(doc.data)
    data["materials"]["steel"].update({**LAW, **constants})
    data["results"] = {"crack_growth": {"final_crack_length": final, "crack_length_count": count,
                                        "load_factor": load if isinstance(load, dict) else list(load), "periodic": periodic,
                                        **({} if ratio is None else {"surface_growth_ratio": ratio})}}
    return Document.from_dict(data)


def small(**kwargs):
    return surface(**{"a": 1.0, "c": 1.0, "t": 2.1, "b": 2.1, "height": 1.2, "h": 0.21, **kwargs})


@pytest.fixture(scope="module")
def grew():
    return run(grown(small()), verbose=False)


# ---- the extrapolation -----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ac, at", [(1.0, 0.2), (0.6, 0.4), (0.4, 0.6), (0.21, 0.8)])
def test_the_extrapolation_reproduces_the_equation_it_takes_its_shape_from(ac, at):
    angle = np.linspace(0, np.pi / 2, 9)
    k = newman_raju(1.0, 1 / ac, 1 / at, 5 / ac, angle)
    value, pull = sl.surface_opening(angle[2:], k[2:], ac)
    assert value == pytest.approx(k[0], rel=1e-12)
    moved = k.copy()
    moved[2] *= 1.01
    assert sl.surface_opening(angle[2:], moved[2:], ac)[0] / value - 1 == pytest.approx(0.01 * pull, rel=1e-9)
    assert 2.5 < pull < 4


@pytest.mark.slow
@pytest.mark.parametrize("ac, at", [(1.0, 0.2), (0.6, 0.4), (0.4, 0.6)])
def test_the_surface_value_follows_the_shape_and_size_of_the_equation(ac, at):
    """S1 and S2. No independent evidence of K at the surface: the shape of the fit is the equation's."""
    exact, found = newman_raju(1.0, 1 / ac, 1 / at, 5 / ac, np.array([0.0]))[0] * 1e6, []
    for h in (1 / 10, 1 / 14):
        front = run(surface(c=1 / ac, t=1 / at, b=5 / ac, h=h), verbose=False).front
        found.append(sl.two_points(front, (0, 0, 0), 1, 0, 1.0, 1 / ac, crack_life.vertices_used(front))[1])
    errors, change = np.array(found) / exact - 1, found[1] / found[0] - 1
    print(f"\nS1 a/c = {ac}, a/t = {at}: {100 * errors[0]:.2f}, {100 * errors[1]:.2f} %; S2 {100 * change:.2f} %")
    assert np.abs(errors).max() <= 0.05 and abs(change) <= 0.02


# ---- S3, S7 and S10 with the equation's K: the path alone -------------------------------------------------------------

def direct(ac, at, ratio, last=0.8, power=3.0):
    """(final c, repeats) by an integrator of its own."""
    def rate(x, y):
        a, c = np.exp(x), np.exp(y[0])
        deepest, at_surface = EQUATION(a, c)
        return [a / c * (ratio * at_surface / deepest) ** power, a / (1e-11 * (deepest / 1e6) ** power)]
    out = solve_ivp(rate, (np.log(at), np.log(last)), [np.log(at / ac), 0.0], rtol=1e-10, atol=1e-10, method="DOP853")
    return np.exp(out.y[0, -1]), out.y[1, -1]


def path(ac, at, ratio, count=6, last=0.8, power=3.0):
    """(final c, repeats) for the ratios asked, as ``sl.grow`` finds them, on ``count`` solved depths; and Heun's c."""
    a, start = at * (last / at) ** (np.arange(count) / (count - 1)), at / ac
    c, deepest, at_surface = sl.heun(EQUATION, a, start, ratio, power)
    three = [0, (count - 1) // 2, count - 1]
    powers = [[np.log(new / old) / np.log1p(sl.NUDGE) for new, old in zip(
        EQUATION(a[i], c[i] * (1 + sl.NUDGE)), (deepest[i], at_surface[i]))] for i in three]
    near = sl.NearPath(a, c, deepest, at_surface, a[three], powers)

    def on(factor):
        _a, half, life, _where = sl.integrate(near, a, start, ratio * factor, power, law(power), None)
        return half[-1], life.repeats_to_end
    return on, c[-1]


@pytest.mark.parametrize("ac, at, ratio", [*CASES, (0.6, 0.2, 1.0)])
def test_the_path_against_another_integrator(ac, at, ratio):
    """S3: 0.5 % on c and 1 % on the life at the default count of depths."""
    c, repeats = direct(ac, at, ratio)
    on, heun = path(ac, at, ratio)
    errors = np.array(on(1.0)) / (c, repeats) - 1
    print(f"\nS3 a/c = {ac}: c {100 * errors[0]:.3f} %, life {100 * errors[1]:.3f} %; Heun alone c {100 * (heun / c - 1):.2f} %")
    assert abs(errors[0]) <= 0.005 and abs(errors[1]) <= 0.01
    coarse, fine = (abs(path(ac, at, ratio, n)[1] / c - 1) for n in (11, 21))
    assert np.log2(coarse / fine) >= 1.8


@pytest.mark.parametrize("ac, at, ratio", CASES)
def test_the_band_of_the_surface_value(ac, at, ratio):
    """S10: what K at the surface moves the life by, against direct integration: 10 % of the change."""
    on, _heun = path(ac, at, ratio)
    base, exact = on(1.0)[1], direct(ac, at, ratio)[1]
    for factor in (0.95, 1.05, 1 / ratio):
        found, wanted = on(factor)[1] / base - 1, direct(ac, at, ratio * factor)[1] / exact - 1
        print(f"\nS10 a/c = {ac}, K_B x {factor:.3f}: {100 * found:.2f} % against {100 * wanted:.2f} %")
        assert found == pytest.approx(wanted, rel=0.1)


def test_the_toughness_may_be_reached_at_the_surface_first():
    a = np.array([1.0, 1.5, 2.0])
    deepest, at_surface = np.array([1e6, 1.2e6, 1.4e6]), np.array([1.1e6, 1.5e6, 2.0e6])
    whole, _where = sl.life_of(a, deepest, at_surface, law(), None)
    assert whole.status == "final_length"
    level = float(np.sqrt(1.1e6 * 1.5e6))                      # half way in ln a between the first two depths
    life, where = sl.life_of(a, deepest, at_surface, law(), level)
    assert (life.status, where) == ("fracture", "surface")
    assert life.final_crack_length == pytest.approx(1.5 ** 0.5, rel=1e-12)
    assert 0 < life.repeats_to_end < whole.repeats_to_end
    assert life.repeats_to_end == pytest.approx(_repeats_to(a, deepest, life.final_crack_length), rel=1e-12)
    at_once, where = sl.life_of(a, deepest, at_surface, law(), 1.05e6)
    assert (at_once.status, at_once.repeats_to_end, where) == ("fracture", 0.0, "surface")
    deep, where = sl.life_of(a, deepest, 0.5 * at_surface, law(), 1.3e6)
    assert (deep.status, where) == ("fracture", "deepest")
    # twice the load reaches the same toughness as half of it
    twice, where = sl.life_of(a, deepest, at_surface, law(load=(0.0, 2.0)), 2 * level)
    assert where == "surface" and twice.final_crack_length == pytest.approx(life.final_crack_length, rel=1e-12)


def _repeats_to(a, k, depth):
    from galerkin.crack_growth import crack_growth_life
    return crack_growth_life(crack_length=[a[0], depth], stress_intensity_factor=[k[0], np.exp(np.interp(
        np.log(depth), np.log(a), np.log(k)))], **law()).repeats_to_end


# ---- S4, S5 and S7 with the run's own K --------------------------------------------------------------------------------

@pytest.mark.slow
def test_a_surface_crack_against_the_path_of_the_equation():
    """S4: a/c = 0.6, a/t from 0.2 to 0.6: 5 % on c and 16 % on the life."""
    t, b = 5.0, 5 / 0.6
    g = run(grown(surface(c=1 / 0.6, t=t, b=b, h=0.1), final="3 m", count=6), verbose=False).growth
    a = np.linspace(0, 1, 2001)
    a = 3.0 ** a
    k = lambda x, c: tuple(1e6 * newman_raju(x, c, t, b, np.array([np.pi / 2, 0.0])))
    c, deepest, at_surface = sl.heun(k, a, 1 / 0.6, RATIO, 3.0)
    life, _where = sl.life_of(a, deepest, at_surface, law(), None)
    errors = g.path_surface_half_length[-1] / c[-1] - 1, g.life.repeats_to_end / life.repeats_to_end - 1
    print(f"\nS4 c {100 * errors[0]:.2f} %, life {100 * errors[1]:.2f} %; a/c at the end {3 / c[-1]:.3f}; K_B "
          f"{np.round(100 * (g.surface_stress_intensity_factor / [k(x, y)[1] for x, y in zip(g.crack_length, g.surface_half_length)] - 1), 2)} %")
    assert abs(errors[0]) <= 0.05 and abs(errors[1]) <= 0.16


@pytest.mark.slow
def test_a_small_semicircle_stays_one():
    """S5: with 0.9 in a thick, wide plate, a/t from 0.1 to 0.2: a/c from 0.95 to 1.05."""
    g = run(grown(surface(c=1.0, t=10.0, b=10.0, h=0.1), final="2 m", count=3), verbose=False).growth
    shape = g.path_crack_length / g.path_surface_half_length
    print(f"\nS5 a/c from {shape.min():.3f} to {shape.max():.3f}, at the end {shape[-1]:.3f}")
    assert shape.min() >= 0.95 and shape.max() <= 1.05


@pytest.mark.slow
def test_twice_the_intervals_change_less_than_the_estimate(grew):
    """S7."""
    fine, g = run(grown(small(), count=5), verbose=False).growth, grew.growth
    life = abs(fine.life.repeats_to_end / g.life.repeats_to_end - 1)
    half = abs(fine.path_surface_half_length[-1] / g.path_surface_half_length[-1] - 1)
    print(f"\nS7 life {100 * life:.3g} % against {100 * g.interval_estimate:.3g} %, c {100 * half:.3g} % against "
          f"{100 * g.half_length_change:.3g} %")
    assert life <= g.interval_estimate and half <= g.half_length_change


# ---- S6 and S8 -----------------------------------------------------------------------------------------------------------

def _two_points(front, a, c):
    """K_A and K_B of half a crack in the plane y, x, found here."""
    k = front.opening_stress_intensity_factor[0]
    angle = np.arctan2(np.abs(front.position[:, 1]) / a, np.abs(front.position[:, 0]) / c)
    order = np.argsort(angle)
    assert np.isnan(k[order[0]]) and angle[order[-1]] == np.pi / 2
    used = np.sort(order[2:])
    return k[order[-1]], sl.surface_opening(angle[used], k[used], a / c)[0]


def test_the_table_begins_with_the_front_of_the_run(grew):
    g = grew.growth
    assert g.crack_length == pytest.approx([1.0, 1.1 ** 0.5, 1.1], rel=1e-15) and g.surface_half_length[0] == 1.0
    assert (g.deepest_stress_intensity_factor[0], g.surface_stress_intensity_factor[0]) == _two_points(
        grew.front, 1.0, 1.0)
    assert g.solves == 2 * 2 + 3                                # and the document's own


@pytest.mark.slow
def test_the_table_is_separate_documents(grew):
    """S6, bit for bit; the first also without ``results.crack_growth``."""
    g = grew.growth
    for i in range(3):
        a, c, h = (float(v[i]) for v in (g.crack_length, g.surface_half_length, g.element_size))
        front = run(small(a=a, c=c, h=h), verbose=False).front
        assert (g.deepest_stress_intensity_factor[i], g.surface_stress_intensity_factor[i]) == _two_points(front, a, c)
        if i == 0:
            assert np.array_equal(front.opening_stress_intensity_factor, grew.front.opening_stress_intensity_factor,
                                  equal_nan=True)


def test_the_log_the_summary_and_the_files(grew, tmp_path):
    grew.save(tmp_path / "out")
    g, log = grew.growth, "\n".join(grew.log)
    s = json.loads((tmp_path / "out" / "summary.json").read_text())["crack_growth"]
    n = g.life.repeats_to_end
    assert s["status"] == "final_length" and s["repeats_to_end"]["value"] == n and s["ends_at"] is None
    assert s["final_surface_half_length"]["value"] == pytest.approx(g.path_surface_half_length[-1], rel=1e-12)
    assert s["repeats_to_end_with_surface_k_higher"]["value"] < n < s["repeats_to_end_with_surface_k_lower"]["value"]
    assert s["repeats_to_end_without_surface_correction"]["value"] < n
    near = sl.NearPath(g.crack_length, g.surface_half_length, g.deepest_stress_intensity_factor,
                       g.surface_stress_intensity_factor, g.sensitivity_depth, g.sensitivity)
    for name, factor in (("with_surface_k_lower", 0.95 * RATIO), ("with_surface_k_higher", 1.05 * RATIO),
                         ("without_surface_correction", 1.0)):
        life = sl.integrate(near, g.crack_length, 1.0, factor, 3.0, law(), None)[2]
        assert s["repeats_to_end_" + name]["value"] == pytest.approx(life.repeats_to_end, rel=1e-12), name
    assert "no independent value" in s["surface_stress_intensity_factor_note"] and "no independent value" in log
    assert "semi-ellipse" in s["assumption"] and s["assumption"] in log and "aluminium" in s["surface_growth_ratio_note"]
    pull = s["percent_on_surface_k_for_one_percent_at_the_nearest_vertex"]
    assert 2.5 < pull < 4 and s["percent_on_surface_growth_rate_for_one_percent_at_the_nearest_vertex"] == pytest.approx(
        100 * ((1 + pull / 100) ** 3 - 1))
    with np.load(tmp_path / "out" / "fields.npz") as f:
        assert np.array_equal(f["table_surface_half_length"], g.surface_half_length)
        assert np.array_equal(f["table_surface_opening_stress_intensity_factor"], g.surface_stress_intensity_factor)
        assert f["life_surface_half_length"][[0, -1]] == pytest.approx([1.0, g.path_surface_half_length[-1]], rel=1e-12)
        assert len(f["life_load_repeats"]) == len(f["life_crack_length"]) == len(f["life_surface_half_length"])
        assert "table_mean_opening_stress_intensity_factor" not in f


@pytest.mark.parametrize("make, code, path, words", [
    (lambda: grown(small(), ratio=None), "E-KEY-MISSING", "surface_growth_ratio",
     ("0.9 is", "0.9 + 0.2 R^2 - 0.1 R^4", "aluminium", "1 means no correction")),
    (lambda: grown(small(), final="1.69 m"), "E-DOMAIN", "final_crack_length", ("0.8 of the thickness",)),
    (lambda: grown(small(), final="0.9 m"), "E-DOMAIN", "final_crack_length", ("above the crack's own length",)),
    (lambda: grown(small(), load={"values": [0, 1, 0.5, 1]}), "E-CONTRACT", "load_factor", ("one load ratio",)),
    (lambda: grown(small(), threshold_stress_intensity_range="1 MPa m^(1/2)"), "E-CONTRACT",
     "materials.steel.threshold_stress_intensity_range", ("not taken for a surface crack",)),
    (lambda: grown(small(), walker_exponent=0.5), "E-CONTRACT", "materials.steel.walker_exponent",
     ("not taken for a surface crack",)),
])
def test_refused_documents(make, code, path, words):
    refused(make, code, path, *words)


def test_the_ratio_is_refused_where_no_surface_slows_the_crack():
    from test_mechanics_crack3d import circle, through
    refused(lambda: grown(through(h=0.1), "0.6 m"), "E-CONTRACT", "surface_growth_ratio", "surface crack only")
    refused(lambda: grown(circle(), "2 m"), "E-CONTRACT", "surface_growth_ratio", "surface crack only")


def test_histories_of_one_load_ratio():
    assert sl.one_load_ratio([0, 1], True) and sl.one_load_ratio([-1, 1, -0.5, 1], True)       # cut at zero: all R = 0
    assert sl.one_load_ratio([0.5, 1, 0.5, 1], True) and not sl.one_load_ratio([0.5, 1, 0, 1], True)


def test_a_path_out_of_the_box_and_loads_that_close_the_crack_are_refused(grew):
    never = lambda *_a: pytest.fail("solved")
    # K_B is overstated by a factor of 3, so the crack runs along the surface into the side
    refused(lambda: crack_life.grow(grown(small(), final="1.5 m", ratio=3.0), grew, [], never), "E-DOMAIN", HERE,
            "at the depth", "the half length at the surface is")
    front = copy.copy(grew.front)
    object.__setattr__(front, "opening_stress_intensity_factor", -front.opening_stress_intensity_factor)
    closed = type("Run", (), {"front": front})
    refused(lambda: crack_life.grow(grown(small()), closed, [], never), "E-DOMAIN", HERE, "close the crack")


def test_lengths_scale_out_of_the_path():
    """S8, of everything but the solves, whose scaling is C6."""
    def scaled(unit):
        k = lambda a, c: tuple(v * unit ** 0.5 for v in EQUATION(a / unit, c / unit))
        a = unit * 0.2 * 4 ** (np.arange(6) / 5)
        c, deepest, at_surface = sl.heun(k, a, 0.4 * unit, RATIO, 3.0)
        near = sl.NearPath(a, c, deepest, at_surface, a[[0, 2, 5]], np.full((3, 2), 0.3))
        rule = {**law(), "reference_growth_rate": 1e-11 * unit, "reference_stress_intensity_range": 1e6 * unit ** 0.5}
        _a, half, life, _where = sl.integrate(near, a, 0.4 * unit, RATIO, 3.0, rule, None)
        return [half[-1] / unit, life.repeats_to_end]
    for unit in (1e-9, 1e3):
        assert scaled(unit) == pytest.approx(scaled(1.0), rel=1e-9)
