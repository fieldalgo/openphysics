# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.crack_growth`` of a surface crack, which grows in depth and along the surface. The criteria S1 to S10 were
registered before the results (docs/packages/simcase/crack_life.md, "Surface cracks: validation"); each test names its
row and prints what it measured. ``EQUATION`` is Newman and Raju's K_I in place of the finite-element one."""
import copy
import json
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from simcase import Document, crack_life, mechanics_crack3d as c3, run, surface_crack_life as sl
from simcase.mechanics_crack3d import newman_raju
from test_crack_life import HERE, LAW, refused
from test_mechanics_crack3d import PULL, document, surface

RATIO = 0.9
THICK, WIDE = 1.0, 10.0                                        # thickness and half width of EQUATION's plate
CASES = [(1.0, 0.2, 0.9), (0.4, 0.2, 0.9)]                      # a / c and a / t at the start, beta


def EQUATION(a, c, t=THICK, b=WIDE):
    """(K_A, K_B). For a > c equations (2b), (11), (13) and (22)-(25) of NASA TM-83200; the authors give them for
    a / c <= 2, and beyond that they only serve as some smooth K."""
    if a <= c:
        return tuple(1e6 * newman_raju(a, c, t, b, np.array([np.pi / 2, 0.0])))
    r, d = c / a, a / t
    m = np.sqrt(r) * (1 + 0.04 * r) + 0.2 * r ** 4 * d ** 2 - 0.11 * r ** 4 * d ** 4
    width = np.sqrt(1 / np.cos(np.pi * c / (2 * b) * np.sqrt(d)))
    k = 1e6 * m * width * np.sqrt(np.pi * a / (1 + 1.464 * r ** 1.65))
    return float(k * np.sqrt(r)), float(k * (1.1 + 0.35 * r * d ** 2))


def law(power=3.0, load=(0.0, 1.0)):
    return dict(load_factor=np.array(load), periodic=True, reference_growth_rate=1e-11,
                reference_stress_intensity_range=1e6, paris_exponent=power)


def grown(doc, final="1.1 m", count=3, load=(0, 1), periodic=True, ratio=RATIO, law=LAW, **constants):
    data = copy.deepcopy(doc.data)
    data["materials"]["steel"].update({**law, **constants})
    data["results"] = {"crack_growth": {"final_crack_length": final, "crack_length_count": count,
                                        "load_factor": load if isinstance(load, dict) else list(load), "periodic": periodic,
                                        **({} if ratio is None else {"surface_growth_ratio": ratio})}}
    return Document.from_dict(data)


def small(**kwargs):
    return surface(**{"a": 1.0, "c": 1.0, "t": 2.1, "b": 2.1, "height": 1.2, "h": 0.21, **kwargs})


@pytest.fixture(scope="module")
def solved():
    """Every size solved: minutes, so for the slow tests alone."""
    return run(grown(small()), verbose=False)


@pytest.fixture(scope="module")
def one_solve():
    """The run with one solve. At the other sizes the front is the first one's, stretched, with K_I in proportion to
    a^0.4 c^0.1: what becomes of the K is checked on it, and that they are the solves' own in the slow tests."""
    first, solve = [], c3._solved

    def stretched(doc, mesh, seconds):
        if not first:
            first.append(solve(doc, mesh, seconds))
            return first[0]
        axes = doc.si["physics"]["crack"]["crack"]["semi_axes"]
        front = copy.copy(first[0].front)
        object.__setattr__(front, "position", front.position * [axes["x"], axes["y"], 1.0])
        for mode in ("opening", "sliding", "tearing"):
            name = mode + "_stress_intensity_factor"
            object.__setattr__(front, name, getattr(front, name) * axes["y"] ** 0.4 * axes["x"] ** 0.1)
        return SimpleNamespace(front=front, warnings=[], overlap=None)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(c3, "_solved", stretched)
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

def direct(ac, at, ratio, last=0.8, power=3.0, surface=1.0, toughness=None, t=THICK, b=WIDE):
    """(final c, repeats) by an integrator of its own, with K_B times ``surface``, up to ``toughness``."""
    def rate(x, y):
        a, c = np.exp(x), np.exp(y[0])
        deepest, at_surface = EQUATION(a, c, t, b)
        return [a / c * (ratio * surface * at_surface / deepest) ** power, a / (1e-11 * (deepest / 1e6) ** power)]

    def broken(x, y):
        deepest, at_surface = EQUATION(np.exp(x), np.exp(y[0]), t, b)
        return max(deepest, surface * at_surface) - toughness
    broken.terminal = True
    # a path along the kink of EQUATION at a = c takes seconds at 1e-10 and changes by 3e-9
    out = solve_ivp(rate, (np.log(at), np.log(last)), [np.log(at / ac), 0.0], rtol=1e-9, atol=1e-9, method="LSODA",
                    events=None if toughness is None else broken)
    return np.exp(out.y[0, -1]), out.y[1, -1]


def path(ac, at, ratio, count=6, last=0.8, power=3.0, toughness=None):
    """What ``sl.grow`` finds with the equation's K."""
    depths = at * (last / at) ** (np.arange(count) / (count - 1))
    depths[-1] = last
    return sl.path_and_life(EQUATION, depths, at / ac, ratio, law(power), toughness)


@pytest.mark.parametrize("ac, at, ratio", [*CASES, (0.6, 0.2, 1.0)])
def test_the_path_against_another_integrator(ac, at, ratio):
    """S3: 0.5 % on c and 1 % on the life at the default count of depths."""
    c, repeats = direct(ac, at, ratio)
    found = path(ac, at, ratio)
    errors = found["path_surface_half_length"][-1] / c - 1, found["life"].repeats_to_end / repeats - 1
    print(f"\nS3 a/c = {ac}: c {100 * errors[0]:.3f} %, life {100 * errors[1]:.3f} %; Heun alone c "
          f"{100 * (found['surface_half_length'][-1] / c - 1):.2f} %")
    assert abs(errors[0]) <= 0.005 and abs(errors[1]) <= 0.01
    coarse, fine = (abs(path(ac, at, ratio, n)["surface_half_length"][-1] / c - 1) for n in (11, 21))
    assert np.log2(coarse / fine) >= 1.8


@pytest.mark.parametrize("ac", [1.7, 2.2, 2.8])
@pytest.mark.parametrize("power", [3.0, 3.5, 4.0])
def test_a_crack_deeper_than_wide(ac, power):
    """S11: the surface grows many times faster than the depth at first. The thresholds of S3; and where the error is
    above 1 %, the estimate is no smaller."""
    for at in (0.15, 0.3):
        for ratio in (0.9, 1.0):
            c, repeats = direct(ac, at, ratio, power=power)
            found = path(ac, at, ratio, power=power)
            errors = found["path_surface_half_length"][-1] / c - 1, found["life"].repeats_to_end / repeats - 1
            estimate = abs(found["others"]["every other depth"] / found["life"].repeats_to_end - 1)
            print(f"\nS11 a/c = {ac}, a/t = {at}, m = {power}, beta = {ratio}: {len(found['crack_length'])} depths, c "
                  f"{100 * errors[0]:.3f} %, life {100 * errors[1]:.3f} % (estimate {100 * estimate:.2g} %)")
            assert abs(errors[0]) <= 0.005 and abs(errors[1]) <= 0.01
            assert abs(errors[1]) <= max(0.01, estimate)
            assert np.diff(np.log(found["surface_half_length"])).max() <= 1.2 * sl.LARGEST_STEP


def test_the_estimate_leaves_out_every_other_depth():
    a = np.array([0.2, 0.3, 0.45, 0.65, 0.8])
    found = sl.path_and_life(EQUATION, a, 0.2, RATIO, law(), None)
    assert np.array_equal(found["crack_length"], a)                                    # no step had to be shortened
    change = []
    for name, keep in zip(sl.EVERY_OTHER, ([0, 2, 4], [0, 1, 3, 4]), strict=True):
        near = sl.NearPath(a[keep], *(found[k][keep] for k in ("surface_half_length", "deepest_stress_intensity_factor",
                                                               "surface_stress_intensity_factor")),
                           found["sensitivity_depth"], found["sensitivity"])
        _a, half, life, _where = sl.integrate(near, a, 0.2, RATIO, 3.0, law(), None)
        assert found["others"][name] == life.repeats_to_end != found["life"].repeats_to_end
        change.append(abs(half[-1] / found["path_surface_half_length"][-1] - 1))
    assert found["half_length_change"] == max(change) > 0 and found["ends_alike"]


def test_too_many_steps_are_refused(monkeypatch):
    monkeypatch.setattr(sl, "MOST_DEPTHS", 8)
    refused(lambda: path(2.8, 0.15, 1.0, power=4.0), "E-DOMAIN", HERE, "8 depths are solved", "Start from a longer crack")


@pytest.mark.parametrize("ac, at, ratio", CASES)
def test_the_band_of_the_surface_value(ac, at, ratio):
    """S10: what K at the surface moves the life by, against direct integration: 10 % of the change."""
    found, exact = path(ac, at, ratio), direct(ac, at, ratio)[1]
    for name, surface, beta in (("surface K lower", 0.95, ratio), ("surface K higher", 1.05, ratio),
                                ("no correction", 1.0, 1.0)):
        told = found["others"][name] / found["life"].repeats_to_end - 1
        wanted = direct(ac, at, beta, surface=surface)[1] / exact - 1
        print(f"\nS10 a/c = {ac}, {name}: {100 * told:.2f} % against {100 * wanted:.2f} %")
        assert told == pytest.approx(wanted, rel=0.1)


@pytest.mark.parametrize("ac", [0.8, 1.0, 1.5])
@pytest.mark.parametrize("level", [1.25, 1.6, 2.0])
def test_the_band_where_the_surface_reaches_the_toughness(ac, level):
    """S12: the toughness is ``level`` times K_B at the start. A changed K_B also reaches it elsewhere; without
    correction the shape changes and the K that is compared with the toughness does not."""
    toughness = level * EQUATION(0.2, 0.2 / ac)[1]
    found, exact = path(ac, 0.2, RATIO, toughness=toughness), direct(ac, 0.2, RATIO, toughness=toughness)[1]
    assert found["ends_at"] == "surface" and found["life"].repeats_to_end == pytest.approx(exact, rel=0.01)
    for name, surface, beta in (("surface K lower", 0.95, RATIO), ("surface K higher", 1.05, RATIO),
                                ("no correction", 1.0, 1.0)):
        told = found["others"][name] / found["life"].repeats_to_end - 1
        wanted = direct(ac, 0.2, beta, surface=surface, toughness=toughness)[1] / exact - 1
        print(f"\nS12 a/c = {ac}, {level}, {name}: {100 * told:.2f} % against {100 * wanted:.2f} %")
        assert told == pytest.approx(wanted, rel=0.1, abs=1e-4)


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
def test_a_deep_narrow_crack_against_the_path_of_the_equation():
    """S14: a/c = 2.5, a/t from 0.25 to 0.7, m = 4: 5 % on c and 22 % on the life."""
    t, b = 4.0, 8.0
    g = run(grown(surface(c=0.4, t=t, b=b, h=0.045), final="2.8 m", count=6, law={**LAW, "paris_exponent": 4}),
            verbose=False).growth
    c, repeats = direct(2.5, 1.0, RATIO, last=2.8, power=4.0, t=t, b=b)
    errors = g.path_surface_half_length[-1] / c - 1, g.life.repeats_to_end / repeats - 1
    print(f"\nS14 {len(g.crack_length)} depths, {g.solves} solves: c {100 * errors[0]:.2f} %, life {100 * errors[1]:.2f} % "
          f"(estimate {100 * g.interval_estimate:.2g} %)")
    assert abs(errors[0]) <= 0.05 and abs(errors[1]) <= 0.22


@pytest.mark.slow
def test_a_crack_off_the_middle_of_the_width():
    """S13: a semicircle nearer to one side, whose ends differ more the nearer it is."""
    crack = dict(shape="elliptical", normal="z", position=(1.0, 0, 0), semi_axes={"x": 1.0, "y": 1.0})
    apart = []
    for side in (6.0, 2.6, 2.3):
        doc = document(crack, ((-4.0, 0, -4), (side, 2.5, 4)), min(0.1, 0.07 * (side - 1)), {}, PULL)
        front = run(doc, verbose=False).front
        apart.append(sl.two_points(front, (1.0, 0, 0), 1, 0, 1.0, 1.0, crack_life.vertices_used(front))[3])
    print(f"\nS13 {np.round(100 * np.array(apart), 2)} %")
    assert apart[0] < 0.005 < apart[1] < crack_life.EVEN < apart[2]
    refused(lambda: crack_life.grow(grown(doc), SimpleNamespace(front=front), [], None), "E-DOMAIN", HERE,
            "at the two ends")


@pytest.mark.slow
def test_a_small_semicircle_stays_one():
    """S5: with 0.9 in a thick, wide plate, a/t from 0.1 to 0.2: a/c from 0.95 to 1.05."""
    g = run(grown(surface(c=1.0, t=10.0, b=10.0, h=0.1), final="2 m", count=3), verbose=False).growth
    shape = g.path_crack_length / g.path_surface_half_length
    print(f"\nS5 a/c from {shape.min():.3f} to {shape.max():.3f}, at the end {shape[-1]:.3f}")
    assert shape.min() >= 0.95 and shape.max() <= 1.05


@pytest.mark.slow
def test_twice_the_intervals_change_less_than_the_estimate(solved):
    """S7."""
    fine, g = run(grown(small(), count=5), verbose=False).growth, solved.growth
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


def test_the_table_begins_with_the_front_of_the_run(one_solve):
    g = one_solve.growth
    assert g.crack_length == pytest.approx([1.0, 1.1 ** 0.5, 1.1], rel=1e-15) and g.surface_half_length[0] == 1.0
    assert (g.deepest_stress_intensity_factor[0], g.surface_stress_intensity_factor[0]) == _two_points(
        one_solve.front, 1.0, 1.0)
    assert g.solves == 2 * 2 + 3                                # and the document's own


@pytest.mark.slow
def test_the_table_is_separate_documents(solved):
    """S6, bit for bit; the first also without ``results.crack_growth``."""
    g = solved.growth
    for i in range(3):
        a, c, h = (float(v[i]) for v in (g.crack_length, g.surface_half_length, g.element_size))
        front = run(small(a=a, c=c, h=h), verbose=False).front
        assert (g.deepest_stress_intensity_factor[i], g.surface_stress_intensity_factor[i]) == _two_points(front, a, c)
        if i == 0:
            assert np.array_equal(front.opening_stress_intensity_factor, solved.front.opening_stress_intensity_factor,
                                  equal_nan=True)


def test_the_log_the_summary_and_the_files(one_solve, tmp_path):
    one_solve.save(tmp_path / "out")
    g, log = one_solve.growth, "\n".join(one_solve.log)
    s = json.loads((tmp_path / "out" / "summary.json").read_text())["crack_growth"]
    n = g.life.repeats_to_end
    assert s["status"] == "final_length" and s["repeats_to_end"]["value"] == n and s["ends_at"] is None
    assert s["final_surface_half_length"]["value"] == pytest.approx(g.path_surface_half_length[-1], rel=1e-12)
    assert s["repeats_to_end_with_surface_k_higher"]["value"] < n < s["repeats_to_end_with_surface_k_lower"]["value"]
    assert s["repeats_to_end_without_surface_correction"]["value"] < n
    near = sl.NearPath(g.crack_length, g.surface_half_length, g.deepest_stress_intensity_factor,
                       g.surface_stress_intensity_factor, g.sensitivity_depth, g.sensitivity)
    for name, model, beta in (("with_surface_k_lower", near.with_surface(0.95), RATIO),
                              ("with_surface_k_higher", near.with_surface(1.05), RATIO),
                              ("without_surface_correction", near, 1.0)):
        life = sl.integrate(model, g.crack_length, 1.0, beta, 3.0, law(), None)[2]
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
    (lambda: grown(small(c=0.33), "1.1 m"), "E-DOMAIN", HERE, ("3.03 times as deep", "up to 3 times")),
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


def test_a_path_out_of_the_box_and_loads_that_close_the_crack_are_refused(one_solve):
    never = lambda *_a: pytest.fail("solved")
    # K_B is overstated by a factor of 3, so the crack runs along the surface into the side
    refused(lambda: crack_life.grow(grown(small(b=1.4, h=0.1), final="1.5 m", ratio=3.0), one_solve, [], never), "E-DOMAIN", HERE,
            "at the depth", "the half length at the surface is")
    front = copy.copy(one_solve.front)
    object.__setattr__(front, "opening_stress_intensity_factor", -front.opening_stress_intensity_factor)
    closed = type("Run", (), {"front": front})
    refused(lambda: crack_life.grow(grown(small()), closed, [], never), "E-DOMAIN", HERE, "close the crack")


def _semicircle(k, tilt=0.0):
    """The front of a whole semicircular crack of radius 1 (depth along y) with K_I ``k`` along it, higher by the part
    ``tilt`` at the end x > 0 and lower at the other."""
    angle = np.pi * np.arange(17) / 16
    ends = np.isin(np.arange(17), [0, 16])
    opening = k * (1 + tilt * np.cos(angle))
    opening[ends] = np.nan
    return SimpleNamespace(position=np.column_stack([np.cos(angle), np.sin(angle), 0 * angle]), front_end=ends,
                           on_symmetry_plane=np.zeros(17, bool), opening_stress_intensity_factor=opening[None],
                           sliding_stress_intensity_factor=0 * opening[None],
                           tearing_stress_intensity_factor=0 * opening[None])


def test_both_ends_of_a_whole_crack_count():
    """The K_I at the surface is the mean of the two ends, and their difference is told."""
    front = _semicircle(2e6, 0.02)
    half = lambda side: np.flatnonzero((side * front.position[:, 0] > 1e-9) | (np.arange(17) == 8))
    used = crack_life.vertices_used(front)
    ends = []
    for side in (1, -1):
        i = [v for v in half(side) if used[v]]
        ends.append(sl.surface_opening(np.arcsin(np.clip(front.position[i, 1], 0, 1)),
                                       front.opening_stress_intensity_factor[0][i], 1.0)[0])
    assert ends[0] > 1.005 * ends[1]
    deepest, mean, _pull, apart = sl.two_points(front, (0, 0, 0), 1, 0, 1.0, 1.0, used)
    assert deepest == pytest.approx(2e6, rel=1e-12) and mean == pytest.approx(np.mean(ends), rel=1e-12)
    assert mean == pytest.approx(2e6, rel=1e-12) and apart == pytest.approx(0.04, rel=1e-9)       # 2 % up, 2 % down


def test_ends_that_grow_at_other_rates_and_mixed_modes_are_refused(monkeypatch):
    """S13, and K_II and K_III, on a made front: the crack in the middle of a whole plate."""
    doc = grown(small(half=False))
    solve = lambda *_a: pytest.fail("solved")
    refused(lambda: crack_life.grow(doc, SimpleNamespace(front=_semicircle(2e6, 0.026)), [], solve), "E-DOMAIN", HERE,
            "at the two ends", "middle of the width")
    for mode in ("sliding", "tearing"):
        for part, words in ((0.06, "K_II or K_III reaches 6 %"), (0.04, "solved")):
            front = _semicircle(2e6)
            getattr(front, mode + "_stress_intensity_factor")[0][5] = -part * 2e6
            run_ = SimpleNamespace(front=front)
            if part > 0.05:
                refused(lambda: crack_life.grow(doc, run_, [], solve), "E-DOMAIN", HERE, words)
            else:
                with pytest.raises(pytest.fail.Exception, match=words):
                    crack_life.grow(doc, run_, [], solve)


def test_a_large_estimate_is_warned_about(one_solve):
    g = copy.copy(one_solve.growth)
    n = g.life.repeats_to_end
    g.ends_alike, g.half_length_change = True, 0.0
    for name in sl.EVERY_OTHER:                                                 # either half of the depths
        g.others = {**g.others, **dict.fromkeys(sl.EVERY_OTHER, n), name: 1.02 * n}
        told, = g.warnings
        assert "life changes by 2 %" in told and "crack_length_count" in told
    g.others = {**g.others, **dict.fromkeys(sl.EVERY_OTHER, n)}
    assert g.warnings == []
    g.half_length_change = 0.02
    assert "the half length changes by 2 %" in g.warnings[0]
    g.half_length_change, g.ends_alike = 0.0, False
    assert "ends in another way" in g.warnings[0] and "ends in another way" in g.lines()[-1]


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
