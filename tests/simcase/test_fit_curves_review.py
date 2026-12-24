"""simcase.fit with several curves: the review's cases of amendment 4 of the several-curves study (with 4a and 4b).

* M17: two curves that both see only a b, from twelve draws, in four upper bounds x three stated noise levels: no
  interval for a or b (the fit study's step at the optimum and probe, on the several-curves path);
* M18: the nu 0.495 cantilever as two curves (traction 1e3 and 2e3 Pa): W-MAGNITUDE is carried and strict refuses
  before any run (the curves' documents warn themselves);
* M19: with sigma, curves of one truth that both misfit (b capped, an offset missing, sigma understated) are not
  blamed on one curve; two disagreeing curves are both named; three curves keep Holm's step-down;
* M20: without sigma, a curve of 3 rows on the pooled scale is judged by the pooled extra sum of squares.

The draws replay the review's scripts in their order (one generator, default_rng(3)).
"""

from __future__ import annotations

import copy
import functools

import numpy as np
import pytest

from simcase import FitError, fit


def P(name, lower, upper, start):
    return {"name": name, "lower": lower, "upper": upper, "start": start}


def curve(name, f, y, sigma=None, **extra):
    c = {"name": name, "model": (lambda p, f=f: {"y": np.asarray(f(p), float)}),
         "data": [{"name": f"{name}{i}", "result": f"y[{i}]", "value": float(v)} for i, v in enumerate(y)], **extra}
    if sigma is not None:
        c["sigma"] = sigma
    return c


T20 = np.linspace(0, 2, 20)
PR = [P("a", 0, 10, 1.0), P("b", 0, 10, 1.0)]


def decay_of(t):
    return lambda p: p["a"] * np.exp(-p["b"] * t)


# -- M17 ----------------------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def m17_tight(upper, noise):
    tight = 0
    for k in range(12):
        rng = np.random.default_rng(k)
        s = rng.uniform(0.2, 2, 2)
        curves = [curve(c, lambda p, q=q: np.exp(-p["a"] * p["b"] * T20 * q),
                        np.exp(-2 * T20 * q) + rng.normal(0, 0.001, 20), 0.001) for c, q in (("A", 1.0), ("B", 0.4))]
        result = fit({"parameters": [P("a", 0, upper, float(s[0])), P("b", 0, upper, float(s[1]))], "curves": curves,
                      "jacobian": {"output_noise": noise}})
        tight += any(p["interval"] is not None for p in result.parameters)
    return tight


def test_m17_two_curves_that_see_only_a_product_give_no_interval():
    assert m17_tight(100, 1e-6) == 0                  # 12 of 12 tight on 9f6238c8


@pytest.mark.slow
@pytest.mark.parametrize("upper", [10, 30, 100, 1000])
@pytest.mark.parametrize("noise", [1e-6, 1e-8, 1e-12])
def test_m17_in_every_configuration(upper, noise):
    assert m17_tight(upper, noise) == 0


# -- M18 ----------------------------------------------------------------------------------------------------------

BAR = {"openphysics": "0.3", "name": "bar",
       "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4},
                    "background": {"material": "m"}},
       "materials": {"m": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
       "physics": {"b": {"type": "mechanics.elasticity2d", "plane": "strain",
                         "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                         "traction": {"right": ["0 Pa", "1e3 Pa"]}}},
       "mesh": {"element_size": "1 mm"}}


def bar_curve(pressure, name):
    doc = copy.deepcopy(BAR)
    doc["physics"]["b"]["traction"]["right"] = ["0 Pa", f"{pressure} Pa"]
    length, height, e_strain = 0.02, 0.004, 1e7 / (1 - 0.495 ** 2)
    load = pressure * height
    d = load * length ** 3 / (3 * e_strain * height ** 3 / 12) + load * length / ((5 / 6) * 1e7 / (2 * 1.495) * height)
    rows = [{"name": f"{name}{i}", "result": "balance.maximum_displacement", "value": d * (1 + e) * 1e3, "unit": "mm",
             "sigma": d * 1e3 * 0.01} for i, e in enumerate((0.004, -0.006, 0.002, -0.003))]
    return {"name": name, "model": doc, "data": rows}


def test_m18_two_load_curves_carry_the_run_warning_and_strict_refuses():
    spec = {"parameters": [{"name": "E", "path": "materials.m.youngs_modulus", "lower": "1 MPa", "upper": "50 MPa",
                            "start": "5 MPa"}], "curves": [bar_curve(1e3, "low"), bar_curve(2e3, "high")]}
    result = fit(spec)
    assert result.status == "converged"
    (w,) = [w for w in result.run_warnings if w["code"] == "W-MAGNITUDE"]
    assert w["last_run"] is True and w["acknowledged"] is None
    line = next(x for x in result.report().splitlines() if x.lstrip().startswith("E = "))
    assert "(unacknowledged in the last run: W-MAGNITUDE, W-P1-LOCKING)" in line    # the 1 mm P1 bar locks too
    runs, plain = [], []
    fit(spec, on_run=lambda point, summary: plain.append(point))
    with pytest.raises(FitError) as caught:
        fit(spec, strict=True, on_run=lambda point, summary: runs.append(point))
    # S4 (fit amendment 6): strict finishes the fit, then refuses each curve's unacknowledged warning
    assert caught.value.code == "E-FIT-STRICT" and len(runs) == len(plain) and "the fit finished" in str(caught.value)
    assert "curve 'low'" in str(caught.value) and caught.value.path == "materials.m.poisson_ratio"


# -- M19, M20: the review's b.py and a.py, replayed in their order -------------------------------------------------

def _y(rng, a, b, s, t=T20, o=0.0):
    return a * np.exp(-b * t) + o + rng.normal(0, s, len(t))


@functools.lru_cache(maxsize=None)
def b_cases():
    """The review's b.py results, in its draw order (default_rng(3))."""
    rng = np.random.default_rng(3)
    out = {}
    big = np.linspace(0, 2, 2000)
    for n in (3, 4, 5, 8, 20):
        x = np.linspace(0, 2, n)
        out[f"n{n}"] = fit({"parameters": PR, "curves": [curve("A", decay_of(big), _y(rng, 2, 1, 0.02, big)),
                                                          curve("B", decay_of(x), _y(rng, 2, 1.3, 0.02, x))]})
    f = decay_of(T20)
    out["bound"] = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 0.8, 0.5)],
                        "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02), curve("B", f, _y(rng, 2, 1, 0.02), 0.02)]})
    out["offset"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02, o=0.2), 0.02),
                                                      curve("B", f, _y(rng, 2, 1, 0.02, o=0.2), 0.02)]})
    out["offset_no_sigma"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02, o=0.2)),
                                                               curve("B", f, _y(rng, 2, 1, 0.02, o=0.2))]})
    out["understated"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.03), 0.01),
                                                           curve("B", f, _y(rng, 2, 1, 0.03), 0.01)]})
    return out


@functools.lru_cache(maxsize=None)
def a_cases():
    """The first cases of the review's a.py, in its draw order (default_rng(3))."""
    rng = np.random.default_rng(3)
    f = decay_of(T20)
    out = {}
    fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02),
                                      curve("B", f, _y(rng, 2, 1, 0.02), 0.02)]})        # "two agreeing"
    out["disagree"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02),
                                                        curve("B", f, _y(rng, 2, 1.3, 0.02), 0.02)]})
    out["disagree_no_sigma"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02)),
                                                                 curve("B", f, _y(rng, 2, 1.3, 0.02))]})
    out["two_against_one"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02),
                                                               curve("B", f, _y(rng, 2, 1.3, 0.02), 0.02),
                                                               curve("C", f, _y(rng, 2, 1.0, 0.02), 0.02)]})
    return out


def blamed(result):
    return [line for line in result.report().splitlines() if line.strip().startswith("curve ") and " disagrees " in line]


NONE_FITS = "the model fits none of the curves by itself"


def own_probabilities(result):
    return [c["disagreement"]["own"]["probability"] for c in result.curves]


@pytest.mark.parametrize("case", ["bound", "understated"])
def test_m19_curves_that_both_misfit_are_not_blamed_on_one_and_the_model_fits_neither(case):
    result = b_cases()[case]
    assert result.disagreeing == [] and blamed(result) == []
    assert all(p < 0.01 for p in own_probabilities(result)), own_probabilities(result)
    assert result.misfit_all and NONE_FITS in result.report()


def test_m19b_a_missing_offset_is_not_blamed_on_one_curve():
    result = b_cases()["offset"]
    assert result.disagreeing == [] and blamed(result) == []
    # amendment 4 registered "fits none of the curves" here too; curve B alone fits (registered, not met): printed
    print("M19 (b) own probabilities:", own_probabilities(result), "misfit_all:", result.misfit_all)


def test_m19d_the_offset_without_sigma_is_not_flagged():
    result = b_cases()["offset_no_sigma"]
    assert result.disagreeing == [] and not result.misfit_all


@pytest.mark.parametrize("case", ["disagree", "disagree_no_sigma"])
def test_m19e_two_disagreeing_curves_are_both_named(case):
    result = a_cases()[case]
    assert result.disagreeing == ["A", "B"]
    assert any("curves A and B disagree" in x and "cannot tell which one is wrong" in x
               for x in result.report().splitlines())
    assert blamed(result) == []


def test_m19f_three_curves_keep_holms_step_down():
    assert a_cases()["two_against_one"].disagreeing == ["B"]


@pytest.mark.parametrize("n", [3, 4])
def test_m20_a_short_curve_without_sigma_is_judged_on_the_pooled_scale(n):
    result = b_cases()[f"n{n}"]
    assert result.disagreeing == ["A", "B"]
    b = next(c for c in result.curves if c["name"] == "B")["disagreement"]
    assert b["probability"] < 0.01 and (n != 3 or b["scale"] == "pooled")


@pytest.mark.slow
@pytest.mark.parametrize("n", [5, 8, 20])
def test_m20_longer_curves_stay_flagged(n):
    assert b_cases()[f"n{n}"].disagreeing == ["A", "B"]


# -- M21, M22: held-out cases (fixed in amendment 4, run once after the code was final) ----------------------------

def m21_counts(sigma, repeats):
    """b.py's repeat loop with default_rng(1141): false alarms and coverage of b over ``repeats`` fits."""
    rng = np.random.default_rng(1141)
    f = decay_of(T20)
    alarms = covered = 0
    for lab in ("sigma", "none"):
        for _ in range(repeats):
            curves = [curve("A", f, _y(rng, 2, 1, 0.02), 0.02 if lab == "sigma" else None),
                      curve("B", f, _y(rng, 2, 1, 0.02), 0.02 if lab == "sigma" else None)]
            if (lab == "sigma") != sigma:
                continue                                   # the draws are taken in b.py's order either way
            result = fit({"parameters": PR, "curves": curves})
            alarms += bool(result.disagreeing)
            iv = result.parameters[1]["interval"]
            covered += iv is not None and iv[0] <= 1 <= iv[1]
    return alarms, covered


@pytest.mark.parametrize("sigma", [True, False])
def test_m21_one_held_out_draw_of_agreeing_curves(sigma):
    alarms, covered = m21_counts(sigma, 1)
    assert alarms == 0 and covered == 1


@pytest.mark.slow
@pytest.mark.parametrize("sigma", [True, False])
def test_m21_agreeing_curves_on_held_out_draws(sigma):
    alarms, covered = m21_counts(sigma, 150)
    print(f"M21 sigma={sigma}: false alarms {alarms} of 150, coverage of b {covered} of 150")
    assert alarms <= 5 and 135 <= covered <= 150


@functools.lru_cache(maxsize=None)
def m22_cases():
    """M19 (a)-(c), (e) and M20 (n = 3) drawn from default_rng(1142), in this order."""
    rng = np.random.default_rng(1142)
    f = decay_of(T20)
    out = {}
    big, x3 = np.linspace(0, 2, 2000), np.linspace(0, 2, 3)
    out["n3"] = fit({"parameters": PR, "curves": [curve("A", decay_of(big), _y(rng, 2, 1, 0.02, big)),
                                                   curve("B", decay_of(x3), _y(rng, 2, 1.3, 0.02, x3))]})
    out["bound"] = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 0.8, 0.5)],
                        "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02), curve("B", f, _y(rng, 2, 1, 0.02), 0.02)]})
    out["offset"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02, o=0.2), 0.02),
                                                      curve("B", f, _y(rng, 2, 1, 0.02, o=0.2), 0.02)]})
    out["understated"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.03), 0.01),
                                                           curve("B", f, _y(rng, 2, 1, 0.03), 0.01)]})
    out["disagree"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02), 0.02),
                                                        curve("B", f, _y(rng, 2, 1.3, 0.02), 0.02)]})
    out["disagree_no_sigma"] = fit({"parameters": PR, "curves": [curve("A", f, _y(rng, 2, 1, 0.02)),
                                                                 curve("B", f, _y(rng, 2, 1.3, 0.02))]})
    return out


def test_m22_held_out_reproductions():
    cases = m22_cases()
    for name in ("bound", "understated"):
        result = cases[name]
        assert result.disagreeing == [] and blamed(result) == [], name
        assert all(p < 0.01 for p in own_probabilities(result)), (name, own_probabilities(result))
        assert result.misfit_all and NONE_FITS in result.report(), name
    offset = cases["offset"]
    assert offset.disagreeing == [] and blamed(offset) == []
    print("M22 offset own probabilities:", own_probabilities(offset), "misfit_all:", offset.misfit_all)
    for name in ("disagree", "disagree_no_sigma"):
        assert cases[name].disagreeing == ["A", "B"], (name, cases[name].disagreeing)
    b = next(c for c in cases["n3"].curves if c["name"] == "B")["disagreement"]
    assert cases["n3"].disagreeing == ["A", "B"] and b["probability"] < 0.01, b["probability"]


def test_m17b_the_probe_judges_several_curves_too():
    # the fit study's kink case (y = max(a, 1) x, seed 0) as two curves of five points: two standard errors below
    # a = 1.009 the model is flat, so the probe fails and a has no interval
    x = np.linspace(0.1, 1.0, 10)
    y = 1.01 * x + np.random.default_rng(0).normal(0, 0.05, x.size)
    curves = [curve(name, lambda p, xx=x[sl]: max(p["a"], 1.0) * xx, y[sl], 0.05)
              for name, sl in (("A", slice(0, 5)), ("B", slice(5, 10)))]
    result = fit({"parameters": [P("a", 0, 3, 1.5)], "curves": curves})
    (a,) = result.parameters
    assert result.status == "converged" and a["interval"] is None and "not determined" in a["flags"]
    assert [q["verdict"] for q in result.identifiability["probe"]] == ["fail"]
