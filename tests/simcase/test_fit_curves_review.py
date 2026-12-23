"""simcase.fit with several curves: the review's cases of amendment 4 of the several-curves study (with 4a and 4b).

* M17: two curves that both see only a b, from twelve draws, in four upper bounds x three stated noise levels: no
  interval for a or b (the fit study's step at the optimum and probe, on the several-curves path);
* M18: the nu 0.495 cantilever as two curves (traction 1e3 and 2e3 Pa): W-MAGNITUDE is carried and strict refuses.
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
    assert "(unacknowledged in the last run: W-MAGNITUDE)" in line
    runs = []
    with pytest.raises(FitError) as caught:
        fit(spec, strict=True, on_run=lambda point, summary: runs.append(point))
    # the first point runs both curves together; strict ends the fit after that first batch
    assert caught.value.code == "E-FIT-STRICT" and len(runs) == 2
