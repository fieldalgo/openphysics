"""simcase.uncertainty's delta-method surrogate, its flag rule, its check against the samples and the ranking: the
gates of the uncertainty-propagation study (registration and amendment 1, fixed before the code).

Every reference is computed here: the closed forms of each case (the means and standard deviations of the input
families from their own formulas, the truncated normal's from phi and Phi, the lognormal moments of products and
ratios), and the delta method's expected numbers from the same points the method uses.

* P1 a linear model with exact variance; P2 a product and a ratio of lognormals; P3 exp(X), X^2, an interaction and
  the registered blind spot; P4 the heat slab, T_max = T0 + q L / k exactly with P1 elements; P5 random quadratic
  models; P6 the surrogate against the samples; P7 the ranking; P8 random linear models; P9 failed runs; P10 units;
  P11 reproducibility; P12 the stored v1 record; P13 resume; P14 strict.
"""

from __future__ import annotations

import copy
import functools
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

import simcase.uncertainty_analysis as driver
from simcase import UncertaintyError, uncertainty

HERE = Path(__file__).parent
REL = 1e-9


def normal(mean, std):
    return {"type": "normal", "mean": mean, "std": std}


def lognormal(median, s):
    return {"type": "lognormal", "median": median, "sigma_log": s}


def spec(inputs, outputs=("y",), surrogate=True, design=None, analysis=None, **extra):
    s = {"inputs": [{"name": n, "distribution": dist} for n, dist in inputs], "outputs": [{"name": o} for o in outputs]}
    if surrogate:
        s["surrogate"] = {"method": "delta"} if surrogate is True else surrogate
    if design is not None:
        s["design"] = design
        s["max_runs"] = 10 ** 7                      # the slow designs exceed the default 20,000 runs
    if analysis is not None:
        s["analysis"] = analysis
    s.update(extra)
    return s


# -- each family's moments, from its own closed form (not from the code's scipy calls; amendment 1, item 11) ------

def moments(dist):
    t = dist["type"]
    if t == "normal":
        return dist["mean"], dist["std"]
    if t == "lognormal":
        m, s = dist["median"], dist["sigma_log"]
        mean = m * math.exp(s * s / 2)
        return mean, mean * math.sqrt(math.exp(s * s) - 1)
    if t == "uniform":
        a, b = dist["lower"], dist["upper"]
        return (a + b) / 2, (b - a) / math.sqrt(12)
    if t == "triangular":
        a, c, b = dist["lower"], dist["mode"], dist["upper"]
        return (a + b + c) / 3, math.sqrt((a * a + b * b + c * c - a * b - a * c - b * c) / 18)
    mu, s, lo, hi = dist["mean"], dist["std"], dist["lower"], dist["upper"]
    alpha, beta = (lo - mu) / s, (hi - mu) / s
    phi = lambda v: math.exp(-v * v / 2) / math.sqrt(2 * math.pi)  # noqa: E731
    big = lambda v: 0.5 * (1 + math.erf(v / math.sqrt(2)))           # noqa: E731
    z = big(beta) - big(alpha)
    mean = mu + s * (phi(alpha) - phi(beta)) / z
    var = s * s * (1 + (alpha * phi(alpha) - beta * phi(beta)) / z - ((phi(alpha) - phi(beta)) / z) ** 2)
    return mean, math.sqrt(var)


def delta_expected(f, mus, sds, h=1.0):
    """The delta method's numbers from its own points (amendments 1, 3 and 3a): the centre, mu +- h sigma and
    mu +- t sigma per input with t = max(1.5, 1.5 h) (inputs whose support allows it), and the four points along the
    linearized output's direction; the ratios per one SD, the mean's bias, the inflation and the odd ratios."""
    mus, sds = np.asarray(mus, float), np.asarray(sds, float)
    d = len(mus)
    t = max(1.5, 1.5 * h)
    f0 = f(mus)

    def along(i, s):
        e = np.zeros(d)
        e[i] = s * sds[i]
        return f(mus + e)
    plus, minus = np.array([along(i, h) for i in range(d)]), np.array([along(i, -h) for i in range(d)])
    plus_t, minus_t = np.array([along(i, t) for i in range(d)]), np.array([along(i, -t) for i in range(d)])
    jac = (plus - minus) / (2 * h * sds)
    lin = math.sqrt(float(np.sum((jac * sds) ** 2)))
    second = plus + minus - 2 * f0
    ratio = [float(abs(s)) / (2 * h * h * lin) for s in second]
    outer = [float(abs(s)) / (2 * t * t * lin) for s in plus_t + minus_t - 2 * f0]
    odd = [float(abs((plus_t[i] - minus_t[i]) / (2 * t * sds[i]) - jac[i]) * sds[i] / ((t * t - h * h) * lin))
           for i in range(d)]
    bias = float(np.sum(second)) / (2 * h * h * lin)
    inflation = math.sqrt(1 + 2 * sum(r * r for r in ratio)) - 1
    if d == 1:
        r_g, r_g_t, odd_g = ratio[0], outer[0], odd[0]
    else:
        delta = jac * sds ** 2 / lin
        g = lambda s: f(mus + s * delta)                                # noqa: E731
        r_g = abs(g(h) + g(-h) - 2 * f0) / (2 * h * h * lin)
        r_g_t = abs(g(t) + g(-t) - 2 * f0) / (2 * t * t * lin)
        slope_h, slope_t = (g(h) - g(-h)) / (2 * h), (g(t) - g(-t)) / (2 * t)
        odd_g = abs(slope_t - slope_h) / ((t * t - h * h) * abs(slope_h))
    flagged = (max(ratio + outer + [r_g, r_g_t]) > 0.1 or abs(bias) > 0.1 or inflation > 0.05
               or max(odd + [odd_g]) > 0.04)
    return {"mean": f0, "std": lin, "shares": (jac * sds) ** 2 / lin ** 2, "jacobian": jac, "curvature": ratio,
            "r_g": r_g, "outer": outer, "r_g_outer": r_g_t, "odd": odd, "odd_g": odd_g, "bias": bias,
            "inflation": inflation, "flagged": flagged}


def check_against(found, expected, names, rel=REL):
    assert found["mean"] == pytest.approx(expected["mean"], rel=rel, abs=rel)
    assert found["std"] == pytest.approx(expected["std"], rel=rel)
    c = found["curvature"]
    for i, n in enumerate(names):
        assert found["shares"][n] == pytest.approx(expected["shares"][i], rel=rel, abs=1e-15)
        assert c[n] == pytest.approx(expected["curvature"][i], rel=1e-6, abs=1e-12)
        assert c["outer"][n] == pytest.approx(expected["outer"][i], rel=1e-6, abs=1e-12)
        assert c["odd"][n] == pytest.approx(expected["odd"][i], rel=1e-5, abs=1e-9)
    assert c["output_direction"] == pytest.approx(expected["r_g"], rel=1e-6, abs=1e-12)
    assert c["outer"]["output_direction"] == pytest.approx(expected["r_g_outer"], rel=1e-6, abs=1e-12)
    assert c["odd"]["output_direction"] == pytest.approx(expected["odd_g"], rel=1e-5, abs=1e-9)
    assert c["bias"] == pytest.approx(expected["bias"], rel=1e-6, abs=1e-12)
    assert c["inflation"] == pytest.approx(expected["inflation"], rel=1e-6, abs=1e-12)
    assert found["flagged"] == expected["flagged"]


def vector(f, names):
    """A callable model of spec ``names`` from a function of the input vector."""
    def model(v):
        x = np.vstack([np.asarray(v[n], float) for n in names]).T
        return {"y": np.array([f(row) for row in x])}
    model.__qualname__ = f"vector_{'_'.join(names)}"
    return model


# -- P1: a linear model, one input of each family -----------------------------------------------------------------

P1_INPUTS = [("x1", normal(1.0, 0.5)), ("x2", lognormal(2.0, 0.2)), ("x3", {"type": "uniform", "lower": 0.0, "upper": 3.0}),
             ("x4", {"type": "triangular", "lower": 0.0, "mode": 1.0, "upper": 4.0}),
             ("x5", {"type": "truncated_normal", "mean": 1.0, "std": 1.0, "lower": 0.0, "upper": 2.5})]
P1_A = np.array([3.0, -2.0, 0.5, 1.5, -1.0])


def p1_model(v):
    return {"y": 3.0 * v["x1"] - 2.0 * v["x2"] + 0.5 * v["x3"] + 1.5 * v["x4"] - 1.0 * v["x5"] + 7.0}


def test_p1_linear_model_exact_mean_sd_and_shares():
    result = uncertainty(spec(P1_INPUTS), model=p1_model)
    s = result.surrogate["y"]
    mom = [moments(d) for _, d in P1_INPUTS]
    mean = 7.0 + sum(a * m for a, (m, _) in zip(P1_A, mom))
    var = sum((a * sd) ** 2 for a, (_, sd) in zip(P1_A, mom))
    assert s["mean"] == pytest.approx(mean, rel=REL) and s["std"] == pytest.approx(math.sqrt(var), rel=REL)
    for (n, _), a, (_, sd) in zip(P1_INPUTS, P1_A, mom):
        assert s["shares"][n] == pytest.approx((a * sd) ** 2 / var, rel=REL)
        assert s["jacobian"][n] == pytest.approx(a, rel=REL)
    assert not s["flagged"] and s["runs"] == 25 and result.plan["surrogate"] == 25
    assert result.as_dict()["format"] == driver.FORMAT_V2 and result.statistics == {}


def test_p1i_the_interval_is_mean_plus_minus_z_sd():
    s = uncertainty(spec(P1_INPUTS), model=p1_model).surrogate["y"]
    z = stats.norm.ppf(0.975)
    assert s["interval"] == pytest.approx([s["mean"] - z * s["std"], s["mean"] + z * s["std"]], rel=REL)
    assert s["interval_note"].startswith("the central 95 % interval of the output if the output is normal")


# -- P2: a product and a ratio of lognormals ----------------------------------------------------------------------

P2_INPUTS = [("x1", lognormal(2.0, 0.1)), ("x2", lognormal(3.0, 0.2)), ("x3", lognormal(1.5, 0.15))]
P2_S2 = 0.1 ** 2 + 0.2 ** 2 + 0.15 ** 2


def p2_model(v):
    return {"y": v["x1"] * v["x2"] / v["x3"]}


def p2_exact():
    mean = 2.0 * 3.0 / 1.5 * math.exp(P2_S2 / 2)
    return mean, mean * math.sqrt(math.exp(P2_S2) - 1)


def test_p2d_the_product_and_ratio_is_flagged_at_its_computed_numbers():
    s = uncertainty(spec(P2_INPUTS), model=p2_model).surrogate["y"]
    mom = [moments(d) for _, d in P2_INPUTS]
    expected = delta_expected(lambda x: x[0] * x[1] / x[2], [m for m, _ in mom], [sd for _, sd in mom])
    check_against(s, expected, ["x1", "x2", "x3"])
    assert s["flagged"] and "the output's direction" in " ".join(s["words"])   # by r_g = 0.1054 (amendment 1, item 6)
    assert s["runs"] == 17                                                   # 4d + 1 + 4k (amendment 3a)
    assert expected["r_g"] == pytest.approx(0.1054, abs=5e-5) and s["curvature"]["x3"] == pytest.approx(0.0852, abs=5e-5)
    mean, sd = p2_exact()
    print(f"P2d: delta SD / exact {s['std'] / sd:.4f}, bias {(s['mean'] - mean) / sd:.3f} SD")
    assert s["std"] / sd == pytest.approx(0.9745, abs=5e-5) and (s["mean"] - mean) / sd == pytest.approx(-0.0811, abs=5e-5)


def check_p2_sampling(samples, replicates, rel):
    result = uncertainty(spec(P2_INPUTS, design={"method": "sobol", "samples": samples, "replicates": replicates,
                                                 "seed": 21}), model=p2_model)
    st = result.statistics["y"]
    mean, sd = p2_exact()
    print(f"P2 N={samples} R={replicates}: mean {st['mean']['value'] / mean - 1:.2e}, SD {st['std']['value'] / sd - 1:.2e}")
    assert abs(st["mean"]["value"] / mean - 1) <= rel and abs(st["std"]["value"] / sd - 1) <= rel
    return result


def test_p2_sampling_of_the_lognormal_product_default():
    check_p2_sampling(1024, 4, 0.01)


@pytest.mark.slow
def test_p2_sampling_of_the_lognormal_product():
    result = check_p2_sampling(4096, 8, 0.005)
    st = result.statistics["y"]
    mean, sd = p2_exact()
    for key, exact in (("mean", mean), ("std", sd)):
        half = (st[key]["interval"][1] - st[key]["interval"][0]) / 2
        se = half / stats.t.ppf(0.975, 7)
        assert abs(st[key]["value"] - exact) <= 3 * se


# -- P3: nonlinear cases ------------------------------------------------------------------------------------------

def test_p3_exp_of_a_normal_is_biased_and_flagged():
    result = uncertainty(spec([("x", normal(0.0, 0.5))]), model=lambda v: {"y": np.exp(v["x"])})
    s = result.surrogate["y"]
    assert s["mean"] == pytest.approx(1.0, abs=1e-12) and s["std"] == pytest.approx(math.sinh(0.5), abs=1e-6)
    assert s["curvature"]["x"] == pytest.approx(math.tanh(0.25), abs=1e-6)
    assert s["flagged"] and s["words"][0].startswith("the delta method's mean and standard deviation are first-order")
    assert s["runs"] == 5 and result.plan["surrogate"] == 5              # d = 1: the direction's points reused
    assert result.warnings == {driver.SURROGATE_CODE: 1}
    assert any(line.strip().startswith("the delta method's mean") for line in result.report().splitlines())


def check_p3s(samples, replicates, rel, sd_registered_not_met=False):
    result = uncertainty(spec([("x", normal(0.0, 0.5))], design={"method": "sobol", "samples": samples,
                                                                 "replicates": replicates, "seed": 31}),
                         model=lambda v: {"y": np.exp(v["x"])})
    st = result.statistics["y"]
    mean, sd = math.exp(0.125), math.exp(0.125) * math.sqrt(math.exp(0.25) - 1)
    sd_error = abs(st["std"]["value"] / sd - 1)
    print(f"P3s N={samples} R={replicates}: mean {abs(st['mean']['value'] / mean - 1):.2e}, SD {sd_error:.2e}"
          + (" (registered, not met)" if sd_error > rel else ""))
    assert abs(st["mean"]["value"] / mean - 1) <= rel
    if not sd_registered_not_met:
        assert sd_error <= rel
    check = result.as_dict()["surrogate_check"]["y"]
    print(f"P3s N={samples}: {check}")
    assert check["disagrees"] == ["mean", "std"]
    assert check["words"] == "the delta method disagrees with the samples: mean and std"


def test_p3s_the_samples_disagree_with_the_delta_method():
    # the SD's 2 % at N = 512, R = 4: registered, not met (0.0263 under both kernels); printed, not asserted
    check_p3s(512, 4, 0.02, sd_registered_not_met=True)


@pytest.mark.slow
def test_p3s_in_4096_draws():
    check_p3s(4096, 8, 0.005)


def test_p3c_a_square_of_a_centred_normal_is_refused():
    s = uncertainty(spec([("x", normal(0.0, 1.0))]), model=lambda v: {"y": v["x"] ** 2}).surrogate["y"]
    assert s == {"withheld": driver.NO_SLOPE_WORDS}                     # it varies, but has no slope at 0


def test_no_slope_at_the_mean_is_not_called_constant():
    # 1/(1 + x^2) at its peak varies at the steps but has no slope there; a constant output keeps the flat words
    s = uncertainty(spec([("x", normal(0.0, 1.0))]), model=lambda v: {"y": 1 / (1 + np.asarray(v["x"]) ** 2)}).surrogate["y"]
    assert s == {"withheld": "the slope at the centre is zero, so the delta method gives no spread; sample the inputs"}
    s = uncertainty(spec([("x", normal(0.0, 1.0))]), model=lambda v: {"y": 0 * np.asarray(v["x"]) + 2.5}).surrogate["y"]
    assert s == {"withheld": "the output does not vary at the surrogate's points"}


def test_p3x_an_interaction_along_the_gradient_is_flagged_by_the_direction_alone():
    names = ["x1", "x2"]
    s = uncertainty(spec([(n, normal(0.0, 1.0)) for n in names]),
                    model=vector(lambda x: x[0] * x[1] + x[0] + x[1], names)).surrogate["y"]
    assert s["curvature"]["x1"] == 0 and s["curvature"]["x2"] == 0
    assert s["curvature"]["output_direction"] == pytest.approx(math.sqrt(2) / 4, rel=1e-9)
    assert s["flagged"] and "the output's direction" in " ".join(s["words"])


def test_p3y_an_interaction_orthogonal_to_the_gradient_is_not_seen():
    # registered as a blind spot (amendment 1, item 3): true SD sqrt(2), delta SD 1, not flagged
    names = ["x1", "x2", "x3"]
    s = uncertainty(spec([(n, normal(0.0, 1.0)) for n in names]),
                    model=vector(lambda x: x[0] + x[1] * x[2], names)).surrogate["y"]
    assert not s["flagged"]
    assert s["std"] == pytest.approx(1.0, abs=1e-12) and s["mean"] == pytest.approx(0.0, abs=1e-12)


def test_a_square_beside_a_line_gets_a_finite_ratio():
    names = ["x1", "x2"]
    s = uncertainty(spec([(n, normal(0.0, 1.0)) for n in names]),
                    model=vector(lambda x: x[0] + x[1] ** 2, names)).surrogate["y"]
    assert s["curvature"]["x2"] == pytest.approx(1.0, rel=1e-9) and s["flagged"]


# -- P4: the heat slab, T_max = T0 + q L / k exactly with P1 elements --------------------------------------------

SLAB = {
    "openphysics": "0.3", "name": "slab",
    "geometry": {"version": 1, "parameters": {"L": {"value": "10 mm"}}, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": "L", "ymin": 0, "ymax": 5},
        "background": {"material": "steel"}}}},
    "materials": {"steel": {"thermal_conductivity": "50 W/(m K)"}},
    "physics": {"heat1": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K"},
                          "inward_heat_flux": {"right": "1e5 W/m^2"}}},
    "mesh": {"element_size": "1 mm"},
}
Q = "physics.heat1.inward_heat_flux.right"
K_PATH = "materials.steel.thermal_conductivity"
T0_PATH = "physics.heat1.prescribed_temperature.left"
L_PATH = "geometry.parameters.L.value"


def slab_spec(inputs, **extra):
    s = {"inputs": [{"name": n, "path": p, "distribution": dist} for n, p, dist in inputs],
         "outputs": [{"name": "T_max", "result": "maximum_temperature"}], "surrogate": {"method": "delta"}}
    s.update(extra)
    return s


def test_p4_the_slab_with_a_normal_flux():
    result = uncertainty(slab_spec([("q", Q, {"type": "normal", "mean": "1e5 W/m^2", "std": "5e3 W/m^2"})]),
                         model=copy.deepcopy(SLAB))
    s = result.surrogate["T_max"]
    # amendment 1, item 9: SD within 1e-9 T_max / SD = 3.2e-7 relative, the mean within 1e-9
    assert s["mean"] == pytest.approx(320.0, rel=1e-9)
    assert s["std"] == pytest.approx(5e3 * 0.01 / 50, rel=1e-9 * 320 / 1.0)
    assert s["shares"] == {"q": pytest.approx(1.0, rel=1e-12)} and not s["flagged"]


P4C = [("q", Q, {"type": "lognormal", "median": "1e5 W/m^2", "sigma_log": 0.1}),
       ("k", K_PATH, {"type": "lognormal", "median": "50 W/(m K)", "sigma_log": 0.05})]


def p4c_expected():
    mq, sq = moments(lognormal(1e5, 0.1))
    mk, sk = moments(lognormal(50.0, 0.05))
    return delta_expected(lambda x: 300 + x[0] * 0.01 / x[1], [mq, mk], [sq, sk])


def test_p4c_the_slab_with_lognormal_flux_and_conductivity():
    s = uncertainty(slab_spec(P4C), model=copy.deepcopy(SLAB)).surrogate["T_max"]
    expected = p4c_expected()
    bound = 1e-9 * expected["mean"] / expected["std"]                 # 1.42e-7 (amendment 1, item 9)
    assert bound == pytest.approx(1.42e-7, rel=1e-2)
    check_against(s, expected, ["q", "k"], rel=bound)
    assert not s["flagged"] and s["shares"]["q"] > s["shares"]["k"]
    assert s["runs"] == 13                                                   # 4d + 1 + 4k (amendment 3a)
    w = 20 * math.exp(0.0125 / 2)
    sd = w * math.sqrt(math.exp(0.0125) - 1)
    print(f"P4c: SD ratio {s['std'] / sd:.4f}, bias {(s['mean'] - 300 - w) / sd:.3f} SD")


@pytest.mark.slow
def test_p4b_slab_sampling_against_the_lognormal_closed_form():
    result = uncertainty({**slab_spec(P4C), "design": {"method": "sobol", "samples": 1024, "replicates": 4,
                                                       "seed": 41}}, model=copy.deepcopy(SLAB))
    st = result.statistics["T_max"]
    w = 20 * math.exp(0.0125 / 2)
    sd = w * math.sqrt(math.exp(0.0125) - 1)
    print(f"P4b: mean {(st['mean']['value'] - 300 - w) / sd:.4f} SD, SD {st['std']['value'] / sd - 1:.4f}")
    assert abs(st["mean"]["value"] - 300 - w) <= 0.01 * sd and abs(st["std"]["value"] / sd - 1) <= 0.02
    check = result.as_dict()["surrogate_check"]["T_max"]
    print(f"P6 slab: {check}")
    assert check["disagrees"] == []                                    # P6


# -- P5: random quadratic models of normal inputs (amendment 1, item 10) -----------------------------------------

def p5_model_of(seed):
    rng = np.random.default_rng(5500 + seed)
    d = int(rng.integers(1, 6))
    mu = rng.normal(size=d)
    sd = np.exp(rng.uniform(-1, 1, d))
    a = rng.normal(size=d)
    c = rng.normal(size=(d, d))
    b = 10 ** rng.uniform(-3, 0) * (c + c.T) / 2
    return d, mu, sd, a, b


def p5_case(seed):
    d, mu, sd, a, b = p5_model_of(seed)
    names = [f"x{i}" for i in range(d)]
    f = lambda x: float(a @ x + x @ b @ x)                          # noqa: E731
    result = uncertainty(spec([(n, normal(float(m), float(s))) for n, m, s in zip(names, mu, sd)]),
                         model=vector(f, names))
    sigma = np.diag(sd ** 2)
    g = a + 2 * b @ mu
    exact_sd = math.sqrt(float(g @ sigma @ g + 2 * np.trace(b @ sigma @ b @ sigma)))
    return result.surrogate["y"], delta_expected(f, mu, sd), exact_sd, names


def check_p5(seeds):
    flagged, worst = 0, 0.0
    for seed in seeds:
        s, expected, exact_sd, names = p5_case(seed)
        check_against(s, expected, names)
        if s["flagged"]:
            flagged += 1
            continue
        worst = max(worst, abs(s["std"] / exact_sd - 1))
    print(f"P5: {flagged} of {len(seeds)} flagged; worst unflagged |SD / exact - 1| = {worst:.4f}")
    assert worst <= 0.10


def test_p5_random_quadratic_models():
    check_p5(range(20))


@pytest.mark.slow
def test_p5_random_quadratic_models_200():
    check_p5(range(200))


@pytest.mark.slow
def test_p6_the_surrogate_against_the_samples():
    disagreed = []
    result = uncertainty(spec(P1_INPUTS, design={"method": "sobol", "samples": 4096, "replicates": 8, "seed": 61}),
                         model=p1_model)
    if result.as_dict()["surrogate_check"]["y"]["disagrees"]:
        disagreed.append("P1")
    used = 0
    for seed in range(200):
        if used == 20:
            break
        d, mu, sd, a, b = p5_model_of(seed)
        names = [f"x{i}" for i in range(d)]
        f = lambda x, a=a, b=b: float(a @ x + x @ b @ x)          # noqa: E731
        r = uncertainty(spec([(n, normal(float(m), float(s))) for n, m, s in zip(names, mu, sd)],
                             design={"method": "sobol", "samples": 1024, "replicates": 4, "seed": 600 + seed}),
                        model=vector(f, names))
        if r.surrogate["y"]["flagged"]:
            continue
        used += 1
        if r.as_dict()["surrogate_check"]["y"]["disagrees"]:
            disagreed.append(f"P5 seed {seed}: {r.as_dict()['surrogate_check']['y']}")
    print(f"P6: {used} unflagged P5 models; disagreements: {disagreed}"
          + (" (registered, not met)" if disagreed else ""))
    # registered: no disagreement where not flagged. Registered, not met: P5's seed 16 (an off-diagonal B term the
    # flag does not see) disagrees on the SD, ratio 0.920 under both kernels; printed, not asserted
    assert used == 20 and "P1" not in disagreed


# -- P7: ranking --------------------------------------------------------------------------------------------------

def p7_model(v):
    return {"y": 4 * v["x1"] + 2 * v["x2"] + v["x3"]}


def check_p7(samples, replicates, values):
    result = uncertainty(spec([(n, normal(0.0, 1.0)) for n in ("x1", "x2", "x3")],
                              design={"method": "sobol", "samples": samples, "replicates": replicates, "seed": 71},
                              analysis={"sobol_indices": True}), model=p7_model)
    r = result.ranking["y"]
    assert [e["input"] for e in r["surrogate"]] == ["x1", "x2", "x3"]
    for e, want in zip(r["surrogate"], (16 / 21, 4 / 21, 1 / 21)):
        assert e["share"] == pytest.approx(want, rel=1e-9) and e["not_separated"] == []
    assert [e["input"] for e in r["sampling"]] == ["x1", "x2", "x3"]
    assert all(e["not_separated"] == [] for e in r["sampling"]) and r["disagreements"] == []
    if values:
        for e, want in zip(r["sampling"], (16 / 21, 4 / 21, 1 / 21)):
            assert abs(e["first"] - want) <= 0.01
    line = next(l for l in result.report().splitlines() if l.endswith("(first-order shares, delta method)"))
    assert line == "  y: x1 0.76, x2 0.19, x3 0.05 (first-order shares, delta method)"


def test_p7_a_known_ranking():
    check_p7(512, 4, False)


@pytest.mark.slow
def test_p7_a_known_ranking_with_its_values():
    check_p7(2048, 8, True)


def test_p7t_a_tie_is_not_separated():
    result = uncertainty(spec([(n, normal(0.0, 1.0)) for n in ("x1", "x2", "x3")],
                              design={"method": "sobol", "samples": 512, "replicates": 4, "seed": 72},
                              analysis={"sobol_indices": True}),
                         model=lambda v: {"y": v["x1"] + v["x2"] + 0.1 * v["x3"]})
    r = result.ranking["y"]
    for key in ("surrogate", "sampling"):
        top = {e["input"]: e["not_separated"] for e in r[key][:2]}
        assert set(top) == {"x1", "x2"}, (key, r[key])
        assert top["x1"] == ["x2"] and top["x2"] == ["x1"], (key, r[key])
    assert "(not separated from x2)" in result.report() or "(not separated from x1)" in result.report()


@pytest.mark.slow
def test_p7g_the_g_function_ranking_output():
    a = [0.0, 0.5, 3.0, 9.0, 99.0, 99.0]
    names = [f"x{i}" for i in range(6)]

    def g(v):
        out = np.ones_like(np.asarray(v["x0"], float))
        for ai, n in zip(a, names):
            out = out * (np.abs(4 * np.asarray(v[n], float) - 2) + ai) / (1 + ai)
        return {"y": out}
    result = uncertainty(spec([(n, {"type": "uniform", "lower": 0.0, "upper": 1.0}) for n in names],
                              design={"method": "sobol", "samples": 16384, "replicates": 4, "seed": 73},
                              analysis={"sobol_indices": True}), model=g)
    order = [e["input"] for e in result.ranking["y"]["sampling"]]
    assert order[:4] == ["x0", "x1", "x2", "x3"]
    marks = {e["input"]: e["not_separated"] for e in result.ranking["y"]["sampling"]}
    assert "x5" in marks["x4"] and "x4" in marks["x5"]                 # a = 99 both: not separated


# -- P8: random linear models -------------------------------------------------------------------------------------

FAMILIES = ("normal", "lognormal", "uniform", "triangular", "truncated_normal")


def p8_case(seed):
    rng = np.random.default_rng(8000 + seed)
    d = int(rng.integers(1, 7))
    a = rng.normal(size=d) * 10 ** rng.uniform(-2, 2, d)
    inputs = []
    for i in range(d):
        kind = FAMILIES[int(rng.integers(0, 5))]
        m, s = float(rng.uniform(1, 5)), float(rng.uniform(0.05, 0.3))
        dist = {"normal": normal(m, s), "lognormal": lognormal(m, s),
                "uniform": {"type": "uniform", "lower": m - 1, "upper": m + 1},
                "triangular": {"type": "triangular", "lower": m - 1, "mode": m - 0.3, "upper": m + 1.5},
                "truncated_normal": {"type": "truncated_normal", "mean": m, "std": 1.0, "lower": m - 1.2,
                                     "upper": m + 2.5}}[kind]
        inputs.append((f"x{i}", dist))
    names = [n for n, _ in inputs]
    result = uncertainty(spec(inputs), model=vector(lambda x: float(a @ x) + 1.0, names))
    mom = [moments(dist) for _, dist in inputs]
    mean = 1.0 + sum(ai * m for ai, (m, _) in zip(a, mom))
    var = sum((ai * s) ** 2 for ai, (_, s) in zip(a, mom))
    s = result.surrogate["y"]
    assert s["mean"] == pytest.approx(mean, rel=REL, abs=REL * max(1.0, abs(mean)))
    assert s["std"] == pytest.approx(math.sqrt(var), rel=REL)
    for n, ai, (_, sd) in zip(names, a, mom):
        assert s["shares"][n] == pytest.approx((ai * sd) ** 2 / var, rel=REL, abs=1e-15)
    assert not s["flagged"]


@pytest.mark.parametrize("seed", range(20))
def test_p8_random_linear_models(seed):
    p8_case(seed)


@pytest.mark.slow
@pytest.mark.parametrize("seed", range(20, 200))
def test_p8_random_linear_models_slow(seed):
    p8_case(seed)


# -- P9: failed runs and the support ------------------------------------------------------------------------------

def test_p9_a_failed_surrogate_run_withholds_the_surrogate_and_not_the_samples():
    def model(v):
        x = np.asarray(v["x"], float)
        if np.any(np.isclose(x, 1.5)):                     # mu + sigma of normal(1, 0.5)
            raise ValueError("no solution there")
        return {"y": 2 * x}
    result = uncertainty(spec([("x", normal(1.0, 0.5))], design={"method": "sobol", "samples": 64, "replicates": 2,
                                                                "seed": 91}), model=model)
    s = result.surrogate["y"]
    assert s == {"withheld": driver.FAILED_WORDS.format(roles="x+")}
    assert [f["role"] for f in result.failures] == ["x+"] and "mean" in result.statistics["y"]


def test_p9_a_document_whose_step_is_refused():
    result = uncertainty(slab_spec([("k", K_PATH, {"type": "normal", "mean": "50 W/(m K)", "std": "60 W/(m K)"})]),
                         model=copy.deepcopy(SLAB))
    assert "withheld" in result.surrogate["T_max"] and result.failures[0]["role"] == "k-"


def test_p9_a_step_that_leaves_the_support_is_refused_before_any_run():
    result = uncertainty(spec([("x", lognormal(1.0, 1.0))]), model=lambda v: {"y": v["x"]})
    assert result.surrogate["y"] == {"withheld": driver.SUPPORT_WORDS.format(h=1.0, name="x")}
    assert result.count == 0
    uni = {"type": "uniform", "lower": 0.0, "upper": 1.0}
    assert "withheld" in uncertainty(spec([("x", uni)], surrogate={"method": "delta", "step": 1.8}),
                                     model=lambda v: {"y": v["x"]}).surrogate["y"]
    assert "withheld" not in uncertainty(spec([("x", uni)], surrogate={"method": "delta", "step": 1.7}),
                                         model=lambda v: {"y": v["x"]}).surrogate["y"]


@pytest.mark.parametrize("surrogate, path", [({"method": "taylor"}, "surrogate.method"),
                                             ({"method": "delta", "step": 0}, "surrogate.step"),
                                             ({"method": "delta", "step": 2.5}, "surrogate.step"),
                                             ({"method": "delta", "order": 2}, "surrogate")])
def test_surrogate_refusals(surrogate, path):
    with pytest.raises(UncertaintyError) as caught:
        uncertainty(spec([("x", normal(0.0, 1.0))], surrogate=surrogate), model=lambda v: {"y": v["x"]})
    assert caught.value.spec_path == path


def test_without_a_design_the_sampling_analyses_are_refused():
    with pytest.raises(UncertaintyError) as caught:
        uncertainty(spec([("x", normal(0.0, 1.0))], analysis={"sobol_indices": True}), model=lambda v: {"y": v["x"]})
    assert caught.value.spec_path == "analysis"


# -- P10: units ---------------------------------------------------------------------------------------------------

def p10(t0, length, flux):
    doc = copy.deepcopy(SLAB)
    result = uncertainty(slab_spec([("T0", T0_PATH, t0), ("L", L_PATH, length), ("q", Q, flux)]), model=doc)
    return result.surrogate["T_max"], [x["inputs"] for x in result.samples]


def test_p10_units_give_the_same_points_and_numbers():
    a = p10(normal("300 K", "2 K"), {"type": "uniform", "lower": "8 mm", "upper": "12 mm"},
            {"type": "normal", "mean": "1e5 W/m^2", "std": "5e3 W/m^2"})
    b = p10(normal("26.85 degC", "2 degC"), {"type": "uniform", "lower": "0.008 m", "upper": "0.012 m"},
            {"type": "normal", "mean": "100 kW/m^2", "std": "5 kW/m^2"})
    si = lambda pts: [{k: v["si"] for k, v in p.items()} for p in pts]  # noqa: E731
    assert si(a[1]) == si(b[1])
    assert a[0] == b[0]


# -- P11, P12, P13, P14 -------------------------------------------------------------------------------------------

def test_p11_the_same_spec_twice_is_identical(tmp_path):
    one = uncertainty(spec(P2_INPUTS, design={"method": "sobol", "samples": 64, "replicates": 2, "seed": 3}),
                      model=p2_model, out=tmp_path / "a")
    two = uncertainty(spec(P2_INPUTS, design={"method": "sobol", "samples": 64, "replicates": 2, "seed": 3}),
                      model=p2_model, out=tmp_path / "b")
    assert (tmp_path / "a" / "uncertainty.json").read_bytes() == (tmp_path / "b" / "uncertainty.json").read_bytes()
    assert one.surrogate == two.surrogate


def p12_model(x):
    return {"y": 3.0 * x["x1"] - 2.0 * x["x2"] + 0.5 * x["x3"] ** 2 + 7.0}


P12_SPEC = {"inputs": [{"name": "x1", "distribution": {"type": "normal", "mean": 1.0, "std": 0.5}},
                       {"name": "x2", "distribution": {"type": "lognormal", "median": 2.0, "sigma_log": 0.2}},
                       {"name": "x3", "distribution": {"type": "uniform", "lower": 0.0, "upper": 3.0}}],
            "outputs": [{"name": "y"}],
            "design": {"method": "sobol", "samples": 16, "replicates": 2, "seed": 12},
            "analysis": {"sobol_indices": True, "exceedance": {"y": 5.0}}}


VERSIONS = re.compile(rb'\n *"versions": \{[^{}]*\}')
#: a float standing as a JSON value, never digits inside a string such as a sha256
FLOATS = re.compile(rb'(?<=[ \[\n])-?\d+(?:\.\d+)?(?:e[+-]?\d+)?(?=[,\n\]])')


def test_p12_a_v1_spec_writes_the_stored_record_byte_for_byte(tmp_path):
    # byte for byte apart from the "versions" block: it records the numpy and scipy that wrote the file, and the
    # stored record is kept as it was written; and apart from the last digits of its numbers: numpy's exp has an
    # AVX-512 and an AVX2 form that differ in the last bit, so the stored digits are those of an AVX-512 processor
    uncertainty(copy.deepcopy(P12_SPEC), model=p12_model, out=tmp_path)
    stored = (HERE / "uncertainty_v1_record.json").read_bytes()
    written = (tmp_path / "uncertainty.json").read_bytes()
    assert len(VERSIONS.findall(stored)) == 1 and len(VERSIONS.findall(written)) == 1
    written_text, stored_text = VERSIONS.sub(b"", written), VERSIONS.sub(b"", stored)
    assert FLOATS.sub(b"#", written_text) == FLOATS.sub(b"#", stored_text)
    got, want = ([float(x) for x in FLOATS.findall(text)] for text in (written_text, stored_text))
    assert len(want) > 500 and all(abs(a - b) <= 1e-14 * max(1.0, abs(b)) for a, b in zip(got, want, strict=True))
    assert json.loads(written)["versions"].keys() == json.loads(stored)["versions"].keys()
    assert json.loads(written)["versions"]["format"] == json.loads(stored)["versions"]["format"]


def test_p13_resume_after_the_third_surrogate_point(tmp_path, monkeypatch):
    s = slab_spec(P4C)
    full = uncertainty(copy.deepcopy(s), model=copy.deepcopy(SLAB), out=tmp_path / "full")
    calls = []

    def stop(k):
        calls.append(k)
        if len(calls) == 3:
            raise KeyboardInterrupt
    monkeypatch.setattr(driver, "_after_sample", stop)
    with pytest.raises(KeyboardInterrupt):
        uncertainty(copy.deepcopy(s), model=copy.deepcopy(SLAB), out=tmp_path / "cut")
    ran = []
    monkeypatch.setattr(driver, "_after_sample", ran.append)
    uncertainty(copy.deepcopy(s), model=copy.deepcopy(SLAB), out=tmp_path / "cut", resume=True)
    assert (tmp_path / "cut" / "uncertainty.json").read_bytes() == (tmp_path / "full" / "uncertainty.json").read_bytes()
    assert len(ran) == full.count - 3 and sorted(calls[:3] + ran) == list(range(full.count))


def test_p14_strict_exits_3_on_a_flagged_surrogate(tmp_path):
    def run(sigma, strict):
        doc = copy.deepcopy(SLAB)
        (tmp_path / "slab.json").write_text(json.dumps(doc), encoding="utf-8")
        s = slab_spec([("k", K_PATH, {"type": "lognormal", "median": "50 W/(m K)", "sigma_log": sigma})])
        s["model"] = "slab.json"
        (tmp_path / "spec.json").write_text(json.dumps(s), encoding="utf-8")
        args = [sys.executable, "-m", "simcase", "uncertainty", str(tmp_path / "spec.json")] + (["--strict"] if strict else [])
        return subprocess.run(args, capture_output=True, text=True)
    flagged = run(0.5, True)
    assert flagged.returncode == 3 and driver.SURROGATE_CODE in flagged.stderr, flagged.stderr
    assert run(0.5, False).returncode == 0
    assert run(0.02, True).returncode == 0


# -- amendments 3 and 3a: the review's repairs (odd curvature, curvature per one SD, small curvatures adding up) ----

def standard(f, d, h=1.0, dist=None):
    names = [f"x{i}" for i in range(d)]
    s = spec([(n, dist or normal(0.0, 1.0)) for n in names], surrogate={"method": "delta", "step": h})
    result = uncertainty(s, model=lambda v: {"y": f(np.vstack([np.asarray(v[n], float) for n in names]))})
    return result, result.surrogate["y"]


def reasons(s):
    return [r["reason"] for r in s["reasons"]]


def odd_closed(g, h=1.0, t=1.5):
    """odd_i from the slopes J(s) = (g(s) - g(-s)) / 2s of a standard normal input, by hand."""
    j = lambda s: (g(s) - g(-s)) / (2 * s)
    return abs(j(t) - j(h)) / ((t * t - h * h) * abs(j(h)))


@pytest.mark.parametrize("name, f, table", [("x^3", lambda x: x ** 3, 1.0), ("x + x^3", lambda x: x + x ** 3, 0.5),
                                            ("sin 3x", lambda x: np.sin(3 * x), 4.494),
                                            ("clip", lambda x: np.clip(x, -1.2, 1.2), 0.16)])
def test_p3o_odd_outputs_are_flagged(name, f, table):
    result, s = standard(lambda x: f(x[0]), 1)
    odd = odd_closed(lambda v: float(f(np.float64(v))))
    assert odd == pytest.approx(table, abs=1e-3)                          # the rounded table of amendments 3 and 3a
    assert s["curvature"]["odd"]["x0"] == pytest.approx(odd, abs=1e-6) and reasons(s) == ["odd"], (name, s)
    assert any(w.startswith("the output's slope changes between ±1 σ and ±1.5 σ along x0") for w in s["words"])


def test_p3h_a_small_step_flags_exp_as_the_default_step_does():
    result, s = standard(lambda x: np.exp(x[0]), 1, h=0.1, dist=normal(0.0, 0.5))
    assert s["curvature"]["x0"] == pytest.approx(0.2499, abs=1e-4) and "curvature" in reasons(s)


def test_p3b_small_curvatures_add_up_to_a_bias():
    result, s = standard(lambda x: np.sum(x + 0.443 * x ** 2, axis=0), 20)
    assert s["curvature"]["bias"] == pytest.approx(0.443 * math.sqrt(20), abs=1e-6)     # 1.98
    assert all(s["curvature"][f"x{i}"] <= 0.1 for i in range(20)) and "bias" in reasons(s)


def test_p3m_the_mirrored_sum_has_no_bias_and_is_flagged_by_inflation():
    signs = np.array([(-1) ** i for i in range(20)], float)[:, None]
    result, s = standard(lambda x: np.sum(x + 0.443 * signs * x ** 2, axis=0), 20)
    assert abs(s["curvature"]["bias"]) <= 1e-12                         # U18: the signed sum
    assert s["curvature"]["inflation"] == pytest.approx(0.180, abs=1e-3) and reasons(s) == ["inflation"]


@pytest.mark.parametrize("f, odd", [(lambda x: x[0] + 0.4 * x[1] ** 3, 0.3714), (lambda x: x[0] + np.sin(3 * x[1]), 0.628),
                                    (lambda x: x[0] + 0.5 * np.sin(np.pi * x[1]), 0.2667)])
def test_p3i_an_odd_term_of_an_input_with_a_small_slope_is_flagged(f, odd):
    result, s = standard(f, 2)
    assert s["curvature"]["odd"]["x1"] == pytest.approx(odd, abs=1e-3) and "odd" in reasons(s)
    assert s["runs"] == 13 and result.plan["surrogate"] == 13            # 4d + 1 + 4k


def test_p3k_the_outer_step_does_not_shrink_with_h():
    result, s = standard(lambda x: np.clip(x[0], -1.2, 1.2), 1, h=0.1)
    assert s["curvature"]["odd"]["x0"] == pytest.approx(0.0893, abs=1e-3) and reasons(s) == ["odd"]
    assert s["curvature"]["steps"]["x0"] == 1.5
    result, s = standard(lambda x: x[0] + 50 * np.maximum(x[0] - 1.2, 0), 1, h=0.5)
    assert s["curvature"]["outer"]["x0"] == pytest.approx(3.333, abs=1e-3)
    assert s["curvature"]["odd"]["x0"] == pytest.approx(2.5, abs=1e-3) and reasons(s) == ["curvature", "odd"]


def test_p3t_the_outer_step_at_the_support():
    uni = {"type": "uniform", "lower": 0.0, "upper": 1.0}
    _, s = standard(lambda x: x[0] ** 3, 1, h=1.0, dist=uni)
    assert s["curvature"]["steps"]["x0"] == 1.5 and s["notes"] == [] and s["curvature"]["odd"]["x0"] is not None
    _, s = standard(lambda x: x[0] ** 3, 1, h=1.2, dist=uni)
    assert s["curvature"]["steps"]["x0"] == pytest.approx(math.sqrt(3), abs=1.2e-6) and s["curvature"]["odd"]["x0"] is not None
    result, s = standard(lambda x: x[0] ** 3, 1, h=1.6, dist=uni)
    assert s["curvature"]["odd"]["x0"] is None and "odd" not in reasons(s)
    words = "the odd-curvature check along x0 could not be made: a step beyond ±1.6 σ leaves its support"
    assert s["notes"] == [words]
    assert any(line.startswith("  y: delta method:") and line.endswith(words) for line in result.report().splitlines())


def test_p5_added_cases_are_flagged():
    for f, d, h, dist in ((lambda x: x[0] ** 3, 1, 1.0, None), (lambda x: np.exp(x[0]), 1, 0.1, normal(0.0, 0.5)),
                          (lambda x: np.sum(x + 0.443 * x ** 2, axis=0), 20, 1.0, None)):
        assert standard(f, d, h, dist)[1]["flagged"]


def test_skewed_inputs_name_bias_and_inflation_estimates():
    _, s = standard(lambda x: np.sum(x + 0.443 * x ** 2, axis=0), 3, dist=lognormal(1.0, 0.3))
    assert any(r["reason"] == "bias" and r["estimate"] for r in s["reasons"])
    assert any("(an estimate: x0 and x1 and x2 are skewed)" in w for w in s["words"])


def test_the_check_mean_floor_is_plain():
    # registered (amendment 3, U20): the 20-input case with a design; the mean disagrees
    names = [f"x{i}" for i in range(20)]
    r = uncertainty(spec([(n, normal(0.0, 1.0)) for n in names], design={"method": "sobol", "samples": 1024,
                                                                       "replicates": 4, "seed": 3200}),
                    model=vector(lambda x: float(np.sum(x + 0.443 * x ** 2)), names))
    assert "mean" in r.as_dict()["surrogate_check"]["y"]["disagrees"]


def test_the_check_mean_floor_is_plain_post_hoc():
    # post hoc (amendment 3b): the registered case shifts the mean by about 1.8 SD, beyond 0.1 sqrt(20) too, so it
    # cannot tell the two floors apart; this case shifts it by about 0.18 SD, between them
    names = [f"x{i}" for i in range(20)]
    r = uncertainty(spec([(n, normal(0.0, 1.0)) for n in names], design={"method": "sobol", "samples": 1024,
                                                                       "replicates": 4, "seed": 3201}),
                    model=vector(lambda x: float(np.sum(x + 0.04 * x ** 2)), names))
    check = r.as_dict()["surrogate_check"]["y"]
    assert 0.1 < abs(check["mean_shift_sd"]) < 0.1 * math.sqrt(20) and "mean" in check["disagrees"], check


def test_h4_the_slab_gentle_and_severe():
    gentle = uncertainty(slab_spec([("q", Q, lognormal("1e5 W/m^2", 0.05)), ("k", K_PATH, lognormal("50 W/(m K)", 0.02)),
                                    ("L", L_PATH, {"type": "uniform", "lower": "9.5 mm", "upper": "10.5 mm"})]),
                         model=copy.deepcopy(SLAB)).surrogate["T_max"]
    severe = uncertainty(slab_spec([("k", K_PATH, lognormal("50 W/(m K)", 0.6))]), model=copy.deepcopy(SLAB)).surrogate["T_max"]
    # the classes from the closed forms: q L / k, lognormal q and k, uniform L
    def moments_w(sq, sk, lo, hi, q=1e5, k=50.0):
        eq, eq2 = q * math.exp(sq ** 2 / 2), q * q * math.exp(2 * sq ** 2)
        ek, ek2 = math.exp(sk ** 2 / 2) / k, math.exp(2 * sk ** 2) / k ** 2       # of 1/k
        el, el2 = (lo + hi) / 2, (lo * lo + lo * hi + hi * hi) / 3
        mean = eq * ek * el
        return mean, math.sqrt(eq2 * ek2 * el2 - mean * mean)
    for s, (sq, sk, lo, hi), want in ((gentle, (0.05, 0.02, 0.0095, 0.0105), False), (severe, (0.0, 0.6, 0.01, 0.01), True)):
        mean, sd = moments_w(sq, sk, lo, hi)
        ratio, bias = s["std"] / sd, (s["mean"] - 300 - mean) / sd
        gentle_class = abs(ratio - 1) <= 0.05 and abs(bias) <= 0.05
        severe_class = abs(ratio - 1) > 0.25 or abs(bias) > 0.3
        print(f"H4: SD ratio {ratio:.4f}, bias {bias:.3f} SD, flagged {s['flagged']}")
        assert (gentle_class, severe_class) == (not want, want) and s["flagged"] == want


# -- held out (amendments 3 and 3a): fixed before any run --------------------------------------------------------

PHI = (lambda x: x, np.sin, lambda x: np.tanh(2 * x), lambda x: np.exp(x / 2), lambda x: x ** 3 / 3,
       lambda x: np.logaddexp(0.0, x), lambda x: 1 / (1 + x * x))


def held_out(k, centred):
    rng = np.random.default_rng(91000 + k)
    d = int(rng.integers(1, 7))
    mu = rng.uniform(-1, 1, d)
    sd = np.exp(rng.uniform(math.log(0.02), 0.0, d))
    a = rng.normal(size=d)
    phi = [PHI[int(rng.integers(0, len(PHI)))] for _ in range(d)]
    c = float(rng.normal(0, 0.1)) if d >= 2 else 0.0
    if centred:
        mu = np.zeros(d)

    def f(x):
        x = np.asarray(x, float)
        y = sum(a[i] * phi[i](x[i]) for i in range(d))
        return y + (c * x[0] * x[1] if d >= 2 else 0.0)
    names = [f"x{i}" for i in range(d)]
    result = uncertainty(spec([(n, normal(float(m), float(s))) for n, m, s in zip(names, mu, sd)]),
                         model=lambda v: {"y": np.asarray(f(np.vstack([np.asarray(v[n], float) for n in names])))})
    s = result.surrogate["y"]
    truth = np.random.default_rng((93000 if centred else 92000) + k).normal(size=(d, 2_000_000)) * sd[:, None] + mu[:, None]
    y = f(truth)
    mean, true_sd = float(y.mean()), float(y.std())
    if "withheld" in s:
        return "withheld", False                 # no number and no flag warning
    ratio, bias = s["std"] / true_sd, (s["mean"] - mean) / true_sd
    if abs(ratio - 1) <= 0.05 and abs(bias) <= 0.05:
        kind = "gentle"
    elif abs(ratio - 1) > 0.25 or abs(bias) > 0.3:
        kind = "severe"
    else:
        kind = "middle"
    return kind, s["flagged"]


def held_out_counts(ks, centred):
    counts = {}
    for k in ks:
        kind, flagged = held_out(k, centred)
        counts.setdefault(kind, [0, 0])
        counts[kind][0] += 1
        counts[kind][1] += bool(flagged)
    return counts


def judge(counts, group):
    g_n, g_flag = counts.get("gentle", [0, 0])
    s_n, s_flag = counts.get("severe", [0, 0])
    print(f"H {group}: {counts} (class: [members, flagged])")
    verdict = []
    if g_n >= 20:
        verdict.append(g_flag <= 0.10 * g_n + 3 * math.sqrt(0.09 * g_n))
    else:
        print(f"H1 {group}: registered, not decidable ({g_n} gentle)")
    # H2 by the strict reading: a withheld surrogate gives no flag warning, so its function counts as a missed severe
    w_n = counts.get("withheld", [0, 0])[0]
    n, missed = s_n + w_n, s_n - s_flag + w_n
    bound = 0.05 * n + 3 * math.sqrt(0.0475 * n)
    if n >= 20:
        verdict.append(missed <= bound)
        print(f"H2 {group}: {missed} of {n} severe missed against {bound:.2f}: "
              f"{'met' if missed <= bound else 'registered, not met'}")
        if w_n:
            b_out = 0.05 * s_n + 3 * math.sqrt(0.0475 * s_n)
            print(f"H2 {group}, post hoc readings: withheld outside the classes {s_n - s_flag} of {s_n} against "
                  f"{b_out:.2f}; withheld as flagged severe {s_n - s_flag} of {n} against {bound:.2f}")
    else:
        print(f"H2 {group}: registered, not decidable ({n} severe)")
    return verdict, (missed, n, round(bound, 2))


@pytest.mark.parametrize("centred", [False, True], ids=["A", "B"])
def test_held_out_default_30_reported(centred):
    judge(held_out_counts(range(30), centred), "AB"[centred] + " (30, reported)")


@pytest.mark.slow
@pytest.mark.parametrize("centred", [False, True], ids=["A", "B"])
def test_held_out_300(centred):
    verdict, h2 = judge(held_out_counts(range(300), centred), "AB"[centred])
    if centred:
        # group B, H2 by the strict reading: registered, not met (11 withheld counted as missed); H1 is met
        assert h2 == (11, 69, 8.88) and verdict == [True, False]
        print("H2 B: registered, not met (11 of 69 against 8.88)")
    else:
        assert all(verdict)
