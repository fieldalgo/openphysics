# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.uncertainty at the ends of the sample: quantiles beyond the plotting positions and exceedance intervals
that would have zero width (docs/packages/simcase/uncertainty.md, "Quantiles beyond the samples").

* T1: q 0.999 and 0.9999 at N x R = 64 x 4 and q 0.9999 at 256 x 8, standard normal, Sobol, 40 seeds: withheld
  in every seed, with the samples per replicate they need (500, 5000, 5000);
* T2: the boundary at N = 64: 1/(2N) and 1 - 1/(2N) are kept and equal the smallest and largest sample; just
  beyond them withheld; N is the smallest replicate's count;
* T3: P = 0.0234 and 0.01 at N = 64, R = 4, seeds 0-99: the 95 % interval covers in at least 89 of 100;
* T4: equal fractions give [p - 1/N, p + 1/N] clipped, with the note; all zero keeps the rule of three;
* T5: 200 seeded configurations inside the range: bit for bit against numpy's Hazen quantile and the t interval;
* amendment 1: T7, T8 quantiles beside the ends keep their value without an interval; T9, T10 equal exceedance
  fractions take the wider of p +- 1/N and Clopper-Pearson, all above mirrors none above; T11 the report's line.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import stats

import simcase.uncertainty_analysis as driver
from simcase import uncertainty

NORMAL = [{"name": "x", "distribution": {"type": "normal", "mean": 0, "std": 1}}]


def identity(v):
    return {"y": v["x"]}


def spec(samples, replicates, seed, method="sobol", **analysis):
    return {"inputs": [dict(i) for i in NORMAL], "outputs": [{"name": "y"}],
            "design": {"method": method, "samples": samples, "replicates": replicates, "seed": seed},
            "analysis": analysis, "max_runs": 10_000_000}


@pytest.mark.parametrize("q, n, r, needed", [(0.999, 64, 4, 500), (0.9999, 64, 4, 5000), (0.9999, 256, 8, 5000)])
def test_t1_a_quantile_beyond_the_plotting_positions_is_withheld_in_every_seed(q, n, r, needed):
    for seed in range(40):
        got = uncertainty(spec(n, r, seed, quantiles=[q]), model=identity).statistics["y"]["quantiles"][repr(q)]
        assert got["value"] is None and got["interval"] is None and got["replicates"] is None, (seed, got)
        assert f"needs at least {needed} samples per replicate" in got["withheld"], got["withheld"]
        assert f"N = {n} " in got["withheld"]


def test_t1_the_report_names_each_withheld_quantile():
    r = uncertainty(spec(64, 4, 0, quantiles=[0.5, 0.999]), model=identity)
    lines = [line for line in r.report().splitlines() if "quantile" in line]
    assert len(lines) == 1 and "0.999 withheld" in lines[0] and "500" in lines[0], lines


@pytest.mark.parametrize("q, kept", [(0.0078125, True), (0.9921875, True), (0.0078, False), (0.9922, False),
                                     (0.99, True), (0.01, True)])
def test_t2_the_outermost_plotting_positions_are_kept_and_beyond_them_withheld(q, kept):
    r = uncertainty(spec(64, 4, 7, quantiles=[q]), model=identity)
    got = r.statistics["y"]["quantiles"][repr(q)]
    assert (got["value"] is not None) == kept, got
    if q in (0.0078125, 0.9921875, 0.99, 0.01):       # amendment 1, R3: beside the ends the interval is withheld
        assert got["interval"] is None and "needs at least" in got["interval_withheld"], got
    if q in (0.0078125, 0.9921875):
        y = r.samples
        ends = [min, max][q > 0.5]
        per = [[s["outputs"]["y"] for s in y if s["replicate"] == k] for k in range(4)]
        assert got["replicates"] == [float(ends(v)) for v in per]


def test_t2_n_is_the_smallest_replicate():
    # one failed sample in replicate 0 leaves it 63 samples: 1 - 1/(2 * 63) < 0.9921875, so q = 0.9921875 is withheld
    s = spec(64, 4, 7, quantiles=[0.9921875])
    first = uncertainty(s, model=identity).samples
    lost = min(x["outputs"]["y"] for x in first if x["replicate"] == 0)

    def model(v):
        if np.any(np.asarray(v["x"]) == lost):
            raise ValueError("one failed sample")
        return {"y": v["x"]}

    s["failures"] = "exclude"
    got = uncertainty(s, model=model).statistics["y"]
    assert got["samples_per_replicate"] == [63, 64, 64, 64]
    assert got["quantiles"]["0.9921875"]["value"] is None and "N = 63 " in got["quantiles"]["0.9921875"]["withheld"]


@pytest.mark.parametrize("p", [0.0234, 0.01])
def test_t3_an_exceedance_interval_covers_in_at_least_89_of_100_seeds(p):
    threshold = float(stats.norm.isf(p))
    covered = equal = 0
    for seed in range(100):
        e = uncertainty(spec(64, 4, seed, exceedance={"y": threshold}), model=identity).statistics["y"]["exceedance"]
        covered += e["interval"][0] <= p <= e["interval"][1]
        equal += len(set(e["replicates"])) == 1 and e["replicates"][0] > 0
    print(f"P = {p}: covered {covered} of 100, equal fractions in {equal}")
    assert covered >= 89, (covered, equal)


def test_t4_equal_fractions_are_one_sample_wide_and_all_zero_keeps_the_rule_of_three():
    seen = {"equal": False, "all": False}
    for seed in range(40):
        e = uncertainty(spec(64, 4, seed, exceedance={"y": float(stats.norm.isf(0.0234))}),
                        model=identity).statistics["y"]["exceedance"]
        if len(set(e["replicates"])) == 1 and e["replicates"][0] > 0:
            p = e["replicates"][0]
            k = round(p * 64) * 4
            alpha = 1 - 0.95                              # the stated confidence, as the code takes it
            cp = [float(stats.beta.ppf(alpha / 2, k, 256 - k + 1)),
                  float(stats.beta.ppf(1 - alpha / 2, k + 1, 256 - k))]
            assert e["value"] == p
            assert e["interval"] == [max(0.0, min(p - 1 / 64, cp[0])), min(1.0, max(p + 1 / 64, cp[1]))]
            assert e["note"] == driver.ONE_SAMPLE
            seen["equal"] = True
    every = uncertainty(spec(64, 4, 0, exceedance={"y": -100.0}), model=identity).statistics["y"]["exceedance"]
    assert every["replicates"] == [1.0] * 4 and every["interval"] == [1.0 - 3.0 / 256, 1.0]
    assert every["note"] == driver.RULE_OF_THREE_ALL
    none = uncertainty(spec(64, 4, 0, exceedance={"y": 100.0}), model=identity).statistics["y"]["exceedance"]
    assert none["interval"] == [0.0, 3.0 / 256] and none["note"] == driver.RULE_OF_THREE
    assert seen["equal"]


def _t_interval(estimates, confidence=0.95):
    e = np.asarray(estimates, dtype=np.float64)
    m = float(e.mean())
    half = float(stats.t.ppf(0.5 + confidence / 2, len(e) - 1) * e.std(ddof=1) / math.sqrt(len(e)))
    return [m - half, m + half], m


def test_t5_inside_the_range_every_value_is_numpys_and_the_t_interval_bit_for_bit():
    rng = np.random.default_rng(2026)
    for case in range(200):
        n = int(rng.choice([16, 32, 64, 128, 256, 512]))
        r = int(rng.integers(2, 9))
        method = ["sobol", "latin_hypercube"][case % 2]
        lo = 3 / (2 * n)                              # amendment 1: inside R3's band the interval is withheld
        qs = sorted({float(round(v, 4)) for v in rng.uniform(max(0.01, lo), min(0.99, 1 - lo), 3)})
        qs = [q for q in qs if lo <= q <= 1 - lo]
        threshold = float(rng.uniform(-1.5, 1.5))
        res = uncertainty(spec(n, r, case, method, quantiles=qs, exceedance={"y": threshold}), model=identity)
        s = res.statistics["y"]
        per = [np.array([x["outputs"]["y"] for x in res.samples if x["replicate"] == k]) for k in range(r)]
        for q in qs:
            got = s["quantiles"][repr(q)]
            want = [float(np.quantile(y, q, method="hazen")) for y in per]
            interval, m = _t_interval(want)
            assert got["replicates"] == want and got["value"] == m and got["interval"] == interval, (case, q)
        fractions = [float((y > threshold).mean()) for y in per]
        e = s["exceedance"]
        assert e["replicates"] == fractions
        if len(set(fractions)) > 1:
            interval, m = _t_interval(fractions)
            assert e["value"] == m and e["interval"] == [max(0.0, interval[0]), min(1.0, interval[1])], case
            assert "note" not in e


# -- amendment 1 ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("n, r", [(64, 4), (64, 16), (256, 8)])
@pytest.mark.parametrize("x", [0.5, 0.75, 1.0, 1.5, 2.5, 5.0])
def test_t7_beside_the_ends_the_interval_is_withheld_and_beyond_it_covers(n, r, x):
    q = 1.0 - x / n
    truth = float(stats.norm.ppf(q))
    covered = withheld = 0
    for seed in range(100):
        got = uncertainty(spec(n, r, seed, quantiles=[q]), model=identity).statistics["y"]["quantiles"][repr(q)]
        assert got["value"] is not None
        if got["interval"] is None:
            withheld += 1
            needed = math.ceil(3 / (2 * (x / n)))
            assert f"needs at least {needed} samples per replicate" in got["interval_withheld"], got
        else:
            covered += got["interval"][0] <= truth <= got["interval"][1]
    print(f"T7 {n}x{r} (1-q)N = {x}: withheld {withheld}, covered {covered} of 100")
    if x < 1.5:
        assert withheld == 100
    else:
        assert withheld == 0 and covered >= 89


@pytest.mark.parametrize("n, r", [(64, 4), (64, 16)])
def test_t8_a_lognormal_beside_its_end_gets_no_interval(n, r):
    q = 1.0 - 1.0 / n
    s = spec(n, r, 0, quantiles=[q])
    s["inputs"] = [{"name": "x", "distribution": {"type": "lognormal", "median": 1, "sigma_log": 1}}]
    for seed in range(100):
        s["design"]["seed"] = seed
        got = uncertainty(s, model=identity).statistics["y"]["quantiles"][repr(q)]
        assert got["interval"] is None and got["value"] is not None


SIX = [{"name": f"x{i}", "distribution": {"type": "normal", "mean": 0, "std": 1}} for i in range(6)]


def six(v):
    return {"y": sum(v[f"x{i}"] for i in range(6))}


@pytest.mark.parametrize("method, p", [("sobol", 0.3), ("sobol", 0.95), ("latin_hypercube", 0.05),
                                       ("latin_hypercube", 0.3)])
def test_t9_equal_fractions_with_six_inputs_cover(method, p):
    threshold = float(math.sqrt(6) * stats.norm.isf(p))
    covered = equal = equal_covered = 0
    for seed in range(100):
        s = spec(64, 2, seed, method, exceedance={"y": threshold})
        s["inputs"] = [dict(i) for i in SIX]
        e = uncertainty(s, model=six).statistics["y"]["exceedance"]
        hit = e["interval"][0] <= p <= e["interval"][1]
        covered += hit
        if len(set(e["replicates"])) == 1 and 0 < e["replicates"][0] < 1:
            equal += 1
            equal_covered += hit
    need = math.floor(equal * (0.95 - 3 * math.sqrt(0.95 * 0.05 / equal))) if equal else 0
    print(f"T9 {method} P {p}: covered {covered} of 100; equal fractions {equal}, of these covered {equal_covered}"
          f" (gate {need})")
    assert covered >= 89 and equal_covered >= need


@pytest.mark.parametrize("r", [2, 4])
def test_t10_all_above_mirrors_none_above(r):
    every = uncertainty(spec(64, r, 0, exceedance={"y": -100.0}), model=identity).statistics["y"]["exceedance"]
    none = uncertainty(spec(64, r, 0, exceedance={"y": 100.0}), model=identity).statistics["y"]["exceedance"]
    assert every["interval"] == [1.0 - 3.0 / (64 * r), 1.0] and every["note"] == driver.RULE_OF_THREE_ALL
    assert none["interval"] == [0.0, 3.0 / (64 * r)] and none["note"] == driver.RULE_OF_THREE
    assert every["value"] == 1.0 and none["value"] == 0.0


def test_t11_the_report_gives_each_exceedance_with_its_interval_and_note():
    r = uncertainty(spec(64, 4, 0, exceedance={"y": 100.0}), model=identity)
    lines = [line for line in r.report().splitlines() if "P(y >" in line]
    assert len(lines) == 1 and "[0, 0.0117188]" in lines[0] and "rule of three" in lines[0], lines
