# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Uncertainty and sensitivity analysis (simcase.uncertainty) on analytic models: gates G1-G5 and G7
(analytic part) of the pre-registration and its amendment 1 (fixed before implementation; never
loosened), and the refusals of the spec.

An analytic model is a Python callable through ``simcase.uncertainty``: the same driver code as a
document (spec reading, design, transforms, statistics, report) but for the evaluation.

* G1 linear model of five inputs, one of each distribution type (uncertainty_models.py): Sobol
  N = 4096, R = 8: |mean - exact| <= 1e-3 sigma_Y, |std / sigma_Y - 1| <= 5e-3, |S_i - exact| and
  |S_Ti - exact| <= 0.01, each exact value inside its 95 % interval or within 0.002 of it; Latin
  hypercube N = 4096, R = 8 with the moment and index thresholds doubled.
* G2 Ishigami, Sobol N = 16384, R = 4: |dS_i|, |dS_Ti| <= 0.015; the mean 3.5 within 1e-3 sigma_Y.
* G3 g-function, Sobol N = 16384, R = 4: |dS_i|, |dS_Ti| <= 0.015; Morris (r = 64, p = 4): the mu*
  ranking of inputs 1-4 is 1, 2, 3, 4 and inputs 5 and 6 have the smallest mu*.
* G4 Ishigami mean, RMSE over 32 seeds at N = 2^8 ... 2^14 (one replicate's mean each): least-squares
  slope of log2 RMSE on log2 N: Latin hypercube <= -0.40, scrambled Sobol <= -0.85, and Sobol's RMSE
  at 2^14 below the Latin hypercube's.
* G5 coverage of the 95 % intervals over 400 seeds: the linear model (Sobol N = 512, R = 8) for the
  mean, the standard deviation, the 0.05, 0.5, 0.95 quantiles and P(Y > 7), and Ishigami (Sobol
  N = 1024, R = 8) for S_1, S_2, S_T1, S_T3: each in [0.92, 0.98], the quantiles and the exceedance in
  [0.90, 0.99]. Known before the run (amendment 1, A3): the coordinator's probe gave 0.905 for the
  mean at R = 8.
* G7 (analytic): the same spec and seed give byte-identical uncertainty.json; the stored reference
  (uncertainty_reference_g1.json) holds the design and the statistics of a G1 run, written on
  OpenBLAS's SkylakeX kernel: the design identical, the statistics within 1e-12 relative. The design
  is bit-identical where the C library is the reference's (Linux x86_64: exp and log enter the inverse
  distribution functions, and their last digits differ on Windows and macOS); on every platform 112 of
  its 7168 rows, stored beside the hash, are compared within 1e-12.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

import numpy as np
import pytest

import simcase.uncertainty_analysis as driver
from simcase import UncertaintyError, uncertainty, uncertainty_plan

sys.path.insert(0, str(Path(__file__).parent))
import uncertainty_models as M  # noqa: E402

HERE = Path(__file__).parent
REFERENCE_G1 = HERE / "uncertainty_reference_g1.json"


def spec(inputs, method="sobol", samples=1024, replicates=8, seed=1, **analysis):
    return {"inputs": copy.deepcopy(inputs), "outputs": [{"name": "y"}],
            "design": {"method": method, "samples": samples, "replicates": replicates, "seed": seed},
            "analysis": analysis, "max_runs": 10_000_000}


def inside(entry, exact, slack):
    lo, hi = entry["interval"]
    return lo - slack <= exact <= hi + slack


# ----------------------------------------------------------------------------- G1

@pytest.mark.slow
@pytest.mark.parametrize("method, factor", [("sobol", 1), ("latin_hypercube", 2)])
def test_g1_linear_model_moments_and_indices_are_exact(method, factor):
    e = M.linear_exact()
    r = uncertainty(spec(M.LINEAR_INPUTS, method, 4096, 8, seed=11, sobol_indices=True), model=M.linear)
    s, idx = r.statistics["y"], r.sobol_indices["y"]
    mean_err = abs(s["mean"]["value"] - e["mean"]) / e["std"]
    std_err = abs(s["std"]["value"] / e["std"] - 1)
    first = [abs(idx[f"x{i + 1}"]["first"]["value"] - e["S"][i]) for i in range(5)]
    total = [abs(idx[f"x{i + 1}"]["total"]["value"] - e["S"][i]) for i in range(5)]
    print(f"G1 {method}: mean {mean_err:.3g} sigma, std {std_err:.3g}, S {max(first):.3g}, S_T {max(total):.3g}")
    assert mean_err <= 1e-3 * factor
    assert std_err <= 5e-3 * factor
    assert max(first) <= 0.01 * factor and max(total) <= 0.01 * factor
    if method == "sobol":
        assert inside(s["mean"], e["mean"], 0.002) and inside(s["std"], e["std"], 0.002)
        for i in range(5):
            assert inside(idx[f"x{i + 1}"]["first"], e["S"][i], 0.002), i
            assert inside(idx[f"x{i + 1}"]["total"], e["S"][i], 0.002), i


# ----------------------------------------------------------------------------- G2, G3

@pytest.mark.slow
def test_g2_ishigami_indices_are_exact():
    e = M.ishigami_exact()
    r = uncertainty(spec(M.ISHIGAMI_INPUTS, "sobol", 16384, 4, seed=12, sobol_indices=True), model=M.ishigami)
    idx = r.sobol_indices["y"]
    first = [abs(idx[f"x{i + 1}"]["first"]["value"] - e["S"][i]) for i in range(3)]
    total = [abs(idx[f"x{i + 1}"]["total"]["value"] - e["ST"][i]) for i in range(3)]
    mean_err = abs(r.statistics["y"]["mean"]["value"] - e["mean"]) / e["std"]
    print(f"G2: S {[round(v, 5) for v in first]}, S_T {[round(v, 5) for v in total]}, mean {mean_err:.3g} sigma")
    assert max(first) <= 0.015 and max(total) <= 0.015
    assert mean_err <= 1e-3


@pytest.mark.slow
def test_g3_g_function_indices_are_exact_and_morris_ranks_the_inputs():
    e = M.g_exact()
    r = uncertainty(spec(M.G_INPUTS, "sobol", 16384, 4, seed=13, sobol_indices=True), model=M.g_function)
    idx = r.sobol_indices["y"]
    first = [abs(idx[f"x{i + 1}"]["first"]["value"] - e["S"][i]) for i in range(6)]
    total = [abs(idx[f"x{i + 1}"]["total"]["value"] - e["ST"][i]) for i in range(6)]
    print(f"G3: S {[round(v, 5) for v in first]}, S_T {[round(v, 5) for v in total]}")
    assert max(first) <= 0.015 and max(total) <= 0.015
    m = uncertainty(spec(M.G_INPUTS, "sobol", 2, 2, seed=14, morris={"trajectories": 64, "levels": 4}),
                    model=M.g_function).morris["y"]
    mu_star = [m[f"x{i + 1}"]["mu_star"] for i in range(6)]
    print(f"G3 Morris mu*: {[round(v, 4) for v in mu_star]}")
    assert sorted(range(4), key=lambda i: -mu_star[i]) == [0, 1, 2, 3]
    assert max(mu_star[4], mu_star[5]) < min(mu_star[:4])


# ----------------------------------------------------------------------------- G4

@pytest.mark.slow
def test_g4_convergence_rate_of_the_ishigami_mean():
    sizes = [2 ** k for k in range(8, 15)]
    rmse = {}
    for method in ("latin_hypercube", "sobol"):
        rmse[method] = []
        for n in sizes:
            errors = []
            for seed in range(16):                    # 16 seeds x 2 replicates = 32 independent means
                r = uncertainty(spec(M.ISHIGAMI_INPUTS, method, n, 2, seed=1000 + seed), model=M.ishigami)
                errors.extend(v - 3.5 for v in r.statistics["y"]["mean"]["replicates"])
            rmse[method].append(math.sqrt(np.mean(np.square(errors))))
    slope = {k: float(np.polyfit(np.log2(sizes), np.log2(v), 1)[0]) for k, v in rmse.items()}
    print(f"G4: slopes {slope}; RMSE at 2^14 {rmse['latin_hypercube'][-1]:.3g} (LHS), {rmse['sobol'][-1]:.3g} (Sobol)")
    assert slope["latin_hypercube"] <= -0.40
    assert slope["sobol"] <= -0.85
    assert rmse["sobol"][-1] < rmse["latin_hypercube"][-1]


# ----------------------------------------------------------------------------- G5

@pytest.mark.slow
def test_g5_interval_coverage_over_400_seeds():
    e, ie = M.linear_exact(), M.ishigami_exact()
    dist = M.linear_distribution()
    exact = {"mean": e["mean"], "std": e["std"], **{f"q{q}": M.linear_quantile(q, dist) for q in (0.05, 0.5, 0.95)},
             "P(Y>7)": M.linear_exceedance(7.0, dist), "S1": ie["S"][0], "S2": ie["S"][1], "ST1": ie["ST"][0],
             "ST3": ie["ST"][2]}
    hits = {k: 0 for k in exact}
    repeats = 400
    for seed in range(1, repeats + 1):
        r = uncertainty(spec(M.LINEAR_INPUTS, "sobol", 512, 8, seed=seed, quantiles=[0.05, 0.5, 0.95],
                             exceedance={"y": 7.0}), model=M.linear)
        s = r.statistics["y"]
        got = {"mean": s["mean"], "std": s["std"], **{f"q{q}": s["quantiles"][repr(q)] for q in (0.05, 0.5, 0.95)},
               "P(Y>7)": s["exceedance"]}
        i = uncertainty(spec(M.ISHIGAMI_INPUTS, "sobol", 1024, 8, seed=seed, sobol_indices=True),
                        model=M.ishigami).sobol_indices["y"]
        got.update(S1=i["x1"]["first"], S2=i["x2"]["first"], ST1=i["x1"]["total"], ST3=i["x3"]["total"])
        for k, entry in got.items():
            hits[k] += inside(entry, exact[k], 0.0)
    coverage = {k: v / repeats for k, v in hits.items()}
    print(f"G5 coverage: {coverage}")
    failed = {}
    for k, c in coverage.items():
        lo, hi = (0.90, 0.99) if k.startswith(("q", "P")) else (0.92, 0.98)
        if not lo <= c <= hi:
            failed[k] = c
    assert not failed, failed


# ----------------------------------------------------------------------------- G7 (analytic)

def test_g7_the_same_spec_and_seed_give_byte_identical_reports(tmp_path):
    s = spec(M.LINEAR_INPUTS, "sobol", 256, 4, seed=21, sobol_indices=True, exceedance={"y": 7.0})
    a = uncertainty(s, model=M.linear, out=tmp_path / "a")
    b = uncertainty(s, model=M.linear, out=tmp_path / "b")
    ta, tb = (tmp_path / "a" / "uncertainty.json").read_bytes(), (tmp_path / "b" / "uncertainty.json").read_bytes()
    assert ta == tb and a.statistics == b.statistics
    assert (tmp_path / "a" / "samples.jsonl").read_bytes() == (tmp_path / "b" / "samples.jsonl").read_bytes()


def _g7_run():
    s = spec(M.LINEAR_INPUTS, "sobol", 256, 4, seed=21, sobol_indices=True, exceedance={"y": 7.0})
    r = uncertainty(s, model=M.linear)
    data = r.as_dict()
    design = np.array([[v["si"] for v in x["inputs"].values()] for x in data["samples"]], dtype="<f8")
    exact = np.ascontiguousarray(design[:, [0, 2, 3]])                  # normal, uniform, triangular
    return {"design_sha256": hashlib.sha256(design.tobytes()).hexdigest(), "design_shape": list(design.shape),
            "design_x1_x3_x4_sha256": hashlib.sha256(exact.tobytes()).hexdigest(),
            "design_every_64th_row": design[::64].tolist(),
            "statistics": data["statistics"], "sobol_indices": data["sobol_indices"]}


def _numbers(a, b, path=""):
    """Pairs of numbers at equal paths of two JSON values (the structures must be equal)."""
    if isinstance(a, dict):
        assert set(a) == set(b), path
        for k in a:
            yield from _numbers(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (x, z) in enumerate(zip(a, b)):
            yield from _numbers(x, z, f"{path}[{i}]")
    elif isinstance(a, float):
        yield path, a, b
    else:
        assert a == b, path


def _avx512_exp_and_log():
    """Whether NumPy runs its AVX-512 float64 exp and log, as on the reference's machine (None: NumPy does not say)."""
    try:
        from numpy.lib.introspect import opt_func_info
    except ImportError:
        return None
    current = [loop["current"] for name in ("exp", "log")
               for loop in opt_func_info(func_name=f"^{name}$", signature="float64")[name].values()]
    return bool(current) and all(c.startswith(("X86_V4", "AVX512")) for c in current)


def test_g7_the_design_and_statistics_equal_the_stored_reference():
    """The reference was written on Linux x86_64 with OpenBLAS's SkylakeX kernel; on another kernel the design
    must be identical and every statistic within 1e-12 relative (G7).

    Another C library changes the design's last digits, and so do NumPy's exp and log loops on a CPU without
    AVX-512: there the lognormal and truncated normal samples differ by at most 8.3e-16. So the stored rows are
    compared everywhere, within 1e-12 of max(1, |value|); on Linux x86_64 the three other inputs must be identical,
    and the whole design where NumPy runs the reference's loops."""
    got = _g7_run()
    ref = json.loads(REFERENCE_G1.read_text(encoding="utf-8"))
    assert got["design_shape"] == ref["design_shape"]
    rows, stored = np.array(got["design_every_64th_row"]), np.array(ref["design_every_64th_row"])
    spread = float(np.max(np.abs(rows - stored) / np.maximum(1.0, np.abs(stored))))
    print(f"G7: design rows within {spread:.3g} of the stored ones")
    assert rows.shape == stored.shape == (112, 5) and spread <= 1e-12
    if platform.system() == "Linux" and platform.machine() == "x86_64":
        assert got["design_x1_x3_x4_sha256"] == ref["design_x1_x3_x4_sha256"]
        if _avx512_exp_and_log():
            assert got["design_sha256"] == ref["design_sha256"]
    worst = 0.0
    for path, x, z in _numbers(got["statistics"], ref["statistics"]):
        worst = max(worst, abs(x - z) / max(abs(z), 1e-300) if x != z else 0.0)
    for path, x, z in _numbers(got["sobol_indices"], ref["sobol_indices"]):
        worst = max(worst, abs(x - z) / max(abs(z), 1e-300) if x != z else 0.0)
    print(f"G7: largest statistic difference {worst:.3g} relative")
    assert worst <= 1e-12


# ----------------------------------------------------------------------------- plan, report, estimators

def test_the_plan_counts_the_runs_before_anything_runs():
    s = {**spec(M.ISHIGAMI_INPUTS, "sobol", 1024, 8, sobol_indices=True, morris={"trajectories": 10, "levels": 4}),
         "max_runs": 50_000}
    plan = uncertainty_plan(s, model=M.ishigami)
    assert plan == {"replicates": 8, "per_replicate": 1024 * 5, "sampling": 1024 * 5 * 8, "morris": 40,
                    "total": 1024 * 5 * 8 + 40}


def test_the_indices_are_saltelli_2010_and_jansen_on_centred_outputs():
    """A1: the first-order estimator on outputs centred by the replicate mean over every row."""
    rng = np.random.default_rng(5)
    blocks = [(300 + rng.normal(size=64), 300 + rng.normal(size=64), [300 + rng.normal(size=64) for _ in range(2)])
              for _ in range(2)]
    got = driver._indices(blocks, 2, 0.95)
    for r, (ya, yb, yab) in enumerate(blocks):
        centre = np.concatenate([ya, yb, *yab]).mean()
        a, b = ya - centre, yb - centre
        v = np.concatenate([a, b]).var()
        for i in range(2):
            ab = yab[i] - centre
            assert got[i]["first"]["replicates"][r] == float(np.mean(b * (ab - a)) / v)
            assert got[i]["total"]["replicates"][r] == float(0.5 * np.mean((a - ab) ** 2) / v)


def test_the_standard_deviation_is_ddof_0_and_quantiles_are_hazen():
    """A2."""
    r = uncertainty(spec(M.LINEAR_INPUTS, "latin_hypercube", 64, 2, seed=3, quantiles=[0.05]), model=M.linear)
    ys = np.array([s["outputs"]["y"] for s in r.samples])
    per = [ys[:64], ys[64:]]
    assert r.statistics["y"]["std"]["replicates"] == [float(y.std(ddof=0)) for y in per]
    assert r.statistics["y"]["quantiles"]["0.05"]["replicates"] == [float(np.quantile(y, 0.05, method="hazen"))
                                                                    for y in per]


def test_no_exceedance_gives_the_rule_of_three_with_its_words():
    r = uncertainty(spec(M.LINEAR_INPUTS, "sobol", 64, 2, seed=4, exceedance={"y": 1e6}), model=M.linear)
    e = r.statistics["y"]["exceedance"]
    assert e["value"] == 0.0 and e["interval"] == [0.0, 3.0 / 128] and e["note"] == driver.RULE_OF_THREE


def test_failed_samples_of_a_callable_are_listed_and_statistics_withheld_or_conditional():
    """G9 (callable part): X_1 > 2.5 raises; every such row is listed, none dropped."""
    def fails(x):
        if np.any(x["x3"] > 2.5):
            raise ValueError("x3 above 2.5")
        return M.linear(x)
    s = spec(M.LINEAR_INPUTS, "latin_hypercube", 64, 2, seed=8)
    r = uncertainty(s, model=fails)
    x3 = np.array([sm["inputs"]["x3"]["si"] for sm in r.samples])
    assert [f["index"] for f in r.failures] == list(np.flatnonzero(x3 > 2.5))
    assert all(f["error"] == "ValueError: x3 above 2.5" for f in r.failures)
    assert r.status == "failed_samples"
    assert r.statistics["y"] == {"unit": "1", "withheld": f"{len(r.failures)} samples failed"}
    r2 = uncertainty({**s, "failures": "exclude"}, model=fails)
    st = r2.statistics["y"]
    assert st["conditional_on_success"] is True and st["samples"] == 128 - len(r2.failures)
    assert st["note"] == driver.CONDITIONAL.format(k=len(r2.failures), n=128)
    good = x3 <= 2.5
    y = np.array([sm["outputs"]["y"] if sm["status"] == "ok" else np.nan for sm in r2.samples])
    assert st["mean"]["replicates"] == [float(y[:64][good[:64]].mean()), float(y[64:][good[64:]].mean())]


def test_failed_rows_exclude_whole_sobol_blocks():
    def fails(x):
        if np.any(x["x3"] > 2.9):
            raise ValueError("x3 above 2.9")
        return M.linear(x)
    s = {**spec(M.LINEAR_INPUTS, "sobol", 64, 2, seed=9, sobol_indices=True), "failures": "exclude"}
    r = uncertainty(s, model=fails)
    failed = {(f["replicate"], f["row"]) for f in r.failures}
    assert r.sobol_indices["y"]["excluded_blocks"] == len(failed)
    assert r.sobol_indices["y"]["conditional_on_success"] is True


# ----------------------------------------------------------------------------- refusals

def _refused(s, words, model=M.linear):
    with pytest.raises(UncertaintyError) as err:
        uncertainty_plan(s, model=model)
    assert words in str(err.value), str(err.value)
    return str(err.value)


def _with(path, value, base=None):
    s = base or spec(M.LINEAR_INPUTS, "sobol", 64, 2)
    s = copy.deepcopy(s)
    node = s
    keys = path.split(".")
    for k in keys[:-1]:
        node = node[int(k)] if isinstance(node, list) else node[k]
    if value is _DELETE:
        del node[keys[-1]]
    else:
        node[int(keys[-1]) if isinstance(node, list) else keys[-1]] = value
    return s


_DELETE = object()

REFUSALS = {
    "U1 unknown type": (_with("inputs.0.distribution.type", "gumbel"),
                        "is not one of normal, lognormal, uniform, triangular, truncated_normal"),
    "U2 missing parameter": (_with("inputs.0.distribution.std", _DELETE), "a normal input takes mean, std; missing std"),
    "U2 extra parameter": (_with("inputs.0.distribution.shape", 2), "unknown shape"),
    "U2 not a number": (_with("inputs.0.distribution.mean", "1"), "must be a finite number"),
    "U3 std <= 0": (_with("inputs.0.distribution.std", 0), "inputs[0].distribution.std: must be above 0"),
    "U3 sigma_log <= 0": (_with("inputs.1.distribution.sigma_log", -0.1), "sigma_log: must be above 0"),
    "U3 lower >= upper": (_with("inputs.2.distribution.upper", 0), "upper: must be above lower"),
    "U3 mode outside": (_with("inputs.3.distribution.mode", 5), "mode: must be within [lower, upper]"),
    "U3 truncation mass": (_with("inputs.4.distribution", {"type": "truncated_normal", "mean": 0, "std": 1,
                                                           "lower": 9, "upper": 10}),
                           "is needed"),
    "U6 repeated input": (_with("inputs.1.name", "x1"), "repeats the input name 'x1'"),
    "U7 Sobol not a power of 2": (_with("design.samples", 100), "100 is not a power of 2"),
    "U7 samples < 2": (_with("design.samples", 1), "must be an integer of at least 2"),
    "U7 replicates < 2": (_with("design.replicates", 1), "at least 2 (the intervals need two)"),
    "U7 seed not an integer": (_with("design.seed", 1.5), "design.seed: must be a non-negative integer"),
    "U8 over budget": (_with("max_runs", 100), "the plan needs 128 runs: 128 sampling runs (2 replicates of 64); "
                                               "the limit is 100"),
    "U9 correlation": (_with("correlation", [[1, 0.5], [0.5, 1]]), "inputs are independent in this version"),
    "U9 unknown key": (_with("estimator", "x"), "has unknown keys ['estimator']"),
    "U11 confidence": (_with("analysis", {"confidence": 1.2}), "analysis.confidence: must be between 0 and 1"),
    "U11 quantile": (_with("analysis", {"quantiles": [0, 0.5]}), "analysis.quantiles[0]: must be between 0 and 1"),
    "U11 exceedance of no output": (_with("analysis", {"exceedance": {"z": 1}}), "names no output"),
    "U13 Morris with an unbounded input": (_with("analysis", {"morris": {"trajectories": 4}}),
                                           "Morris takes bounded inputs only"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_refusals_name_the_rule_before_any_run(case):
    s, words = REFUSALS[case]
    calls = []
    _refused(s, words, model=lambda x: calls.append(1) or M.linear(x))
    with pytest.raises(UncertaintyError):
        uncertainty(s, model=lambda x: calls.append(1) or M.linear(x))
    assert calls == []


def test_the_function_and_its_module_do_not_shadow_each_other():
    """simcase.uncertainty is the function, whatever was imported first; the driver module has its own
    name, so ``import simcase.uncertainty_analysis`` gives the module after the function is loaded."""
    import importlib
    import types

    import simcase
    assert callable(simcase.uncertainty) and not isinstance(simcase.uncertainty, types.ModuleType)
    module = importlib.import_module("simcase.uncertainty_analysis")
    assert isinstance(module, types.ModuleType) and module.uncertainty is simcase.uncertainty
    assert callable(simcase.uncertainty)
