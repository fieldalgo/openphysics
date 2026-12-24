# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.fit against several measured curves at once, on Python callables, and points left out.

The cases and their independent references:

* M1 (c): one curve in the ``curves`` form equals the current form bit for bit;
* M2: three linear curves sharing four parameters, against the weighted normal equations, the sandwich covariance
  (sigma given, unequal weights), (A^T A)^-1 (equal weights) and, without sigma, a noise scale per curve from the
  hat matrix with Welch-Satterthwaite degrees of freedom; a curve of 3 rows takes the pooled scale; replication;
* M3: refusals at their paths, and the W-FIT-REPEATED-ROWS warning;
* M4: y = (a + b) x and y = (a - b) x^2: each curve alone misses one direction, together they determine both;
* M6: per-curve effective degrees of freedom against the closed form and 400 draws; two noise levels a factor 10
  apart keep the coverage of the 95 % intervals;
* M7: the disagreement statistic against brute-force least-squares minima, its calibration, a planted offset;
* M8: points left out equal the same data without them; R2: 200 random linear multi-curve fits (seeds 20-199 slow).
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy import stats

from simcase import FitError, fit, fit_check
from simcase import parameter_fit as driver

NORMAL = 1.959963984540054          # the 97.5 % normal quantile (Phi(1.96) = 0.9750)


def hexes(values):
    return [None if v is None else float(v).hex() for v in values]


def matrix_hex(rows):
    return None if rows is None else [hexes(r) for r in rows]


def by_name(result):
    return {p["name"]: p for p in result.parameters}


def line_model(name, columns):
    """A callable y = sum theta_k f_k(x) over the named parameters."""
    def model(values):
        return {"y": sum(values[k] * f for k, f in columns.items())}
    model.__name__ = name
    return model


def curve_rows(prefix, y, sigma=None):
    out = []
    for i, v in enumerate(y):
        row = {"name": f"{prefix}{i}", "result": f"y[{i}]", "value": float(v)}
        if sigma is not None:
            row["sigma"] = float(sigma)
        out.append(row)
    return out


# -- M2: three linear curves ------------------------------------------------------------------------

THETA = {"t1": 2.0, "t2": -1.0, "t3": 0.5, "t4": 3.0}
NAMES = list(THETA)
XA, XB, XC = np.linspace(0, 1, 8), np.linspace(0, 2, 10), np.linspace(1, 2, 6)
COLUMNS = {"A": {"t1": np.ones_like(XA), "t2": XA}, "B": {"t2": XB, "t3": XB ** 2},
           "C": {"t1": np.ones_like(XC), "t4": XC ** 3}}
SIGMA2 = {"A": 0.01, "B": 0.05, "C": 0.2}
MODELS = {c: line_model(c, cols) for c, cols in COLUMNS.items()}


def m2_data(seed=0):
    rng = np.random.default_rng(seed)
    out = {}
    for c, cols in COLUMNS.items():
        clean = sum(THETA[k] * f for k, f in cols.items())
        out[c] = clean + rng.normal(0.0, SIGMA2[c], clean.size)
    return out


M2_Y = m2_data()


def m2_spec(weights=(1, 4, 0.25), sigma=True, cut=None, data=None, left_out=None):
    data = M2_Y if data is None else data
    curves = []
    for (c, cols), w in zip(COLUMNS.items(), weights):
        y = data[c] if cut is None or c != "C" else data[c][:cut]
        entry = {"name": c, "model": MODELS[c] if (cut is None or c != "C") else
                 line_model("C3", {k: f[:cut] for k, f in cols.items()}),
                 "parameters": list(cols), "data": curve_rows(c, y), "weight": w}
        if sigma:
            entry["sigma"] = SIGMA2[c]
        if left_out and c in left_out:
            entry["left_out"] = [{"row": f"{c}{i}", "reason": "test"} for i in left_out[c]]
        curves.append(entry)
    return {"parameters": [{"name": k, "lower": -10, "upper": 10, "start": 0} for k in NAMES], "curves": curves}


def design(cut=None, scales=None):
    """(X, y, curve of each row): the stacked design in the four parameters, each row divided by ``scales[c]``."""
    X, y, which = [], [], []
    for c, cols in COLUMNS.items():
        n = len(M2_Y[c]) if cut is None or c != "C" else cut
        for i in range(n):
            s = 1.0 if scales is None else scales[c]
            X.append([cols[k][i] / s if k in cols else 0.0 for k in NAMES])
            y.append(M2_Y[c][i] / s)
            which.append(c)
    return np.array(X), np.array(y), np.array(which)


def weights_of(which, weights):
    return np.array([dict(zip(COLUMNS, weights))[c] for c in which])


def spread(v):
    v = np.asarray(v)
    return float(np.sqrt(np.mean((v - v.mean()) ** 2)))


def per_curve_reference(X, y, which, w, nf_level=0.95):
    """The closed form without sigma: theta, the per-curve dof and scales, the sandwich, the Welch-Satterthwaite dof."""
    W = np.diag(w)
    A = np.linalg.inv(X.T @ W @ X)
    theta = A @ X.T @ W @ y
    P = X @ A @ X.T @ W
    M = np.eye(len(y)) - P
    dof_rows = np.diag(M @ M.T)
    e = X @ theta - y
    m, n = X.shape
    pooled = float((w * e ** 2).sum() / (m - n))
    var, kinds, dofs, groups = np.empty(m), {}, {}, []
    for c in COLUMNS:
        rows = which == c
        if not rows.any():
            continue
        d = float(dof_rows[rows].sum())
        dofs[c] = d
        if d >= 3 * (1 - 1e-9):
            var[rows] = (e[rows] ** 2).sum() / d
            kinds[c] = "own"
            groups.append((rows, d))
        else:
            var[rows] = pooled / w[rows][0]
            kinds[c] = "pooled"
    pooled_rows = np.array([kinds[c] == "pooled" for c in which])
    if pooled_rows.any():
        groups.append((pooled_rows, float(m - n)))
    cov = A @ X.T @ W @ np.diag(var) @ W @ X @ A
    parts = np.array([np.diag(A @ X[g].T @ np.diag((w * w * var)[g]) @ X[g] @ A) for g, _ in groups])
    nu = parts.sum(0) ** 2 / (parts ** 2 / np.array([d for _, d in groups])[:, None]).sum(0)
    return theta, cov, dofs, kinds, nu


def test_m2_the_optimum_and_the_sandwich_covariance_with_sigma_and_unequal_weights():
    result = fit(m2_spec())
    assert result.status == "converged", result.message
    X, y, which = design(scales=SIGMA2)
    w = weights_of(which, (1, 4, 0.25))
    W = np.diag(w)
    A = np.linalg.inv(X.T @ W @ X)
    theta = A @ X.T @ W @ y
    cov = A @ X.T @ W @ W @ X @ A
    got = np.array([by_name(result)[k]["value_si"] for k in NAMES])
    assert np.all(np.abs(got - theta) <= 1e-9 * np.abs(theta)), (got, theta)
    C = np.array(result.covariance)
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov)), (C, cov)
    for k, j in zip(NAMES, range(4)):
        p = by_name(result)[k]
        assert abs((p["interval_si"][1] - p["value_si"]) / p["standard_error_si"] / NORMAL - 1) <= 1e-9


def test_m2_with_equal_weights_the_covariance_is_the_plain_inverse():
    result = fit(m2_spec(weights=(1, 1, 1)))
    assert result.status == "converged", result.message
    X, _, _ = design(scales=SIGMA2)
    cov = np.linalg.inv(X.T @ X)
    C = np.array(result.covariance)
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov))


def test_m2_without_sigma_each_curve_has_its_own_scale_and_satterthwaite_dof():
    result = fit(m2_spec(sigma=False))
    assert result.status == "converged", result.message
    scales = {c: spread(M2_Y[c]) for c in COLUMNS}
    X, y, which = design(scales=scales)
    w = weights_of(which, (1, 4, 0.25))
    theta, cov, dofs, kinds, nu = per_curve_reference(X, y, which, w)
    got = np.array([by_name(result)[k]["value_si"] for k in NAMES])
    assert np.all(np.abs(got - theta) <= 1e-9 * np.abs(theta))
    C = np.array(result.covariance)
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov)), (C, cov)
    assert all(k == "own" for k in kinds.values())
    for b in result.curves:
        assert b["noise_scale"] == "own" and abs(b["goodness_of_fit"]["dof"] / dofs[b["name"]] - 1) <= 1e-9
    for j, k in enumerate(NAMES):
        p = by_name(result)[k]
        assert abs(p["dof"] / nu[j] - 1) <= 1e-9, (k, p["dof"], nu[j])
        half = (p["interval_si"][1] - p["value_si"]) / p["standard_error_si"]
        assert abs(half / stats.t.ppf(0.975, nu[j]) - 1) <= 1e-9


def test_m2_a_curve_with_fewer_than_three_effective_dof_takes_the_pooled_scale():
    result = fit(m2_spec(sigma=False, cut=3))
    assert result.status == "converged", result.message
    scales = {c: spread(M2_Y[c] if c != "C" else M2_Y[c][:3]) for c in COLUMNS}
    X, y, which = design(cut=3, scales=scales)
    w = weights_of(which, (1, 4, 0.25))
    theta, cov, dofs, kinds, nu = per_curve_reference(X, y, which, w)
    assert kinds["C"] == "pooled" and dofs["C"] < 3
    block = next(b for b in result.curves if b["name"] == "C")
    assert block["noise_scale"] == "pooled"
    assert driver.pooled_words("C", block["goodness_of_fit"]["dof"]) in result.report()
    C = np.array(result.covariance)
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov))


def test_m2_replication_a_weight_is_a_repeated_curve_without_sigma_and_sigma_over_root_w_with_it():
    doubled = m2_spec(weights=(1, 1, 0.25), sigma=False)
    b = doubled["curves"][1]
    b["data"] = b["data"] + [dict(r, name=r["name"] + "x") for r in b["data"]]
    b["model"] = line_model("B2", {k: np.concatenate([f, f]) for k, f in COLUMNS["B"].items()})
    b["data"] = [dict(r, result=f"y[{i}]") for i, r in enumerate(b["data"])]
    weighted = fit(m2_spec(weights=(1, 2, 0.25), sigma=False))
    repeated = fit(doubled)
    for k in NAMES:
        a, c = by_name(weighted)[k]["value_si"], by_name(repeated)[k]["value_si"]
        assert abs(a - c) <= 1e-10 * abs(c), (k, a, c)
    plain = m2_spec(weights=(1, 1, 0.25))
    plain["curves"][1]["sigma"] = SIGMA2["B"] / 2
    sigma_w = fit(m2_spec(weights=(1, 4, 0.25)))
    plain_fit = fit(plain)
    for k in NAMES:
        a, c = by_name(sigma_w)[k]["value_si"], by_name(plain_fit)[k]["value_si"]
        assert abs(a - c) <= 1e-10 * abs(c), (k, a, c)


# -- M1 (c): one curve in the curves form ----------------------------------------------------------

T = np.linspace(0.0, 2.0, 20)


def decay(values):
    return {"y": values["a"] * np.exp(-values["b"] * T)}


EXP = [{"name": "a", "lower": 0, "upper": 10, "start": 2}, {"name": "b", "lower": 0.5, "upper": 4, "start": 1}]


def v1_fields(result):
    data = result.as_dict()
    keep = {k: data[k] for k in driver.FitResult.__dataclass_fields__ if k in data and k not in ("timings", "format")}
    keep["residuals"] = [{k: v for k, v in r.items() if k != "curve"} for r in data["residuals"]]
    keep["history"] = [{k: v for k, v in h.items() if k != "curve"} for h in data["history"]]
    keep["parameters"] = [{k: v for k, v in p.items() if k not in ("dof", "quantile")} for p in data["parameters"]]
    keep["not_determined"] = [{k: v for k, v in d.items() if k != "seen_by"} for d in data["not_determined"]]
    return {k: v for k, v in keep.items() if k not in ("curves", "left_out", "disagreeing", "warnings", "misfit_all")}


@pytest.mark.parametrize("sigma", [0.02, None])
def test_m1c_one_curve_in_the_curves_form_equals_the_current_form_bit_for_bit(sigma):
    y = decay({"a": 1.0, "b": 2.0})["y"] + np.random.default_rng(0).normal(0, 0.02, T.size)
    data = [{"name": f"y{i}", "result": f"y[{i}]", "value": float(v), **({"sigma": sigma} if sigma else {})}
            for i, v in enumerate(y)]
    current = fit({"parameters": [dict(p) for p in EXP], "data": data}, model=decay)
    one = fit({"parameters": [dict(p) for p in EXP], "curves": [{"name": "c", "model": decay, "data": data}]})
    assert current.format == driver.FORMAT and one.format == driver.FORMAT_V2
    import json
    assert json.dumps(v1_fields(current), sort_keys=True) == json.dumps(v1_fields(one), sort_keys=True)
    assert matrix_hex(current.covariance) == matrix_hex(one.covariance)
    assert [p["value_si"].hex() for p in current.parameters] == [p["value_si"].hex() for p in one.parameters]


# -- M3: refusals and the repeated-row warning ------------------------------------------------------

def base_two():
    return {"parameters": [{"name": "t1", "lower": -10, "upper": 10}, {"name": "t2", "lower": -10, "upper": 10}],
            "curves": [{"name": "A", "model": MODELS["A"], "data": curve_rows("A", M2_Y["A"]), "sigma": 0.01},
                       {"name": "B", "model": line_model("B1", {"t2": XB}), "parameters": ["t2"],
                        "data": curve_rows("B", M2_Y["B"]), "sigma": 0.05}]}


def edited(change):
    spec = base_two()
    change(spec)
    return spec


def _set(path_keys, value):
    def change(spec):
        node = spec
        for k in path_keys[:-1]:
            node = node[k]
        node[path_keys[-1]] = value
    return change


def _del(path_keys):
    def change(spec):
        node = spec
        for k in path_keys[:-1]:
            node = node[k]
        del node[path_keys[-1]]
    return change


REFUSALS = [
    (_set(["curves", 1, "name"], "A"), "curves[1].name", "repeats the curve name"),
    (_set(["curves", 1, "weight"], 0), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "weight"], -1), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "weight"], float("nan")), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "weight"], float("inf")), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "weight"], True), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "weight"], "2"), "curves[1].weight", "above 0"),
    (_set(["curves", 1, "data"], []), "curves[1].data", "at least one row"),
    (_set(["curves", 1, "left_out"], [{"row": f"B{i}", "reason": "x"} for i in range(10)]), "curves[1].left_out",
     "leaves every row out"),
    (lambda s: (s["curves"][0].__setitem__("parameters", ["t1"]), s["curves"][1].__setitem__("parameters", ["t1"])),
     "parameters[1]", "is used by no curve"),
    (_set(["curves", 1, "parameters"], ["t9"]), "curves[1].parameters[0]", "is not a parameter"),
    (_del(["curves", 1, "sigma"]), "curves[1].sigma", "for every curve or for none"),
    (lambda s: [r.__setitem__("sigma", 0.1) for r in s["curves"][1]["data"]], "curves[1].sigma",
     "beside the rows' own sigma"),
    (_set(["curves", 1, "case"], {"physics.heat.x": "1 K"}), "curves[1].case", "takes no load case"),
    (_set(["curves", 1, "left_out"], [{"row": "B0", "reason": ""}]), "curves[1].left_out[0].reason", "missing or empty"),
    (_set(["curves", 1, "left_out"], [{"row": "B0", "reason": "   "}]), "curves[1].left_out[0].reason", "missing or empty"),
    (_set(["curves", 1, "left_out"], [{"row": "B0"}]), "curves[1].left_out[0].reason", "missing or empty"),
    (_set(["curves", 1, "left_out"], [{"row": "B0", "reason": "a\nb"}]), "curves[1].left_out[0].reason", "one line"),
    (_set(["curves", 1, "left_out"], [{"row": "B0", "reason": "x" * 201}]), "curves[1].left_out[0].reason",
     "at most 200"),
    (_set(["curves", 1, "left_out"], [{"row": "Q", "reason": "x"}]), "curves[1].left_out[0].row", "not a row"),
    (_set(["curves", 1, "left_out"], [{"row": "B0", "reason": "x"}, {"row": "B0", "reason": "y"}]),
     "curves[1].left_out[1].row", "twice"),
    (_set(["curves", 1, "model"], {"openphysics": "0.3"}), "curves[1].model", "all documents or all callables"),
    (lambda s: s.__setitem__("data", []), "curves", "beside data"),
    (_set(["curves", 1, "data"], [{"name": "B0", "result": "y[0]", "value": "x"}]), "curves[1].data[0].value",
     "finite number"),
]


@pytest.mark.parametrize("change, path, words", REFUSALS)
def test_m3_a_spec_that_cannot_run_is_refused_at_its_path(change, path, words):
    spec = edited(change)
    for call in (fit, fit_check):
        with pytest.raises(FitError) as info:
            call(spec)
        assert info.value.spec_path == path and words in str(info.value), (path, str(info.value))
        assert info.value.code == "E-CONTRACT"


def test_m3_a_copied_curve_is_refused_and_a_copied_file_too(tmp_path):
    spec = base_two()
    spec["curves"][1] = dict(spec["curves"][0], name="A2")
    with pytest.raises(FitError) as info:
        fit(spec)
    assert info.value.spec_path == "curves[1]" and "a copy, not a repeat" in str(info.value)
    (tmp_path / "a.csv").write_text("name,value,result\nA0,1,y[0]\nA1,2,y[1]\n", encoding="utf-8")
    (tmp_path / "b.csv").write_text("name,value,result\nA0,1,y[0]\nA1,2,y[1]\n", encoding="utf-8")
    spec = base_two()
    spec["curves"][0]["data"] = {"csv": str(tmp_path / "a.csv")}
    spec["curves"][1]["data"] = {"csv": str(tmp_path / "b.csv")}
    with pytest.raises(FitError) as info:
        fit_check(spec)
    assert info.value.spec_path == "curves[1].data.csv" and "the same bytes" in str(info.value)


def test_m3_an_equal_row_in_two_curves_of_one_model_is_a_warning_and_changes_nothing():
    model = MODELS["A"]
    rows_a = curve_rows("A", M2_Y["A"])
    rows_b = curve_rows("B", M2_Y["A"] + 0.003)
    rows_b[2] = dict(rows_a[2], name="B2")                     # the same result, value and sigma as A's row 2
    spec = {"parameters": [{"name": "t1", "lower": -10, "upper": 10}, {"name": "t2", "lower": -10, "upper": 10}],
            "curves": [{"name": "A", "model": model, "data": rows_a, "sigma": 0.01},
                       {"name": "B", "model": model, "data": rows_b, "sigma": 0.01}]}
    result = fit(spec)
    assert result.status == "converged", result.message
    assert [w["code"] for w in result.warnings] == [driver.REPEATED_ROWS]
    assert result.warnings[0]["path"] == "curves[1].data[2]" and "curves[0].data[2]" in result.warnings[0]["message"]
    assert driver.REPEATED_ROWS in result.report()
    assert fit_check(spec)["warnings"] == result.warnings
    apart = {**spec, "curves": [spec["curves"][0], dict(spec["curves"][1], data=[dict(r) for r in rows_b])]}
    apart["curves"][1]["data"][2]["value"] = rows_a[2]["value"]          # the same numbers, a different model below
    other = line_model("A2", COLUMNS["A"])
    apart["curves"][1]["model"] = other
    moved = fit(apart)
    assert moved.warnings == []
    assert matrix_hex(moved.covariance) == matrix_hex(result.covariance)
    assert [p["value_si"].hex() for p in moved.parameters] == [p["value_si"].hex() for p in result.parameters]


# -- M4: a pair only the curves together determine -------------------------------------------------

X4 = np.linspace(1.0, 2.0, 10)


def m4_spec(third=False):
    rng = np.random.default_rng(1)
    ya = 3 * X4 + rng.normal(0, 0.01, 10)
    yb = 1 * X4 ** 2 + rng.normal(0, 0.01, 10)
    params = [{"name": "a", "lower": 0, "upper": 5, "start": 1}, {"name": "b", "lower": 0, "upper": 5, "start": 1}]
    if third:
        params.append({"name": "c", "lower": 0, "upper": 5, "start": 1})
    return {"parameters": params,
            "curves": [{"name": "A", "model": lambda v: {"y": (v["a"] + v["b"]) * X4},
                        "parameters": ["a", "b", "c"] if third else ["a", "b"],
                        "data": curve_rows("A", ya), "sigma": 0.01},
                       {"name": "B", "model": lambda v: {"y": (v["a"] - v["b"]) * X4 ** 2},
                        "parameters": ["a", "b"], "data": curve_rows("B", yb), "sigma": 0.01}]}


def angle(u, v):
    u, v = np.asarray(u) / np.linalg.norm(u), np.asarray(v) / np.linalg.norm(v)
    return math.acos(min(1.0, abs(float(u @ v))))


def test_m4_two_parameters_only_the_curves_together_determine():
    result = fit(m4_spec())
    assert result.status == "converged", result.message
    X = np.vstack([np.column_stack([X4, X4]), np.column_stack([X4 ** 2, -X4 ** 2])]) / 0.01
    cov = np.linalg.inv(X.T @ X)
    C = np.array(result.covariance)
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov))
    for name in ("a", "b"):
        p = by_name(result)[name]
        assert p["interval"] is not None and driver.JOINT_FLAG in p["flags"], p["flags"]
    blocks = {b["name"]: b for b in result.curves}
    for name, expected in (("A", (1, -1)), ("B", (1, 1))):
        dirs = [d for d in blocks[name]["not_determined"] if len(d["parameters"]) == 2]
        assert len(dirs) == 1
        assert angle([dirs[0]["scaled"]["a"], dirs[0]["scaled"]["b"]], expected) <= 1e-3


def test_m4_a_parameter_that_no_curve_sees_has_no_interval():
    result = fit(m4_spec(third=True))
    assert result.status == "converged", result.message
    c = by_name(result)["c"]
    assert c["interval"] is None and "not determined" in c["flags"]
    entry = next(d for d in result.not_determined if d["parameters"] == ["c"])
    assert entry["seen_by"] == []
    for name in ("a", "b"):
        p = by_name(result)[name]
        assert p["interval"] is not None and p["conditional_on"] == ["c"]


def test_a_parameter_one_curve_alone_determines_is_named_only_when_no_other_rows_check_it():
    """With the M4 pair, a curve C that sees a alone does not get a named: A and B together determine a. A curve D
    that alone takes d does: nothing else in the data checks d. In M2, t3 is fixed by B alone and t4 by C alone,
    while t1 and t2 are each seen by two curves."""
    spec = m4_spec()
    rng = np.random.default_rng(2)
    spec["parameters"].append({"name": "d", "lower": -5, "upper": 5, "start": 0})
    spec["curves"] += [{"name": "C", "model": lambda v: {"y": v["a"] * X4}, "parameters": ["a"],
                        "data": curve_rows("C", 2 * X4 + rng.normal(0, 0.01, 10)), "sigma": 0.01},
                       {"name": "D", "model": lambda v: {"y": v["a"] + v["d"] * X4}, "parameters": ["a", "d"],
                        "data": curve_rows("D", 2 + 0.5 * X4 + rng.normal(0, 0.01, 10)), "sigma": 0.01}]
    result = fit(spec)
    assert result.status == "converged", result.message
    flags = {p["name"]: p["flags"] for p in result.parameters}
    assert flags["d"] == [driver.one_curve_flag("D", "d")], flags
    assert not any("determines" in f for name in ("a", "b") for f in flags[name]), flags
    lines = result.report().splitlines()
    assert any(t.startswith("  d = ") and t.endswith("only curve 'D' determines d; nothing else in these data checks it")
               for t in lines), lines
    m2 = {p["name"]: p for p in fit(m2_spec()).parameters}
    flags = {name: p["flags"] for name, p in m2.items()}
    assert driver.one_curve_flag("B", "t3") in flags["t3"] and driver.one_curve_flag("C", "t4") in flags["t4"]
    assert not any("determines" in f for f in flags["t2"]), flags
    # O5 (fit amendment 6): t1, seen by A (sigma 0.01) and C (sigma 0.2), is now named at A; its verdict changed, so
    # it is recorded as registered, not met, with its factor, and printed rather than asserted
    named = m2["t1"].get("one_curve")
    if named is None:
        print("O5: M2 t1 not named, as before")
    else:
        print(f"O5: M2 t1 named at curve {named['curve']}, F = {named['factor']:.3g}: registered, not met (was not named)")
    # only A determines a and b, but B checks a + b, which reaches both: neither is named
    rng = np.random.default_rng(3)
    checked = {"parameters": [{"name": "a", "lower": 0, "upper": 5, "start": 1},
                              {"name": "b", "lower": 0, "upper": 5, "start": 1}],
               "curves": [{"name": "A", "model": lambda v: {"y": v["a"] + v["b"] * X4},
                           "data": curve_rows("A", 1 + 2 * X4 + rng.normal(0, 0.01, 10)), "sigma": 0.01},
                          {"name": "B", "model": lambda v: {"y": (v["a"] + v["b"]) * X4},
                           "data": curve_rows("B", 3 * X4 + rng.normal(0, 0.01, 10)), "sigma": 0.01}]}
    result = fit(checked)
    assert result.status == "converged", result.message
    assert not any("determines" in f for p in result.parameters for f in p["flags"]), result.parameters


T_SHIFT = np.linspace(0.0, 4.0, 12)


def shift_spec(ya, yb, offsets):
    """Two curves of y = a exp(-b t) sharing a and b, sigma 0.02; with offsets, each curve adds its own offset."""
    def model(own):
        def f(v):
            return {"y": v["a"] * np.exp(-v["b"] * T_SHIFT) + (v[own] if offsets else 0.0)}
        return f
    params = [{"name": "a", "lower": 0.1, "upper": 10, "start": 1.5},
              {"name": "b", "lower": 0.01, "upper": 5, "start": 0.5}]
    if offsets:
        params += [{"name": "off_A", "lower": -1, "upper": 1, "start": 0},
                   {"name": "off_B", "lower": -1, "upper": 1, "start": 0}]
    return {"parameters": params,
            "curves": [{"name": c, "model": model(f"off_{c}"), "data": curve_rows(c, y), "sigma": 0.02,
                        "parameters": ["a", "b"] + ([f"off_{c}"] if offsets else [])}
                       for c, y in (("A", ya), ("B", yb))]}


def test_a_calibration_shift_per_curve_and_an_offset_parameter_per_curve():
    """Each curve's points all shifted by one draw of N(0, sigma) (a calibration error per curve): the 95 % interval
    of the shared b covers its truth in far fewer than 95 % of 200 draws; an offset parameter per curve restores
    the coverage (seeds 0-199, the example of the docs' several curves)."""
    covered = {False: 0, True: 0}
    for seed in range(200):
        rng = np.random.default_rng(seed)
        clean = 2.0 * np.exp(-0.8 * T_SHIFT)
        ya = clean + rng.normal(0, 0.02, T_SHIFT.size) + rng.normal(0, 0.02)
        yb = clean + rng.normal(0, 0.02, T_SHIFT.size) + rng.normal(0, 0.02)
        for offsets in (False, True):
            result = fit(shift_spec(ya, yb, offsets))
            assert result.status == "converged", result.message
            lo, hi = by_name(result)["b"]["interval"]
            covered[offsets] += lo <= 0.8 <= hi
    print(f"b covered: without offsets {covered[False]} of 200, with an offset per curve {covered[True]} of 200")
    assert covered[False] <= 160 and covered[True] >= 182, covered


# -- M6 and M7: goodness of fit per curve, disagreement ----------------------------------------------

X6A, X6B = np.linspace(0, 1, 12), np.linspace(0, 1, 8)
TRUTH6 = {"t1": 1.0, "t2": 2.0, "t3": -1.0}
F6A = line_model("A6", {"t1": np.ones(12), "t2": X6A})
F6B = line_model("B6", {"t1": np.ones(8), "t3": X6B})


def m6_spec(ya, yb, weights=(1, 1), sigma=(0.1, 0.1)):
    def entry(name, f, params, y, w, s):
        e = {"name": name, "model": f, "parameters": params, "data": curve_rows(name, y), "weight": w}
        if s is not None:
            e["sigma"] = s
        return e
    return {"parameters": [{"name": k, "lower": -10, "upper": 10, "start": 0} for k in TRUTH6],
            "curves": [entry("A", F6A, ["t1", "t2"], ya, weights[0], sigma[0]),
                       entry("B", F6B, ["t1", "t3"], yb, weights[1], sigma[1])]}


CLEAN_A = TRUTH6["t1"] + TRUTH6["t2"] * X6A
CLEAN_B = TRUTH6["t1"] + TRUTH6["t3"] * X6B
X6 = np.vstack([np.column_stack([np.ones(12), X6A, np.zeros(12)]), np.column_stack([np.ones(8), np.zeros(8), X6B])])
WHICH6 = np.array(["A"] * 12 + ["B"] * 8)


def dof_reference(w):
    W = np.diag(w)
    X = X6 / 0.1
    P = X @ np.linalg.inv(X.T @ W @ X) @ X.T @ W
    M = np.eye(20) - P
    d = np.diag(M @ M.T)
    return {"A": float(d[:12].sum()), "B": float(d[12:].sum())}


@pytest.fixture(scope="module")
def m6_draws():
    rng = np.random.default_rng(10)
    out = []
    for _ in range(400):
        ya, yb = CLEAN_A + rng.normal(0, 0.1, 12), CLEAN_B + rng.normal(0, 0.1, 8)
        out.append((fit(m6_spec(ya, yb)), fit(m6_spec(ya, yb, weights=(1, 9))),
                    fit(m6_spec(ya, yb, sigma=(None, None)))))
    return out


def test_m6_per_curve_dof_and_probability_against_the_closed_form(m6_draws):
    for k, w in ((0, np.array([1.0] * 12 + [1.0] * 8)), (1, np.array([1.0] * 12 + [9.0] * 8))):
        ref = dof_reference(w)
        result = m6_draws[0][k]
        assert result.status == "converged", result.message
        blocks = {b["name"]: b for b in result.curves}
        for c in "AB":
            g = blocks[c]["goodness_of_fit"]
            assert abs(g["dof"] / ref[c] - 1) <= 1e-9, (k, c, g["dof"], ref[c])
            assert g["probability"] == pytest.approx(stats.chi2.sf(g["chi_square"], g["dof"]), rel=1e-12, abs=0)
        if k == 0:
            assert abs(blocks["A"]["goodness_of_fit"]["dof"] + blocks["B"]["goodness_of_fit"]["dof"] - 17) <= 1e-12


def test_m6_the_mean_chi_square_of_each_curve_is_its_effective_dof(m6_draws):
    for k, w in ((0, np.array([1.0] * 20)), (1, np.array([1.0] * 12 + [9.0] * 8))):
        ref = dof_reference(w)
        for c in "AB":
            chi = np.array([next(b for b in d[k].curves if b["name"] == c)["goodness_of_fit"]["chi_square"]
                            for d in m6_draws])
            se = chi.std(ddof=1) / math.sqrt(chi.size)
            assert abs(chi.mean() - ref[c]) <= 3 * se, (k, c, chi.mean(), ref[c], se)


def test_m7b_the_disagreement_probability_is_calibrated(m6_draws):
    band = (0.05 - 3 * math.sqrt(0.05 * 0.95 / 400), 0.05 + 3 * math.sqrt(0.05 * 0.95 / 400))
    assert band == pytest.approx((0.0173, 0.0827), abs=1e-4)
    for k in (0, 2):
        for c in "AB":
            p = np.array([next(b for b in d[k].curves if b["name"] == c)["disagreement"]["probability"]
                          for d in m6_draws])
            share = float(np.mean(p < 0.05))
            assert band[0] <= share <= band[1], (k, c, share)


def test_m7d_the_share_of_fits_that_flag_a_curve_without_a_bias(m6_draws):
    # amendment 3: Holm keeps the chance of any flagged curve at most 0.01; 400 draws: 0.01 + 3 sqrt(0.01 0.99 / 400)
    limit = 0.01 + 3 * math.sqrt(0.01 * 0.99 / 400)
    assert limit == pytest.approx(0.0249, abs=1e-4)
    for k in (0, 2):
        share = float(np.mean([bool(d[k].disagreeing) for d in m6_draws]))
        assert share <= limit, (k, share)


SLOPES = (2.0, -1.0, 0.5, 1.5, -2.0)
LINE_ROWS = (12, 8, 10, 6, 9)


def lines_spec(ys):
    """Amendment 3a: K curves y = t1 + t_(k+1) x, no sigma."""
    curves = []
    for k, y in enumerate(ys):
        x = np.linspace(0, 1, LINE_ROWS[k])
        curves.append({"name": f"L{k + 1}", "model": line_model(f"L{k + 1}", {"t1": np.ones(x.size), f"s{k + 1}": x}),
                       "parameters": ["t1", f"s{k + 1}"], "data": curve_rows(f"L{k + 1}_", y)})
    names = ["t1"] + [f"s{k + 1}" for k in range(len(ys))]
    return {"parameters": [{"name": n, "lower": -10, "upper": 10, "start": 0} for n in names], "curves": curves}


def lines_draws(count, seed):
    rng = np.random.default_rng(seed)
    flagged = 0
    for _ in range(400):
        ys = []
        for k in range(count):
            x = np.linspace(0, 1, LINE_ROWS[k])
            ys.append(1.0 + SLOPES[k] * x + rng.normal(0, 0.1, x.size))
        result = fit(lines_spec(ys))
        assert result.status == "converged", result.message
        flagged += bool(result.disagreeing)
    return flagged


def test_m7d_false_alarms_without_sigma_for_two_three_and_five_curves(m6_draws):
    # amendment 3a: 400 draws for each count (2: M6's draws; 3: default_rng(13); 5: default_rng(15)); each share at most
    # 0.01 + 3 sqrt(0.01 0.99 / 400), the 1200 together at most 0.01 + 3 sqrt(0.01 0.99 / 1200)
    flagged = {2: sum(bool(d[2].disagreeing) for d in m6_draws), 3: lines_draws(3, 13), 5: lines_draws(5, 15)}
    print("M7d without sigma, fits that flag a curve:", {k: v / 400 for k, v in flagged.items()})
    for count, n in flagged.items():
        assert n / 400 <= 0.01 + 3 * math.sqrt(0.01 * 0.99 / 400), (count, n)
    assert sum(flagged.values()) / 1200 <= 0.01 + 3 * math.sqrt(0.01 * 0.99 / 1200), flagged


def knee(a):
    return a if a <= 4 else 4 + (a - 4) - (a - 4) ** 2 / 16


def test_m16_a_parameter_linear_only_near_the_start_gets_no_secant_at_the_optimum():
    rng = np.random.default_rng(16)
    ya = knee(7.0) * X4 + rng.normal(0, 0.01, 10)
    yb = 1.0 * X4 ** 2 + rng.normal(0, 0.01, 10)
    spec = {"parameters": [{"name": "a", "lower": 0, "upper": 10, "start": 1},
                           {"name": "b", "lower": -10, "upper": 10, "start": 0}],
            "curves": [{"name": "A", "model": lambda v: {"y": knee(v["a"]) * X4}, "parameters": ["a"],
                        "data": curve_rows("A", ya), "sigma": 0.01},
                       {"name": "B", "model": lambda v: {"y": v["b"] * X4 ** 2}, "parameters": ["b"],
                        "data": curve_rows("B", yb), "sigma": 0.01}]}
    result = fit(spec)
    assert result.status == "converged", result.message
    assert result.jacobian["linear"] == {"A": [], "B": ["b"]}, result.jacobian.get("linear")
    a = by_name(result)["a"]["value_si"]
    slope = 1.0 if a <= 4 else 1 - (a - 4) / 8
    J = np.zeros((20, 2))
    J[:10, 0] = slope * X4 / 0.01
    J[10:, 1] = X4 ** 2 / 0.01
    cov = np.linalg.inv(J.T @ J)
    C = np.array([[0.0 if v is None else v for v in row] for row in result.covariance])
    assert np.all(np.abs(C - cov) <= 1e-6 * np.abs(cov)), (C, cov)


def test_m6_two_noise_levels_a_factor_ten_apart_keep_the_coverage():
    rng = np.random.default_rng(11)
    covered = {k: 0 for k in TRUTH6}
    for _ in range(400):
        ya, yb = CLEAN_A + rng.normal(0, 0.01, 12), CLEAN_B + rng.normal(0, 0.1, 8)
        result = fit(m6_spec(ya, yb, sigma=(None, None)))
        assert result.status == "converged", result.message
        assert [b["noise_scale"] for b in result.curves] == ["own", "own"]
        for k, truth in TRUTH6.items():
            lo, hi = by_name(result)[k]["interval"]
            covered[k] += lo <= truth <= hi
    for k, n in covered.items():
        assert 0.9173 <= n / 400 <= 0.9827, (k, n / 400)


X7C, X7D = np.linspace(0, 1, 6), np.array([0.0, 1.0])
F7C = line_model("C7", {"t1": np.ones(6), "t4": X7C ** 2})
F7D = line_model("D7", {"t5": np.ones(2), "t6": X7D})


def m7_spec(sigma=True):
    rng = np.random.default_rng(12)
    ya, yb = CLEAN_A + rng.normal(0, 0.1, 12), CLEAN_B + rng.normal(0, 0.1, 8)
    yc = 1.0 + 0.5 * X7C ** 2 + rng.normal(0, 0.1, 6)
    yd = 2.0 - X7D + rng.normal(0, 0.1, 2)
    spec = m6_spec(ya, yb, sigma=(0.1, 0.1) if sigma else (None, None))
    spec["parameters"] += [{"name": k, "lower": -10, "upper": 10, "start": 0} for k in ("t4", "t5", "t6")]
    for name, f, params, y in (("C", F7C, ["t1", "t4"], yc), ("D", F7D, ["t5", "t6"], yd)):
        e = {"name": name, "model": f, "parameters": params, "data": curve_rows(name, y)}
        if sigma:
            e["sigma"] = 0.1
        spec["curves"].append(e)
    return spec, {"A": ya, "B": yb, "C": yc, "D": yd}


def m7_design(scales):
    cols = {"A": (["t1", "t2"], [np.ones(12), X6A]), "B": (["t1", "t3"], [np.ones(8), X6B]),
            "C": (["t1", "t4"], [np.ones(6), X7C ** 2]), "D": (["t5", "t6"], [np.ones(2), X7D])}
    names = ["t1", "t2", "t3", "t4", "t5", "t6"]
    blocks = []
    for c, (ps, fs) in cols.items():
        Xc = np.zeros((fs[0].size, 6))
        for p, f in zip(ps, fs):
            Xc[:, names.index(p)] = f / scales[c]
        blocks.append(Xc)
    which = np.concatenate([[c] * b.shape[0] for c, b in zip(cols, blocks)])
    return np.vstack(blocks), which, names


def lstsq_rss(X, y):
    keep = np.linalg.norm(X, axis=0) > 0
    theta = np.zeros(X.shape[1])
    if keep.any():
        theta[keep] = np.linalg.lstsq(X[:, keep], y, rcond=None)[0]
    r = X @ theta - y
    return float(r @ r), np.linalg.matrix_rank(X[:, keep]) if keep.any() else 0, theta, keep


@pytest.mark.parametrize("sigma", [True, False])
def test_m7a_the_disagreement_equals_brute_force_minima(sigma):
    spec, ys = m7_spec(sigma)
    result = fit(spec)
    assert result.status == "converged", result.message
    scales = {c: 0.1 if sigma else spread(ys[c]) for c in ys}
    X, which, names = m7_design(scales)
    y = np.concatenate([ys[c] / scales[c] for c in "ABCD"])
    whole, k_all, theta_all, _ = lstsq_rss(X, y)
    for b in result.curves:
        c = b["name"]
        others = which != c
        rest, k_o, theta_o, keep_o = lstsq_rss(X[others], y[others])
        dis = b["disagreement"]
        if sigma:
            # amendment 4 of the several-curves study: the difference only, k = dof1 - dof_self degrees of freedom;
            # the brute force is min chi^2 (all) - min chi^2 (the others) - min chi^2 (c alone)
            own_rss, k_c, _, _ = lstsq_rss(X[which == c], y[which == c])
            dof1 = int((which == c).sum()) - (k_all - k_o)
            dof_self = int((which == c).sum()) - k_c
            if c == "D":
                assert dis["testable"] is False and dis["reason"]
                continue
            assert dis["dof"] == dof1 - dof_self, (c, dis["dof"], dof1 - dof_self)
            G = whole - rest - own_rss
            assert abs(dis["statistic"] / G - 1) <= 1e-9, (c, dis["statistic"], G)
            assert abs(dis["own"]["statistic"] / own_rss - 1) <= 1e-9 and dis["own"]["dof"] == dof_self
        else:
            # amendment 3: the leave-one-out Welch-type test, against its brute force by exact least squares
            ref = loo_reference(X, y, which, np.ones(len(y)), c)
            if c == "D":
                assert dis["testable"] is False and dis["reason"] and ref is None
                continue
            T, k, nu, p = ref
            assert dis["dof"] == k, (c, dis["dof"], k)
            for got, want in ((dis["statistic"], T), (dis["dof_others"], nu), (dis["probability"], p)):
                assert abs(got / want - 1) <= 1e-9, (c, got, want)
        for j, name in enumerate(names):
            se = by_name(result)[name]["standard_error_si"]
            got = dis["shift_without"][name]
            if not keep_o[j]:
                assert got is None
            else:
                want = (theta_o[j] - theta_all[j]) / se
                assert abs(got - want) <= 1e-9 * max(abs(want), 1.0), (c, name, got, want)


def _basis(A, tol=1e-10):
    """An orthonormal basis of col(A) (zero columns dropped), by the SVD of A's unit columns."""
    norms = np.linalg.norm(A, axis=0)
    keep = norms > 0
    if not keep.any():
        return np.zeros((A.shape[0], 0))
    U, sv, _ = np.linalg.svd(A[:, keep] / norms[keep], full_matrices=False)
    return U[:, sv >= tol * sv[0]]


def loo_reference(X, y, which, w, c):
    """Amendment 3's test without sigma by brute force: (T, k, nu, probability) of curve c, or None when not testable.
    The others refit by exact weighted least squares (numpy.linalg.pinv), their scales and dofs from that refit, and
    c's own fit; X and y are scaled by each curve's data scale."""
    o = which != c
    sw = np.sqrt(w)
    Xw = X[o] * sw[o][:, None]
    pinv = np.linalg.pinv(Xw, rcond=1e-10)
    theta = pinv @ (y[o] * sw[o])
    rank_o = np.linalg.matrix_rank(Xw, tol=1e-10 * np.linalg.norm(Xw, 2))
    e_o = X[o] @ theta - y[o]
    P = X[o] @ pinv @ np.diag(sw[o])
    M = np.eye(int(o.sum())) - P
    dof_rows = np.diag(M @ M.T)
    m_o = int(o.sum())
    pooled = float(np.sum(w[o] * e_o ** 2) / (m_o - rank_o))
    var = np.empty(m_o)
    groups, pooled_rows = [], np.zeros(m_o, dtype=bool)
    for g in sorted(set(which[o].tolist())):
        rows = which[o] == g
        d = float(dof_rows[rows].sum())
        if d >= 3 * (1 - 1e-9):
            var[rows] = (e_o[rows] ** 2).sum() / d
            groups.append((rows, d))
        else:
            var[rows] = pooled / w[o][rows][0]
            pooled_rows |= rows
    if pooled_rows.any():
        groups.append((pooled_rows, float(m_o - rank_o)))
    cov_part = lambda mask: pinv @ np.diag(w[o] * var * mask) @ pinv.T
    Xc, yc = X[~o], y[~o]
    e = Xc @ theta - yc
    _, sv, Vt = np.linalg.svd(Xw, full_matrices=True)
    null = Vt[rank_o:].T
    H = _basis(Xc)
    Nb = _basis(Xc @ null) if null.shape[1] else np.zeros((Xc.shape[0], 0))
    U, sb, _ = np.linalg.svd(H - Nb @ (Nb.T @ H) if Nb.shape[1] else H, full_matrices=False)
    B = U[:, sb > 0.5]
    k, dof_self = B.shape[1], Xc.shape[0] - H.shape[1]
    if k < 1 or dof_self < 1:
        return None
    u = e - H @ (H.T @ e)
    s2 = float(u @ u) / dof_self
    BX = B.T @ Xc
    V = s2 * np.eye(k) + BX @ cov_part(np.ones(m_o)) @ BX.T
    Vinv = np.linalg.inv(V)
    q = B.T @ e
    T = float(q @ Vinv @ q) / k
    terms = [(s2 * float(np.trace(Vinv)), dof_self)] + [(float(np.trace(Vinv @ BX @ cov_part(mask) @ BX.T)), d)
                                                          for mask, d in groups]
    nu = k ** 2 / sum(t ** 2 / d for t, d in terms if t > 0)
    return T, k, nu, float(stats.f.sf(T, k, nu))


EXP3 = [{"name": "a", "lower": 0, "upper": 10, "start": 2}, {"name": "b", "lower": 0.5, "upper": 4, "start": 1}]


def m7c_spec(offset, seeds=(40, 41, 42)):
    curves = []
    for k, seed in enumerate(seeds):
        y = decay({"a": 1.0, "b": 2.0})["y"] + np.random.default_rng(seed).normal(0, 0.02, T.size)
        if k == 2:
            y = y + offset
        curves.append({"name": f"c{k + 1}", "model": decay, "data": curve_rows(f"c{k + 1}_", y), "sigma": 0.02})
    curves[1]["model"] = lambda v: decay(v)
    curves[2]["model"] = lambda v: decay(v)
    return {"parameters": [dict(p) for p in EXP3], "curves": curves}


# amendment 3: the held-out seeds, fixed before they were run
# amendment 3a: (40-45) were run once before the approval and are no longer held out; these are, fixed before a run
M7C_SEEDS = ((60, 61, 62), (63, 64, 65))


@pytest.mark.parametrize("seeds", M7C_SEEDS)
def test_m7c_a_curve_with_a_planted_offset_disagrees_and_the_control_does_not(seeds):
    planted = fit(m7c_spec(0.06, seeds))
    assert planted.status == "converged", planted.message
    dis = {b["name"]: b["disagreement"] for b in planted.curves}
    assert dis["c3"]["probability"] < 1e-3
    assert max(dis, key=lambda c: dis[c]["statistic"] / dis[c]["dof"]) == "c3"
    assert planted.disagreeing == ["c3"]
    assert driver.disagree_words("c3", dis["c3"]["probability"]) in planted.report()
    control = fit(m7c_spec(0.0, seeds))
    assert all(b["disagreement"]["probability"] >= 0.01 for b in control.curves)
    assert control.disagreeing == [] and "disagrees with the other curves" not in control.report()


# -- M8: points left out -----------------------------------------------------------------------------

def same_fit(a, b):
    assert [p["value_si"].hex() for p in a.parameters] == [p["value_si"].hex() for p in b.parameters]
    assert matrix_hex(a.covariance) == matrix_hex(b.covariance)
    assert a.evaluations == b.evaluations and a.history == b.history and a.residuals == b.residuals


def test_m8a_rows_left_out_equal_the_data_without_them():
    left = {"A": [2], "B": [5], "C": [0]}
    with_left = fit(m2_spec(left_out=left))
    data = {c: np.delete(M2_Y[c], left[c]) for c in COLUMNS}
    spec = m2_spec(data=data)
    for e, c in zip(spec["curves"], COLUMNS):
        keep = [i for i in range(len(M2_Y[c])) if i not in left[c]]
        e["data"] = [dict(r, name=f"{c}{keep[i]}", result=f"y[{keep[i]}]") for i, r in enumerate(e["data"])]
    without = fit(spec)
    same_fit(with_left, without)
    assert [(e["curve"], e["name"]) for e in with_left.left_out] == [("A", "A2"), ("B", "B5"), ("C", "C0")]
    values = {k: by_name(with_left)[k]["value_si"] for k in NAMES}
    for e in with_left.left_out:
        i = int(e["name"][1:])
        f = MODELS[e["curve"]]({k: values[k] for k in COLUMNS[e["curve"]]})["y"][i]
        assert e["model"] == float(f)
        assert abs(e["residual"] - (e["model"] - e["value_si"]) / e["sigma_si"]) <= 1e-12 * max(1, abs(e["residual"]))
        assert e["reason"] == "test"


def test_m8c_the_report_line_of_points_left_out():
    result = fit(m2_spec(left_out={"A": [2], "B": [5]}))
    assert "  left out: 2 of 24 points (not in the fit): A/A2: test; B/B5: test" in result.report().split("\n")
    none = fit(m2_spec())
    assert "  left out: none of 24 points" in none.report().split("\n")
    assert driver.left_out_line([], 5, False) == "left out: none of 5 points"
    assert driver.left_out_line([{"curve": "data", "name": "T3", "line": 5, "reason": "the probe came loose"},
                                 {"curve": "data", "name": "T7", "line": 9, "reason": "outlier"}], 10, False) == \
        "left out: 2 of 12 points (not in the fit): T3 (line 5): the probe came loose; T7 (line 9): outlier"


# -- R2: random linear multi-curve fits ------------------------------------------------------------

def random_multi(seed):
    rng = np.random.default_rng(seed)
    n = int(rng.integers(2, 5))
    names = [f"t{k}" for k in range(n)]
    ncurves = int(rng.integers(2, 5))
    takes = [sorted(rng.choice(n, size=int(rng.integers(1, n + 1)), replace=False).tolist()) for _ in range(ncurves)]
    for k in range(n):
        if not any(k in t for t in takes):
            takes[int(rng.integers(ncurves))].append(k)
    takes = [sorted(set(t)) for t in takes]
    truth = rng.uniform(-2, 2, n)
    lower = truth + rng.uniform(-1.0, 0.5, n)
    upper = lower + rng.uniform(0.5, 3.0, n)
    start = lower + rng.uniform(0.1, 0.9, n) * (upper - lower)
    given = bool(seed % 2)
    curves, blocks = [], []
    for c in range(ncurves):
        m = int(rng.integers(3, 9))
        x = np.linspace(0, 1, m) + rng.uniform(0, 0.1)
        basis = [x ** (k % 3 + 1) * (1 + 0.3 * k) if k % 2 else np.exp(x * (0.5 + 0.2 * k)) for k in range(n)]
        offset = (0.0, 300.0, 1e6)[int(rng.integers(3))]
        sigma = float(rng.uniform(0.01, 0.1))
        w = [0.25, 1.0, 4.0, float(rng.lognormal(0, 1))][int(rng.integers(4))]
        y = offset + sum(truth[k] * basis[k] for k in takes[c]) + rng.normal(0, sigma, m)
        F = np.column_stack([basis[k] if k in takes[c] else np.zeros(m) for k in range(n)])
        cols = {names[k]: basis[k] for k in takes[c]}

        def model(v, cols=cols, offset=offset, m=m):
            return {"y": offset + sum(v[k] * f for k, f in cols.items())}
        drop = rng.choice(m, size=int(rng.integers(0, min(2, m - 1) + 1)), replace=False).tolist()
        entry = {"name": f"c{c}", "model": model, "parameters": [names[k] for k in takes[c]],
                 "data": curve_rows(f"c{c}_", y), "weight": w}
        if given:
            entry["sigma"] = sigma
        curves.append(entry)
        blocks.append({"F": F, "y": y - offset, "sigma": sigma if given else None, "w": w, "drop": sorted(drop)})
    spec = {"parameters": [{"name": names[k], "lower": float(lower[k]), "upper": float(upper[k]),
                            "start": float(start[k])} for k in range(n)], "curves": curves}
    return spec, blocks, lower, upper


def stacked(blocks, drop=True):
    A, b = [], []
    for blk in blocks:
        keep = [i for i in range(len(blk["y"])) if not (drop and i in blk["drop"])]
        y = blk["y"][keep]
        scale = math.sqrt(blk["w"]) / blk["scale"]
        A.append(blk["F"][keep] * scale)
        b.append(y * scale)
    return np.vstack(A), np.concatenate(b)


def brute(A, b, lower, upper):
    best, best_theta = math.inf, None
    n = A.shape[1]
    for sides in itertools.product((0, -1, 1), repeat=n):
        theta = np.where(np.array(sides) == -1, lower, np.where(np.array(sides) == 1, upper, 0.0))
        free = [k for k in range(n) if sides[k] == 0]
        fixed = [k for k in range(n) if sides[k] != 0]
        rest = b - A[:, fixed] @ theta[fixed]
        if free:
            theta[free] = np.linalg.lstsq(A[:, free], rest, rcond=None)[0]
        if np.all(theta >= lower - 1e-12) and np.all(theta <= upper + 1e-12):
            r = A @ theta - b
            if 0.5 * float(r @ r) < best:
                best, best_theta = 0.5 * float(r @ r), theta
    return best, best_theta


def check_random_multi(seed):
    spec, blocks, lower, upper = random_multi(seed)
    for blk, entry in zip(blocks, spec["curves"]):
        values = np.array([r["value"] for r in entry["data"]])
        keep = [i for i in range(values.size) if i not in blk["drop"]]
        kept = values[keep]
        blk["scale"] = blk["sigma"] if blk["sigma"] is not None else (
            spread(kept) or float(np.sqrt(np.mean(kept ** 2))) or 1.0)         # the fit's data scale
        if blk["drop"]:
            entry["left_out"] = [{"row": entry["data"][i]["name"], "reason": "random"} for i in blk["drop"]]
    result = fit(spec)
    if result.status == "not_converged":
        return
    assert result.status == "converged", (seed, result.message)
    A, b = stacked(blocks)
    best, _ = brute(A, b, lower, upper)
    theta = np.array([p["value_si"] for p in result.parameters])
    r = A @ theta - b
    got = 0.5 * float(r @ r)
    assert got <= best * (1 + 1e-6) + 1e-300, (seed, got, best)
    # left out against deleted
    deleted = {**spec, "curves": []}
    for blk, entry in zip(blocks, spec["curves"]):
        e = {k: v for k, v in entry.items() if k != "left_out"}
        e["data"] = [r for i, r in enumerate(entry["data"]) if i not in blk["drop"]]
        deleted["curves"].append(e)
    if any(blk["drop"] for blk in blocks):
        other = fit(deleted)
        assert [p["value_si"].hex() for p in result.parameters] == [p["value_si"].hex() for p in other.parameters]
        assert matrix_hex(result.covariance) == matrix_hex(other.covariance)
        assert result.residuals == other.residuals and result.evaluations == other.evaluations
    # every converged fit without a parameter "not determined" (withheld, as registered). A parameter at a bound is
    # held at its bound value: the fit reports None in its covariance row and column, and the covariance of the
    # others conditional on it; the closed form is the same formula on the free columns, the residuals taken with the
    # bound parameters at their values. Exactly that is compared.
    if not any("not determined" in p["flags"] for p in result.parameters):
        free = [j for j, p in enumerate(result.parameters) if p["at_bound"] is None]
        held = [j for j in range(len(result.parameters)) if j not in free]
        C = result.covariance
        for j in held:
            assert all(v is None for v in C[j]) and all(row[j] is None for row in C), (seed, j, C)
        if free:
            which = np.concatenate([[k] * (len(blk["y"]) - len(blk["drop"])) for k, blk in enumerate(blocks)])
            w = np.array([blocks[k]["w"] for k in which])
            X = A / np.sqrt(w)[:, None]
            Xf = X[:, free]
            if result.sigma == "absolute":
                Ainv = np.linalg.inv(Xf.T @ np.diag(w) @ Xf)
                cov = Ainv @ Xf.T @ np.diag(w ** 2) @ Xf @ Ainv
                if np.all(w == w[0]):
                    cov = np.linalg.inv(Xf.T @ Xf)
            else:
                cov = multi_reference_cov(X, b / np.sqrt(w), which, w, theta, free)
            Cf = np.array([[C[a][c] for c in free] for a in free], dtype=float)
            assert np.all(np.abs(Cf - cov) <= 1e-6 * np.abs(cov) + 1e-12 * np.abs(cov).max()), (seed, Cf, cov)
        return True
    return False


def multi_reference_cov(X, y, which, w, theta, free=None):
    """The covariance without sigma of the ``free`` columns (all by default), the others held at their values."""
    e = X @ theta - y
    if free is not None:
        X = X[:, free]
    W = np.diag(w)
    A = np.linalg.inv(X.T @ W @ X)
    P = X @ A @ X.T @ W
    M = np.eye(len(y)) - P
    dof_rows = np.diag(M @ M.T)
    m, n = X.shape
    if len(set(which.tolist())) == 1:
        return A * float((w * e ** 2).sum() / (m - n))
    pooled = float((w * e ** 2).sum() / (m - n))
    var = np.empty(m)
    for c in sorted(set(which.tolist())):
        rows = which == c
        d = float(dof_rows[rows].sum())
        var[rows] = (e[rows] ** 2).sum() / d if d >= 3 * (1 - 1e-9) else pooled / w[rows][0]
    return A @ X.T @ W @ np.diag(var) @ W @ X @ A


@pytest.mark.parametrize("seed", range(20))
def test_r2_random_multi_curve_fits_reach_the_constrained_optimum(seed):
    check_random_multi(seed)


@pytest.mark.slow
@pytest.mark.parametrize("seed", range(20, 200))
def test_r2_random_multi_curve_fits_slow(seed):
    check_random_multi(seed)
