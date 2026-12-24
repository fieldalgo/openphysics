"""simcase.fit: residuals correlated in row order (W-FIT-CORRELATED), the gates of the correlated-residuals study.

The registration and its amendment 1 fix the statistic (Durbin-Watson d over each curve's weighted residuals in row
order), its null (the fit's own linearized projection), the rule of when a curve is tested, the decision (lower tail,
0.01, Holm's step-down over the curves) and what the result, the report and strict do. Every reference here is
computed in this file: d from the residuals the result lists, and p from a Monte Carlo of the same ratio under a
projection built from the model's analytic Jacobian, not from the fit's.

* C1: d and p on twelve configurations; C2: today's intervals under AR(1) noise against the closed form;
* C3: false alarms on white noise; C4: detection; C5: a random check; C6: the order of the rows;
* C7: several curves; C8: strict and accept; C9: the noise floor; C13: the moment approximation; C14: a wrong model.
"""

from __future__ import annotations

import copy
import functools
import math

import numpy as np
import pytest
from scipy import stats

from simcase import FitError, fit
from simcase import parameter_fit as driver


# the default draw counts (post hoc, amendment 2 of the study: the registered ones took 41.5 s of the 20 s budget;
# the registered counts run in the slow tests, each band recomputed for its count)
C2_DEFAULT = 50
C3_DEFAULT = 100
C3A_DEFAULT = 2
C4_DEFAULT = 50
C5_DEFAULT = 10
C7A_DEFAULT = 30
C7B_DEFAULT = 100
C7B_CONFIGURATIONS = 1


def P(name, lower, upper, start):
    return {"name": name, "lower": lower, "upper": upper, "start": start}


def rows(y, sigma=None, prefix="y"):
    out = []
    for i, v in enumerate(y):
        row = {"name": f"{prefix}{i}", "result": f"y[{i}]", "value": float(v)}
        if sigma is not None:
            row["sigma"] = float(sigma if np.isscalar(sigma) else sigma[i])
        out.append(row)
    return out


def ar1(rng, phi, n, s):
    """A stationary AR(1) series of lag-1 correlation phi and marginal standard deviation s."""
    e = np.empty(n)
    e[0] = rng.normal(0.0, s)
    w = rng.normal(0.0, s * math.sqrt(1.0 - phi * phi), n)
    for i in range(1, n):
        e[i] = phi * e[i - 1] + w[i]
    return e


def model_of(f):
    return lambda p: {"y": np.asarray(f(p), dtype=float)}


def dw(e):
    e = np.asarray(e, dtype=float)
    return float(np.sum(np.diff(e) ** 2) / np.sum(e ** 2))


def correlation(result, curve=None):
    """A curve's test: the fit's own with one curve (the current form, or one curve), else the curve's block."""
    if len(result.curves) <= 1:
        return result.goodness_of_fit["correlation"]
    return next(c for c in result.curves if c["name"] == curve)["goodness_of_fit"]["correlation"]


def curve_names(result):
    return [cv["name"] for cv in result.curves] if len(result.curves) > 1 else [None]


def flagged(result) -> list:
    return [w["path"] for w in result.warnings if w["code"] == driver.SERIAL_CODE]


LINE2 = [P("a", -10, 10, 0.0), P("b", -10, 10, 0.0)]


def line(t):
    return model_of(lambda p: p["a"] + p["b"] * t)


def decay(t):
    return model_of(lambda p: p["a"] * np.exp(-p["b"] * t))


def fit_line(y, t, sigma=None, **extra):
    return fit({"parameters": copy.deepcopy(LINE2), "data": rows(y, sigma), **extra}, model=line(t))


# -- the independent null: a projection from the analytic Jacobian, and a Monte Carlo of d ------------------------

def monte_carlo_p(blocks, target, d_obs, draws=100_000, seed=7, rcond=1e-6):
    """P(d_target <= d_obs) under the linearized null of a weighted fit, by Monte Carlo.

    blocks: per curve (J in data units, omega = the search's weight of each row, var = each row's noise variance[,
    sigma = each row's sigma, the divisor of the weighted residuals; 1 without sigma]); the fit's residuals are
    (I - P) epsilon with P = J (J^T Omega J)^+ J^T Omega and epsilon ~ N(0, diag(var)), and d is taken over them
    divided by sigma."""
    J = np.vstack([b[0] for b in blocks])
    omega = np.concatenate([b[1] for b in blocks])
    var = np.concatenate([b[2] for b in blocks])
    divisor = np.concatenate([b[3] if len(b) > 3 else np.ones(b[0].shape[0]) for b in blocks])
    sw = np.sqrt(omega)
    U, s, Vt = np.linalg.svd(J * sw[:, None], full_matrices=False)
    keep = s > rcond * s[0] if s.size else np.zeros(0, dtype=bool)
    Q = U[:, keep]                                    # an orthonormal basis of the weighted column space
    start = sum(b[0].shape[0] for b in blocks[:target])
    stop = start + blocks[target][0].shape[0]
    rng = np.random.default_rng(seed)
    count = 0
    for chunk in range(draws // 10_000):
        eps = rng.normal(size=(10_000, J.shape[0])) * np.sqrt(var)
        z = eps * sw
        r = z - (z @ Q) @ Q.T                         # the weighted residuals
        e = (r / sw / divisor)[:, start:stop]         # each row's residual over its sigma, the curve's rows
        d = np.sum(np.diff(e, axis=1) ** 2, axis=1) / np.sum(e ** 2, axis=1)
        count += int(np.sum(d <= d_obs))
    return count / draws


def own_projection(X, e):
    """e projected off col(X), X the curve's own weighted Jacobian rows (amendment 4: several curves)."""
    Q = np.linalg.svd(X, full_matrices=False)[0][:, :np.linalg.matrix_rank(X)]
    return e - Q @ (Q.T @ e)


def monte_carlo_own(X, d_obs, draws=100_000, seed=7):
    """P(d <= d_obs) for e = (I - Q Q^T) z, z ~ N(0, I), Q an orthonormal basis of col(X): the null of amendment 4."""
    Q = np.linalg.svd(X, full_matrices=False)[0][:, :np.linalg.matrix_rank(X)]
    rng = np.random.default_rng(seed)
    count = 0
    for chunk in range(draws // 10_000):
        z = rng.normal(size=(10_000, X.shape[0]))
        e = z - (z @ Q) @ Q.T
        d = np.sum(np.diff(e, axis=1) ** 2, axis=1) / np.sum(e ** 2, axis=1)
        count += int(np.sum(d <= d_obs))
    return count / draws


def close(p, p_mc, draws=100_000):
    return abs(p - p_mc) <= 3 * math.sqrt(max(p_mc * (1 - p_mc), 1e-12) / draws) + 1e-4


# -- C1: d and p on twelve configurations -------------------------------------------------------------------------

T40 = np.linspace(0.0, 1.0, 40)


def c1_case(name):
    """(result, the independent null blocks, the curve's residuals in data units in row order) of configuration name."""
    rng = np.random.default_rng(sum(map(ord, name)))
    t = T40
    if name in ("line", "one", "three", "four", "hetero", "no_sigma", "left_out"):
        design = {"one": [t], "line": [np.ones_like(t), t], "three": [np.ones_like(t), t, t ** 2],
                  "four": [np.ones_like(t), t, t ** 2, t ** 3]}.get(name, [np.ones_like(t), t])
        names = ["a", "b", "c", "d"][:len(design)]
        truth = [1.0, 2.0, -1.0, 0.5][:len(design)]
        y = sum(c * x for c, x in zip(truth, design)) + ar1(rng, 0.2, t.size, 0.05)
        sigma = 0.05
        if name == "hetero":
            sigma = np.where(np.arange(t.size) % 2, 0.02, 0.08)
            y = sum(c * x for c, x in zip(truth, design)) + ar1(rng, 0.2, t.size, 1.0) * sigma
        if name == "no_sigma":
            sigma = None
        spec = {"parameters": [P(n, -10, 10, 0.0) for n in names], "data": rows(y, sigma)}
        keep = np.arange(t.size)
        if name == "left_out":
            out = [3, 11, 12, 30, 38]
            spec["left_out"] = [{"row": f"y{i}", "reason": "probe slipped"} for i in out]
            keep = np.array([i for i in range(t.size) if i not in out])
        result = fit(spec, model=model_of(lambda p: sum(p[n] * x for n, x in zip(names, design))))
        J = np.column_stack(design)[keep]
        s = np.full(t.size, 1.0) if sigma is None else np.broadcast_to(sigma, t.shape).astype(float)
        omega = 1.0 / s[keep] ** 2
        blocks = [(J, omega, s[keep] ** 2, s[keep] if sigma is not None else np.ones(keep.size))]
        return result, blocks, 0
    if name == "exp":
        y = 2.0 * np.exp(-1.5 * t) + ar1(rng, 0.2, t.size, 0.02)
        result = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 10, 1.0)], "data": rows(y, 0.02)}, model=decay(t))
        a, b = (p["value"] for p in result.parameters)
        J = np.column_stack([np.exp(-b * t), -a * t * np.exp(-b * t)])
        return result, [(J, np.full(t.size, 1 / 0.02 ** 2), np.full(t.size, 0.02 ** 2))], 0
    if name == "bound":                               # a >= 0 with the unconstrained a below 0: a is held at 0
        y = -0.3 + 2.0 * t + ar1(rng, 0.2, t.size, 0.05)
        result = fit({"parameters": [P("a", 0, 10, 1.0), P("b", -10, 10, 0.0)], "data": rows(y, 0.05)}, model=line(t))
        assert result.parameters[0]["at_bound"] == "lower"
        J = t[:, None]
        return result, [(J, np.full(t.size, 400.0), np.full(t.size, 0.0025))], 0
    if name == "product":                             # y = a b t: only the product is determined (rank 1)
        y = 2.0 * t + ar1(rng, 0.2, t.size, 0.05)
        result = fit({"parameters": [P("a", 0.1, 10, 1.0), P("b", 0.1, 10, 1.0)], "data": rows(y, 0.05)},
                     model=model_of(lambda p: p["a"] * p["b"] * t))
        a, b = (p["value"] for p in result.parameters)
        J = np.column_stack([b * t, a * t])
        return result, [(J, np.full(t.size, 400.0), np.full(t.size, 0.0025))], 0
    if name in ("two_sigma", "two_scales"):           # two curves sharing a and b; weights 1 and 4 with sigma
        t2 = np.linspace(0.0, 1.0, 30)
        ya = 1.0 + 2.0 * t + ar1(rng, 0.2, t.size, 0.05)
        yb = 1.0 + 2.0 * t2 + ar1(rng, 0.2, t2.size, 0.05 if name == "two_sigma" else 0.5)
        if name == "two_sigma":
            curves = [{"name": "A", "model": line(t), "data": rows(ya, 0.05, "a")},
                      {"name": "B", "model": line(t2), "data": rows(yb, 0.05, "b"), "weight": 4}]
        else:
            curves = [{"name": "A", "model": line(t), "data": rows(ya, None, "a")},
                      {"name": "B", "model": line(t2), "data": rows(yb, None, "b")}]
        result = fit({"parameters": copy.deepcopy(LINE2), "curves": curves})
        Ja, Jb = np.column_stack([np.ones_like(t), t]), np.column_stack([np.ones_like(t2), t2])
        if name == "two_sigma":
            blocks = [(Ja, np.full(t.size, 400.0), np.full(t.size, 0.0025)),
                      (Jb, np.full(t2.size, 1600.0), np.full(t2.size, 0.0025))]
        else:
            scales = []
            for cv in result.curves:
                s = cv["goodness_of_fit"]["residual_standard_deviation"]
                scales.append((s, cv["data_scale"]))
            blocks = [(Ja, np.full(t.size, 1.0 / scales[0][1] ** 2), np.full(t.size, scales[0][0] ** 2)),
                      (Jb, np.full(t2.size, 1.0 / scales[1][1] ** 2), np.full(t2.size, scales[1][0] ** 2))]
        return result, blocks, 0
    raise KeyError(name)


C1_CASES = ["line", "one", "three", "four", "exp", "bound", "product", "hetero", "no_sigma", "two_sigma",
            "two_scales", "left_out"]


@functools.lru_cache(maxsize=None)
def c1(name):
    return c1_case(name)


def curve_residuals(result, curve=None):
    """The curve's residuals in data units, in row order, from the result's residual list."""
    out = [(e["model"] - e["data"]) / (e["sigma"] or 1.0) for e in result.residuals
           if curve is None or e.get("curve") == curve]
    return np.array(out)


@pytest.mark.parametrize("name", C1_CASES)
def test_c1a_d_and_phi_against_the_direct_formula(name):
    result, _, _ = c1(name)
    assert result.status == "converged", result.message
    _, blocks, _ = c1(name)
    for k, cv in enumerate(curve_names(result)):
        corr = correlation(result, cv)
        e = curve_residuals(result, cv)
        if cv is not None:                            # amendment 4: projected off the curve's own Jacobian
            e = own_projection(blocks[k][0] / np.sqrt(blocks[k][2])[:, None], e)
        assert corr["tested"], corr
        assert corr["d"] == pytest.approx(dw(e), rel=1e-12)
        assert corr["phi"] == pytest.approx(1 - corr["d"] / 2, rel=1e-12, abs=1e-15)
        assert corr["order"] == "rows" and corr["method"] == "exact"


@pytest.mark.parametrize("name", C1_CASES)
def test_c1b_p_against_a_monte_carlo_of_the_same_ratio(name):
    result, blocks, _ = c1(name)
    for k, cv in enumerate(curve_names(result)):
        corr = correlation(result, cv)
        if blocks[k][1].size != curve_residuals(result, cv).size:
            raise AssertionError("the null and the residuals disagree in size")
        p_mc = monte_carlo_p(blocks, k, corr["d"]) if cv is None else monte_carlo_own(blocks[k][0], corr["d"])
        assert close(corr["probability"], p_mc), (name, cv, corr["probability"], p_mc)


# -- C2: the reference; today's intervals under AR(1) noise -------------------------------------------------------

T200 = np.linspace(0.0, 1.0, 200)


def c2_counts(phi, sigma_given, draws, seed=1201):
    rng = np.random.default_rng(seed)
    covered, slopes, ses = 0, [], []
    for _ in range(draws):
        y = 1.0 + 2.0 * T200 + ar1(rng, phi, T200.size, 0.05)
        result = fit_line(y, T200, 0.05 if sigma_given else None)
        b = result.parameters[1]
        covered += b["interval"][0] <= 2.0 <= b["interval"][1]
        slopes.append(b["value"])
        ses.append(b["standard_error"])
    return covered, float(np.std(slopes, ddof=1) / np.mean(ses))


def c2_closed_form(phi, n=200):
    t = np.linspace(0.0, 1.0, n)
    X = np.column_stack([np.ones(n), t])
    inv = np.linalg.inv(X.T @ X)
    c = (inv @ X.T)[1]
    i = np.arange(n)
    ratio = float(c @ (phi ** np.abs(i[:, None] - i[None, :])) @ c / inv[1, 1])
    return ratio, float(2 * stats.norm.cdf(1.96 / math.sqrt(ratio)) - 1)


def band(q, draws):
    half = 3 * math.sqrt(q * (1 - q) / draws)
    return q - half, q + half


def check_c2(draws):
    ratio, coverage = c2_closed_form(0.8)
    assert ratio == pytest.approx(8.40, abs=0.01) and coverage == pytest.approx(0.501, abs=0.001)
    covered, sd_ratio = c2_counts(0.8, True, draws)
    low, high = band(coverage, draws)
    print(f"C2a coverage {covered}/{draws}, closed form {coverage:.3f}; C2b SD/SE {sd_ratio:.3f} "
          f"(closed form {math.sqrt(ratio):.3f})")
    assert low <= covered / draws <= high and covered / draws < 0.70
    if draws >= 200:                                  # the SD of 50 draws is itself uncertain by 10 % (amendment 2)
        assert abs(sd_ratio / math.sqrt(ratio) - 1) <= 0.10
    covered_est, _ = c2_counts(0.8, False, draws, seed=1202)
    print(f"C2c coverage without sigma {covered_est}/{draws}")
    assert covered_est / draws < 0.70
    control, _ = c2_counts(0.0, True, draws, seed=1203)
    low, high = band(0.95, draws)
    print(f"C2d control coverage {control}/{draws}")
    assert low <= control / draws <= high


def test_c2_todays_intervals_are_too_narrow_under_ar1_noise():
    check_c2(C2_DEFAULT)


@pytest.mark.slow
def test_c2_in_200_draws():
    check_c2(200)


@pytest.mark.slow
def test_c2_in_1000_draws():
    check_c2(1000)


# -- C3: false alarms on white noise -----------------------------------------------------------------------------

def false_alarms(kind, n, sigma_given, draws, seed):
    """(false alarms, draws that converged): a draw whose fit spends its run budget is left out of the count (post
    hoc, amendment 3: the a b x + 0.1 a x^2 model does in about 1 draw of 200); the line and the exponential must
    converge in every draw."""
    rng = np.random.default_rng(seed)
    t = np.linspace(0.0, 1.0, n)
    count = converged = 0
    for _ in range(draws):
        if kind == "line":
            y = 1.0 + 2.0 * t + rng.normal(0, 0.05, n)
            result = fit_line(y, t, 0.05 if sigma_given else None)
        elif kind == "exp":
            y = 2.0 * np.exp(-1.5 * t) + rng.normal(0, 0.02, n)
            result = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 10, 1.0)],
                          "data": rows(y, 0.02 if sigma_given else None)}, model=decay(t))
        else:                                         # y = a b x + 0.1 a x^2
            y = 2.0 * t + 0.1 * t ** 2 + rng.normal(0, 0.02, n)
            result = fit({"parameters": [P("a", 0.1, 10, 1.0), P("b", 0.1, 10, 1.0)],
                          "data": rows(y, 0.02 if sigma_given else None)},
                         model=model_of(lambda p: p["a"] * p["b"] * t + 0.1 * p["a"] * t ** 2))
        if result.status != "converged":
            assert kind == "quad" and "run budget" in result.message, result.message
            continue
        converged += 1
        count += bool(flagged(result))
    return count, converged


def upper(draws, q=0.01):
    return math.floor(draws * (q + 3 * math.sqrt(q * (1 - q) / draws)))


C3A = [("line", 50, True), ("line", 50, False), ("line", 200, True), ("line", 200, False)]
C3B = [("exp", 100, True), ("exp", 100, False), ("quad", 100, True), ("quad", 100, False)]


@pytest.mark.parametrize("kind, n, sigma_given", C3A[:C3A_DEFAULT])
def test_c3a_false_alarms_on_white_noise_for_the_line(kind, n, sigma_given):
    count, done = false_alarms(kind, n, sigma_given, C3_DEFAULT, 1300 + n + sigma_given)
    print(f"C3a {kind} n={n} sigma={sigma_given}: {count} of {done}")
    assert done == C3_DEFAULT and count <= upper(C3_DEFAULT)


@pytest.mark.slow
@pytest.mark.parametrize("kind, n, sigma_given", C3A + C3B)
def test_c3_false_alarms_in_200_draws(kind, n, sigma_given):
    count, done = false_alarms(kind, n, sigma_given, 200, 1350 + n + sigma_given + 7 * (kind != "line"))
    print(f"C3 {kind} n={n} sigma={sigma_given}: {count} of {done} converged (200 drawn)")
    assert count <= upper(done)


@pytest.mark.slow
@pytest.mark.parametrize("kind, n, sigma_given", C3A + C3B)
def test_c3_false_alarms_in_1000_draws(kind, n, sigma_given):
    count, done = false_alarms(kind, n, sigma_given, 1000, 1310 + n + sigma_given + 7 * (kind != "line"))
    print(f"C3 {kind} n={n} sigma={sigma_given}: {count} of {done} converged (1000 drawn)")
    assert count <= upper(done)
    if kind == "line":
        assert count >= 1                             # p is exact for the line: the band's lower end too


@pytest.mark.slow
def test_c3c_all_configurations_together():
    found = [false_alarms(k, n, s, 500, 1390 + i) for i, (k, n, s) in enumerate(C3A + C3B)]
    total, done = sum(f[0] for f in found), sum(f[1] for f in found)
    print(f"C3c: {total} of {done} converged (4000 drawn)")
    assert total <= upper(done)


# -- C4: detection ------------------------------------------------------------------------------------------------

def detections(kind, phi, n, draws, seed):
    rng = np.random.default_rng(seed)
    t = np.linspace(0.0, 1.0, n)
    count = 0
    for _ in range(draws):
        if kind == "line":
            result = fit_line(1.0 + 2.0 * t + ar1(rng, phi, n, 0.05), t, 0.05)
        else:
            y = 2.0 * np.exp(-1.5 * t) + ar1(rng, phi, n, 0.02)
            result = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 10, 1.0)], "data": rows(y, 0.02)},
                         model=decay(t))
        count += bool(flagged(result))
    return count


def lower(draws, q):
    return math.ceil(draws * (q - 3 * math.sqrt(q * (1 - q) / draws)))


@pytest.mark.parametrize("kind", ["line", "exp"])
def test_c4a_detection_at_phi_half(kind):
    count = detections(kind, 0.5, 100, C4_DEFAULT, 1401 if kind == "line" else 1402)
    print(f"C4a {kind}: {count} of {C4_DEFAULT}")
    assert count >= lower(C4_DEFAULT, 0.95)


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["line", "exp"])
def test_c4a_in_400_draws(kind):
    count = detections(kind, 0.5, 100, 400, 1411 if kind == "line" else 1412)
    print(f"C4a {kind}: {count} of 400")
    assert count >= 380


@pytest.mark.slow
def test_c4b_detection_where_the_intervals_fail():
    count = detections("line", 0.6, 200, 400, 1421)
    print(f"C4b: {count} of 400")
    assert count >= 396


@pytest.mark.slow
def test_c4c_phi_0_3_reported():
    count = detections("line", 0.3, 100, 400, 1431)
    q = count / 400
    print(f"C4c: {count} of 400 (rate {q:.3f}, SD {math.sqrt(q * (1 - q) / 400):.3f})")


# -- C5: a random check -------------------------------------------------------------------------------------------

def c5_problem(seed):
    rng = np.random.default_rng(5000 + seed)
    k = int(rng.integers(1, 5))
    ncurves = int(rng.integers(1, 4))
    sigma_given = bool(rng.integers(0, 2))
    names = ["a", "b", "c", "d"][:k]
    curves, blocks = [], []
    for c in range(ncurves):
        n = int(rng.integers(10 + 2 * k, 81))
        X = rng.normal(size=(n, k))
        truth = rng.normal(size=k)
        s = rng.uniform(0.02, 0.2) * np.ones(n)
        y = X @ truth + ar1(rng, float(rng.uniform(0, 0.4)), n, 1.0) * s
        left = sorted(set(rng.integers(0, n, int(rng.integers(0, 3))).tolist()))
        entry = {"name": f"c{c}", "model": model_of(lambda p, X=X: X @ np.array([p[m] for m in names])),
                 "data": rows(y, s if sigma_given else None, f"c{c}_")}
        if left:
            entry["left_out"] = [{"row": f"c{c}_{i}", "reason": "random"} for i in left]
        keep = np.array([i for i in range(n) if i not in left])
        curves.append(entry)
        blocks.append((X[keep], s[keep], keep))
    result = fit({"parameters": [P(m, -50, 50, 0.0) for m in names], "curves": curves})
    return result, blocks, sigma_given


def check_c5(seed):
    result, blocks, sigma_given = c5_problem(seed)
    assert result.status == "converged", result.message
    null = []
    for cv, (X, s, keep) in zip(result.curves, blocks):
        if sigma_given:
            null.append((X, 1.0 / s ** 2, s ** 2, s))
        else:
            g = cv["goodness_of_fit"]
            rsd = g["residual_standard_deviation"]
            null.append((X, np.full(keep.size, 1.0 / cv["data_scale"] ** 2), np.full(keep.size, rsd ** 2)))
    J = np.vstack([b[0] for b in null])
    sw = np.sqrt(np.concatenate([b[1] for b in null]))
    Q = np.linalg.svd(J * sw[:, None], full_matrices=False)[0][:, :J.shape[1]]
    hat = np.sum(Q * Q, axis=1)                       # the diagonal of the weighted projection
    several = len(result.curves) > 1
    start = 0
    for k, cv in enumerate(result.curves):
        name = cv["name"] if len(result.curves) > 1 else None
        corr = correlation(result, name)
        e = curve_residuals(result, name)
        n = e.size
        X = null[k][0] / null[k][3][:, None] if sigma_given else null[k][0]
        dof = n - (np.linalg.matrix_rank(X) if several else float(np.sum(hat[start:start + n])))
        start += n
        expect_tested = n >= driver.SERIAL_ROWS and dof >= driver.SERIAL_DOF
        assert corr["tested"] == expect_tested, (seed, cv["name"], n, dof, corr)
        if not corr["tested"]:
            continue
        if several:                                   # amendment 4: each curve on its own Jacobian
            assert corr["d"] == pytest.approx(dw(own_projection(X, e)), rel=1e-12)
            p_mc = monte_carlo_own(X, corr["d"], draws=20_000, seed=seed + 1)
            assert close(corr["probability"], p_mc, 20_000), (seed, cv["name"], corr["probability"], p_mc)
            continue
        assert corr["d"] == pytest.approx(dw(e), rel=1e-12)
        p_mc = monte_carlo_p(null, k, corr["d"], draws=20_000, seed=seed + 1)
        assert close(corr["probability"], p_mc, 20_000), (seed, cv["name"], corr["probability"], p_mc)


@pytest.mark.parametrize("seed", range(C5_DEFAULT))
def test_c5_random_linear_problems(seed):
    check_c5(seed)


@pytest.mark.slow
@pytest.mark.parametrize("seed", range(C5_DEFAULT, 200))
def test_c5_random_linear_problems_slow(seed):
    check_c5(seed)


# -- C6: the order of the rows ------------------------------------------------------------------------------------

def test_c6_csv_left_out_and_reversed_order(tmp_path):
    rng = np.random.default_rng(1601)
    t = T40
    y = 1.0 + 2.0 * t + ar1(rng, 0.5, t.size, 0.05)
    as_json = fit_line(y, t, 0.05)
    (tmp_path / "data.csv").write_text("name,value,unit,sigma\n" + "".join(f"y{i},{float(v)!r},,0.05\n"
                                                                            for i, v in enumerate(y)), encoding="utf-8")
    as_csv = fit({"parameters": copy.deepcopy(LINE2), "data": {"csv": str(tmp_path / "data.csv"), "result": "y"}},
                 model=line(t))
    assert as_csv.goodness_of_fit["correlation"] == as_json.goodness_of_fit["correlation"]
    out = [5, 6, 20]
    left = fit({"parameters": copy.deepcopy(LINE2), "data": rows(y, 0.05),
                "left_out": [{"row": f"y{i}", "reason": "probe slipped"} for i in out]}, model=line(t))
    keep = [i for i in range(t.size) if i not in out]
    deleted = fit({"parameters": copy.deepcopy(LINE2), "data": rows(y[keep], 0.05)}, model=line(t[keep]))
    assert left.goodness_of_fit["correlation"] == deleted.goodness_of_fit["correlation"]
    reverse = fit_line(y[::-1], t[::-1], 0.05)
    assert reverse.goodness_of_fit["correlation"]["d"] == pytest.approx(as_json.goodness_of_fit["correlation"]["d"],
                                                                        rel=1e-12)
    # the order is the series: the same values sorted are another series
    order = np.argsort(y - (1.0 + 2.0 * t))
    shuffled = fit_line(y[order], t[order], 0.05)
    assert shuffled.goodness_of_fit["correlation"]["d"] != pytest.approx(
        as_json.goodness_of_fit["correlation"]["d"], rel=1e-3)


# -- C7: several curves -------------------------------------------------------------------------------------------

def two_curve_flags(draws, seed):
    rng = np.random.default_rng(seed)
    t = np.linspace(0.0, 1.0, 100)
    a_count = b_count = 0
    for _ in range(draws):
        ya = 1.0 + 2.0 * t + ar1(rng, 0.6, t.size, 0.05)
        yb = 1.0 + 2.0 * t + rng.normal(0, 0.05, t.size)
        result = fit({"parameters": copy.deepcopy(LINE2),
                      "curves": [{"name": "A", "model": line(t), "data": rows(ya, 0.05, "a")},
                                 {"name": "B", "model": line(t), "data": rows(yb, 0.05, "b")}]})
        paths = flagged(result)
        a_count += "curves[0].data" in paths
        b_count += "curves[1].data" in paths
    return a_count, b_count


def test_c7a_the_correlated_curve_is_flagged_and_its_white_neighbour_is_not():
    a, b = two_curve_flags(C7A_DEFAULT, 1701)
    print(f"C7a: A {a}, B {b} of {C7A_DEFAULT}")
    assert a >= lower(C7A_DEFAULT, 0.99) and b <= upper(C7A_DEFAULT)


@pytest.mark.slow
def test_c7a_in_400_draws():
    a, b = two_curve_flags(400, 1711)
    print(f"C7a: A {a}, B {b} of 400")
    assert a >= 396 and b <= 9


def family_alarms(ncurves, sigma_given, draws, seed):
    rng = np.random.default_rng(seed)
    t = np.linspace(0.0, 1.0, 30)
    count = 0
    for _ in range(draws):
        curves = [{"name": f"c{c}", "model": line(t),
                   "data": rows(1.0 + 2.0 * t + rng.normal(0, 0.05, t.size), 0.05 if sigma_given else None, f"c{c}_")}
                  for c in range(ncurves)]
        count += bool(flagged(fit({"parameters": copy.deepcopy(LINE2), "curves": curves})))
    return count


@pytest.mark.parametrize("ncurves, sigma_given", [(3, False), (2, True), (5, True)][:C7B_CONFIGURATIONS])
def test_c7b_holm_keeps_the_family_rate_on_white_noise(ncurves, sigma_given):
    count = family_alarms(ncurves, sigma_given, C7B_DEFAULT, 1720 + ncurves + sigma_given)
    print(f"C7b {ncurves} curves sigma={sigma_given}: {count} of {C7B_DEFAULT}")
    assert count <= upper(C7B_DEFAULT)


@pytest.mark.slow
@pytest.mark.parametrize("ncurves", [2, 3, 5])
@pytest.mark.parametrize("sigma_given", [True, False])
def test_c7b_in_1000_draws(ncurves, sigma_given):
    count = family_alarms(ncurves, sigma_given, 1000, 1730 + ncurves + sigma_given)
    print(f"C7b {ncurves} curves sigma={sigma_given}: {count} of 1000")
    assert count <= 19


def test_c7c_no_difference_across_a_curve_boundary():
    rng = np.random.default_rng(1741)
    t = T40
    ya = 1.0 + 2.0 * t + rng.normal(0, 0.05, t.size)
    yb = 6.0 + 2.0 * t + rng.normal(0, 0.05, t.size)     # 100 sigma above A
    result = fit({"parameters": [P("a", -10, 10, 0.0), P("b", -10, 10, 0.0), P("o", -10, 10, 0.0)],
                  "curves": [{"name": "A", "model": model_of(lambda p: p["a"] + p["b"] * t),
                              "data": rows(ya, 0.05, "a"), "parameters": ["a", "b"]},
                             {"name": "B", "model": model_of(lambda p: p["a"] + p["o"] + p["b"] * t),
                              "data": rows(yb, 0.05, "b")}]})
    one = np.ones_like(t)
    for name, X in (("A", np.column_stack([one, t])), ("B", np.column_stack([one, t, one]))):
        corr = correlation(result, name)
        assert corr["d"] == pytest.approx(dw(own_projection(X, curve_residuals(result, name))), rel=1e-12)
    assert flagged(result) == []


# -- C8: strict and accept ----------------------------------------------------------------------------------------

def smooth_wiggle(t):
    return 0.1 * np.sin(2 * np.pi * t)


def test_c8_strict_refuses_an_unacknowledged_warning_and_accept_takes_it_with_its_reason():
    t = T40
    y = 1.0 + 2.0 * t + smooth_wiggle(t) + np.random.default_rng(1801).normal(0, 0.01, t.size)
    plain = fit_line(y, t, 0.05)
    assert plain.status == "converged" and flagged(plain) == ["data"]
    assert plain.warnings[0]["acknowledged"] is None
    assert plain.parameters[1]["interval"] is not None
    with pytest.raises(FitError) as caught:
        fit({"parameters": copy.deepcopy(LINE2), "data": rows(y, 0.05)}, model=line(t), strict=True)
    assert caught.value.code == "E-FIT-STRICT" and caught.value.path == "data"
    message = str(caught.value)
    assert driver.SERIAL_CODE in message and "d = " in message and "p = " in message
    accepted = fit({"parameters": copy.deepcopy(LINE2), "data": rows(y, 0.05),
                    "accept": {driver.SERIAL_CODE: "a slow drift of the bench"}},
                   model=line(t), strict=True)
    assert accepted.warnings[0]["acknowledged"] == "a slow drift of the bench"
    assert "(acknowledged: a slow drift of the bench)" in accepted.report()


# accept takes the shared form of a physics entry's accept, {code: reason} (the general strict rule)
@pytest.mark.parametrize("accept, path", [
    ({"W-MAGNITUDE": "x"}, "accept.W-MAGNITUDE"),
    ({"W-FIT-CORRELATED": " "}, "accept.W-FIT-CORRELATED"),
    ({"W-FIT-CORRELATED": "x" * 201}, "accept.W-FIT-CORRELATED"),
    ({"W-FIT-CORRELATED": 1}, "accept.W-FIT-CORRELATED"),
    ([{"code": "W-FIT-CORRELATED", "reason": "x"}], "accept"),
])
def test_c8_accept_refusals(accept, path):
    with pytest.raises(FitError) as caught:
        fit({"parameters": copy.deepcopy(LINE2), "data": rows(T40, 0.05), "accept": accept}, model=line(T40))
    assert caught.value.path == path


def test_c8_several_curves_strict_names_the_curve_and_accept_takes_one_curve():
    t = T40
    rng = np.random.default_rng(1802)
    curves = [{"name": "A", "model": line(t), "data": rows(1 + 2 * t + rng.normal(0, 0.05, t.size), 0.05, "a")},
              {"name": "B", "model": line(t), "data": rows(1 + 2 * t + smooth_wiggle(t), 0.05, "b")}]
    with pytest.raises(FitError) as caught:
        fit({"parameters": copy.deepcopy(LINE2), "curves": copy.deepcopy(curves)}, strict=True)
    assert caught.value.code == "E-FIT-STRICT" and caught.value.path == "curves[1]"
    assert "of curve B" in str(caught.value)
    curves[1]["accept"] = {driver.SERIAL_CODE: "B drifts"}            # one curve: its own accept
    ok = fit({"parameters": copy.deepcopy(LINE2), "curves": copy.deepcopy(curves)}, strict=True)
    assert [w["acknowledged"] for w in ok.warnings if w["code"] == driver.SERIAL_CODE] == ["B drifts"]
    del curves[1]["accept"]                                              # every curve: the spec's accept
    every = fit({"parameters": copy.deepcopy(LINE2), "curves": copy.deepcopy(curves),
                 "accept": {driver.SERIAL_CODE: "the bench drifts"}}, strict=True)
    assert [w["acknowledged"] for w in every.warnings if w["code"] == driver.SERIAL_CODE] == ["the bench drifts"]
    curves[0]["accept"] = {"W-MAGNITUDE": "x"}
    with pytest.raises(FitError) as caught:
        fit({"parameters": copy.deepcopy(LINE2), "curves": copy.deepcopy(curves)})
    assert caught.value.path == "curves[0].accept.W-MAGNITUDE"


SLAB_XS = tuple(range(1, 20))
SLAB = {"openphysics": "0.3", "name": "slab",
        "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                     "background": {"material": "wall"}},
        "materials": {"wall": {"thermal_conductivity": "2 W/(m K)"}},
        "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "1e6 W/m^3",
                             "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"right": "2e4 W/m^2"}}},
        "mesh": {"element_size": "1 mm"},
        "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                 "points": [[f"{x} mm", "1 mm"] for x in SLAB_XS]}]}}
K = {"name": "k", "path": "materials.wall.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "10 W/(m K)",
     "start": "1 W/(m K)"}
Q = {"name": "q", "path": "physics.heat.inward_heat_flux.right", "lower": "0 W/m^2", "upper": "1e5 W/m^2",
     "start": "5e4 W/m^2"}


@functools.lru_cache(maxsize=None)
def slab_temperatures():
    import simcase.optimization as optimization
    return tuple(optimization._run_point(copy.deepcopy(SLAB))["derived"]["T"]["value"])


def slab_rows(values, sigma=None):
    out = []
    for i, v in enumerate(values):
        row = {"name": f"T{i}", "result": f"derived.T[{i}]", "value": float(v), "unit": "K"}
        if sigma is not None:
            row["sigma"] = sigma
        out.append(row)
    return out


def test_c8_a_document_fit_under_strict():
    x = np.array(SLAB_XS) / 20.0
    y = np.array(slab_temperatures()) + 0.3 * np.sin(2 * np.pi * x)
    spec = {"parameters": [dict(K), dict(Q)], "data": slab_rows(y, 0.05)}
    with pytest.raises(FitError) as caught:
        fit(copy.deepcopy(spec), model=copy.deepcopy(SLAB), strict=True)
    assert caught.value.code == "E-FIT-STRICT" and driver.SERIAL_CODE in str(caught.value)
    spec["accept"] = {driver.SERIAL_CODE: "the thermocouples share a drift"}
    result = fit(spec, model=copy.deepcopy(SLAB), strict=True)
    assert result.converged and flagged(result) == ["data"]
    assert result.interval_warning == driver.CORRELATED_WARNING


# -- C9: the noise floor ------------------------------------------------------------------------------------------

def test_c9_exact_data_and_solver_noise_are_not_tested():
    t = T40
    exact = fit_line(1.0 + 2.0 * t, t)
    corr = exact.goodness_of_fit["correlation"]
    assert not corr["tested"] and corr["reason"] == "the residuals are at the model's output noise"
    assert flagged(exact) == [] and driver.SERIAL_TAIL_WORDS not in exact.report()
    tiny = fit({"parameters": [P("a", 0, 10, 1.0), P("b", 0, 10, 1.0)],
                "data": rows(2.0 * np.exp(-1.5 * t))}, model=decay(t))
    assert not tiny.goodness_of_fit["correlation"]["tested"] and flagged(tiny) == []
    document = fit({"parameters": [dict(K), dict(Q)], "data": slab_rows(slab_temperatures())},
                   model=copy.deepcopy(SLAB))
    corr = document.goodness_of_fit["correlation"]
    assert not corr["tested"] and corr["reason"] == "the residuals are at the model's output noise", corr
    short = fit_line((1.0 + 2.0 * T40)[:9] + np.random.default_rng(1901).normal(0, 0.05, 9), T40[:9], 0.05)
    assert short.goodness_of_fit["correlation"]["reason"] == f"fewer than {driver.SERIAL_ROWS} rows"
    x11 = np.linspace(-1.0, 1.0, 11)
    few = fit({"parameters": [P(n, -10, 10, 0.0) for n in "abcdefg"],
               "data": rows(np.random.default_rng(1902).normal(0, 0.05, 11), 0.05)},
              model=model_of(lambda p: sum(p[n] * x11 ** k for k, n in enumerate("abcdefg"))))
    assert few.goodness_of_fit["correlation"]["reason"] == f"fewer than {driver.SERIAL_DOF:g} degrees of freedom"


# -- C10: the result's form, and nothing else changes -------------------------------------------------------------

def test_c10_the_result_report_and_record_of_a_flagged_and_a_clean_fit():
    t = T40
    clean = fit_line(1.0 + 2.0 * t + np.random.default_rng(1001).normal(0, 0.05, t.size), t, 0.05)
    assert clean.goodness_of_fit["correlation"]["tested"] and not clean.goodness_of_fit["correlation"]["flagged"]
    assert clean.interval_warning is None and "warnings" not in clean.as_dict()
    assert f"  {driver.SERIAL_TAIL_WORDS}" in clean.report().splitlines()
    y = 1.0 + 2.0 * t + smooth_wiggle(t)
    bad = fit_line(y, t, 0.05)
    record = bad.as_dict()
    assert record["warnings"] == bad.warnings and record["goodness_of_fit"]["correlation"]["flagged"]
    for p in record["parameters"]:
        assert p["interval_warning"] == driver.CORRELATED_WARNING
    lines = bad.report().splitlines()
    assert any(line.startswith(f"  warning {driver.SERIAL_CODE} at data: the residuals are correlated in row order")
               for line in lines)


def test_c10_the_bound_sentence_and_the_mark_are_joined():
    t = T40
    y = -0.3 + 2.0 * t + smooth_wiggle(t)
    result = fit({"parameters": [P("a", 0, 10, 1.0), P("b", -10, 10, 0.0)], "data": rows(y, 0.05)}, model=line(t))
    assert result.parameters[0]["at_bound"] == "lower" and flagged(result)
    assert result.interval_warning == ("with an estimate at a bound the interval is not a 95 % one; "
                                       + driver.CORRELATED_WARNING)


# -- C13: the moment approximation --------------------------------------------------------------------------------

def c13_design(name, n):
    t = np.linspace(0.0, 1.0, n)
    if name == "line":
        return [np.column_stack([np.ones(n), t])], [np.ones(n)]
    if name == "exp":
        a, b = 2.0, 1.5
        return [np.column_stack([np.exp(-b * t), -a * t * np.exp(-b * t)])], [np.ones(n)]
    half = n // 2
    ta, tb = np.linspace(0, 1, half), np.linspace(0, 1, n - half)
    return [np.column_stack([np.ones(half), ta]), np.column_stack([np.ones(n - half), tb])], \
        [np.ones(half), 4.0 * np.ones(n - half)]


def c13_pairs(name, n, draws, seed):
    """[(exact p, approximate p)] for draws of the curve's residuals under the design's null, phi set so that p
    falls between 1e-4 and 0.1."""
    Js, ws = c13_design(name, n)
    J = np.vstack(Js)
    w = np.concatenate(ws)
    sw = np.sqrt(w)
    Jn = J * sw[:, None]
    A = np.linalg.inv(Jn.T @ Jn)
    U = (Jn / sw[:, None]) @ A
    V = Jn * sw[:, None]
    var = np.ones(J.shape[0])
    H = V.T @ (V * var[:, None])
    rows_c = np.arange(Js[0].shape[0])
    Uc, Wc, Dc = U[rows_c], V[rows_c] * var[rows_c][:, None], var[rows_c]
    sigma = np.diag(Dc) - Wc @ Uc.T - Uc @ Wc.T + Uc @ H @ Uc.T
    rng = np.random.default_rng(seed)
    out = []
    sd = 2.0 / math.sqrt(rows_c.size)
    basis = driver._serial_basis(0.5 * (sigma + sigma.T))
    for k in range(draws):
        target = 10 ** rng.uniform(-3.7, -1.2)              # a p between 2e-4 and 6e-2
        d = 2.0 - (stats.norm.isf(target) * sd)          # about there under the null's mean of nearly 2
        exact = driver._serial_exact(None, d, basis)
        approx = driver._serial_moments(Dc, Uc, Wc, H, d)
        out.append((exact, approx))
    return out


def check_c13(n, draws):
    for name in ("line", "exp", "two"):
        for exact, approx in c13_pairs(name, n, draws, 1300 + n):
            if exact is not None and 1e-4 <= exact <= 0.1:
                print(f"C13 {name} n={n}: exact {exact:.4g}, moments {approx:.4g}")
                assert abs(approx / exact - 1) <= 0.10, (name, n, exact, approx)


def test_c13_the_moment_approximation_at_600_rows():
    check_c13(600, 5)


@pytest.mark.slow
@pytest.mark.parametrize("n", [4000, 5000])
def test_c13_the_moment_approximation_at_4000_to_5000_rows(n):
    check_c13(n, 10)


def test_c13_above_the_limit_the_moments_are_used(monkeypatch):
    monkeypatch.setattr(driver, "SERIAL_EXACT_ROWS", 30)
    t = T40
    result = fit_line(1.0 + 2.0 * t + smooth_wiggle(t), t, 0.05)
    corr = result.goodness_of_fit["correlation"]
    assert corr["method"] == "moments" and corr["tested"] and corr["flagged"]


# -- C14: a wrong model gives correlated residuals too ------------------------------------------------------------

def test_c14_a_smooth_misfit_with_white_noise():
    t = np.linspace(0.0, 1.0, 100)
    y = 1.0 + 2.0 * t + 0.5 * t ** 2 + np.random.default_rng(1401).normal(0, 0.02, t.size)
    result = fit_line(y, t, 0.02)
    corr = result.goodness_of_fit["correlation"]
    messages = [w["message"] for w in result.warnings if w["code"] == driver.SERIAL_CODE]
    gof = result.goodness_of_fit
    runs_fired = any(m.startswith("the residuals' signs are not in random order") for m in gof["misfit"])
    explained_fired = any("explained fraction" in m for m in gof["misfit"])
    print(f"C14: W-FIT-CORRELATED {bool(messages)} (d {corr['d']:.3g}, p {corr['probability']:.3g}); runs test "
          f"{runs_fired} (p {gof['runs']['probability']:.3g}); R^2 <= 0 {explained_fired} (R^2 {gof['explained']:.4g}); "
          f"misfit probability {gof['probability'] < driver.MISFIT_PROBABILITY} (p {gof['probability']:.3g})")
    assert len(messages) == 1
    assert "the model misses a smooth trend" in messages[0] and "either the noise is correlated" in messages[0]




# -- amendment 4: several curves with unequal noise (C15-C17), and the moments above 2000 rows ------------------------

C15_DEFAULT = 100
T_A4 = np.linspace(0.0, 1.0, 40)
A4 = [P("a", -10, 10, 0.0), P("b", -10, 10, 0.0), P("c", -10, 10, 0.0)]


def unequal_flags(draws, seed, b_noise, sigma_given=False, a_phi=0.0, b_phi=0.0, b_weight=1):
    """(A flagged, B flagged, any flagged) in draws fits of A: y = a + b t (noise 0.05) and B: y = b + c t^2."""
    rng = np.random.default_rng(seed)
    t = T_A4
    counts = [0, 0, 0]
    for _ in range(draws):
        ya = 1.0 + 2.0 * t + ar1(rng, a_phi, t.size, 0.05)
        yb = 2.0 - 1.0 * t ** 2 + ar1(rng, b_phi, t.size, b_noise)
        curves = [{"name": "A", "model": model_of(lambda p: p["a"] + p["b"] * t), "parameters": ["a", "b"],
                   "data": rows(ya, 0.05 if sigma_given else None, "a")},
                  {"name": "B", "model": model_of(lambda p: p["b"] + p["c"] * t ** 2), "parameters": ["b", "c"],
                   "data": rows(yb, b_noise if sigma_given else None, "b"), "weight": b_weight}]
        paths = flagged(fit({"parameters": copy.deepcopy(A4), "curves": curves}))
        counts[0] += "curves[0].data" in paths
        counts[1] += "curves[1].data" in paths
        counts[2] += bool(paths)
    return counts


@pytest.mark.parametrize("k, b_noise", [(1, 0.5), (2, 1.5)])
def test_c15_unequal_noise_without_sigma_keeps_the_family_rate(k, b_noise):
    a, b, family = unequal_flags(C15_DEFAULT, 15500 + 10 * k, b_noise)
    print(f"C15 B noise {b_noise}, no sigma: A {a}, B {b}, family {family} of {C15_DEFAULT}")
    assert family <= upper(C15_DEFAULT)


@pytest.mark.slow
@pytest.mark.parametrize("k, b_noise", [(0, 0.05), (1, 0.5), (2, 1.5)])
@pytest.mark.parametrize("sigma_given", [False, True])
def test_c15_in_2000_draws(k, b_noise, sigma_given):
    a, b, family = unequal_flags(2000, 15000 + 10 * k + sigma_given, b_noise, sigma_given)
    print(f"C15 B noise {b_noise}, sigma={sigma_given}: A {a}, B {b}, family {family} of 2000")
    assert family <= 33


def test_c16_a_correlated_b_is_found_and_the_quiet_a_is_not_accused():
    a, b, _ = unequal_flags(C15_DEFAULT, 16500, 0.5, b_phi=0.6)
    print(f"C16: A {a}, B {b} of {C15_DEFAULT}")
    assert b >= 68 and a <= upper(C15_DEFAULT)


@pytest.mark.slow
def test_c16_in_2000_draws():
    a, b, _ = unequal_flags(2000, 16000, 0.5, b_phi=0.6)
    print(f"C16: A {a}, B {b} of 2000")
    assert b >= 1546 and a <= 33


def test_c17_a_correlated_a_is_found_beside_a_noisy_b():
    a, b, _ = unequal_flags(C15_DEFAULT, 17500, 0.5, a_phi=0.6)
    print(f"C17: A {a}, B {b} of {C15_DEFAULT}")
    assert a >= 68 and b <= upper(C15_DEFAULT)


@pytest.mark.slow
def test_c17_in_2000_draws():
    a, b, _ = unequal_flags(2000, 17000, 0.5, a_phi=0.6)
    print(f"C17: A {a}, B {b} of 2000")
    assert a >= 1546 and b <= 33


def test_amendment_4_the_exact_limit_is_2000_rows():
    assert driver.SERIAL_EXACT_ROWS == 2000


@pytest.mark.slow
@pytest.mark.parametrize("n", [2000, 2500])
def test_c13_the_moment_approximation_at_2000_and_2500_rows(n):
    check_c13(n, 10)
