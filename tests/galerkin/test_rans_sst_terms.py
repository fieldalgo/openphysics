# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans_sst: the SSTm terms at points against the model typed separately in omega (rans_sst_cases), the
behaviour under a change of units, the guards of g and k, and the manufactured sources for the coming solver."""
import numpy as np
import pytest

import rans_sst_cases as cases
from galerkin.rans_sst import CONSTANTS, sst_terms

N = 4000


def _points():
    """Random states over the ranges of a boundary layer and a free stream; every switch takes both sides."""
    rng = np.random.default_rng(20261222)
    log = lambda lo, hi: 10.0 ** rng.uniform(lo, hi, N)                      # noqa: E731
    nu, d, w, k = log(-7, -2), log(-5, 0), log(-1, 7), log(-9, 1)
    angle = rng.uniform(0, 2 * np.pi, (2, N))
    dk = (k / d * log(-2, 1))[:, None] * np.stack([np.cos(angle[0]), np.sin(angle[0])], axis=1)
    dw = (w / d * log(-2, 1))[:, None] * np.stack([np.cos(angle[1]), np.sin(angle[1])], axis=1)
    return dict(k=k, w=w, dk=dk, dw=dw, S=w * log(-2, 1.5), Om=w * log(-2, 1.5), d=d, nu=nu)


def _engine(q, **changes):
    q = {**q, **changes}
    g = q["w"] ** -0.5
    dg = -0.5 * (q["w"] ** -1.5)[:, None] * q["dw"]
    return sst_terms(q["k"], g, q["dk"], dg, q["S"], q["Om"], q["d"], q["nu"], g), g, dg


def test_e1_terms_agree_with_the_model_typed_in_omega(record_property):
    q = _points()
    out, g, dg = _engine(q)
    typed, sides = [], []
    for i in range(N):
        a, b = cases.scalar_terms(q["k"][i], q["w"][i], q["dk"][i], q["dw"][i], q["S"][i], q["Om"][i], q["d"][i],
                                  q["nu"][i])
        typed.append(a)
        sides.append(b)
    ref = {name: np.array([t[name] for t in typed]) for name in typed[0]}
    counts = {name: int(sum(b[name] for b in sides)) for name in sides[0]}
    record_property("branch_counts", counts)
    assert all(100 <= c <= N - 100 for c in counts.values()), counts
    worst = {}
    for name in ("eddy_viscosity", "k_production", "k_destruction", "sigma_k", "sigma_omega", "beta", "gamma", "f1",
                 "f2"):
        worst[name] = float(np.max(np.abs(getattr(out, name) / ref[name] - 1)))
    # the g source is -(g^3/2) times the omega terms, less the 3 D |grad g|^2/g that the change of variable adds
    D = q["nu"] + ref["sigma_omega"] * ref["eddy_viscosity"]
    parts = np.stack([0.5 * g ** 3 * ref["omega_destruction"], -0.5 * g ** 3 * ref["omega_production"],
                      -0.5 * g ** 3 * ref["cross"], -3 * D * np.sum(dg * dg, axis=1) / g])
    worst["g_source"] = float(np.max(np.abs(out.g_source - parts.sum(axis=0)) / np.abs(parts).max(axis=0)))
    record_property("worst_relative", worst)
    assert max(worst.values()) <= 1e-12, worst
    assert not np.any(out.floor_active)


def test_constants_are_the_published_ones():
    published = {"beta_star": 0.09, "kappa": 0.41, "a_1": 0.31, "sigma_k1": 0.85, "sigma_k2": 1.0,
                 "sigma_omega1": 0.5, "sigma_omega2": 0.856, "beta_1": 0.075, "beta_2": 0.0828,
                 "gamma_1": 0.075 / 0.09 - 0.5 * 0.41 ** 2 / 0.3, "gamma_2": 0.0828 / 0.09 - 0.856 * 0.41 ** 2 / 0.3,
                 "production_limit": 20.0}
    assert set(CONSTANTS) == set(published)
    for name, value in published.items():
        assert CONSTANTS[name] == pytest.approx(value, rel=1e-14)


@pytest.mark.parametrize("length, time, tolerance", [
    (2.0 ** 10, 1.0, 0.0), (2.0 ** -10, 1.0, 0.0), (1.0, 2.0 ** 10, 0.0), (1.0, 2.0 ** -10, 0.0),
    (1e3, 1.0, 1e-12), (1e-3, 1.0, 1e-12), (1.0, 1e3, 1e-12), (1.0, 1e-3, 1e-12)])
def test_terms_do_not_depend_on_the_units(length, time, tolerance):
    """Exactly equal for powers of two (2^10 in time is 2^5 in g), to rounding for powers of ten."""
    q = _points()
    g, dg = q["w"] ** -0.5, -0.5 * (q["w"] ** -1.5)[:, None] * q["dw"]
    base = sst_terms(q["k"], g, q["dk"], dg, q["S"], q["Om"], q["d"], q["nu"], g)
    root = np.sqrt(time)
    new = sst_terms(q["k"] * length ** 2 / time ** 2, g * root, q["dk"] * length / time ** 2, dg * root / length,
                    q["S"] / time, q["Om"] / time, q["d"] * length, q["nu"] * length ** 2 / time, g * root)
    unit = {"eddy_viscosity": length ** 2 / time, "k_production": length ** 2 / time ** 3,
            "k_destruction": length ** 2 / time ** 3}
    for name in ("eddy_viscosity", "k_production", "k_destruction", "sigma_k", "sigma_omega", "beta", "gamma", "f1",
                 "f2"):
        a, b = getattr(base, name), getattr(new, name) / unit.get(name, 1.0)
        assert np.max(np.abs(b - a) / np.abs(a)) <= tolerance, name
    size = (0.5 * base.beta / g + 3 * (q["nu"] + base.sigma_omega * base.eddy_viscosity) * np.sum(dg * dg, axis=1) / g
            + 0.5 * base.gamma * g ** 3 * q["S"] ** 2)
    assert np.max(np.abs(new.g_source * root - base.g_source) / size) <= tolerance


@pytest.mark.parametrize("length, time", [(2.0 ** 10, 1.0), (2.0 ** -10, 1.0), (1.0, 2.0 ** 10), (1.0, 2.0 ** -10)])
def test_complex_step_derivatives_do_not_depend_on_the_units(length, time):
    """The derivatives by an unscaled complex step are bit-identical for powers of two. Slopes below 1e-250 are left
    out: times the step 1e-30 and the products inside the model they fall into the subnormal numbers."""
    q = _points()
    g, dg = q["w"] ** -0.5, -0.5 * (q["w"] ** -1.5)[:, None] * q["dw"]
    fields = {"k": q["k"], "g": g, "dk": q["dk"], "dg": dg, "S": q["S"], "Om": q["Om"]}
    root = np.sqrt(time)
    units = {"k": length ** 2 / time ** 2, "g": root, "dk": length / time ** 2, "dg": root / length, "S": 1 / time,
             "Om": 1 / time}
    results = {"eddy_viscosity": length ** 2 / time, "k_production": length ** 2 / time ** 3,
               "k_destruction": length ** 2 / time ** 3, "f1": 1.0, "f2": 1.0, "g_source": 1 / root}

    def slopes(scale, which):
        a = {n: v * scale.get(n, 1.0) for n, v in fields.items()}
        a[which] = a[which] + 1e-30j
        ll, tt = (length, time) if scale else (1.0, 1.0)
        out = sst_terms(a["k"], a["g"], a["dk"], a["dg"], a["S"], a["Om"], q["d"] * ll, q["nu"] * ll ** 2 / tt,
                        g * scale.get("g", 1.0))
        return {n: np.imag(getattr(out, n)) * scale.get(which, 1.0) / (results[n] if scale else 1.0) for n in results}
    for which in fields:
        base, new = slopes({}, which), slopes(units, which)
        for name in results:
            resolved = (np.abs(base[name]) > 1e-250) | (np.abs(new[name]) > 1e-250)
            assert np.array_equal(base[name][resolved], new[name][resolved]), (which, name)


def test_complex_step_derivatives_match_differences():
    q = _points()
    g, dg = q["w"] ** -0.5, -0.5 * (q["w"] ** -1.5)[:, None] * q["dw"]
    fixed = (q["S"], q["Om"], q["d"], q["nu"])
    for which in ("k", "g"):
        def run(factor, which=which):
            kk, gg = (q["k"] * factor, g) if which == "k" else (q["k"], g * factor)
            return sst_terms(kk, gg, q["dk"], dg, *fixed, g)
        exact, plus, minus = run(1 + 1e-30j), run(1 + 1e-6), run(1 - 1e-6)
        for name in ("eddy_viscosity", "k_production", "k_destruction"):
            slope = getattr(exact, name).imag / 1e-30
            difference = (getattr(plus, name) - getattr(minus, name)) / 2e-6
            error = np.abs(slope - difference) / np.abs(getattr(exact, name).real)
            # a point within 1e-6 of a switch may take both sides in the difference
            assert np.mean(error > 1e-6) <= 1e-3, (which, name)


def test_g_floor_and_negative_k():
    """g <= 0 stays finite and is flagged, with a floor proportional to the element's g; a negative k gives no eddy
    viscosity and no production, and a destruction that raises k."""
    g = np.array([-0.2, 0.0, 0.5e-3, 1.0e-3, 0.5])
    one, zero = np.ones(5), np.zeros((5, 2))
    out = sst_terms(one, g, zero, zero, one, one, one, 1e-2, one)
    assert out.floor_active.tolist() == [True, True, True, False, False]
    assert all(np.all(np.isfinite(a)) for a in out)
    assert np.all(out.k_destruction[:4] == out.k_destruction[3])                 # the same floored omega = 1e6
    out = sst_terms(-one, 0.5 * one, zero, zero, one, one, one, 1e-2, one)
    assert np.all(out.eddy_viscosity == 0) and np.all(out.k_production == 0) and np.all(out.k_destruction < 0)
    assert all(np.all(np.isfinite(a)) for a in out)


@pytest.mark.parametrize("case", ["a", "b", "w"])
def test_manufactured_sources(case, record_property):
    """The g source from the g form equals the one from the omega form; the branches written in the case are the
    model's over the square; and the engine's terms on the exact fields give the case's algebraic terms."""
    m = cases.manufactured(case)
    line = np.linspace(0, 1, 41)
    X, Y = np.meshgrid(line, line if case != "w" else np.linspace(1e-3, 1, 41))
    for name, margin in m["switches"].items():
        assert np.min(cases.evaluate(margin, X, Y)) > 0, name
    a, b = cases.evaluate(m["g_source"], X, Y), cases.evaluate(m["g_source_from_omega"], X, Y)
    record_property("g_source_difference", float(np.max(np.abs(a - b))))
    # near the wall of case w the terms of size beta/(2 g) cancel
    size = 1 + 1 / cases.evaluate(m["g"], X, Y)
    assert np.max(np.abs(a - b) / size) <= 1e-13
    f = {name: cases.evaluate(m[name], X, Y) for name in
         ("k", "g", "k_gradient", "g_gradient", "strain_rate", "vorticity", "distance", "eddy_viscosity",
          "k_algebraic", "g_algebraic")}
    out = sst_terms(f["k"], f["g"], f["k_gradient"], f["g_gradient"], f["strain_rate"], f["vorticity"], f["distance"],
                    float(m["nu"]), f["g"])
    assert np.max(np.abs(out.eddy_viscosity / f["eddy_viscosity"] - 1)) <= 1e-12
    k_size = out.k_production + out.k_destruction
    assert np.max(np.abs(out.k_production - out.k_destruction - f["k_algebraic"]) / k_size) <= 1e-12
    assert np.max(np.abs(out.g_source - f["g_algebraic"]) / size) <= 1e-12
    assert not np.any(out.floor_active)


def test_wall_case_has_no_slip_and_the_asymptotic_g():
    m = cases.manufactured("w")
    X = np.linspace(0, 1, 11)
    zero = np.zeros_like(X)
    assert np.max(np.abs(cases.evaluate(m["velocity"], X, zero))) == 0
    assert np.max(np.abs(cases.evaluate(m["k"], X, zero))) == 0 and np.max(np.abs(cases.evaluate(m["g"], X, zero))) == 0
    slope = cases.evaluate(m["g_gradient"], X, zero)[:, 1]
    assert slope == pytest.approx(np.sqrt(0.075 / (6 * float(m["nu"]))) * np.ones_like(X), rel=1e-14)
