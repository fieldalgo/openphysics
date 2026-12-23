# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 6a corpus (cad_physics_cases.json) and its oracle, checked without a solver: the corpus's
structure, every registered value and bound recomputed from cad_physics_oracle.py, and the oracle against
forms derived apart from it (the method of images, quadrature of its profiles, the exact slab with a
convecting face, explicit stepping, the Joule bar's differential equation). The cases themselves run once
the route is wired; until then they are registered."""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from cad_physics_oracle import be_factor, evaluate, lumped_temperature_bound, semi_infinite_temperature

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
CORPUS = json.loads((HERE / "cad_physics_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PAGES = [ROOT / "docs/packages/simcase/cad_physics_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_physics_acceptance.md"]
OPS = {"set_material", "set_condition", "set_interface", "transient", "converge_time", "electric", "converge_joule",
       "transient_joule", "same_mesh_reference", "edit_feature", "converge_space"}


def items(case):
    for step in case["steps"]:
        for key in ("outputs", "expect", "each_level"):
            if isinstance(step.get(key), list):
                yield from step[key]


# ---- structure -----------------------------------------------------------------------------------

def test_cases_are_unique_registered_and_use_known_steps():
    assert len(CASES) == len(CORPUS["cases"])
    for c in CORPUS["cases"]:
        assert c["status"] in ("registered", "wired"), c["id"]
        assert (c["status"] == "wired") == ("runner" in c), c["id"]
        assert c["start"] in CORPUS["fixtures"], c["id"]
        assert set(map(str, c["criteria"])) <= set(CORPUS["criteria"]), c["id"]
        for step in c["steps"]:
            assert step["op"] in OPS, (c["id"], step["op"])
            assert step["op"] in CORPUS["steps"] or step["op"] in ("set_interface",), step["op"]
        for it in items(c):
            assert it["quantity"] in CORPUS["quantities"], (c["id"], it["quantity"])


def test_the_time_grids_hold_the_output_times_and_version_10s_limit():
    """A study's time is {end_s, steps, save_every} on the grid t_k = k end_s / steps (contract version 10
    section 5, step limit as amended in 906c4b4c): every output time lies on the grid of every level and is
    saved (a multiple of save_every, or the last step); steps of a converging series double; every level
    has 1 to 10000 steps and at most 201 saved times, 1 + floor(steps / save_every) plus the last step when
    it is not a multiple."""
    for c in CORPUS["cases"]:
        for step in c["steps"]:
            time = step.get("study", {}).get("time")
            if time is None:
                continue
            levels = time["steps"] if isinstance(time["steps"], list) else [time["steps"]]
            every = time.get("save_every", 1)
            everies = every if isinstance(every, list) else [every] * len(levels)
            assert len(everies) == len(levels), c["id"]
            for n, e in zip(levels, everies):
                assert 1 <= n <= 10000 and 1 <= e <= n, (c["id"], n, e)
                assert 1 + n // e + (n % e != 0) <= 201, (c["id"], n, e)
                for it in step.get("outputs", []):
                    k = it["time_s"] * n / time["end_s"]
                    assert abs(k - round(k)) < 1e-9, (c["id"], n, it["time_s"])
                    assert round(k) % e == 0 or round(k) == n, (c["id"], n, e, it["time_s"])
            if isinstance(time["steps"], list):
                assert len(levels) >= 4 and all(b == 2 * a for a, b in zip(levels, levels[1:])), c["id"]


def test_every_value_and_bound_is_the_oracles():
    for c in CORPUS["cases"]:
        for it in items(c):
            if "formula" in it:
                assert it["value"] == pytest.approx(evaluate(it["formula"], it["params"]), rel=1e-12), (c["id"], it)
            tol = it.get("tol", {})
            if "abs_formula" in tol:
                want = evaluate(tol["abs_formula"], tol["params"]) + tol.get("slab_gap", 0.0)
                assert tol["abs"] == pytest.approx(want, rel=1e-12), (c["id"], it)
                assert tol["params"]["margin"] == 2 and tol["params"].get("c", 2) == 2, c["id"]


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page.name, cid)


# ---- the oracle against forms derived apart from it ------------------------------------------------

SLAB = dict(k=10.0, rho_c=1e6, L=5e-3, T0=300.0, T1=400.0, A=2e-4)


def images(x, t, p):
    """The slab held at x = 0 and insulated at x = L by the method of images: (T - T0) / (T1 - T0) =
    sum_k (-1)^k [erfc((2kL + x) / (2 sqrt(alpha t))) + erfc((2(k+1)L - x) / (2 sqrt(alpha t)))]."""
    s = 2 * math.sqrt(p["k"] / p["rho_c"] * t)
    total = sum((-1) ** k * (math.erfc((2 * k * p["L"] + x) / s) + math.erfc((2 * (k + 1) * p["L"] - x) / s))
                for k in range(60))
    return p["T0"] + (p["T1"] - p["T0"]) * total


@pytest.mark.parametrize("t", [0.01, 0.1, 0.5, 1.25, 2.5])
@pytest.mark.parametrize("x", [0.0, 1e-3, 2.5e-3, 5e-3])
def test_the_fourier_series_is_the_method_of_images(x, t):
    assert evaluate("slab_temperature", {**SLAB, "x": x, "t": t}) == pytest.approx(images(x, t, SLAB), abs=1e-9)


@pytest.mark.parametrize("t", [0.5, 1.25, 2.5])
def test_the_stored_heat_is_the_integral_of_the_profile(t):
    nodes, weights = np.polynomial.legendre.leggauss(80)
    xs = (nodes + 1) / 2 * SLAB["L"]
    integral = sum(w * (evaluate("slab_temperature", {**SLAB, "x": x, "t": t}) - SLAB["T0"])
                   for x, w in zip(xs, weights))
    integral *= SLAB["L"] / 2 * SLAB["rho_c"] * SLAB["A"]
    assert evaluate("slab_stored_heat", {**SLAB, "t": t}) == pytest.approx(integral, rel=1e-9)


@pytest.mark.parametrize("t", [0.5, 1.0, 2.0])
def test_a_long_slab_is_semi_infinite_at_short_times(t):
    """TH3's basis: a 20 mm slab's stored heat and near-face temperature equal the semi-infinite forms to far
    below the bounds (the far end's image only)."""
    long = {**SLAB, "L": 0.02, "A": 5e-5, "t": t}
    semi = {**SLAB, "A": 5e-5, "t": t}
    assert abs(evaluate("slab_stored_heat", long) - evaluate("semi_infinite_heat", semi)) < 1e-8
    for x in (1e-3, 3e-3):
        want = semi_infinite_temperature({**semi, "x": x})
        assert evaluate("slab_temperature", {**long, "x": x}) == pytest.approx(want, abs=1e-6)


def test_the_semi_infinite_heat_is_the_integral_of_the_face_flux():
    """2 k dT A sqrt(t / (pi alpha)) against the time integral of k A dT/dx at the face, quadrature in sqrt(t)."""
    p = {**SLAB, "A": 5e-5, "t": 1.0}
    alpha = p["k"] / p["rho_c"]
    nodes, weights = np.polynomial.legendre.leggauss(40)
    u = (nodes + 1) / 2  # t = u^2 tau removes the 1/sqrt(t) singularity of the flux
    flux = p["k"] * p["A"] * (p["T1"] - p["T0"]) / np.sqrt(np.pi * alpha * u * u * p["t"])
    integral = float(np.sum(weights / 2 * flux * 2 * u * p["t"]))
    assert evaluate("semi_infinite_heat", p) == pytest.approx(integral, rel=1e-12)


def robin_slab_mean(bi, fo):
    """The exact mean temperature ratio of a slab of half-thickness l with both faces convecting (Biot bi,
    Fourier number alpha t / l^2): sum 2 sin(m)^2 / (m (m + sin m cos m)) exp(-m^2 fo) over m tan m = bi."""
    total = 0.0
    for n in range(60):
        lo, hi = n * math.pi + 1e-15, n * math.pi + math.pi / 2 - 1e-15
        for _ in range(200):
            mid = (lo + hi) / 2
            if mid * math.tan(mid) < bi:
                lo = mid
            else:
                hi = mid
        m = (lo + hi) / 2
        total += 2 * math.sin(m) ** 2 / (m * (m + math.sin(m) * math.cos(m))) * math.exp(-m * m * fo)
    return total


@pytest.mark.parametrize("ratio", [0.5, 1.0, 2.0])
def test_the_lumped_models_error_is_within_its_bi_over_three(ratio):
    """lumped_temperature_bound's model term, exp(Bi lam t / 3) - 1 relative with Bi of the largest
    half-dimension, against the exact slab with convecting faces at TH2's Biot number 0.01 and also at 0.05."""
    for bi in (0.01, 0.05):
        fo = ratio / bi  # t = ratio tau, and tau = l^2 / (alpha bi) for a slab
        exact, lumped = robin_slab_mean(bi, fo), math.exp(-ratio)
        assert abs(exact - lumped) <= lumped * math.expm1(bi / 3 * ratio), (bi, ratio, exact, lumped)
        assert abs(exact - lumped) >= lumped * bi / 3 * ratio * 0.5  # the first-order term, not a loose one


def test_the_lumped_bound_has_its_two_terms():
    p = dict(rho_c=1e6, V=1e-6, A=7e-4, h_c=10.0, T0=400.0, T_inf=300.0, k=10.0, l=0.01, t=142.857142857,
             dt=1e-9, margin=1)
    assert lumped_temperature_bound(p) == pytest.approx(100 * math.exp(-1) * math.expm1(0.01 / 3), rel=1e-6)


@pytest.mark.parametrize("lam,dt,n", [(8.9, 0.00625, 400), (0.007, 1.4285714, 100), (1e4, 0.01, 50)])
def test_backward_eulers_factor_is_explicit_stepping(lam, dt, n):
    value = 1.0
    for _ in range(n):
        value = value / (1 + lam * dt)
    assert be_factor(lam, n * dt, dt) == pytest.approx(value, rel=1e-12, abs=0)


def test_the_joule_bar_solves_its_equation_and_balance():
    p = dict(sigma=1e5, L=0.02, A=5e-5, V=0.1, k=10.0, T0=300.0)
    q, d = evaluate("joule_density", p), 1e-5
    for x in (0.003, 0.01, 0.017):
        f = [evaluate("joule_bar_temperature", {**p, "x": x + s * d}) for s in (-1, 0, 1)]
        assert p["k"] * (f[0] - 2 * f[1] + f[2]) / d ** 2 == pytest.approx(-q, rel=1e-6)
    ends = [evaluate("joule_bar_temperature", {**p, "x": x}) for x in (0.0, p["L"])]
    assert ends == [300, 300]
    power = evaluate("joule_power", p)
    assert q * p["A"] * p["L"] == pytest.approx(power, rel=1e-12)
    assert 2 * evaluate("joule_bar_end_rate", p) == pytest.approx(power, rel=1e-12)
    assert evaluate("bar_current", p) ** 2 * evaluate("bar_resistance", p) == pytest.approx(power, rel=1e-12)


def test_the_series_conductors_carry_one_current():
    p = dict(sigma1=1e5, sigma2=5e4, L1=5e-3, L2=5e-3, A=2e-4, V=0.01)
    i, phi = evaluate("series_current", p), evaluate("series_interface_potential", p)
    assert (p["V"] - phi) * p["sigma1"] * p["A"] / p["L1"] == pytest.approx(i, rel=1e-12)
    assert phi * p["sigma2"] * p["A"] / p["L2"] == pytest.approx(i, rel=1e-12)
