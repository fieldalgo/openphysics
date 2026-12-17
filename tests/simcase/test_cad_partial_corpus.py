# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 7d-2 pre-registration (cad_partial_cases.json): each case's shape, and its closed forms recomputed
apart from the corpus, without any implementation. PR1 to PR11 are the contract draft's table, PX1 to PX6 independent
closed forms; what depends on an open question of the draft is each case's contract_gaps, and nothing here runs a
recompute."""
import json
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
CORPUS = json.loads((HERE / "cad_partial_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PAGES = [ROOT / "docs/packages/simcase/cad_partial_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_partial_acceptance.md"]


def series(l2_mm, k2=40.0, k1=10.0, l1_mm=5.0, area_mm2=200.0, hot=400.0, cold=300.0):
    """Two plates in series: R = L / (k A) each, Q = dT / (R1 + R2), the interface at hot - Q R1."""
    r1 = l1_mm * 1e-3 / (k1 * area_mm2 * 1e-6)
    r2 = l2_mm * 1e-3 / (k2 * area_mm2 * 1e-6)
    q = (hot - cold) / (r1 + r2)
    return {"R1_k_per_w": r1, "R2_k_per_w": r2, "Q_w": q, "interface_k": hot - q * r1}


def bar_current(width_mm, sigma=1e5, volts=0.1, length_mm=20.0, depth_mm=5.0):
    """A uniform bar: I = sigma V A / L."""
    return sigma * volts * width_mm * depth_mm * 1e-6 / (length_mm * 1e-3)


def test_the_cases_are_the_contract_table_then_the_closed_forms():
    assert list(CASES) == [f"PR{i}" for i in range(1, 14)] + [f"PX{i}" for i in range(1, 7)]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case_shape(cid):
    c = CASES[cid]
    if c["status"] == "wired":
        assert c["runner"] == f"pytest:tests/simcase/test_cad_partial_runner.py::test_case[{cid}]", c["runner"]
        assert c["wired"].startswith("Wired (2026-12-17) on claude/cad7d2-land fe656af79"), c["wired"]
    else:
        assert c["status"] == "registered" and "runner" not in c
    assert c["title"] and c["setup"] and c["expect"] and c["scheme"]
    assert c["reference"] and set(c["reference"]) <= set(CORPUS["references"]), c["reference"]
    assert "full_recompute" in c["reference"] or "previous_run" in c["reference"]
    assert c["platforms"] and set(c["platforms"]) <= set(CORPUS["platforms"]) and "linux" in c["platforms"]
    assert isinstance(c["contract_gaps"], list) and all(g.strip() for g in c["contract_gaps"])
    assert isinstance(c["expect"]["reused"], list) and isinstance(c["expect"]["recomputed"], list)


def test_geometry_stage_waits_for_its_key():
    """Contract sections 3.1 and 5 (65ae8c3d9): no case lists a geometry or a factorization stage."""
    assert "keys.geometry is absent" in CORPUS["geometry_stage"]
    for c in CASES.values():
        listed = c["expect"]["reused"] + c["expect"]["recomputed"]
        assert not any(x.startswith("geometry") or "factorization" in x for x in listed), c["id"]


def test_no_field_tolerance_on_reuse():
    """Every reuse is exact (section 4): the contract cases compare byte for byte, and only closed forms carry a
    tolerance."""
    for cid, c in CASES.items():
        if cid.startswith("PR"):
            assert "tol" not in c["expect"] or "closed_form" in c["reference"], cid  # PR13's closed forms
            assert c["expect"]["record_equal_to_full_recompute"].startswith("byte for byte"), cid


def test_full_recompute_request_records_disabled():
    """PR12 (contract section 6): a run with "reuse": false reuses nothing and records every stage as disabled."""
    e = CASES["PR12"]["expect"]
    assert e["recomputed"][0] == "every stage of the second run (disabled)"
    assert '"reuse": false' in CASES["PR12"]["title"]


def test_joule_loop_closed_form():
    """PR13: backward Euler on the uniform bar, dtheta/dt = sigma0 (1 + gamma theta) E^2 / (rho c), is exactly
    theta_N = (r^-N - 1) / gamma with r = 1 - dt gamma sigma0 E^2 / (rho c); sigma0 and gamma from the table."""
    c = CASES["PR13"]
    m, j = c["setup"]["material"], c["setup"]["joule"]
    (t0, t1), (v0, v1) = m["electrical_conductivity"]["kelvin"], m["electrical_conductivity"]["values"]
    sigma0 = Fraction(v0) + (Fraction(v1) - Fraction(v0)) / (Fraction(t1) - Fraction(t0)) * (300 - Fraction(t0))
    gamma = (Fraction(v1) - Fraction(v0)) / (Fraction(t1) - Fraction(t0)) / sigma0
    field = Fraction(2, 100) / Fraction(20, 1000)
    rho_c = Fraction(m["density"]) * Fraction(m["specific_heat"])
    n = j["time"]["steps"]
    dt = Fraction(j["time"]["end_s"]) / n
    r = 1 - dt * gamma * sigma0 * field ** 2 / rho_c
    theta = (r ** -n - 1) / gamma
    want = {"temperature_k": float(300 + theta),
            "current_a": float(sigma0 * (1 + gamma * theta) * Fraction(5, 10**5) * field),
            "principal_pa": float(-Fraction(m["young_modulus"]) * Fraction(m["thermal_expansion"]) * theta
                                  / (1 - 2 * Fraction(m["poisson_ratio"])))}
    assert c["expect"]["closed_form"] == pytest.approx(want, rel=1e-15)
    assert c["expect"]["closed_form"]["temperature_k"] == pytest.approx(330.1483494934614, rel=1e-15)
    assert c["expect"]["tol"] == {"temperature_k_abs": 1e-6, "current_rel": 1e-8, "principal_rel": 1e-6}


def test_series_bar_after_a_geometry_edit():
    """PX1: AS4's stack (5 mm at k 10, 5 mm at k 40, 200 mm2, 400 / 300 K) gives 32 W and 320 K; the second plate at
    8 mm gives R2 = 1 K/W, 100 / 3.5 W and 400 - (100 / 3.5) x 2.5 K."""
    e = CASES["PX1"]["expect"]
    for got, want in ((e["before"], series(5.0)), (e["after"], series(8.0))):
        assert got == pytest.approx(want, rel=1e-15)
    assert e["before"]["Q_w"] == pytest.approx(32.0, rel=1e-15)
    assert e["before"]["interface_k"] == pytest.approx(320.0, rel=1e-15)
    assert e["after"]["Q_w"] == pytest.approx(100.0 / 3.5, rel=1e-15)
    assert e["tol"] == {"rates_rel": 1e-9, "interface_k_rel": 1e-9, "balance_w_abs_rel_of_Q": 1e-9}
    assert any(r.startswith("the mesh") for r in e["recomputed"])


def test_series_bar_material_edit():
    """PX2: inst2 at k 20 gives R2 = 1.25 K/W, 100 / 3.75 W and 400 - (100 / 3.75) x 2.5 K; the mesh is kept."""
    e = CASES["PX2"]["expect"]
    assert e["after"] == pytest.approx(series(5.0, k2=20.0), rel=1e-15)
    assert e["after"]["interface_k"] == pytest.approx(400.0 - 2.5 * 100.0 / 3.75, rel=1e-15)
    assert any(r.startswith("the mesh") for r in e["reused"])


def test_parallel_bars_currents():
    """PX3 and PX4: 1e5 S/m x 0.1 V x (10 x 5 mm2) / 20 mm = 25 A; the bar at 6 mm 15 A, at half sigma 12.5 A."""
    px3, px4 = CASES["PX3"]["expect"], CASES["PX4"]["expect"]
    assert px3["before_a"] == pytest.approx({"inst1": 25.0, "inst2": 25.0}, rel=1e-15)
    assert px3["after_a"] == pytest.approx({"inst1": bar_current(10.0), "inst2": 15.0}, rel=1e-15)
    assert px4["after_a"] == pytest.approx({"inst1": 25.0, "inst2": bar_current(10.0, sigma=5e4)}, rel=1e-15)
    assert px4["after_a"]["inst2"] == pytest.approx(12.5, rel=1e-15)


def test_no_op_edit_reuses_every_kept_stage():
    """PX5: the mesh reused; the heat, which feeds no other unit, never kept."""
    e = CASES["PX5"]["expect"]
    assert e["reused"] == ["the mesh"] and [r[:15] for r in e["recomputed"]] == ["heat (not_kept:"]


def test_expansion_bar_alpha_edit():
    """PX6: free expansion alpha dT L, 1.2e-5 x 100 K x 20 mm = 0.024 mm, doubled to 0.048 mm."""
    e = CASES["PX6"]["expect"]
    assert e["before"]["face_mean_x_mm_side_right"] == pytest.approx(0.024, rel=1e-15)
    assert e["after"]["face_mean_x_mm_side_right"] == pytest.approx(0.048, rel=1e-15)
    assert "heat" in e["reused"]


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page, cid)
