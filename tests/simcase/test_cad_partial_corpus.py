# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 7d-2 pre-registration (cad_partial_cases.json): each case's shape, and its closed forms recomputed
apart from the corpus, without any implementation. The cases are registered before the 7d-2 contract; what that
contract must still decide is each case's contract_gaps, and nothing here runs a recompute."""
import json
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


def test_the_cases_are_pr1_to_pr8():
    assert list(CASES) == [f"PR{i}" for i in range(1, 9)]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case_shape(cid):
    c = CASES[cid]
    assert c["status"] == "registered" and "runner" not in c
    assert c["title"] and c["setup"] and c["expect"] and c["scheme"]
    assert c["reference"] and set(c["reference"]) <= set(CORPUS["references"]), c["reference"]
    assert c["platforms"] and set(c["platforms"]) <= set(CORPUS["platforms"]) and "linux" in c["platforms"]
    assert isinstance(c["contract_gaps"], list) and all(g.strip() for g in c["contract_gaps"])


def test_series_bar_before_and_after_the_edit():
    """PR2: AS4's stack (5 mm at k 10, 5 mm at k 40, 200 mm2, 400 / 300 K) gives 32 W and 320 K; the second plate at
    8 mm gives R2 = 1 K/W, 100 / 3.5 W and 400 - (100 / 3.5) x 2.5 K."""
    e = CASES["PR2"]["expect"]
    for got, want in ((e["before"], series(5.0)), (e["after"], series(8.0))):
        assert got == pytest.approx(want, rel=1e-15)
    assert e["before"]["Q_w"] == pytest.approx(32.0, rel=1e-15)
    assert e["before"]["interface_k"] == pytest.approx(320.0, rel=1e-15)
    assert e["after"]["Q_w"] == pytest.approx(100.0 / 3.5, rel=1e-15)
    assert e["tol"] == {"rates_rel": 1e-9, "interface_k_rel": 1e-9, "balance_w_abs_rel_of_Q": 1e-9}


def test_parallel_bars_currents():
    """PR3: I = sigma V A / L, 1e5 S/m x 0.1 V x (10 x 5 mm2) / 20 mm = 25 A; the edited bar at 6 x 5 mm2 15 A."""
    e = CASES["PR3"]["expect"]
    assert e["before_a"] == pytest.approx({"inst1": 25.0, "inst2": 25.0}, rel=1e-15)
    assert e["after_a"] == pytest.approx({"inst1": 25.0, "inst2": 1e5 * 0.1 * 30e-6 / 0.02}, rel=1e-15)
    assert e["after_a"]["inst2"] == pytest.approx(15.0, rel=1e-15)


def test_material_only_edit():
    """PR7: inst2 at k 20 gives R2 = 1.25 K/W, 100 / 3.75 W and 400 - (100 / 3.75) x 2.5 K."""
    e = CASES["PR7"]["expect"]
    assert e["after"] == pytest.approx(series(5.0, k2=20.0), rel=1e-15)
    assert e["after"]["interface_k"] == pytest.approx(400.0 - 2.5 * 100.0 / 3.75, rel=1e-15)


def test_the_contact_area_after_the_narrowing_edit():
    """PR5: inst1's end 20 x 8 mm on inst2's 20 x 10 mm start overlaps in 160 mm2."""
    assert "160 mm2" in CASES["PR5"]["expect"]["contact"]
    assert 20 * 8 == 160


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page, cid)
