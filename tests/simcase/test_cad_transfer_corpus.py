# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 7d field-transfer corpus (cad_transfer_cases.json), checked without any implementation:
every case names its scheme, references and systems; every order bound is three quarters of its expected
order (cad_document_v15.md section 13); and the closed forms the cases state are recomputed here
independently. Registered cases are not run by anything yet."""
import json
import math
from pathlib import Path

import pytest

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
CORPUS = json.loads((HERE / "cad_transfer_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PAGES = [ROOT / "docs/packages/simcase/cad_transfer_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_transfer_acceptance.md"]


def test_the_cases_are_tr1_to_tr9():
    assert list(CASES) == ["TR1", "TR2", "TR3a", "TR3b", "TR4", "TR5", "TR6", "TR7", "TR8", "TR9"]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case_shape(cid):
    c = CASES[cid]
    assert c["status"] == "registered" and "runner" not in c
    assert c["scheme"] and c["contract"].startswith("v15 section")
    assert c["reference"] and set(c["reference"]) <= set(CORPUS["references"]), c["reference"]
    assert c["platforms"] and set(c["platforms"]) <= set(CORPUS["platforms"]) and "linux" in c["platforms"]
    for gap in c.get("contract_gaps", []):
        assert gap.strip()


def walk(value):
    if isinstance(value, dict):
        yield value
        for v in value.values():
            yield from walk(v)
    elif isinstance(value, list):
        for v in value:
            yield from walk(v)


def test_every_order_bound_is_three_quarters_of_the_expected_order():
    """Section 13: P1's order 2 is registered at 1.5 (as EJ2, EL3, EL5 and N1 do), the projection's order 1 at
    0.75."""
    fraction = CORPUS["order_bound_rule"]["fraction_of_expected"]
    seen = 0
    for c in CORPUS["cases"]:
        for d in walk(c["expect"]):
            bound = d.get("order_finest_pair_min", d.get("order_min"))
            if bound is not None:
                assert bound == pytest.approx(fraction * d["order_expected"], rel=1e-15), (c["id"], d)
                seen += 1
    assert seen == 5


def test_the_refinement_levels_keep_their_ratio():
    for cid, key, ratio in (("TR2", "structure_h_mm", 0.65), ("TR4", "structure_h_mm", 1.3)):
        levels = CASES[cid]["setup"]["levels"]
        assert [lv["heat_h_mm"] for lv in levels] == [2, 1, 0.5, 0.25]
        assert all(lv[key] == pytest.approx(ratio * lv["heat_h_mm"], rel=1e-12) for lv in levels)
    b = CASES["TR3b"]["setup"]
    assert [lv["heat_h_mm"] for lv in b["scheme_S"]] == [1, 0.5, 0.25]
    assert {lv["electric_h_mm"] for lv in b["scheme_S"]} == {1}
    assert all(lv["heat_h_mm"] == pytest.approx(0.7 * lv["electric_h_mm"]) for lv in b["scheme_B"])


def test_tr1_field_is_linear_and_held():
    held = CASES["TR1"]["setup"]["heat"]["held"]
    t = lambda x_mm: 400.0 - 5.0 * x_mm
    assert (t(0), t(20)) == (held["side/left (x = 0)"], held["side/right (x = 20 mm)"])


def test_tr3a_closed_form():
    """EJ1's bar: R = L / (sigma A), I = V / R, P = V^2 / R = I^2 R."""
    s = CASES["TR3a"]["setup"]
    sigma, volts = s["material"]["electrical_conductivity"], s["potential"]["side/left"]
    length, area = 0.02, 10e-3 * 5e-3
    cf = CASES["TR3a"]["expect"]["closed_form"]
    r = length / (sigma * area)
    assert cf["R_ohm"] == pytest.approx(r, rel=1e-15) and cf["I_a"] == pytest.approx(volts / r, rel=1e-15)
    assert cf["P_w"] == pytest.approx((volts / r) ** 2 * r, rel=1e-14)


def test_tr3b_power_is_the_integral_of_its_density():
    """P = 2 pi sigma L V^2 / ln(b/a), checked against the shell integral of q = sigma (V / ln(b/a))^2 / r^2
    by quadrature in r (an independent route)."""
    from scipy.integrate import quad
    a, b, length, sigma, volts = 5e-3, 10e-3, 10e-3, 1e5, 0.01
    q = lambda r: sigma * (volts / math.log(b / a)) ** 2 / r ** 2
    integral, _ = quad(lambda r: q(r) * 2 * math.pi * r * length, a, b, epsabs=0, epsrel=1e-13)
    assert CASES["TR3b"]["expect"]["closed_form"]["P_w"] == pytest.approx(integral, rel=1e-12)


def test_tr6_contact_term_is_the_contact_rule_on_the_cylinder_box():
    d = math.sqrt(3) * 20.0      # radius 10, length 20 mm: a 20 mm cube
    assert CASES["TR6"]["expect"]["contact_term_mm"] == pytest.approx(max(1e-6 * d, 1e-6), rel=1e-15)


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page.name, cid)
