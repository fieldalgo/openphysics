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
    assert list(CASES) == ["TR1", "TR2", "TR3a", "TR3b", "TR4", "TR5", "TR6", "TR6b", "TR7", "TR8", "TR9"]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case_shape(cid):
    c = CASES[cid]
    assert c["status"] == "wired", c["status"]
    assert c["runner"] == f"pytest:tests/simcase/test_cad_transfer_runner.py::test_case[{cid}]", c["runner"]
    assert c["wired"].startswith("Wired (2026-12-21) on main 0250f06ee"), c["wired"]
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
    for cid, key, ratio, heat, rel in (("TR2", "structure_h_mm", 0.65, [2, 1, 0.5], 1e-12),
                                       ("TR4", "structure_h_mm", 1.3, [1, 0.7071, 0.5, 0.3536], 1e-4)):
        levels = CASES[cid]["setup"]["levels"]
        assert [lv["heat_h_mm"] for lv in levels] == heat
        assert all(lv[key] == pytest.approx(ratio * lv["heat_h_mm"], rel=rel) for lv in levels)
    # TR4: heat h at the fixed ratio sqrt(2), written to 4 decimals (each rounded by at most 5e-5 mm, so a ratio
    # of two such values is within 5e-5 / 0.3536 + 5e-5 / 0.5 < 2.5e-4 of sqrt(2)); the coarsest structure h at
    # most half the plate's 5 mm thickness
    tr4 = [lv["heat_h_mm"] for lv in CASES["TR4"]["setup"]["levels"]]
    assert all(a / b == pytest.approx(math.sqrt(2), rel=2.5e-4) for a, b in zip(tr4, tr4[1:]))
    assert CASES["TR4"]["setup"]["levels"][0]["structure_h_mm"] <= 2.5
    b = CASES["TR3b"]["setup"]
    assert [lv["heat_h_mm"] for lv in b["scheme_S"]] == [1.4, 0.7, 0.35]
    assert {lv["electric_h_mm"] for lv in b["scheme_S"]} == {2}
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


def test_tr6b_contact_term_is_the_contact_rule_on_the_hemisphere_box():
    # the hemisphere of radius 5 mm spans 10 x 5 x 10 mm, so d = 15 mm
    assert CASES["TR6b"]["expect"]["contact_term_mm"] == pytest.approx(max(1e-6 * math.sqrt(10**2 + 5**2 + 10**2), 1e-6),
                                                                      rel=1e-15)


def test_tr6_contact_term_is_the_contact_rule_on_the_cylinder_box():
    d = math.sqrt(3) * 20.0      # radius 10, length 20 mm: a 20 mm cube
    assert CASES["TR6"]["expect"]["contact_term_mm"] == pytest.approx(max(1e-6 * d, 1e-6), rel=1e-15)


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page.name, cid)


def test_tr9_table_gives_an_oscillating_loop_factor():
    """The bar held at both ends: mean rise = sigma V^2 / (12 k); on the table's falling segment the fixed-point
    map's slope is f' = (mean rise per S/m) x (d sigma / dT), about -1.9: diverging at relaxation 1, contracting at
    0.5 ((1 - w) + w f'); the fixed point lies on that segment."""
    c = CASES["TR9"]
    table, d = c["setup"]["electrical_conductivity"], c["expect"]["derivation"]
    per = 0.1 ** 2 / (12 * 10.0)
    slope = (table["values"][2] - table["values"][1]) / (table["kelvin"][2] - table["kelvin"][1])
    assert d["mean_rise_k_per_s_m"] == pytest.approx(per) and d["falling_slope_s_m_per_k"] == pytest.approx(slope)
    f = per * slope
    assert abs(f) > 1 and abs(0.5 + 0.5 * f) < 1
    # fixed point: rise = per * sigma(300 + rise) on the falling segment
    rise = (per * (table["values"][1] - slope * table["kelvin"][1] + slope * 300)) / (1 - per * slope)
    assert table["kelvin"][1] < 300 + rise < table["kelvin"][2] and rise == pytest.approx(d["fixed_point_rise_k"], abs=0.01)
    hi, lo = per * table["values"][0], per * table["values"][2]
    assert [round(hi, 2), round(lo, 2)] == d["two_cycle_rises_k"] and 300 + hi > table["kelvin"][2] and 300 + lo < table["kelvin"][1]


def test_tr2_slab_closed_form():
    """-k T'' = q with T(0) = T(L) = 300 K: T = 300 + q x (L - x) / (2 k), peak q L^2 / (8 k) at the middle."""
    s = CASES["TR2"]["setup"]
    q, k, length = s["heat_source_density_w_m3"], s["material"]["thermal_conductivity"], 0.02
    assert 300 + q * length ** 2 / (8 * k) == pytest.approx(350.0, rel=1e-15)
    assert s["held"] == {"side/left (x = 0)": 300.0, "side/right (x = 20 mm)": 300.0}


def test_tr3a_uniform_density():
    raw = CASES["TR3a"]["expect"]["raw_density"]
    assert raw["sigma_V_over_L_squared_w_m3"] == pytest.approx(1e5 * (0.1 / 0.02) ** 2, rel=1e-15)
    # the density times the bar's volume is the closed-form power
    assert raw["sigma_V_over_L_squared_w_m3"] * 0.02 * 5e-5 == pytest.approx(CASES["TR3a"]["expect"]["closed_form"]["P_w"])
