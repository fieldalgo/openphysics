# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 4 acceptance corpus: its closed-form values, its tolerances and its bookkeeping.

cad_analysis_cases.json was registered before any stage 4 code existed. This module checks that
every expected heat rate and temperature equals its formula evaluated by the independent oracle
(cad_analysis_oracle.py) from the parameters written beside it; that the parameters match the
geometry the case starts from (areas and radii); that every expected measure, including the chord
bounds of curved faces, equals the exact closed form; that the fixtures are well-formed version 5
documents whose used sketches have zero degrees of freedom; that each tolerance taken from the
calibration follows the registered rule; that each case is wired or registered and each stage 3
case it supersedes exists; and that the English and Korean pages list every case and question.
It runs no Studio, worker, mesher or solver: registered cases have not run anywhere, and the
summary says so.
"""
import json
import math
import re
from fractions import Fraction
from pathlib import Path

import pytest

from cad_analysis_oracle import evaluate
from cad_parametric_oracle import PI, Pi, counted_dof, measure

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
CORPUS = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))
STAGE3 = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))
PAGES = [ROOT / "docs/packages/simcase/cad_analysis_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_analysis_acceptance.md"]
CRITERIA = set(range(1, 10))
NEEDS = {"mesh", "curved", "bodies", "interface", "units", "heat", "document", "source", "convection", "flux",
         "convergence", "local_size", "quality", "mesh_key", "reference", "cavity"}
GEOMETRIES, MEASURES, FIXTURES = CORPUS["geometries"], CORPUS["measures"], CORPUS["fixtures"]
CASES = {c["id"]: c for c in CORPUS["cases"]}


def exact(value):
    return None if value is None else Pi.of(value if isinstance(value, str) else int(value))


def expectations(case):
    """(step, item) for every expectation item of every heat step."""
    for step in case.get("steps", []):
        if step.get("op") in ("heat", "heat_document", "recompute_saved_result") and isinstance(step.get("expect"), list):
            for item in step["expect"]:
                yield step, item


def geometry_of(fixture):
    """The measures of the first geometry made from this fixture (this corpus, then stage 3)."""
    for geometries, measures in ((GEOMETRIES, MEASURES), (STAGE3["geometries"], STAGE3["measures"])):
        for name, g in geometries.items():
            if g["fixture"] == fixture:
                return measures[name]
    return None


# ---- values ----------------------------------------------------------------------------------

def test_every_value_is_its_formula():
    count = 0
    for c in CORPUS["cases"]:
        for _, item in expectations(c):
            if "formula" in item:
                assert math.isclose(item["value"], evaluate(item["formula"], item["params"]), rel_tol=1e-14), (c["id"], item)
                count += 1
    assert count >= 30


def test_hand_values():
    """A few values worked by hand, so that a wrong formula cannot agree with itself."""
    by = {(c["id"], i): item["value"] for c in CORPUS["cases"]
          for i, (_, item) in enumerate(x for x in expectations(c) if "formula" in x[1])}
    assert by[("H1", 0)] == pytest.approx(8, rel=1e-15) and by[("H1", 2)] == pytest.approx(5, rel=1e-15)
    assert by[("B1", 0)] == pytest.approx(6.4, rel=1e-15) and by[("B1", 2)] == pytest.approx(304, rel=1e-15)
    assert by[("C1", 0)] == pytest.approx(4, rel=1e-15) and by[("C1", 2)] == pytest.approx(310, rel=1e-15)
    assert by[("C3", 2)] == pytest.approx(325, rel=1e-15)
    assert by[("H2", 0)] == pytest.approx(2 * math.pi / math.log(1.5), rel=1e-15)
    assert by[("H3", 0)] == pytest.approx(0.5 * math.pi, rel=1e-15) and by[("H3", 1)] == pytest.approx(306.25, rel=1e-15)
    assert by[("H4", 0)] == pytest.approx(20 * math.pi, rel=1e-15)
    assert by[("B5", 3)] == pytest.approx(328.125, rel=1e-15)
    assert by[("V3", 0)] == pytest.approx(1 / 3, rel=1e-15)


def test_parameters_match_the_starting_geometry():
    """Each area parameter is a face of the case's geometry, and each radius one of its curved faces."""
    for c in CORPUS["cases"]:
        m = geometry_of(c.get("start"))
        if m is None:
            continue
        areas = {exact(f["area_mm2"]) for f in m["faces"].values()}
        radii = {Fraction(f["radius_mm"]) for f in m["faces"].values() if "radius_mm" in f}
        for _, item in expectations(c):
            p = item.get("params", {})
            if "area" in p:
                assert Pi.of(Fraction(str(p["area"])) * 10 ** 6) in areas, (c["id"], item)
            for key in ("r1", "r2", "r3", "R"):
                if key in p and radii:
                    assert Fraction(str(p[key])) * 1000 in radii, (c["id"], key)
            for face in item.get("faces", []):
                assert face in m["faces"], (c["id"], face)


# ---- measures --------------------------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(GEOMETRIES))
def test_expected_measures_equal_the_closed_form(name):
    oracle, written = measure(GEOMETRIES[name]), MEASURES[name]
    assert exact(written["volume_mm3"]) == oracle["volume"], name
    assert set(written["faces"]) == set(oracle["faces"]), name
    for label, expected in oracle["faces"].items():
        mine = written["faces"][label]
        assert mine["surface"] == expected["surface"], label
        assert exact(mine["area_mm2"]) == expected["area"], label
        assert [exact(v) for v in mine["centroid_mm"]] == expected["centroid"], label
    assert {k: exact(v) for k, v in written.get("bodies", {}).items()} == oracle.get("bodies", {})


@pytest.mark.parametrize("name", sorted(GEOMETRIES))
def test_chord_bounds_follow_the_rule(name):
    """A curved face: A / rho. A planar face with curved edges: their length. A body: its curved area."""
    written = MEASURES[name]
    turn = Fraction(GEOMETRIES[name]["params"].get("angle", 360)) / 360
    curved = Pi()
    for label, f in written["faces"].items():
        if f["surface"] != "plane":
            assert exact(f["chord_area_per_sag_mm"]) == exact(f["area_mm2"]) * Pi.of(Fraction(1, f["radius_mm"])), label
            curved = curved + exact(f["area_mm2"])
        elif "curved_edge_radii_mm" in f:
            length = 2 * sum(Fraction(r) for r in f["curved_edge_radii_mm"]) * turn * PI
            assert exact(f["chord_area_per_sag_mm"]) == length, label
        else:
            assert "chord_area_per_sag_mm" not in f, label
    assert exact(written.get("chord_volume_per_sag_mm2", 0)) == curved, name


@pytest.mark.parametrize("name", sorted(GEOMETRIES))
def test_inscribed_signs_follow_the_shape(name):
    """Signs only where geometry makes them certain (tolerances.inscribed): a cylinder's caps and volume
    shrink, a plate's caps and volume around its holes grow; a ring, a shell or two bodies carry none, and
    a curved face never does."""
    shape, written = GEOMETRIES[name]["shape"], MEASURES[name]
    want = {"cylinder": "le", "plate_with_holes": "ge"}.get(shape)
    assert written.get("inscribed_volume_sign") == want, name
    for label, f in written["faces"].items():
        expected = want if (f["surface"] == "plane" and "curved_edge_radii_mm" in f) else None
        assert f.get("inscribed_area_sign") == expected, (name, label)


def test_every_geometry_is_used():
    used = set()
    for c in CORPUS["cases"]:
        for s in c.get("steps", []):
            used.add(s.get("geometry"))
            if isinstance(s.get("expect"), dict):
                used.add(s["expect"].get("geometry"))
    assert set(GEOMETRIES) <= used, set(GEOMETRIES) - used
    assert set(MEASURES) == set(GEOMETRIES)


def test_fixtures_are_well_formed_version_5_documents():
    for name, doc in FIXTURES.items():
        assert doc["format"] == "openphysics-cad" and doc["version"] in (4, 5), name
        ids = [c["id"] for c in doc["commands"]] + [w["id"] for w in doc["workplanes"]] + [c["id"] for c in doc["conditions"]]
        for c in doc["commands"]:
            if c["op"] == "sketch":
                ids += [e["id"] for key in ("points", "lines", "arcs", "circles", "constraints") for e in c.get(key, [])]
            if "body" in c and c.get("operation", "new") == "new" and c["op"] in ("extrude", "revolve"):
                ids.append(c["body"])
        assert len(ids) == len(set(ids)), (name, sorted(i for i in ids if ids.count(i) > 1))
        suffixes = [int(m.group(1)) for i in ids if (m := re.search(r"(\d+)$", i))]
        assert doc["next_id"] > max(suffixes, default=0), name
        used = {c["sketch"] for c in doc["commands"] if "sketch" in c and c["op"] != "sketch"}
        for sketch in (c for c in doc["commands"] if c["op"] == "sketch" and c["id"] in used):
            assert counted_dof(sketch) == 0, (name, sketch["id"])
    for name in ("plate", "v4_plate_caps", "v5_plate_caps", "plate_hole", "cylinder", "tube", "joined", "hole_pair", "two_boxes"):
        assert FIXTURES[name] == STAGE3["fixtures"][name], name


# ---- tolerances ------------------------------------------------------------------------------

def up_one_figure(x):
    """Round up to one significant figure, as the corpus's tolerance rule says."""
    e = math.floor(math.log10(x))
    return math.ceil(round(x / 10 ** e, 9)) * 10 ** e


#: (case, how to find the tolerance, the calibration entry and level, the multiplier to the tolerance's unit)
CALIBRATED = [
    ("H2", ("outward_rate_w", "rel"), "ring_rate_rel", "1", 1),
    ("H2", ("nodal_max_error_k", "abs_k"), "ring_nodal_max_k", "1", 1),
    ("H3", ("generated_w", "abs_or_rel"), "disc_generated_rel", "0.5", 1),
    ("H3", ("max_temperature_k", "abs_k"), "disc_max_temperature_rel", "1", 6.25),  # 0.5 is not monotone: the coarser level
    ("H4", ("outward_rate_w", "rel"), "shell_rate_rel", "1", 1),
    ("B2", ("outward_rate_w", "rel"), "concentric_rate_rel", "1", 1),
    ("B2", ("temperature_k_on_contact", "abs_k"), "concentric_interface_max_k", "1", 1),
    ("B5", ("temperature_k_on_contact", "abs_k"), "source_top_interface_max_k", "1", 1),
    ("B5", ("max_temperature_k", "abs_k"), "source_top_max_k_error", "1", 1),
    ("C5", ("outward_rate_w", "rel"), "ring_convection_rate_rel", "1", 1),
]


@pytest.mark.parametrize("cid,where,key,level,scale", CALIBRATED)
def test_curved_tolerances_follow_the_calibration_rule(cid, where, key, level, scale):
    quantity, kind = where
    item = next(i for _, i in expectations(CASES[cid]) if i["quantity"] == quantity)
    tol = item["tol"].get("rel", item["tol"].get("abs_k"))
    assert tol == pytest.approx(up_one_figure(3 * abs(CORPUS["calibration"][key][level]) * scale), rel=1e-12), (cid, quantity)


def test_convergence_bounds_follow_the_calibration_rule():
    cal = CORPUS["calibration"]
    n1 = {e["error"]: e for s in CASES["N1"]["steps"] if s["op"] == "converge" for e in s["errors"]}
    n2 = {e["error"]: e for s in CASES["N2"]["steps"] if s["op"] == "converge" for e in s["errors"]}
    assert n1["rms_over_scale"]["finest_max"] == pytest.approx(up_one_figure(3 * cal["ring_rms_over_dT"]["0.5"]))
    assert n1["rate_rel"]["finest_max"] == pytest.approx(up_one_figure(3 * cal["ring_rate_rel"]["0.5"]))
    assert n2["rms_over_scale"]["finest_max"] == pytest.approx(up_one_figure(3 * cal["disc_rms_over_dTc"]["0.25"]))
    assert n2["generated_rel"]["finest_max"] == pytest.approx(up_one_figure(3 * abs(cal["disc_generated_rel"]["0.25"])))
    # the required order sits below what the independent runs show on the same finest pair; N1's pair
    # is h = 0.5 and 0.25 mm since its result (decided after it), its finest bounds still those of h = 0.5
    assert [s["h_mm"] for s in CASES["N1"]["steps"] if s["op"] == "converge"] == [[2, 1, 0.5, 0.25]]
    ring = [cal["ring_rms_over_dT"][h] for h in ("0.5", "0.25")]
    disc = [cal["disc_rms_over_dTc"][h] for h in ("0.5", "0.25")]
    gen = [abs(cal["disc_generated_rel"][h]) for h in ("0.5", "0.25")]
    for pair, bound in ((ring, n1["rms_over_scale"]), (disc, n2["rms_over_scale"]), (gen, n2["generated_rel"])):
        assert math.log(pair[0] / pair[1]) / math.log(2) > bound["order_min_finest_pair"] == 1.5
    for s in (n1, n2):
        assert all(e["decreasing"] for e in s.values())


def test_the_balance_floor_binds_only_without_heat_flow():
    """The absolute floor of the heat balance is below the relative bound of every expected nonzero rate, so it
    changes nothing in a run with heat flow; every balance item and N3 carry the same pair."""
    tol = CORPUS["tolerances"]
    rates = [abs(item["value"] * item.get("factor", 1)) for c in CORPUS["cases"] for _, item in expectations(c)
             if item.get("formula") and item["quantity"] in ("outward_rate_w", "generated_w", "interface_rate_w")]
    smallest = min(r for r in rates if r > 0)
    assert smallest == pytest.approx(1 / 3, rel=1e-12)  # V3
    assert tol["balance_abs_floor_w"] < tol["balance_rel"] * smallest
    assert CASES["N3"]["expect"] == {"rel": tol["balance_rel"], "abs_floor_w": tol["balance_abs_floor_w"]}
    for c in CORPUS["cases"]:
        for _, item in expectations(c):
            if item["quantity"] == "balance":
                assert item["tol"] == CASES["N3"]["expect"], c["id"]


def test_linear_cases_use_the_linear_tolerances():
    tol = CORPUS["tolerances"]
    for cid in ("A7", "H1", "B1", "C1", "C2", "C3", "C6", "K2", "V3"):
        for _, item in expectations(CASES[cid]):
            if item.get("formula") and item["quantity"] == "outward_rate_w":
                assert item["tol"] == {"rel": tol["linear_rate_rel"]}, (cid, item)
            if item.get("formula") and item["quantity"] in ("temperature_k_on_faces", "temperature_k_on_contact"):
                assert item["tol"] == {"abs_k": tol["linear_temperature_abs_k"]}, (cid, item)
        for _, item in expectations(CASES[cid]):
            if item["quantity"] == "balance":
                assert item["tol"] == {"rel": tol["balance_rel"], "abs_floor_w": tol["balance_abs_floor_w"]}


# ---- bookkeeping -----------------------------------------------------------------------------

def test_case_bookkeeping():
    assert len(CASES) == len(CORPUS["cases"])
    covered = set()
    stage3 = {c["id"]: c for c in STAGE3["cases"]}
    for c in CORPUS["cases"]:
        assert c["status"] in {"wired", "registered"}, c["id"]
        assert c["criteria"] and set(c["criteria"]) <= CRITERIA, c["id"]
        assert c.get("expect_text") and c["steps"], c["id"]
        assert c["needs"] and set(c["needs"]) <= NEEDS, c["id"]
        assert set(c.get("contract_question", [])) <= set(CORPUS["questions"]), c["id"]
        for sid in c.get("covers_stage3", []):
            assert sid in stage3, (c["id"], sid)
        if "start" in c:
            assert c["start"] in FIXTURES, c["id"]
            m = geometry_of(c["start"]) or {"faces": {}}
            for step in c["steps"]:
                if step.get("op") == "start":
                    m = geometry_of(step["fixture"])
                for face in step.get("faces", []) if m["faces"] else []:
                    assert face in m["faces"], (c["id"], face)
        if c["status"] == "wired":
            assert "runner" in c, c["id"]
        covered |= set(c["criteria"])
    assert covered == CRITERIA
    for sid, entry in CORPUS["superseded_stage3"].items():
        assert stage3[sid]["status"] == "wired", sid
        assert entry["now"] and set(entry["now"]) <= set(CASES), sid
        assert all(sid in CASES[n].get("covers_stage3", []) for n in entry["now"]), sid
    for q, entry in CORPUS["questions"].items():
        assert entry["asked"] and entry["answer"], q
    asked = {q for c in CORPUS["cases"] for q in c.get("contract_question", [])}
    assert asked == set(CORPUS["questions"]), set(CORPUS["questions"]) - asked


def test_the_reference_case_names_its_record():
    step = next(s for s in CASES["X1"]["steps"] if s["op"] == "heat")
    ref = next(i for i in step["expect"] if i["quantity"] == "reference")
    assert ref["record"].startswith("tests/simcase/reference_values/skfem/")
    assert ref["names"] == ["Q_wall", "Q_left", "Q_end", "T_mean_right"]
    assert (ROOT / ref["record"]).is_file()  # its contents are checked by test_reference_cad_analysis.py

def test_the_pages_list_every_case_and_question():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for c in CORPUS["cases"]:
            assert f"| {c['id']} |" in text, (page.name, c["id"])
        for q in CORPUS["questions"]:
            assert f"**{q}**" in text, (page.name, q)
        assert "cad_analysis_cases.json" in text


def test_registered_cases_are_reported_as_not_run(capsys):
    registered = [c["id"] for c in CORPUS["cases"] if c["status"] == "registered"]
    wired = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"]
    with capsys.disabled():
        print(f"\nCAD stage 4 corpus: {len(wired)} wired, {len(registered)} registered and not run by anything")
    assert len(wired) + len(registered) == len(CORPUS["cases"])


def test_the_convergence_study_shrinks_its_curve_tolerance_with_h():
    """N1 (stage 5c): each level's curve tolerance is h^2 / (16 rho_min), rho_min = 10 mm the inner wall,
    half the deviation the size alone allows, so the geometric error falls as h^2 and a default that does
    not shrink with h cannot spoil the study."""
    (step,) = [s for s in CASES["N1"]["steps"] if s["op"] == "converge"]
    assert step["curve_tolerance_mm"] == pytest.approx([h * h / (16 * 10) for h in step["h_mm"]], rel=1e-15)
    for h, tol in zip(step["h_mm"], step["curve_tolerance_mm"]):
        assert tol < h * h / (8 * 15)  # binds on the outer wall (rho 15) as on the inner
