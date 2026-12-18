# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bookkeeping of the CAD stage 5 (5a) acceptance corpus, tests/simcase/cad_part_cases.json.

It checks the corpus itself, never the product: every measure expression against the closed forms of
cad_part_oracle.py, every heat value against its formula, the STEP files against their recorded SHA-256
and the hand-made ones against their generator, the identifiers and edge entries of the fixtures
against the contract's rules, the cost bounds against the independent counts, the questions the cases
cite, and that the acceptance pages list every case and question. It runs no Studio, worker, mesher or
solver code, and prints how many cases are wired.
"""
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from cad_part_oracle import chord, cone_bounds, evaluate, expr, measure

ROOT = Path(__file__).resolve().parents[2]
CORPUS = json.loads((ROOT / "tests/simcase/cad_part_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PAGES = [ROOT / "docs/packages/simcase/cad_part_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_part_acceptance.md"]
NEEDS = {"step", "export", "import", "curved", "bodies", "cavity", "units", "assembly", "fillet", "chamfer", "mesh",
         "heat", "conditions", "refusal", "offset", "delete", "inclined", "convergence", "cost", "upgrade", "save",
         "regression", "shell", "pattern", "draft", "hole", "sweep", "loft"}


STAGE4 = json.loads((ROOT / "tests/simcase/cad_analysis_cases.json").read_text(encoding="utf-8"))


def geometry_exists(name):
    """A measures entry of this corpus, or of the stage 4 corpus when prefixed stage4:."""
    if name.startswith("stage4:"):
        return name[7:] in STAGE4["measures"] and STAGE4["fixtures"][name[7:]] == CORPUS["fixtures"][name[7:]]
    return name in CORPUS["measures"]


def test_summary():
    wired = sum(c["status"] == "wired" for c in CASES.values())
    print(f"CAD stage 5 corpus: {wired} wired, {len(CASES) - wired} registered and not run by anything")
    assert len(CASES) == len(CORPUS["cases"])


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case_shape(cid):
    c = CASES[cid]
    assert c["status"] in ("registered", "wired")
    if c["status"] == "wired":
        assert re.fullmatch(r"pytest:tests/simcase/\w+\.py::test_\w+\[" + cid + r"\]", c["runner"]), c.get("runner")
    else:
        assert "runner" not in c
    assert c["start"] in CORPUS["fixtures"], c["start"]
    assert set(c["needs"]) <= NEEDS, set(c["needs"]) - NEEDS
    assert set(map(str, c["criteria"])) <= set(CORPUS["criteria"])
    assert set(c.get("contract_question", [])) <= set(CORPUS["questions"])
    for step in c["steps"]:
        assert step["op"] in {"check", "mesh", "heat", "set_material", "set_condition", "converge", "step_list",
                              "import_listed", "check_reference", "round_trip", "edit", "add_file", "read_document",
                              "upgrade", "save_load", "mesh_count", "runner", "check_replay", "check_solid", "export",
                              "replay_plc"}, step["op"]
        expect = step.get("expect") if isinstance(step.get("expect"), dict) else {}
        for geometry in (step.get("geometry"), expect.get("geometry"), expect.get("same_as")):
            if geometry:
                assert geometry_exists(geometry), geometry


# ---- measures --------------------------------------------------------------------------------

@pytest.mark.parametrize("name", sorted(CORPUS["geometries"]))
def test_measures_equal_the_closed_form(name):
    oracle, written = measure(CORPUS["geometries"][name]), CORPUS["measures"][name]
    assert expr(written["volume_mm3"]) == pytest.approx(oracle["volume"], rel=1e-12)
    assert [expr(x) for x in written["bbox_mm"]] == pytest.approx(oracle["bbox"], abs=1e-12)
    assert ("body_volumes_mm3" in written) == ("bodies" in oracle)
    for body, volume in written.get("body_volumes_mm3", {}).items():
        assert expr(volume) == pytest.approx(oracle["bodies"][body], rel=1e-12), body
    if "bodies" in oracle:
        assert set(written["body_volumes_mm3"]) == set(oracle["bodies"])
    assert ("unreferenced_area_mm2" in written) == ("unreferenced" in oracle)
    if "unreferenced" in oracle:
        assert expr(written["unreferenced_area_mm2"]) == pytest.approx(oracle["unreferenced"], rel=1e-12)
    assert set(written.get("groups", {})) == set(oracle.get("groups", {}))
    for group, areas in written.get("groups", {}).items():
        assert [expr(a) for a in areas] == pytest.approx(oracle["groups"][group], rel=1e-12), group
    if "faces" in written:
        assert set(written["faces"]) == set(oracle["faces"])
        for face, area in written["faces"].items():
            assert expr(area) == pytest.approx(oracle["faces"][face], rel=1e-12), face


@pytest.mark.parametrize("name", sorted(CORPUS["geometries"]))
def test_chord_factors_equal_the_closed_form(name):
    """tolerances.chord: each face's factor (area over the smallest radius of curvature for a curved face,
    curved edge length for a planar face) as the oracle derives it; and every geometry a mesh step checks
    that has a factor carries them all, so no face of a curved model goes unchecked."""
    oracle, written = chord(CORPUS["geometries"][name]), CORPUS["measures"][name]
    factors = dict(written.get("chord_area_per_sag_mm", {}))
    if "chord_unreferenced_per_sag_mm" in written:
        factors["unreferenced"] = written["chord_unreferenced_per_sag_mm"]
    meshed = {s["expect"].get("geometry") for c in CORPUS["cases"] for s in c["steps"] if s["op"] == "mesh"}
    if name in meshed or factors:
        assert set(factors) == set(oracle), set(factors) ^ set(oracle)
    for face, factor in factors.items():
        assert expr(factor) == pytest.approx(oracle[face], rel=1e-12), face


def test_the_hole_fillet_follows_pappus_by_quadrature():
    """F4's removed volume and round area, by direct integration over the round's quarter section."""
    R, r, n = 4.0, 1.0, 20000
    volume = area = 0.0
    for i in range(n):  # the section: 0 <= u, v <= r outside the quarter disc centred at (r, r)
        theta = (i + 0.5) / n * math.pi / 2
        rho = R + r - r * math.cos(theta)
        area += 2 * math.pi * rho * r * (math.pi / 2 / n)
    for i in range(n):
        u = (i + 0.5) / n * r  # distance from the wall
        depth = r - math.sqrt(r * r - (r - u) ** 2)  # the spandrel's height above the arc at u
        volume += 2 * math.pi * (R + u) * depth * (r / n)
    assert volume == pytest.approx(expr("(29/3)*pi - (5/2)*pi**2"), rel=1e-6)
    assert area == pytest.approx(expr("5*pi**2 - 2*pi"), rel=1e-6)


def items(case):
    for step in case["steps"]:
        expect = step.get("expect")
        if isinstance(expect, list):
            yield from expect


def test_heat_values_follow_their_formulas():
    seen = 0
    for c in CASES.values():
        for item in items(c):
            if "formula" in item:
                assert evaluate(item["formula"], item["params"]) == pytest.approx(item["value"], rel=1e-12), c["id"]
                seen += 1
    assert seen >= 7


def test_heat_values_by_hand():
    assert evaluate("slab_rate", {"k": 10, "area": 2e-4, "dT": 20, "L": 0.005}) == pytest.approx(8.0)
    assert evaluate("slab_rate", {"k": 10, "area": 1.92e-4, "dT": 20, "L": 0.005}) == pytest.approx(7.68)
    assert evaluate("convection_slab_rate", {"T1": 320, "T_amb": 300, "L": 0.005, "k": 10, "area": 2e-4, "h": 500}) == pytest.approx(1.6)


# ---- files -----------------------------------------------------------------------------------

def file_entries():
    for name, doc in CORPUS["fixtures"].items():
        for f in doc.get("files", []):
            yield name, f


@pytest.mark.parametrize("name,entry", list(file_entries()), ids=lambda v: v if isinstance(v, str) else v["path"])
def test_fixture_files_match_their_hash(name, entry):
    data = (ROOT / entry["path"]).read_bytes()
    assert hashlib.sha256(data).hexdigest() == entry["sha256"] and len(data) == entry["bytes"], name
    assert re.fullmatch(r"file\d+", entry["id"]) and 1 <= len(entry["name"]) <= 255


def test_the_tilted_box_has_irrational_corners():
    """P1 must reach section 8's sampled path. Its workplane's normal is (0, -1/2, sqrt(3)/2), so the box's
    corners y c - z s and y s + z c are not integers. (The 3-4-5 normal registered first gave integer
    corners, whose faces the worker keeps as one facet each, so P1 would not have seen the new path.)"""
    n = CORPUS["fixtures"]["tilted_box"]["workplanes"][0]["normal"]
    s, c = -n[1], n[2]
    assert abs(s * s + c * c - 1) < 1e-15 and abs(c - math.sqrt(3) / 2) < 1e-16
    corners = [y * c - z * s for y in (0, 10) for z in (0, 5)] + [y * s + z * c for y in (0, 10) for z in (0, 5)]
    assert any(v != round(v) for v in corners)


def test_the_rounded_box_is_the_minkowski_sum():
    """F12 by the steiner formula of a box grown by r: V = V_core + A_core r + (pi/4) L_core r^2 + 4/3 pi r^3,
    L_core the core's total edge length, and the faces' areas adding up to its area."""
    a, b, c, r = 18, 8, 3, 1
    m = measure(CORPUS["geometries"]["plate_rounded"])
    assert m["volume"] == pytest.approx(a * b * c + 2 * (a * b + b * c + a * c) * r + math.pi / 4 * 4 * (a + b + c) * r * r
                                        + 4 / 3 * math.pi * r ** 3, rel=1e-14)
    area = sum(m["faces"].values()) + m["unreferenced"]
    assert area == pytest.approx(2 * (a * b + b * c + a * c) + 2 * math.pi * r * (a + b + c) + 4 * math.pi * r * r, rel=1e-14)


def test_the_grooved_file_writes_its_wall_as_one_face_in_two_bands():
    """W1-W4: the wall is one ADVANCED_FACE on the cylinder r = 5 with four circle bounds at z = 0, 4, 6, 10,
    and the solid's other faces are the two discs, the groove's floor and ceiling and its core."""
    text = (ROOT / "tests/simcase/data/cad_step/grooved_two_bands.step").read_text(encoding="utf-8")
    wall = re.search(r"#102=ADVANCED_FACE\('wall',\(([^)]*)\),(#\d+),\.T\.\)", text)
    assert wall and len(wall.group(1).split(",")) == 4
    assert re.search(re.escape(wall.group(2)) + r"=CYLINDRICAL_SURFACE\('',#\d+,5\.0\)", text)
    assert text.count("=ADVANCED_FACE(") == 6 and "#140=MANIFOLD_SOLID_BREP(" in text


def test_the_refusal_files_are_what_their_cases_say():
    data = ROOT / "tests/simcase/data/cad_step"
    with pytest.raises(UnicodeDecodeError):
        (data / "latin1.step").read_bytes().decode("utf-8")
    box = (data / "box_mm.step").read_text(encoding="utf-8")
    assert re.search(r"#66=ADVANCED_FACE\(", box) and re.search(r"#168=MANIFOLD_SOLID_BREP\(", box)  # J6, U6
    missing = (data / "box_missing_face.step").read_text(encoding="utf-8")
    assert missing.count("=ADVANCED_FACE(") == 5 and "CLOSED_SHELL" in missing  # J7
    assert "MANIFOLD_SOLID_BREP" not in (data / "no_solid.step").read_text(encoding="utf-8")  # J5
    assert (data / "box_mm.step").stat().st_size < 10485761 - 7634  # J2 pads it to the limit and past it
    text = (data / "control_char.step").read_bytes().decode("utf-8")
    assert "\x01" in text  # J8
    off = (data / "box_vertex_off.step").read_text(encoding="utf-8")
    assert "(20.0005,10.0,5.0)" in off and "MANIFOLD_SOLID_BREP('box'" in off  # U7


REPRESENTATION_ITEMS = ("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP", "SHELL_BASED_SURFACE_MODEL")


def test_listed_and_imported_items_are_representation_items_of_their_files():
    """Every item a case lists or imports is the entity number of a solid's representation item in that file
    (section 4), so a case cannot name a face or a number the file does not hold."""
    seen = 0
    for c in CASES.values():
        doc = CORPUS["fixtures"][c["start"]]
        if not doc.get("files"):
            continue
        text = (ROOT / doc["files"][0]["path"]).read_bytes().decode("utf-8", "replace")
        kinds = {int(n): k for n, k in re.findall(r"#(\d+)\s*=\s*([A-Z_]+)\(", text)}
        items = [cmd["item"] for cmd in doc["commands"] if cmd["op"] == "import"]
        for step in c["steps"]:
            expect = step["expect"] if isinstance(step.get("expect"), dict) else {}
            items += expect.get("items", [])
            command = step.get("add_command") or {}
            if command.get("op") == "import" and expect.get("params", {}).get("reason") != "item":
                items.append(command["item"])
        for item in items:
            assert kinds.get(item) in REPRESENTATION_ITEMS, (c["id"], item, kinds.get(item))
            seen += 1
    assert seen >= 15


def test_nist_files_are_recorded_with_their_terms():
    nist = CORPUS["data"]["nist"]
    assert "without any restrictions" in nist["terms"]
    for path in nist["files"]:
        assert (ROOT / path).read_bytes().startswith(b"ISO-10303-21;")


# ---- identifiers and edges --------------------------------------------------------------------

def ids(doc):
    out = [f["id"] for f in doc.get("files", [])] + [w["id"] for w in doc.get("workplanes", [])]
    for c in doc["commands"]:
        out.append(c["id"])
        if c.get("body") and c["op"] in ("extrude", "revolve", "import") and c.get("operation", "new") == "new":
            out.append(c["body"])
        out += [e["id"] for e in c.get("edges", [])]
    return out


@pytest.mark.parametrize("name", sorted(n for n, d in CORPUS["fixtures"].items() if d["version"] == 7))
def test_fixture_identifiers_come_from_next_id(name):
    doc = CORPUS["fixtures"][name]
    assert list(doc)[:6] == ["format", "version", "name", "unit", "next_id", "files"]
    numbers = [int(re.search(r"\d+$", i).group()) for i in ids(doc)]
    assert len(set(ids(doc))) == len(ids(doc))
    assert all(n < doc["next_id"] for n in numbers), (name, numbers, doc["next_id"])


def feature_order(doc):
    return {c["id"]: i for i, c in enumerate(doc["commands"])}


def edge_key(doc, ref):
    """Section 6: document order of the faces' features, ties by string order (so face/120 before face/98)."""
    feature = ref.split("/")[1]
    return (feature_order(doc).get(feature, -1), ref)


def all_edges():
    for name, doc in CORPUS["fixtures"].items():
        for c in doc["commands"]:
            for e in c.get("edges", []):
                yield name, doc, e
    for c in CASES.values():
        doc = CORPUS["fixtures"][c["start"]]
        for step in c["steps"]:
            expect = step["expect"] if isinstance(step.get("expect"), dict) else {}
            if expect.get("code") == "CAD_SCHEMA" or expect.get("entry_kept_as_written"):
                continue  # F11: a pair named twice, and a reader's acceptance of the other order
            for e in (step.get("add_command") or {}).get("edges", []):
                if "faces" in e:
                    yield c["id"], doc, e


def test_edge_entries_name_two_faces_in_document_order():
    count = 0
    for where, doc, e in all_edges():
        a, b = e["faces"]
        assert a != b, where
        assert edge_key(doc, a) < edge_key(doc, b), (where, e)
        count += 1
    assert count >= 12


# ---- cost, questions, pages -------------------------------------------------------------------

def test_the_cost_bounds_are_the_ratio_times_the_independent_counts():
    step = CASES["K1"]["steps"][0]["expect"]
    assert step["ratio_max"] == CORPUS["tolerances"]["cost"]["ratio_max"] == 1.5
    assert step["tetrahedra_max"] == [math.floor(1.5 * n) for n in step["independent"]] == [6765, 46875]


def test_every_question_is_cited_or_open():
    cited = {q for c in CASES.values() for q in c.get("contract_question", [])}
    assert "Q0" in cited and cited <= set(CORPUS["questions"])


def test_the_pages_list_every_case_and_question():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for cid in CASES:
            assert f"| {cid} |" in text, (page.name, cid)
        for q in CORPUS["questions"]:
            assert f"**{q}**" in text, (page.name, q)


# ---- stage 5c: the cone bounds' derivation (cad_part_oracle.cone_bounds) ---------------------------------

def test_the_cone_bounds_reduce_to_the_chord_rule_on_a_cylinder():
    """A cylinder is a cone of half angle 0: no boundary term, and the interior factor is the version 6
    chord rule's A / rho."""
    b = cone_bounds(5, 5, 10, 1)
    assert b["boundary_mm2"] == 0 and b["rho_min"] == 5
    assert b["interior"] == pytest.approx(2 * math.pi * 5 * 10 / 5, rel=1e-15)
    assert b["deviation_cap_mm"] == pytest.approx(1 / 40, rel=1e-15)


@pytest.mark.parametrize("l_over_rho", [0.05, 0.3, 1.0, 2.0])
def test_the_sagitta_of_an_arc_is_within_l2_over_8_rho(l_over_rho):
    """(a): an arc of length l on a circle of radius rho lies within rho (1 - cos(l / (2 rho))) of its
    chord, at most l^2 / (8 rho) for every l (1 - cos x <= x^2 / 2)."""
    rho = 3.0
    l = l_over_rho * rho
    assert rho * (1 - math.cos(l / (2 * rho))) <= l * l / (8 * rho) * (1 + 1e-15)


@pytest.mark.parametrize("k, l", [(0.5, 0.3), (1.0, 1.0), (0.2, 2.0)])
def test_the_interior_slope_is_bounded_by_the_deviation(k, l):
    """(b), interior: k x^2 / 2 less its interpolant on [0, l] has max e = k l^2 / 8 and max |e'|^2 =
    (k l / 2)^2 = 2 k max e, with no side length or angle in the bound."""
    x = [i * l / 1000 for i in range(1001)]
    e = [k * t * (l - t) / 2 for t in x]
    slope = [abs(k * (l - 2 * t) / 2) for t in x]
    assert max(slope) ** 2 == pytest.approx(2 * k * max(e), rel=1e-12)


@pytest.mark.parametrize("l_over_r", [0.01, 0.05, 0.2])
def test_a_circular_segment_is_two_thirds_chord_times_sagitta_to_first_order(l_over_r):
    """(b), boundary: the area between an arc of length l and its chord, r^2 (theta - sin theta) / 2 with
    theta = l / r, is (2/3) l s (s = l^2 / (8 r)) to first order in l / r."""
    r = 2.0
    l = l_over_r * r
    theta = l / r
    exact = r * r * (theta - math.sin(theta)) / 2
    first = 2 / 3 * l * (l * l / (8 * r))
    assert exact == pytest.approx(first, rel=0.5 * l_over_r ** 2 + 1e-12)


def test_where_the_size_sets_the_chords_each_rim_adds_the_same():
    """(b), boundary: (pi/6) h^2 sin(alpha) per rim, whatever its radius, when the chords are h (h^2 below
    8 rho_c tol on both rims: here the default tolerance, 0.1 mm)."""
    b = cone_bounds(2, 5, 2, 1)
    assert b["boundary_mm2"] == pytest.approx(2 * math.pi / 6 * math.sin(math.atan2(3, 2)), rel=1e-14)


def test_no_tolerance_means_the_workers_default():
    """Version 9 section 7: without a curve tolerance the worker samples to 0.1 mm, so the cap is
    min(h^2 / (8 rho_min), 0.1) and the rims' chords min(h^2, 8 rho_c 0.1)."""
    assert cone_bounds(1, 4, 2, 2) == cone_bounds(1, 4, 2, 2, tol=0.1)
    assert cone_bounds(1, 4, 2, 2)["deviation_cap_mm"] == 0.1
    assert cone_bounds(2, 5, 2, 1)["deviation_cap_mm"] == pytest.approx(1 / (8 * math.sqrt(13)), rel=1e-14)


def test_with_a_tolerance_each_rim_follows_its_own_spacing():
    """A frustum 0.5 to 5 at tolerance 0.01: the wide rim's chord is set by its own radius of curvature,
    ten times the narrow rim's c^2, not by rho_min."""
    alpha = math.atan2(4.5, 5)
    b = cone_bounds(0.5, 5, 5, 2, tol=0.01)
    narrow, wide = 8 * 0.5 / math.cos(alpha) * 0.01, 8 * 5 / math.cos(alpha) * 0.01
    assert wide == pytest.approx(10 * narrow, rel=1e-14) and wide < 4
    assert b["boundary_mm2"] == pytest.approx(math.pi / 6 * math.sin(alpha) * (narrow + wide), rel=1e-14)


def test_the_cone_bounds_refuse_a_face_that_reaches_the_apex():
    """rho_min = 0 at an apex: such a face is sampled by the version 6 rules, outside these bounds."""
    with pytest.raises(ValueError):
        cone_bounds(0, 5, 5, 1)


def test_the_deviation_cap_is_the_smaller_of_the_sagitta_and_the_tolerance():
    b = cone_bounds(2, 5, 2, 2, tol=0.01)
    assert b["deviation_cap_mm"] == 0.01
    assert b["area_cap_mm2"] == pytest.approx(0.01 * b["interior"] + b["boundary_mm2"], rel=1e-15)
    assert cone_bounds(5, 5, 10, 0.1, tol=0.01)["deviation_cap_mm"] == pytest.approx(0.01 / 40, rel=1e-15)  # h^2 / (8 rho) < tol


def test_the_bounds_apply_only_where_the_cap_is_within_rho_min_over_8():
    """First order, with d = min(h^2 / (8 rho_min), tol): the stage 5b necks at h = 2 mm are in range at
    the default 0.1 mm (T5's rho_min 1.25: 0.1 <= 0.156); a neck of rho_min 0.3 is not, and is at 0.01."""
    for r_small, r_large, height in ((2, 5, 2), (1, 4, 2), (1, 4, 4)):
        assert cone_bounds(r_small, r_large, height, 2)["first_order"]
    assert not cone_bounds(0.3, 0.5, 5, 2)["first_order"]
    assert cone_bounds(0.3, 0.5, 5, 2, tol=0.01)["first_order"]
    assert not cone_bounds(1, 4, 2, 2, tol=0.5)["first_order"]


def test_the_derived_rim_term_applies_to_the_open_neck_cases_only():
    """The user's approval of 2026-12-11: the rim term of tolerances.chord_cone joins the area bound of
    T3, T4 and T5's cone faces only. Each entry is that face's frustum (r_small, r_large, height) as the
    oracle builds it, and its written chord factor is the derivation's interior term A / rho_min."""
    carrying = {name for name, m in CORPUS["measures"].items() if "chord_cone_rims" in m}
    assert carrying == {"b8_hourglass_steep", "b8_hourglass_neck4", "b8_hourglass_narrow"}
    used = {c["id"] for c in CORPUS["cases"] for s in c["steps"]
            if s["op"] == "mesh" and s["expect"].get("geometry") in carrying}
    # MQ4 (stage 5d) repeats T4's step at h 2, tolerance 0.01 with its own K2 margin: T4's bounds, no others
    assert used == {"T3", "T4", "T5", "MQ4"}
    (mq4,) = [s for c in CORPUS["cases"] if c["id"] == "MQ4" for s in c["steps"] if s["op"] == "mesh"]
    (t4,) = [s for c in CORPUS["cases"] if c["id"] == "T4" for s in c["steps"]
             if s["op"] == "mesh" and s["h_mm"] == 2 and s.get("curve_tolerance_mm") == 0.01]
    extra = ("min_ratio_min", "plc_sampling", "sampled_min_angle_min_deg", "sampled_deviation_max_mm")
    assert {k: v for k, v in mq4["expect"].items() if k not in extra} == {
        k: v for k, v in t4["expect"].items() if k not in extra}
    assert mq4["expect"]["sampled_deviation_max_mm"] <= t4["expect"]["sampled_deviation_max_mm"]
    for name in carrying:
        p, m = CORPUS["geometries"][name]["params"], CORPUS["measures"][name]
        pre = p["prefix"]
        assert m["chord_cone_rims"] == {f"{pre}/side/lower": [p["r_neck"], p["r_bottom"], p["h_lower"]],
                                        f"{pre}/side/upper": [p["r_neck"], p["r_top"], p["h_upper"]]}
        for face, (r_small, r_large, height) in m["chord_cone_rims"].items():
            b = cone_bounds(r_small, r_large, height, 1)
            assert expr(m["chord_area_per_sag_mm"][face]) == pytest.approx(b["interior"], rel=1e-12), face
            assert expr(m["faces"][face]) == pytest.approx(b["area"], rel=1e-12), face


def test_the_cap_boundary_sag_applies_to_the_open_neck_caps_only():
    """The user's decision of 2026-12-13 (option A2): the area bound of T3, T4 and T5's two caps takes the
    larger of the body's s and its largest boundary_sag_mm; no other geometry or face carries it, and the
    caps keep their written chord factors."""
    carrying = {name for name, m in CORPUS["measures"].items() if "chord_cap_boundary_sag" in m}
    assert carrying == {"b8_hourglass_steep", "b8_hourglass_neck4", "b8_hourglass_narrow"}
    for name in carrying:
        pre, m = CORPUS["geometries"][name]["params"]["prefix"], CORPUS["measures"][name]
        assert m["chord_cap_boundary_sag"] == [f"{pre}/side/bottom", f"{pre}/side/top"]
        assert all(face in m["chord_area_per_sag_mm"] for face in m["chord_cap_boundary_sag"])


def test_area_unbounded_and_volume_only_meshes_say_why():
    """Stage 5c: a mesh step may leave a curved face's area unchecked only for a free-form face (no derived
    bound; stage 5d: or a torus groove, whose rims are not geodesics), naming a measured face that has no
    chord factor, and only where the case says so; volume_only
    only where the measures fix no faces, saying so."""
    for c in CORPUS["cases"]:
        for s in c["steps"]:
            if s["op"] != "mesh":
                continue
            e = s["expect"]
            m = CORPUS["measures"].get(e.get("geometry"), {})
            for face in e.get("area_unbounded", []):
                assert face in m["faces"] and face not in m.get("chord_area_per_sag_mm", {}), (c["id"], face)
                shape = CORPUS["geometries"][e["geometry"]]["shape"]
                assert shape in ("loft_ruled", "loft_skin_circles", "loft_skin_squares", "revolve_groove"), c["id"]
                why = ("No area bound on the torus groove" if shape == "revolve_groove"
                       else "No area bound on the free-form wall")
                assert why in c["expect_text"], c["id"]
            if e.get("volume_only"):
                assert "faces" not in m and "groups" not in m, c["id"]
                assert "face areas are not checked" in c["expect_text"].lower(), c["id"]


# ---- stage 5d: MF4's derived volume bound ------------------------------------------------------------

def test_a_flat_triangles_mean_gap_is_three_quarters_of_its_centroid_gap():
    """The basis of volume_sag_factor: under a quadratic surface z = x^T H x / 2 (any H, definite or not)
    the gap of a triangle whose corners lie on it, integrated by quadrature, is 3/4 of its value at the
    centroid times the triangle's area."""
    rng = np.random.default_rng(5)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    for _ in range(20):
        v = rng.normal(size=(3, 2))
        H = rng.normal(size=(2, 2))
        H = H + H.T
        q = lambda x: 0.5 * np.einsum("...i,ij,...j->...", x, H, x)
        e1, e2 = v[1] - v[0], v[2] - v[0]
        area = 0.5 * abs(e1[0] * e2[1] - e1[1] * e2[0])
        total = 0.0
        for a, wa in zip((nodes + 1) / 2, weights / 2):  # Duffy map of the unit triangle
            for b, wb in zip((nodes + 1) / 2, weights / 2):
                lam = np.array([1 - a, a * (1 - b), a * b])
                x = lam @ v
                total += wa * wb * a * 2 * area * (q(x) - lam @ q(v))
        centroid = q(v.mean(axis=0)) - q(v).mean()
        assert total == pytest.approx(0.75 * centroid * area, rel=1e-9, abs=1e-12)


def test_the_derived_volume_bound_is_mf4s_only_and_its_rho_is_the_tube():
    """volume_sag_factor 3/4 on MF4's step, whose rho_min is the profile circle's radius: the helix's other
    principal radius, (1 - r k) / k on the inner side with k the centre helix's curvature, is larger."""
    steps = [(c["id"], s) for c in CORPUS["cases"] for s in c["steps"]
             if s["op"] == "mesh" and "volume_sag_factor" in s["expect"]]
    assert [cid for cid, _ in steps] == ["MF4"]
    ((_, step),) = steps
    assert step["expect"]["volume_sag_factor"] == 0.75
    (sweep,) = [c for c in CORPUS["fixtures"]["c9_sweep_helix"]["commands"] if c["op"] == "sweep"]
    p = CORPUS["geometries"]["c9_sweep_helix"]["params"]
    r = math.sqrt(p["area"] / math.pi)
    c = sweep["path"]["pitch"] / (2 * math.pi)
    k = p["centroid_radius"] / (p["centroid_radius"] ** 2 + c * c)
    assert step["expect"]["volume_rho_min_mm"] == pytest.approx(r, rel=1e-12)
    assert (1 - r * k) / k > r



def test_area_rel_names_listed_faces_and_the_spline_bounded_tolerance():
    """The user's decision of 2026-12-18 (W3): a measure's area_rel names faces the corpus expects to be bounded by
    a kernel spline, each mapped to tolerances.spline_bounded_area_rel (1e-8, with its basis); every name is one of
    the measure's listed faces, and nothing else in the corpus is relaxed."""
    tol = CORPUS["tolerances"]
    assert tol["spline_bounded_area_rel"] == 1e-8 and "W3" in tol["spline_bounded_basis"]
    carrying = {name: m["area_rel"] for name, m in CORPUS["measures"].items() if "area_rel" in m}
    assert carrying == {"grooved_top_offset": {"body3/import2/face/84": "spline_bounded_area_rel"}}
    for name, named in carrying.items():
        assert set(named) <= set(CORPUS["measures"][name]["faces"]), name
        assert set(named.values()) == {"spline_bounded_area_rel"}, name
