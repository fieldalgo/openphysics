# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 3 acceptance corpus: its closed-form values and its bookkeeping.

studio_cad_parametric.cjs runs the wired cases against the Studio modules and the CAD worker and
reports every registered case as todo. This module checks that every expected volume, face area,
face centroid, body volume and hole measure in cad_parametric_cases.json equals the independent
oracle exactly; that every hole diameter can be recovered from both its wall area and the volume;
that the diagnostics agree with an independent count of degrees of freedom; that the expected
version 5 upgrade equals the contract's rule; that each case is wired or registered (never both,
never silently dropped); and that the English and Korean pages list every case. It runs no Studio
or worker code: registered cases have not run anywhere, and this test says so in its summary.
"""
import json
import re
from fractions import Fraction
from pathlib import Path

import pytest

from cad_parametric_oracle import PI, Pi, counted_dof, measure, upgrade_v4, upgrade_v5, upgrade_v6, upgrade_v7, upgrade_v8, upgrade_v9, upgrade_v10, upgrade_v11, upgrade_v12, upgrade_v13, upgrade_v14, upgrade_v15

ROOT = Path(__file__).resolve().parents[2]
CORPUS = json.loads(Path(__file__).with_name("cad_parametric_cases.json").read_text(encoding="utf-8"))
STAGE2 = json.loads(Path(__file__).with_name("cad_face_tracking_cases.json").read_text(encoding="utf-8"))
PAGES = [ROOT / "docs/packages/simcase/cad_parametric_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_parametric_acceptance.md"]
CRITERIA = set(range(1, 10))
TRACKS = {"A", "B", "C", "D"}
STAGE2_REGISTERED = {"N3b", "T12", "T14", "A12", "U3"}
QUESTIONS = {"Q1", "Q2", "Q3", "Q4", "Q5"}
GEOMETRIES, MEASURES, FIXTURES = CORPUS["geometries"], CORPUS["measures"], CORPUS["fixtures"]


def walk_steps(case):
    for step in case.get("steps", []):
        yield step
        if isinstance(step.get("action"), dict):
            yield step["action"]


def exact(value):
    return None if value is None else Pi.of(value if isinstance(value, str) else int(value))


@pytest.mark.parametrize("name", sorted(GEOMETRIES))
def test_expected_measures_equal_the_closed_form(name):
    oracle, written = measure(GEOMETRIES[name]), MEASURES[name]
    assert exact(written["volume_mm3"]) == oracle["volume"], name
    assert set(written["faces"]) == set(oracle["faces"]), (name, set(written["faces"]) ^ set(oracle["faces"]))
    for label, expected in oracle["faces"].items():
        mine = written["faces"][label]
        assert mine["surface"] == expected["surface"], label
        assert exact(mine["area_mm2"]) == expected["area"], label
        assert [exact(c) for c in mine["centroid_mm"]] == expected["centroid"], label
        # a planar face's centroid is always fixed; only swept curved faces may leave components open
        if mine["surface"] == "plane" and not label.startswith("?") and name not in {"sector_a", "sector_mirror", "sector_cap_a", "hole_pair_b"}:
            assert None not in mine["centroid_mm"], label
    assert {k: exact(v) for k, v in written.get("bodies", {}).items()} == oracle.get("bodies", {})
    holes = written.get("holes", {})
    assert set(holes) == set(oracle.get("holes", {}))
    for key, hole in holes.items():
        ref = oracle["holes"][key]
        d, h = Fraction(hole["diameter_mm"]), Fraction(hole["depth_mm"])
        assert (d, h) == (ref["diameter"], ref["depth"]), key
        assert exact(hole["wall_area_mm2"]) == ref["wall_area"] == PI * d * h, key
        assert exact(hole["removed_volume_mm3"]) == ref["removed_volume"] == PI * d * d * h / 4, key


@pytest.mark.parametrize("name", sorted(g for g in GEOMETRIES if MEASURES[g].get("holes")))
def test_hole_diameters_follow_from_the_wall_and_from_the_volume(name):
    """The two ways a runner recovers a hole diameter give the registered value from exact data."""
    import math
    for hole in MEASURES[name]["holes"].values():
        d, h = float(Fraction(hole["diameter_mm"])), float(Fraction(hole["depth_mm"]))
        assert math.isclose(float(exact(hole["wall_area_mm2"])) / (math.pi * h), d, rel_tol=1e-15)
        assert math.isclose(2 * math.sqrt(float(exact(hole["removed_volume_mm3"])) / (math.pi * h)), d, rel_tol=1e-15)


def test_every_geometry_and_measure_is_used():
    used = {s["geometry"] for c in CORPUS["cases"] for s in walk_steps(c) if s.get("op") == "check"}
    assert set(MEASURES) == set(GEOMETRIES)
    assert used == set(GEOMETRIES), set(GEOMETRIES) - used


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
        used = [c["sketch"] for c in doc["commands"] if "sketch" in c and c["op"] != "sketch"]
        assert len(used) == len(set(used)), name


def test_every_sketch_a_feature_uses_counts_zero_degrees_of_freedom():
    """An independent count (2 per point, 1 per circle, -1 per arc, minus each constraint's
    weight): a feature may use only a sketch with zero degrees of freedom (contract section 5)."""
    for name, doc in FIXTURES.items():
        used = {c["sketch"] for c in doc["commands"] if "sketch" in c and c["op"] != "sketch"}
        for sketch in (c for c in doc["commands"] if c["op"] == "sketch" and c["id"] in used):
            assert counted_dof(sketch) == 0, (name, sketch["id"])


def test_expected_diagnostics_agree_with_the_count():
    for c in CORPUS["cases"]:
        sketches = {s["id"]: s for s in FIXTURES[c.get("start", "blank")]["commands"] if s["op"] == "sketch"}
        for step in c.get("steps", []):
            if step.get("op") == "edit_sketch" and step["sketch"] in sketches:  # added by an earlier step
                s = sketches[step["sketch"]]
                sketches[step["sketch"]] = {**s, "constraints": s["constraints"] + step.get("add_constraints", [])}
            expect = step.get("expect") if step.get("op") == "diagnostics" else None
            if not expect or "degrees_of_freedom" not in expect:
                continue
            sketch = sketches[step["sketch"]]
            # redundant and conflicting constraints are not kept (contract section 5), so they remove
            # nothing from the count; every one of them in this corpus has weight 1
            dropped = len(expect["redundant"]) + len(expect["conflicting"])
            assert counted_dof(sketch) + dropped == expect["degrees_of_freedom"], (c["id"], step)
            names = {e["id"] for key in ("points", "lines", "arcs", "circles") for e in sketch[key]}
            assert set(expect["free"]) <= names, c["id"]
            assert (expect["degrees_of_freedom"] == 0) == (not expect["free"]), c["id"]


def test_the_expected_upgrade_is_the_contract_rule():
    assert upgrade_v4(FIXTURES["v4_plate_caps"]) == FIXTURES["v5_plate_caps"]
    case = next(c for c in CORPUS["cases"] if c["id"] == "V2")
    assert case["expect"]["document"] == "v5_plate_caps"
    # stage 4: Studio reads into version 6, and V2 and V3 compare with the version 6 form of a
    # version 5 document (cad_document_v6.md section 11), key order included
    for name, doc in FIXTURES.items():
        if doc.get("version") != 5:
            continue
        v6 = upgrade_v5(doc)
        assert list(v6) == ["format", "version", "name", "unit", "next_id", "workplanes", "commands",
                            "materials", "bodies", "interfaces", "conditions"], name
        assert v6["version"] == 6 and v6["materials"] == v6["bodies"] == v6["interfaces"] == [], name
        assert {k: v for k, v in v6.items() if k not in ("materials", "bodies", "interfaces", "version")} == \
            {k: v for k, v in doc.items() if k != "version"}, name
        # stage 5: Studio reads into version 7 (cad_document_v7.md section 11), files [] after next_id
        v7 = upgrade_v6(v6)
        assert list(v7) == ["format", "version", "name", "unit", "next_id", "files", "workplanes", "commands",
                            "materials", "bodies", "interfaces", "conditions"], name
        assert v7["version"] == 7 and v7["files"] == [], name
        assert {k: v for k, v in v7.items() if k not in ("files", "version")} == \
            {k: v for k, v in v6.items() if k != "version"}, name
        # stage 5b: Studio reads into version 8 (cad_document_v8.md section 9), only the version changes
        v8 = upgrade_v7(v7)
        assert list(v8) == list(v7) and v8["version"] == 8, name
        assert {k: v for k, v in v8.items() if k != "version"} == {k: v for k, v in v7.items() if k != "version"}, name
        # stage 5c: Studio reads into version 9 (cad_document_v9.md section 9), only the version changes
        v9 = upgrade_v8(v8)
        assert list(v9) == list(v8) and v9["version"] == 9, name
        assert {k: v for k, v in v9.items() if k != "version"} == {k: v for k, v in v8.items() if k != "version"}, name
        # stage 6a: Studio reads into version 10 (cad_document_v10.md section 12), studies [] after conditions
        v10 = upgrade_v9(v9)
        assert list(v10) == [*v9, "studies"] and v10["version"] == 10 and v10["studies"] == [], name
        assert {k: v for k, v in v10.items() if k not in ("version", "studies")} == \
            {k: v for k, v in v9.items() if k != "version"}, name
        # stage 6b: Studio reads into version 11 (cad_document_v11.md section 12), only the version changes
        v11 = upgrade_v10(v10)
        assert list(v11) == list(v10) and v11["version"] == 11, name
        assert {k: v for k, v in v11.items() if k != "version"} == {k: v for k, v in v10.items() if k != "version"}, name
        # stage 6c: Studio reads into version 12 (cad_document_v12.md section 12), only the version changes
        v12 = upgrade_v11(v11)
        assert list(v12) == list(v11) and v12["version"] == 12, name
        assert {k: v for k, v in v12.items() if k != "version"} == {k: v for k, v in v11.items() if k != "version"}, name
        # stage 7a: Studio reads into version 13 (cad_document_v13.md section 12), a part document, only the version changes
        v13 = upgrade_v12(v12)
        assert list(v13) == list(v12) and v13["version"] == 13 and "kind" not in v13, name
        assert {k: v for k, v in v13.items() if k != "version"} == {k: v for k, v in v12.items() if k != "version"}, name
        # stage 7b: Studio reads into version 14 (cad_document_v14.md section 12), only the version changes
        v14 = upgrade_v13(v13)
        assert list(v14) == list(v13) and v14["version"] == 14, name
        assert {k: v for k, v in v14.items() if k != "version"} == {k: v for k, v in v13.items() if k != "version"}, name
        # stage 7d: Studio reads into version 15 (cad_document_v15.md section 12), only the version changes
        v15 = upgrade_v14(v14)
        assert list(v15) == list(v14) and v15["version"] == 15, name
        assert {k: v for k, v in v15.items() if k != "version"} == {k: v for k, v in v14.items() if k != "version"}, name
        # stage 8: Studio reads into version 16 (cad_document_v16.md section 11), only the version changes
        v16 = upgrade_v15(v15)
        assert list(v16) == list(v15) and v16["version"] == 16, name
        assert {k: v for k, v in v16.items() if k != "version"} == {k: v for k, v in v15.items() if k != "version"}, name


def current_faces(case):
    """Yield (step, faces of the geometry last checked before it)."""
    faces = None
    for step in case.get("steps", []):
        if step.get("op") == "check":
            faces = set(MEASURES[step["geometry"]]["faces"])
        yield step, faces


def test_case_bookkeeping():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids))
    covered, stage2 = set(), set()
    for c in CORPUS["cases"]:
        assert c["status"] in {"wired", "registered"}, c["id"]
        assert c["criteria"] and set(c["criteria"]) <= CRITERIA, c["id"]
        assert c.get("expect_text"), c["id"]
        covered |= set(c["criteria"])
        stage2 |= set(c.get("covers_stage2", []))
        if c["status"] == "registered":
            assert c["blocked_on"] and set(c["blocked_on"]) <= TRACKS, c["id"]
        else:
            assert "blocked_on" not in c and c["steps"], c["id"]
        assert "contract_question" not in c, (c["id"], "every contract question is answered")
        if "runner" in c:  # a wired case run by a pytest test, which reads its steps from here
            m = re.fullmatch(r"pytest:(tests/.+\.py)::(test_\w+)", c["runner"])
            assert m and c["status"] == "wired", c["id"]
            source = (ROOT / m[1]).read_text(encoding="utf-8")
            assert f"def {m[2]}(" in source and f'"{c["id"]}"' in source, c["id"]
        if "contract_dependent" in c:  # a pending contract amendment, named
            assert c["status"] == "registered" and isinstance(c["contract_dependent"], str), c["id"]
        if "start" in c:
            assert c["start"] in FIXTURES, c["id"]
        for step, faces in current_faces(c):
            if step.get("op") == "set_condition":
                assert faces and set(step["faces"]) <= faces, (c["id"], step)
                assert not any(f.startswith("?") for f in step["faces"]), (c["id"], "a face without a reference takes no condition")
            if step.get("op") == "check_conditions":
                assert step["misplaced"] == 0, c["id"]
                for item in step["conditions"]:
                    assert set(item["faces"]) <= faces, (c["id"], item)
            for key in ("fixture", "with"):
                if key in step:
                    assert step[key] in FIXTURES, (c["id"], step)
    assert covered == CRITERIA
    assert stage2 <= STAGE2_REGISTERED and stage2 == {"N3b", "T12", "A12", "U3"}
    # every case the stage 2 corpus points here exists and says it covers that case
    for c in STAGE2["cases"]:
        if c.get("covered_by_stage3"):
            target = next(x for x in CORPUS["cases"] if x["id"] == c["covered_by_stage3"])
            assert c["id"] in target.get("covers_stage2", []), c["id"]


def test_the_pages_list_every_case_and_question():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for c in CORPUS["cases"]:
            assert f"| {c['id']} |" in text, (page.name, c["id"])
        for q in QUESTIONS:
            assert f"**{q}**" in text, (page.name, q)
        assert "cad_parametric_cases.json" in text


def test_registered_cases_are_reported_as_not_run(capsys):
    registered = [c["id"] for c in CORPUS["cases"] if c["status"] == "registered"]
    wired = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"]
    pytest_run = [c["id"] for c in CORPUS["cases"] if "runner" in c]
    with capsys.disabled():
        print(f"\nCAD stage 3 corpus: {len(wired)} wired ({len(wired) - len(pytest_run)} Node, "
              f"{len(pytest_run)} pytest: {', '.join(pytest_run)}; {', '.join(wired)}), "
              f"{len(registered)} registered and not run by anything")
    assert wired and len(wired) + len(registered) == len(CORPUS["cases"])
