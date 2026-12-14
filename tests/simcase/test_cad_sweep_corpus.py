# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stage 6c corpus (cad_sweep_cases.json) is well formed, and every registered value follows from its
closed form as the case's text states."""
import json
import math
import re
from pathlib import Path

import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_sweep_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
M = CORPUS["materials"]
SIGMA, K, E, NU = M["electrical_conductivity"], M["thermal_conductivity"], M["young_modulus"], M["poisson_ratio"]
A_YZ = 10e-3 * 5e-3
F = 1e4


def sweep(cid):
    (s,) = [s for s in CASES[cid]["steps"] if s["op"] == "sweep"]
    return s


def corner(length_mm, young=E):
    """The far corner's displacement magnitude of the bar of SW3 (mm): |(F/(EA)) (L, -nu W, -nu H)|."""
    s = F / (young * A_YZ)
    return math.sqrt((s * length_mm) ** 2 + (NU * s * 10.0) ** 2 + (NU * s * 5.0) ** 2)


def test_ids_steps_and_fixtures():
    assert len(CASES) == len(CORPUS["cases"]) == 25
    for c in CORPUS["cases"]:
        assert c["status"] in ("registered", "wired") and c["start"] in CORPUS["fixtures"]
        assert all(str(k) in CORPUS["criteria"] for k in c["criteria"])
        fixture = json.dumps(CORPUS["fixtures"][c["start"]])
        for step in c["steps"]:
            assert step["op"] in CORPUS["steps"], step["op"]
            for face in step.get("faces", []):
                body, feature, sketch = face.split("/")[:3]
                assert all(f'"{x}"' in fixture for x in (body, feature, sketch)), face
            if step["op"] == "sweep":
                values = step["values"]
                assert 2 <= len(values) <= 16 and values == sorted(set(values)), values
                p = step["parameter"]
                if p["kind"] == "dimension":
                    assert f'"{p["sketch"]}"' in fixture and f'"{p["constraint"]}"' in fixture
                if p["kind"] == "feature":
                    assert f'"{p["feature"]}"' in fixture and f'"{p["key"]}"' in fixture


def test_sweep_values_follow_from_the_closed_forms():
    s = sweep("SW1")
    for length, point in zip(s["values"], s["expect"]["points"]):
        r = length * 1e-3 / (SIGMA * A_YZ)
        got = point["summary"]
        assert math.isclose(got["resistance_ohm"]["value"], r, rel_tol=1e-15)
        assert math.isclose(got["power_w"]["value"], 0.01 / r, rel_tol=1e-15)
    s = sweep("SW2")
    for t, point in zip(s["values"], s["expect"]["points"]):
        rate = K * 200e-6 * 100.0 / (t * 1e-3)
        values = [v["value"] for k, v in point["summary"].items() if k.startswith("conditions_w")]
        assert sorted(values) == pytest.approx([-rate, rate], rel=1e-15)
    for cid in ("SW3", "SW4"):
        s = sweep(cid)
        for v, point in zip(s["values"], s["expect"]["points"]):
            length, e = (v, E) if cid == "SW3" else (20.0, v)
            want = corner(length, e)
            assert math.isclose(point["summary"]["bodies/body3/max_displacement_mm"]["value"], want, rel_tol=1e-12)
            work = F * F * length * 1e-3 / (e * A_YZ)
            assert math.isclose(point["summary"]["load_work_j"]["value"], work, rel_tol=1e-12)
    s = sweep("SW8")
    r = 0.02 / (SIGMA * A_YZ)
    for v, point in zip(s["values"], s["expect"]["points"]):
        current = point["summary"]["conditions_a@body3/extrude2/sketch1/side/left"]["value"]
        assert math.isclose(current, v / r, rel_tol=1e-15)


@pytest.mark.parametrize("cid,numbers", [
    ("SW3", [corner(10.0), corner(20.0), corner(40.0)]),
    ("SW4", [corner(20.0, 5e10), corner(20.0, 1e11), corner(20.0, 2e11)]),
    ("CP2", [corner(20.0)])])
def test_texts_quote_the_computed_numbers(cid, numbers):
    text = CASES[cid]["expect_text"]
    for n in numbers:
        assert f"{n:.6f}" in text, (cid, f"{n:.6f}")


def test_mesh_key_expectations_match_the_parameter_kind():
    for cid in ("SW1", "SW2", "SW3", "SW4", "SW7", "SW8"):
        s = sweep(cid)
        geometric = s["parameter"]["kind"] in ("dimension", "feature")
        assert s["expect"]["mesh_keys"] == ("all_differ" if geometric else "all_equal"), cid


def test_refused_points_and_comparisons_name_contract_codes():
    points = sweep("SW5")["expect"]["points"]
    assert [p["status"] for p in points] == ["refused", "done", "done", "refused"]
    assert sweep("SW5")["expect"]["refusal_equals_run"] and sweep("LM2")["expect"]["refusal_equals_run"]
    compares = [s for s in CASES["CP3"]["steps"] if s["op"] == "compare"]
    reasons = [s["expect"]["reason"] for s in compares if "refused" in s["expect"]]
    assert sorted(reasons) == ["kind", "maps", "mesh", "mesh"]


def test_page_lists_every_case():
    page = (HERE.parents[1] / CORPUS["page"]).read_text(encoding="utf-8")
    ko = (HERE.parents[1] / "docs/locales/ko/pages" / CORPUS["page"].removeprefix("docs/")).read_text(encoding="utf-8")
    for c in CORPUS["cases"]:
        assert f"| {c['id']} |" in page and f"| {c['id']} |" in ko
    assert re.search(rf"\b{len(CASES)} cases\b", page)
