# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD stage 2 acceptance corpus: its closed-form values, its bookkeeping and its Python cases.

studio_cad_face_tracking.cjs runs the wired cases against the Studio modules and the CAD worker.
This module checks that every expected area, centroid, volume and face count in
cad_face_tracking_cases.json equals the independent oracle, that each case is either wired or
registered (never both, never silently dropped), that the English and Korean pages list every case,
and runs case B1 (the heat endpoint refuses a pending temperature before meshing).
"""
import copy
import json
from fractions import Fraction
from pathlib import Path

import pytest

from cad_face_tracking_oracle import plate

ROOT = Path(__file__).resolve().parents[2]
CORPUS = json.loads((Path(__file__).with_name("cad_face_tracking_cases.json")).read_text(encoding="utf-8"))
PAGES = [ROOT / "docs/packages/simcase/cad_face_tracking_acceptance.md",
         ROOT / "docs/locales/ko/pages/packages/simcase/cad_face_tracking_acceptance.md"]
CRITERIA = set(range(1, 8))


def exact(value):
    return Fraction(value).limit_denominator(10**6) if isinstance(value, float) else Fraction(value)


@pytest.mark.parametrize("name", sorted(CORPUS["faces"]))
def test_expected_faces_equal_the_closed_form(name):
    faces, _ = plate(CORPUS["geometries"][name])
    written = CORPUS["faces"][name]
    assert set(written) == set(faces)
    for label, (area, centroid) in faces.items():
        assert exact(written[label]["area_mm2"]) == area, label
        assert [exact(c) for c in written[label]["centroid_mm"]] == list(centroid), label


def test_case_bookkeeping():
    ids = [c["id"] for c in CORPUS["cases"]]
    assert len(ids) == len(set(ids))
    covered = set()
    for c in CORPUS["cases"]:
        assert c["status"] in {"wired", "registered"}, c["id"]
        assert c["criteria"] and set(c["criteria"]) <= CRITERIA, c["id"]
        covered |= set(c["criteria"])
        if c["status"] == "registered":
            assert c["blocked_on"] and c["expect_text"] and "steps" not in c, c["id"]
            continue
        assert "start" in c and "steps" in c and ("expect" in c or "expect_one_of" in c), c["id"]
        assert c["start"] in CORPUS["fixtures"] or c["start"] in CORPUS["derived_fixtures"], c["id"]
        for expect in c.get("expect_one_of", [c.get("expect", {})]):
            if "geometry" not in expect:
                continue
            faces, volume = plate(CORPUS["geometries"][expect["geometry"]])
            assert expect["geometry"] in CORPUS["faces"], c["id"]
            assert expect["face_count"] == len(faces), c["id"]
            assert exact(expect["volume_mm3"]) == volume, c["id"]
            named = set(expect["conditions"]) | {f for p in expect["pending"] for f in p["candidates"]}
            assert named <= set(faces), (c["id"], named - set(faces))
    assert covered == CRITERIA


def test_the_pages_list_every_case():
    for page in PAGES:
        text = page.read_text(encoding="utf-8")
        for c in CORPUS["cases"]:
            assert f"| {c['id']} |" in text, (page.name, c["id"])
        assert "cad_face_tracking_cases.json" in text


def split_pending():
    """Case B1's document in the version 3 encoding: bottom split, its 300 K pending, top 320 K."""
    doc = copy.deepcopy(CORPUS["fixtures"]["plate"])
    prefix = "body1/extrude1/sketch1/side/"
    doc["version"] = 3
    doc["commands"].append({"op": "split_side", "line": "bottom", "children": ["part1", "part2"]})
    doc["fixed_temperatures"] = [{"face": prefix + "top", "kelvin": 320}]
    doc["pending_temperatures"] = [{"face": prefix + "bottom", "kelvin": 300, "reason": "split",
                                    "candidates": [prefix + "part1", prefix + "part2"]}]
    return doc


def test_b1_heat_endpoint_refuses_pending_before_meshing(monkeypatch):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app, cad_mesh

    def unexpected(*args, **kwargs):
        pytest.fail("a document with a pending temperature reached the mesher")

    monkeypatch.setattr(cad_mesh, "generate", unexpected)
    case = next(c for c in CORPUS["cases"] if c["id"] == "B1")
    reply = TestClient(app).post("/api/model3d/cad/heat",
                                 json={"doc": split_pending(), "h_mm": 2, "conductivity": 10}).json()
    assert reply["ok"] is False and reply["code"] == case["expect"]["heat_code"]
