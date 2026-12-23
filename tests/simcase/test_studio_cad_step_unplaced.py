# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An import read unplaced (cad_document_v16.md section 4.2.3, draft): the solid at its occurrence moved back by the
inverse of the transform the file composes there, through the server's replay with the pinned worker.

assembly_pair.step places one 20 x 10 x 5 mm box twice: "left" moved 30 mm along x, "right" turned a quarter about z
and moved to (0, 50, 10). Read unplaced, both are the box as its product defines it, the file's own vertices: from
(0, 0, 0) to (20, 10, 5). The tests need the pinned CAD worker; without it they are skipped, not passed.
"""
import copy
import hashlib
import os
from pathlib import Path

import pytest

from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"
PAIR = (DATA / "assembly_pair.step").read_text(encoding="utf-8")


@pytest.fixture(autouse=True)
def worker(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))


def doc(occurrence, version=16, text=PAIR, item=168, **keys):
    data = text.encode()
    return {"format": "openphysics-cad", "version": version, "name": "Unplaced", "unit": "mm", "next_id": 4,
            "files": [{"id": "file1", "name": "pair.step", "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data),
                       "text": text}], "workplanes": [],
            "commands": [dict({"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": item,
                               "occurrence": occurrence}, **keys)],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def body(reply):
    assert reply["ok"], reply
    (b,) = reply["bodies"]
    return b


@pytest.mark.parametrize("occurrence", [[0, 0], [0, 1]])
def test_an_unplaced_read_is_the_product_s_own_geometry_with_the_placed_read_s_faces(occurrence):
    placed = body(cad_replay.replay(doc(occurrence)))
    own = body(cad_replay.replay(doc(occurrence, unplaced=True)))
    box = own["measure"]["bbox"]
    assert box["min"] == pytest.approx([0.0, 0.0, 0.0], abs=1e-12)
    assert box["max"] == pytest.approx([20.0, 10.0, 5.0], abs=1e-12)
    assert own["measure"]["volume"] == pytest.approx(placed["measure"]["volume"], rel=1e-12)
    # the same faces, in the same order, with the same references and sources
    keys = lambda b: [(f["reference"], f["sources"], f["surface"]) for f in b["face_table"]]
    assert keys(own) == keys(placed)
    assert [f["area_mm2"] for f in own["face_table"]] == pytest.approx([f["area_mm2"] for f in placed["face_table"]], rel=1e-12)


@pytest.mark.parametrize("value", [False, "true", 1])
def test_unplaced_is_true_or_left_out(value):
    reply = cad_replay.replay(doc([0, 1], unplaced=value))
    assert (reply["ok"], reply["code"], reply.get("path")) == (False, "CAD_SCHEMA", "/commands/0/unplaced")


def test_unplaced_needs_an_occurrence_and_version_16():
    reply = cad_replay.replay(doc([], unplaced=True))
    assert (reply["ok"], reply["code"], reply.get("path")) == (False, "CAD_SCHEMA", "/commands/0/unplaced")
    reply = cad_replay.replay(doc([0, 1], version=15, unplaced=True))
    assert (reply["ok"], reply["code"]) == (False, "CAD_SCHEMA")


def test_an_unplaced_and_a_placed_read_of_one_solid_in_one_document_are_kept_apart():
    d = doc([0, 1])
    d["commands"].append({"op": "import", "id": "import4", "file": "file1", "body": "body5", "item": 168, "occurrence": [0, 1],
                          "unplaced": True})
    d["next_id"] = 6
    reply = cad_replay.replay(d)
    assert reply["ok"], reply
    placed, own = reply["bodies"]
    assert placed["measure"]["bbox"]["min"] == pytest.approx([-10.0, 50.0, 10.0], abs=1e-9)
    assert own["measure"]["bbox"]["min"] == pytest.approx([0.0, 0.0, 0.0], abs=1e-12)


#: E's stage 10 cases IA3a, IA3b (a mirror, determinant -1) and IA4 (scale 2, determinant 8): the plate at [0, 1]
#: (tests/simcase/cad_stage10_assembly_cases.json)
NOT_RIGID = [("stage10/ia3a_mirror.step", -1.0, [1.0, 1.0, 1.0]), ("stage10/ia3b_operator_no_axis2.step", -1.0, [1.0, 1.0, 1.0]),
             ("stage10/ia4_scale.step", 8.0, [2.0, 2.0, 2.0])]


@pytest.mark.parametrize("name, determinant, scale", NOT_RIGID)
def test_a_mirrored_or_scaled_occurrence_is_refused_unplaced_with_the_occurrence_and_read_placed(name, determinant, scale):
    text = (DATA / name).read_text(encoding="utf-8")
    listed = cad_replay.step_list(name, text)
    assert listed["ok"], listed
    (item,) = {s["item"] for s in listed["solids"] if s["occurrence"] == [0, 1]}
    reply = cad_replay.replay(doc([0, 1], text=text, item=item, unplaced=True))
    assert (reply["ok"], reply["code"], reply.get("path")) == (False, "CAD_IMPORT", "/commands/0")
    # sections 4.2.2 and 4.2.3: the occurrence, its determinant and its column lengths
    assert reply["params"] == {"reason": "placement", "occurrence": [0, 1], "determinant": determinant, "scale": scale}
    # the same solid imported placed, as into a part document, is read as before
    assert body(cad_replay.replay(doc([0, 1], text=text, item=item)))["measure"]["volume"] > 0
