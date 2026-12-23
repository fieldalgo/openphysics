# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A face that a region's construction covers whole reads an exposed area of exactly 0 (cad_document_v6.md section 5,
as stage 9 decided), through the server's replay with the pinned worker.

The part is box_vertex_off.step, a 20 x 10 x 5 mm box whose corner vertex lies 0.0005 mm off its edges' lines: its face
table's areas and its contacts' areas come from two integrals of one boundary. In a box enclosure made with
`subtract`, every face of the part lies on the region and every inner face of the region on the part, so each reads 0,
not the rounding between the two integrals. The tests need the pinned CAD worker; without it they are skipped, not
passed.
"""
import hashlib
import os
from pathlib import Path

import pytest

from simcase.studio import cad_replay

TEXT = (Path(__file__).parent / "data" / "cad_step" / "box_vertex_off.step").read_text(encoding="utf-8")


@pytest.fixture(autouse=True)
def worker(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))


def enclosed(region):
    listed = cad_replay.step_list("box.step", TEXT)
    assert listed["ok"], listed
    (solid,) = [s for s in listed["solids"] if s["closed"]]
    data = TEXT.encode()
    doc = {"format": "openphysics-cad", "version": 16, "name": "Exposed", "unit": "mm", "next_id": 10,
           "files": [{"id": "file1", "name": "box.step", "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data),
                      "text": TEXT}], "workplanes": [],
           "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                         "occurrence": solid["occurrence"]},
                        dict({"op": "enclosure", "id": "enclosure4", "body": "body5", "around": "all"}, **region)],
           "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    reply = cad_replay.replay(doc)
    assert reply["ok"], reply
    return reply


@pytest.mark.parametrize("region", [{"shape": "box", "margin": 2}, {"shape": "sphere", "margin": 1}])
def test_every_face_the_construction_covers_reads_exactly_zero(region):
    reply = enclosed(region)
    part, enclosure = reply["bodies"]
    assert [f.get("exposed_area_mm2") for f in part["face_table"]] == [0.0] * len(part["face_table"])
    # the region's faces on the part read 0 too; its outer faces, which nothing touches, carry no exposed area
    inner = [f for f in enclosure["face_table"] if "exposed_area_mm2" in f]
    assert inner and all(f["exposed_area_mm2"] == 0.0 for f in inner)
    assert len(inner) < len(enclosure["face_table"]), "the enclosure's outer faces touch nothing"
