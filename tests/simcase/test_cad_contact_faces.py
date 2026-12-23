# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Each contact piece is named after the face it lies on (cad_document_v6.md section 5, version 9 section 7).

NIST CTC-05's torus face 4480 (3.71 mm²) meets torus 4448 at a small angle; a point inside 4480 lies within
the kernel's tolerance of 4448's surface, which the kernel reads as distance 0. The PLC ranks such faces by
the distance from their exact surface (version 9 section 7, case X3); the contact pieces of `meeting` named
4480's piece after 4448, so the contact listed one pair fewer than its pieces and no pair for 4480. With a
box enclosure around the part (cad_document_v16.md section 6.1), every face of the part is in the contact,
each with its own pair. The test needs the CAD worker; without it
it is skipped, not passed. The worker is run directly, without the replay's time limit, which this model
exceeded before its contacts were taken from the enclosure's construction: the test is about the names.
"""
import copy
import json
import subprocess
from pathlib import Path

import pytest
import cad_worker
import cad_enclosure_docs as E

from simcase.studio import cad_replay

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
CORPUS = json.loads((HERE / "cad_part_cases.json").read_text(encoding="utf-8"))["fixtures"]
ITEM = 6534  # the closed solid of the file, as test_studio_cad_x3_mesh.py imports it


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def enclosed_part():
    doc = copy.deepcopy(CORPUS["nist_ctc_05"])
    entry = doc["files"][0]
    entry["text"] = (ROOT / entry.pop("path")).read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    doc["commands"].append({"op": "enclosure", "id": "enclosure4", "body": "body5", "shape": "box", "around": "all",
                            "margin": 10})
    doc["next_id"] = 6
    return doc


@pytest.mark.slow
def test_every_contact_piece_of_ctc05_has_its_own_face_pair(worker):
    job = subprocess.run([worker], input=json.dumps(enclosed_part()).encode(), capture_output=True, check=True)
    reply = json.loads(job.stdout)
    assert reply["ok"], reply
    [contact] = reply["contacts"]
    assert contact["bodies"] == ["body3", "body5"]
    part = {f["reference"] for f in next(b for b in reply["bodies"] if b["id"] == "body3")["face_table"]}
    paired = [a for a, _ in contact["faces"]]
    assert len(paired) == len(set(paired)) == len(contact["patches"])
    assert "body3/import2/face/4480" in paired and "body3/import2/face/4448" in paired
    assert set(paired) == part


def plate_with(extra, workplanes=(), margin=2):
    """The 20 x 10 x 5 mm plate of the clean-up cases (body3), more bodies, and a box enclosure around all."""
    doc = E.doc([E.rect("s1", "XY", 0, 0, 20, 10, "A"), E.ext("e2", "s1", "body3", "new", 5), *extra], workplanes)
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    doc["commands"].append({"op": "enclosure", "id": "enclosure50", "body": "body51", "shape": "box", "around": "all",
                            "margin": margin})
    doc["next_id"] = 60
    return doc


def areas(reply):
    assert reply["ok"], reply
    return {c["tag"]: (len(c["faces"]), c["area_mm2"]) for c in reply["contacts"]}


def test_a_face_another_body_covers_in_part_touches_the_region_on_the_rest(worker):
    """A 5 mm cube on the plate's top: the region touches the top's 175 mm² beside the cube, not its 200."""
    reply = cad_replay.replay(plate_with([E.rect("s4", "wp10", 2, 2, 7, 7, "B"), E.ext("e5", "s4", "body6", "new", 5)],
                                         [E.wp(10, 5)]))
    assert areas(reply) == {"~body3|body6": (1, pytest.approx(25.0, rel=1e-12)), "~body3|body51": (6, pytest.approx(675.0, rel=1e-12)),
                            "~body6|body51": (5, pytest.approx(125.0, rel=1e-12))}


def test_region_faces_spanning_two_bodies_touch_each_on_its_own_faces(worker):
    """Two plates side by side: the region's top and sides span both; each plate touches it on its own faces."""
    reply = cad_replay.replay(plate_with([E.rect("s4", "XY", 20, 0, 30, 10, "B"), E.ext("e5", "s4", "body6", "new", 5)]))
    assert areas(reply) == {"~body3|body6": (1, pytest.approx(50.0, rel=1e-12)), "~body3|body51": (5, pytest.approx(650.0, rel=1e-12)),
                            "~body6|body51": (5, pytest.approx(350.0, rel=1e-12))}
