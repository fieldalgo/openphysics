# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The import's volume check (cad_document_v16.md section 4.10): a warning, never a refusal.

Each imported solid's kernel volume V is compared with the signed volume V_mesh of its display mesh at a chord of
c = 0.01 mm, against that mesh's area A: every display triangle lies within c of its surface, so a sound solid has
|V - V_mesh| <= A c, whatever its size or unit. A ratio |V - V_mesh| / (A c) above 1 is the warning: the body opens as
it is, and the reply says so. The case: the 10 mm cube with its top plane raised 0.15 mm above its edges and an
accuracy of 0.005 mm in its file (case WR5), which passes every kernel test while its kernel volume is 1015 mm3 and its
display, following the edges, 1000 mm3: ratio 2.5. The test needs the CAD worker; without it it is skipped, not passed.
"""
import copy
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"


@pytest.fixture(scope="module")
def worker():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")


def imported(name, text):
    """A version 16 document of one import of the first solid of `text`."""
    (solid, *_) = cad_replay.step_list(name, text)["solids"]
    sha, size = cad_replay.text_digest(text)
    return {"format": "openphysics-cad", "version": 16, "name": "Import", "unit": "mm", "next_id": 10,
            "files": [{"id": "file1", "name": name, "sha256": sha, "bytes": size, "text": text}], "workplanes": [],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                          "occurrence": solid["occurrence"]}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def face_lift():
    """Case WR5 from the closed cube: its file's accuracy 0.005 mm, its top plane 0.15 mm above its edges."""
    text = (DATA / "stage8" / "s8_box_closed.step").read_text(encoding="utf-8")
    for old, new in [("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(0.005)"),
                     ("#161=CARTESIAN_POINT('',(0.,0.,10.));", "#161=CARTESIAN_POINT('',(0.,0.,10.15));")]:
        assert text.count(old) == 1
        text = text.replace(old, new)
    return text


def check(reply):
    assert reply["ok"], reply
    (body,) = reply["bodies"]
    return body["import"]["volume_check"], body


def test_a_sound_solid_passes_whatever_its_unit(worker):
    for name in ("box_mm.step", "box_inch.step"):
        text = (DATA / name).read_text(encoding="utf-8")
        found, body = check(cad_replay.replay(imported(name, text)))
        assert found["exceeds"] is False and found["ratio"] < 1e-9, found
        assert found["volume_mm3"] == pytest.approx(body["measure"]["volume"], rel=1e-12)


def test_a_face_off_its_edges_is_warned_and_opened_as_it_is(worker):
    """Ratio 2.5: kernel 1015 mm3, display 1000 mm3, bound 6 mm3 (the cube's 600 mm2 times 0.01 mm)."""
    found, body = check(cad_replay.replay(imported("s8_box_face_lift.step", face_lift())))
    assert found["exceeds"] is True
    assert found["ratio"] == pytest.approx(2.5, rel=1e-9)
    assert found["volume_mm3"] == pytest.approx(1015.0, rel=1e-12)
    assert found["mesh_volume_mm3"] == pytest.approx(1000.0, rel=1e-12)
    assert found["bound_mm3"] == pytest.approx(6.0, rel=1e-12)
    # the body is the one the file gives
    assert body["measure"]["volume"] == pytest.approx(1015.0, rel=1e-12)


def test_a_solid_that_is_not_closed_is_not_checked(worker):
    """An open import taken over by a repair: the import's check says why it could not be read."""
    text = (DATA / "box_missing_face.step").read_text(encoding="utf-8")
    doc = imported("box_missing_face.step", text)
    doc["commands"].append({"op": "repair", "id": "repair4", "body": "body3", "gap_mm": 0.001, "short_edge_mm": 0,
                            "sliver_mm": 0, "patch_holes": True})
    reply = cad_replay.replay(copy.deepcopy(doc))
    if not reply["ok"]:
        pytest.fail(f"the repaired box did not replay: {reply}")
    assert reply["bodies"][0]["import"]["volume_check"] == {"checked": False, "reason": "open"}


def test_the_listing_gives_the_same_check_before_the_import(worker):
    """Studio can warn in its import dialog: each listed solid carries the check the import will give, the same numbers."""
    text = face_lift()
    (solid, *_) = cad_replay.step_list("s8_box_face_lift.step", text)["solids"]
    found, _ = check(cad_replay.replay(imported("s8_box_face_lift.step", text)))
    assert solid["volume_check"] == found and found["exceeds"] is True
