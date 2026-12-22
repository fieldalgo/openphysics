# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stage 8b: IGES files read through the pinned kernel's STEP translation (tools/studio_cad/iges.rs).

The files are written here card by card (cad_iges_cards.py), so each value has an independent
reference: a box's volume and area from its sides, an inch box from 25.4 mm, a translated box's
extent from the 124 transform, and each face of the imported solid from the plane of the 510 entry
it is named after. The refusals (Compressed ASCII, a model space scale other than 1) and the conic
arcs of form 0 are the worker's own checks before the kernel's translation.

The tests need the pinned CAD worker (OPENPHYSICS_CAD_WORKER); without it they are skipped.
"""
import copy
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from cad_iges_cards import box, sewn_box  # noqa: E402

from simcase.studio import cad_replay  # noqa: E402


def worker_path():
    return os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")


@pytest.fixture
def worker():
    path = worker_path()
    if not path:
        pytest.skip("Pinned CAD worker required")
    return path


def iges_list(worker, text):
    raw = json.dumps(dict(protocol=8, text=text)).encode()
    done = subprocess.run([worker, "--iges-list"], input=raw, capture_output=True, timeout=600, check=True)
    return json.loads(done.stdout)


def document(text, item, occurrence, name="box.igs"):
    sha256, size = cad_replay.text_digest(text)
    return {"format": "openphysics-cad", "version": 7, "name": "IGES box", "unit": "mm", "next_id": 3,
            "files": [{"id": "file1", "name": name, "sha256": sha256, "bytes": size, "text": text}],
            "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2", "item": item,
                          "occurrence": occurrence}]}


def test_a_box_lists_as_one_solid_named_by_its_186(worker):
    text, made = box()
    reply = iges_list(worker, text)
    assert reply["ok"] and reply["format"] == "iges", reply
    [solid] = reply["solids"]
    assert (solid["item"], solid["naming"], solid["faces"], solid["closed"]) == (made["solid"], "de", 6, True)
    # names keeps --step-list's meaning: the product names along the solid's path, as many as its occurrence
    assert isinstance(solid["names"], list) and all(isinstance(n, str) for n in solid["names"])
    assert len(solid["names"]) == len(solid["occurrence"])
    assert solid["unit"] == "mm"
    assert solid["measure"]["volume"] == pytest.approx(20 * 10 * 5, rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(2 * (20 * 10 + 10 * 5 + 5 * 20), rel=1e-12)


def test_an_inch_box_is_read_in_millimetres(worker):
    text, _ = box(size=(2.0, 1.0, 0.5), units="in")
    [solid] = iges_list(worker, text)["solids"]
    assert solid["measure"]["volume"] == pytest.approx(2.0 * 1.0 * 0.5 * 25.4 ** 3, rel=1e-12)


def test_a_transformed_box_is_placed_by_its_124(worker):
    text, _ = box(translate=(100.0, -20.0, 3.0))
    [solid] = iges_list(worker, text)["solids"]
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["bbox"]["min"] == pytest.approx([100.0, -20.0, 3.0], abs=1e-9)
    assert solid["measure"]["bbox"]["max"] == pytest.approx([120.0, -10.0, 8.0], abs=1e-9)


def test_a_model_space_scale_other_than_1_is_refused(worker):
    text, _ = box(scale=2.0)
    reply = iges_list(worker, text)
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_IMPORT", {"reason": "units", "scale": 2.0})


def test_a_compressed_ascii_file_is_refused(worker):
    text, _ = box(first_letter="C")
    reply = iges_list(worker, text)
    assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_IMPORT", {"reason": "format", "format": "iges", "form": "compressed"})


def test_a_mirroring_or_scaling_transform_is_refused(worker):
    """v16 section 4.6: placements are proper rigid motions; a 124 that mirrors (determinant -1) or scales is
    CAD_IMPORT placement, as section 4.2's."""
    for rotation, det, scale in [(((-1, 0, 0), (0, 1, 0), (0, 0, 1)), -1.0, [1.0, 1.0, 1.0]),
                                 (((2, 0, 0), (0, 1, 0), (0, 0, 1)), 2.0, [2.0, 1.0, 1.0])]:
        text, _ = box(rotation=rotation)
        reply = iges_list(worker, text)
        assert (reply["ok"], reply["code"]) == (False, "CAD_IMPORT"), reply
        assert reply["params"] == {"reason": "placement", "occurrence": None, "determinant": det, "scale": scale}


def test_a_rotated_box_keeps_its_measures(worker):
    """A quarter turn about z (a proper rigid motion) is read: the box's extent turns with it."""
    text, _ = box(rotation=((0, -1, 0), (1, 0, 0), (0, 0, 1)))
    [solid] = iges_list(worker, text)["solids"]
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["bbox"]["min"] == pytest.approx([-10.0, 0.0, 0.0], abs=1e-9)
    assert solid["measure"]["bbox"]["max"] == pytest.approx([0.0, 20.0, 5.0], abs=1e-9)


@pytest.mark.parametrize("units, name", [("mm", "mm"), ("in", "in"), ("m", "m")])
def test_each_solid_gives_the_unit_it_was_read_in(worker, units, name):
    text, _ = box(units=units)
    [solid] = iges_list(worker, text)["solids"]
    assert solid["unit"] == name


def test_conic_arcs_of_form_0_take_the_form_of_their_coefficients(worker):
    """B^2 - 4AC below, above and at 0: an ellipse (form 1), a hyperbola (2) and a parabola (3)."""
    text, made = box(conics=[(1.0, 0.0, 1.0), (1.0, 0.0, -1.0), (1.0, 2.0, 1.0)])
    reply = iges_list(worker, text)
    forms = [w for w in reply["warnings"] if "conic arc of form 0" in w]
    first = made["solid"] + 2
    assert forms == [f"IGES DE {first}: conic arc of form 0 read as form 1",
                     f"IGES DE {first + 2}: conic arc of form 0 read as form 2",
                     f"IGES DE {first + 4}: conic arc of form 0 read as form 3"]
    assert reply["solids"][0]["closed"]


@pytest.mark.parametrize("order", [None, (5, 3, 0, 4, 1, 2)], ids=["listed", "shuffled"])
def test_each_face_is_named_by_its_510(worker, order):
    """The shell's face list in another order: each face still carries the DE of the 510 it came from,
    told by its centroid lying on that face's plane (a coordinate of 0 or the side length)."""
    text, made = box(order=order)
    [solid] = iges_list(worker, text)["solids"]
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"]))
    assert result["ok"], result
    faces = cad_replay.faces_of(result)
    assert len(faces) == 6
    size = (20.0, 10.0, 5.0)
    named = {}
    for face in faces:
        de = int(face["reference"].rsplit("/", 1)[-1])
        normal = made["faces"][de]
        axis = max(range(3), key=lambda k: abs(normal[k]))
        at = size[axis] if normal[axis] > 0 else 0.0
        assert face["centroid_mm"][axis] == pytest.approx(at, abs=1e-9), (de, normal, face)
        named[de] = face
    assert sorted(named) == sorted(made["faces"])


def test_the_same_box_from_step_and_from_iges_has_the_same_measures(worker):
    """The box written as STEP by the worker's own export and read back, against the IGES box."""
    text, _ = box()
    [solid] = iges_list(worker, text)["solids"]
    doc = document(text, solid["item"], solid["occurrence"])
    from_iges = cad_replay.replay(copy.deepcopy(doc))
    assert from_iges["ok"], from_iges
    exported = cad_replay.step_export(doc)
    assert exported["ok"], exported
    [step] = cad_replay.step_list("box.step", exported["text"])["solids"]
    m = from_iges["bodies"][0]["measure"]
    assert step["measure"]["volume"] == pytest.approx(m["volume"], rel=1e-12) == pytest.approx(1000.0, rel=1e-12)
    assert step["measure"]["area"] == pytest.approx(m["area"], rel=1e-12) == pytest.approx(700.0, rel=1e-12)


def test_a_body_sewn_from_trimmed_surfaces_keeps_the_translation_s_numbers(worker):
    """Six trimmed planes (144) and no B-rep: the kernel sews them into a closed shell, a solid of the box's
    measures. Such a body has no directory entry of its own: it is listed with its translation's item and
    "naming": "translation" (coordinator's decision, 2026-12-22: DE names for 186 solids only in the first
    version), against the 186 box's "de"; "names" stays the product names, as for STEP."""
    text, surfaces = sewn_box()
    reply = iges_list(worker, text)
    assert reply["ok"], reply
    [solid] = reply["solids"]
    assert (solid["naming"], solid["closed"], solid["faces"]) == ("translation", True, 6)
    assert isinstance(solid["names"], list) and len(solid["names"]) == len(solid["occurrence"])
    assert solid["item"] not in surfaces
    assert solid["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
    assert solid["measure"]["area"] == pytest.approx(700.0, rel=1e-12)
    result = cad_replay.replay(document(text, solid["item"], solid["occurrence"]))
    assert result["ok"], result
    assert result["bodies"][0]["measure"]["volume"] == pytest.approx(1000.0, rel=1e-12)
