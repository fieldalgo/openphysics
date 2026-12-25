# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The import's cone apex fix (cad_document_v16.md section 4.11), where it does not apply.

The import sets a cone's apex rows onto its apex by itself, and opens the solid valid, only when all three hold:
- the solid fails only the kernel's cone apex tests (SMLib's pole test, SmSurface #5, and the generating-curve test,
  SmSurfOfRevolution #10, on cones);
- every row it moves lies within 0.001 mm of the apex;
- the fixed body passes the whole check.
The worker's unit tests show it applying, on a cone whose net was cut short of its apex. This file's cone fails the
pole test as NIST STC-07's cones do: a 10 mm cone whose surface is cut 2.4e-5 mm short of its tip, with an accuracy of
0.001 mm. Setting the row onto the apex leaves its seam edge ending off the tip (SmFace #31), so the fix does not
pass the whole check. Such a solid is listed, refused and accepted exactly as before the fix existed.
The test needs the CAD worker; without it it is skipped, not passed.
"""
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"
POLE = "Bad Surf Pole Approximation: Surface is close to singular at boundary - should be tightened to exactly singular"


@pytest.fixture(scope="module")
def worker():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")


def document(text, accept=False):
    (solid,) = cad_replay.step_list("cone_near_apex.step", text)["solids"]
    sha, size = cad_replay.text_digest(text)
    command = {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
               "occurrence": solid["occurrence"]}
    if accept:
        command["accept"] = "kernel_check"
    return {"format": "openphysics-cad", "version": 16, "name": "Import", "unit": "mm", "next_id": 10,
            "files": [{"id": "file1", "name": "cone_near_apex.step", "sha256": sha, "bytes": size, "text": text}],
            "workplanes": [], "commands": [command], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "studies": []}


def test_a_cone_the_apex_fix_cannot_make_valid_is_listed_refused_and_accepted_as_before(worker):
    text = (DATA / "cone_near_apex.step").read_text(encoding="utf-8")
    (solid,) = cad_replay.step_list("cone_near_apex.step", text)["solids"]
    # listed: acceptable for the pole test alone, with no apex fix and no hand-over
    assert "apex_fixed" not in solid and "hand_over" not in solid, solid
    assert solid["acceptable"]["tests"] == [{"class": "SmSurface", "number": 5, "label": POLE, "count": 1}]
    # imported without `accept`: refused `invalid` for that test
    refused = cad_replay.replay(document(text))
    assert refused["ok"] is False and refused["code"] == "CAD_IMPORT", refused
    assert refused["params"]["reason"] == "invalid" and refused["params"]["checks"] == ["smlib"], refused["params"]
    assert "SmSurface::Test #5 Bad Surf Pole Approximation" in refused["params"]["message"]
    # imported with `accept`: accepted as read, and the import entry has no apex fix
    accepted = cad_replay.replay(document(text, accept=True))
    assert accepted["ok"], accepted
    (body,) = accepted["bodies"]
    assert body["accepted"] == solid["acceptable"]["tests"]
    assert "apex_fixed" not in body["import"], body["import"]
