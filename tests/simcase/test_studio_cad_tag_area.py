# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The exact area of a PLC tag is the area of every face it covers (stage 5d2).

cad_mesh bounds a body's mesh volume by 1e-6 V + the sum over its curved tags of the tag's exact area
times its deviation_mm, and reports each boundary's exact area (cad_area_mm2) beside its mesh area.
A sweep's side along a path of lines and arcs is one face per segment, all with the sweep's one
reference (c9_sweep_bend: a tube along a line, a quarter arc and a line, three faces, 125.66 +
197.39 + 125.66 mm²), and its PLC tag covers them all. The exact area was the first such face's
alone, so the volume bound was 2.3 times too small there and the reported area was the bend's.

The first tests need no worker; the last needs OPENPHYSICS_CAD_WORKER and the compiled mesher, and
without them is skipped, not passed.
"""
import copy
import json
import math
import os
import shutil
from pathlib import Path

import pytest

from simcase.studio import cad_mesh


def solid(faces, contacts=()):
    return {"bodies": [{"id": "body4", "face_table": faces}], "contacts": list(contacts)}


def test_a_tag_on_several_faces_has_their_summed_area():
    tag = "body4/sweep3/sketch2/side/rim"
    faces = [{"reference": tag, "area_mm2": 125.0}, {"reference": tag, "area_mm2": 197.0},
             {"reference": "body4/sweep3/sketch2/start", "area_mm2": 12.5},
             {"reference": tag, "area_mm2": 125.0, "exposed_area_mm2": 100.0}]
    assert cad_mesh._exact_area(solid(faces), tag) == 125.0 + 197.0 + 100.0
    assert cad_mesh._exact_area(solid(faces), "body4/sweep3/sketch2/start") == 12.5


def test_a_face_without_a_reference_and_a_contact():
    faces = [{"area_mm2": 3.0}, {"reference": None, "area_mm2": 4.0}]
    assert cad_mesh._exact_area(solid(faces), "?body4/1") == 4.0
    contact = {"tag": "~body3|body4", "area_mm2": 7.0}
    assert cad_mesh._exact_area(solid(faces, [contact]), "~body3|body4") == 7.0


def test_an_unknown_tag_is_an_error():
    with pytest.raises(ValueError):
        cad_mesh._exact_area(solid([{"reference": "body4/a", "area_mm2": 1.0}]), "body4/b")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def test_the_bent_sweep_reports_its_whole_side(native):
    """c9_sweep_bend at h 2: the side's reported exact area is the tube of length 20 + 5 pi, 2 pi r
    (20 + 5 pi) with r = 2, not the bend's quarter torus alone (10 pi^2)."""
    cases = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(copy.deepcopy(cases["fixtures"]["c9_sweep_bend"]), 2.0, None, jobs=Jobs())
    assert reply["ok"], reply
    side = next(b for b in reply["boundaries"] if b["name"].endswith("/side/rim"))
    assert side["cad_area_mm2"] == pytest.approx(4 * math.pi * (20 + 5 * math.pi), rel=1e-6)
