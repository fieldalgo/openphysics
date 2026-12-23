# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Imported solids at the ends of the range the CAD kernel measures: the exact volume, or a refusal of the import.

The files are the 20 x 10 x 5 mm box of the test data (1000 mm^3) with its coordinates scaled in the text, so its
volume is 1000 times the cube of the scale.
"""
import re
from pathlib import Path

import cad_worker
import pytest

pytest.importorskip("fastapi")
from simcase.studio import cad_replay

BOX = (Path(__file__).parent / "data" / "cad_step" / "box_mm.step").read_text(encoding="utf-8")
ITEM = int(re.search(r"#(\d+)=MANIFOLD_SOLID_BREP", BOX)[1])


def scaled(k):
    def lengths(match):
        return match[1] + ",".join(repr(float(x) * k).upper() for x in match[2].split(",")) + match[3]
    text = re.sub(r"(=CARTESIAN_POINT\('[^']*',\()([^)]*)(\))", lengths, BOX)
    return re.sub(r"(=VECTOR\('[^']*',#\d+,)([^)]*)(\))", lengths, text)


def replayed(text):
    solid = cad_replay.step_list("a.step", text)["solids"][0]
    assert solid["item"] == ITEM and solid["closed"] is True
    sha256, size = cad_replay.text_digest(text)
    return cad_replay.replay({
        "format": "openphysics-cad", "version": 7, "name": "extent", "unit": "mm", "next_id": 3,
        "files": [{"id": "file1", "name": "a.step", "sha256": sha256, "bytes": size, "text": text}],
        "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
        "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2", "item": ITEM,
                      "occurrence": solid["occurrence"]}]})


@pytest.fixture(autouse=True)
def worker(monkeypatch):
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")


@pytest.mark.parametrize("scale", [1e-4, 1.0, 5e4])
def test_a_solid_from_half_a_micrometre_to_a_kilometre_imports_to_its_exact_volume(scale):
    reply = replayed(scaled(scale))
    assert reply["ok"] is True, reply
    assert reply["bodies"][0]["measure"]["volume"] == pytest.approx(1000 * scale**3, rel=1e-9)


@pytest.mark.parametrize("scale", [1e-6, 1e6])
def test_a_solid_the_kernel_cannot_measure_is_refused_as_an_import(scale):
    """It was CAD_EXTRUDE without a reason, which Studio words as an extrusion that cannot be built."""
    reply = replayed(scaled(scale))
    assert (reply["ok"], reply["code"], reply["params"]["reason"], reply["params"]["body"]) == (
        False, "CAD_IMPORT", "unmeasured", "body2"), reply
