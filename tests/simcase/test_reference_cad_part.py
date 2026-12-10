# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stored OCCT reference of the CAD stage 5 external STEP cases X1-X3.

The record (tests/simcase/reference_values/occt/cad_part_nist_step.json, written by
studies/cad_part_reference_values.py) holds, for three NIST test parts, the volume, area, bounding box,
centroid and face count OCCT reads from each solid. This module checks the record's provenance, that it
names the same files the corpus names (by SHA-256), that its thresholds are the registered ones, and
that OCCT agrees with the files' own structure and validation properties. ``compare_run`` is how a
runner compares the product's measures of one of those solids with the record.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference

ROOT = Path(__file__).resolve().parents[2]
RECORD_PATH = ROOT / "tests/simcase/reference_values/occt/cad_part_nist_step.json"
CORPUS = json.loads((ROOT / "tests/simcase/cad_part_cases.json").read_text(encoding="utf-8"))
REFERENCE = load_reference(ROOT / "tests/simcase/reference_values/occt/cad_part_nist_step.json")
TAU = {"volume_rel": 1e-5, "area_rel": 1e-5, "bbox_abs_mm": 1e-3}
CASES = ("X1", "X2", "X3")


def values(cid):
    return {k.split("_", 1)[1]: v for k, v in REFERENCE.arrays.items() if k.startswith(f"{cid}_")}


def compare_run(cid, solid):
    """Compare the product's measures of the case's solid ({volume, area, bbox, faces} in mm) with the
    record; returns the list of failures, empty when every quantity is within its threshold."""
    ref, fails = values(cid), []
    volume, area, bbox = float(ref["volume"][0]), float(ref["area"][0]), np.asarray(ref["bbox"][0])
    if abs(solid["volume"] - volume) > TAU["volume_rel"] * volume:
        fails.append(("volume", solid["volume"], volume))
    if abs(solid["area"] - area) > TAU["area_rel"] * area:
        fails.append(("area", solid["area"], area))
    if np.max(np.abs(np.asarray(solid["bbox"], dtype=float) - bbox)) > TAU["bbox_abs_mm"]:
        fails.append(("bbox", list(solid["bbox"]), bbox.tolist()))
    if solid["faces"] != int(ref["faces_occt"][0]):
        fails.append(("faces", solid["faces"], int(ref["faces_occt"][0])))
    return fails


def test_the_record_names_the_corpus_files_by_hash():
    files = REFERENCE.inputs["files"]
    assert set(files) == set(CASES)
    for cid in CASES:
        entry = files[cid]
        data = (ROOT / entry["path"]).read_bytes()
        assert hashlib.sha256(data).hexdigest() == entry["sha256"] and len(data) == entry["bytes"], cid
        case = next(c for c in CORPUS["cases"] if c["id"] == cid)
        fixture = CORPUS["fixtures"][case["start"]]
        assert [f["sha256"] for f in fixture["files"]] == [entry["sha256"]], cid


def test_the_thresholds_are_the_registered_ones():
    assert REFERENCE.inputs["tau"] == TAU == CORPUS["tolerances"]["external"]["tau"]


def test_provenance():
    record = REFERENCE.record
    assert record["consumers"] == ["tests/simcase/test_reference_cad_part.py"]
    ref = record["references"][0]
    assert ref["execution"] == "separate-process" and ref["independence"]["product_loaded"] is False
    assert "LGPL-2.1-only" in ref["license"]


@pytest.mark.parametrize("cid", CASES)
def test_occt_reads_one_solid_with_the_shell_of_the_file(cid):
    ref = values(cid)
    assert int(ref["solids"][0]) == 1
    assert int(ref["faces_occt"][0]) == REFERENCE.inputs["files"][cid]["shell_faces"][0]
    lo, hi = np.asarray(ref["bbox"][0][:3]), np.asarray(ref["bbox"][0][3:])
    assert np.all(hi > lo) and float(ref["volume"][0]) > 0 and float(ref["area"][0]) > 0


def test_ftc_11_box_is_the_drawing_s_envelope():
    """FTC-11 is a 63 mm disc, 3 mm thick, centred on the origin. OCCT's box is the exact one widened by its
    confusion tolerance (1e-7 mm), far inside the registered 1e-3 mm."""
    assert values("X1")["bbox"][0].tolist() == pytest.approx([-31.5, -31.5, -1.5, 31.5, 31.5, 1.5], abs=2e-7)


def test_occt_agrees_with_the_ctc_05_validation_properties():
    """CTC-05 carries the originating system's volume and area (in cubic and square inches)."""
    ref = values("X3")
    volume, area = 774.6912251592 * 25.4 ** 3, 1334.929190494 * 25.4 ** 2
    assert abs(float(ref["volume"][0]) - volume) / volume < TAU["volume_rel"] / 10
    assert abs(float(ref["area"][0]) - area) / area < TAU["area_rel"] / 10


def test_compare_run_accepts_the_reference_and_rejects_a_missing_face():
    ref = values("X2")
    solid = {"volume": float(ref["volume"][0]), "area": float(ref["area"][0]), "bbox": ref["bbox"][0].tolist(),
             "faces": int(ref["faces_occt"][0])}
    assert compare_run("X2", solid) == []
    assert [f[0] for f in compare_run("X2", {**solid, "faces": solid["faces"] - 1})] == ["faces"]
    assert [f[0] for f in compare_run("X2", {**solid, "volume": solid["volume"] * (1 + 2e-5)})] == ["volume"]
