# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A spline face the kernel reads as a torus lying off the face by more than the curve tolerance is sampled on its
spline (cad_document_v16.md section 11, a torus the kernel fits loosely): the model meshes, and the PLC's `curved`
lists the face with the kernel's kind, `torus`, sampling `projection`, its deviation from the spline within the
tolerance. A spline the kernel fits within the tolerance stays on its torus.

The face: a quarter-torus band (R 200 mm) written as a bicubic spline with a slightly elliptic section, semi-axes 20
and 20.014 mm (cad_spline_band.py), closed by two planar caps. The kernel reads it as a torus 0.028 mm off the band at
its fitted points; at a curve tolerance of 0.02 mm the worker refused it before, its samples off that torus (NIST
CTC-02 AP242 e2, face 2893, the public case: 0.1308 mm off at the default 0.1 mm). The tests need the CAD worker;
without it they are skipped, not passed.
"""
import json
import subprocess

import pytest
import cad_spline_band
import cad_worker


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def band(b):
    text, solid = cad_spline_band.step_text(b=b)
    return {"format": "openphysics-cad", "version": 16, "name": "band", "unit": "mm", "next_id": 4, "workplanes": [],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": [],
            "files": [cad_spline_band.file_entry("file1", text)],
            "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid,
                          "occurrence": [0], "surfaces": "analytic"}]}


def plc(worker, doc, tolerance):
    out = subprocess.run([worker, "--plc", "--h-mm=20", f"--curve-tolerance-mm={tolerance}"],
                         input=json.dumps(doc).encode(), capture_output=True, timeout=600, check=True)
    return json.loads(out.stdout)


def band_face(reply):
    table = reply["bodies"][0]["face_table"]
    face = next(f for f in table if f["surface"] not in ("plane",))
    curved = next(c for c in reply["plc"]["curved"] if c["tag"] == face["reference"])
    return face, curved


def test_a_spline_the_kernel_fits_loosely_as_a_torus_meshes_on_its_spline(worker):
    reply = plc(worker, band(20.014), 0.02)
    assert reply.get("ok") is not False, reply
    face, curved = band_face(reply)
    assert face["surface"] == "torus"                       # the kernel's kind, in the face table
    assert curved["surface"] == "torus" and curved["sampling"] == "projection"
    assert curved["deviation_mm"] <= 0.02


def test_a_spline_the_kernel_fits_within_the_tolerance_stays_on_its_torus(worker):
    reply = plc(worker, band(20.0), 0.02)
    assert reply.get("ok") is not False, reply
    face, curved = band_face(reply)
    assert face["surface"] == "torus" and curved["surface"] == "torus"
    assert curved["sampling"] == "lattice"
