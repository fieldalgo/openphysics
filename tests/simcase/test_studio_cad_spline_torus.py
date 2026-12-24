# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A spline face the kernel reads as a torus lying off the face by more than the curve tolerance is sampled on its
spline (cad_document_v16.md section 11, a torus the kernel fits loosely): the model meshes, and the PLC's `curved`
lists the face with the kernel's kind, `torus`, sampling `projection`, its deviation from the spline within the
tolerance. A spline the kernel fits within the tolerance stays on its torus.

The face: a quarter-torus band (R 200 mm) written as a bicubic spline with a slightly elliptic section, semi-axes 20
and 20.014 mm (cad_spline_band.py), closed by two planar caps. The kernel reads it as a torus 0.028 mm off the band at
its fitted points; at a curve tolerance of 0.02 mm the worker refused it before, its samples off that torus (NIST
CTC-02 AP242 e2, face 2893, the public case: 0.1308 mm off at the default 0.1 mm). A contact on such a face is
either shared (the enclosure of section 6.1 around the band, one operation) or refused `contact` (a plate cut by a
second import of the band, the band in the hole): no silent mesh of two independent copies. On a band the kernel fits within the tolerance the same plate shares the
torus face; the plate's top edge across it, which the two bodies compute apart (up to 5.8e-5 mm), is sampled once.
The tests need the CAD worker; without it they are skipped, not passed.
"""
import json
import subprocess

import pytest
import cad_enclosure_docs as E
import cad_spline_band
import cad_worker


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def band(b, *more):
    text, solid = cad_spline_band.step_text(b=b)
    imported = {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid, "occurrence": [0],
                "surfaces": "analytic"}
    commands = [imported] + [command(imported) for command in more]
    return {"format": "openphysics-cad", "version": 16, "name": "band", "unit": "mm", "next_id": 200 if more else 4,
            "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": [],
            "files": [cad_spline_band.file_entry("file1", text)], "commands": commands}


def enclosure(imported):
    return {"op": "enclosure", "id": "enclosure50", "body": "body51", "around": ["body3"], "shape": "box", "margin": 5}


def second_import(imported):
    return dict(imported, id="import20", body="body21")


def plate_cut_by_second_import():
    """A 100 x 260 x 10 mm plate across the band's outer half, cut by body21, the band (body3) left in the hole."""
    return [E.rect("s22", "XY", 150, -10, 250, 250, "B"), E.ext("e23", "s22", "body24", "new", 10),
            {"op": "boolean", "id": "b25", "body": "body24", "operation": "cut", "tools": ["body21"]}]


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


def test_a_contact_on_a_loosely_fitted_torus_made_by_an_enclosure_is_shared(worker):
    """Section 6.3, one operation: the enclosure's inner face is the kernel cut's copy of the band, so the face is one
    face of both bodies, sampled on its spline once."""
    reply = plc(worker, band(20.014, enclosure), 0.02)
    assert reply.get("ok") is not False, reply
    curved = [c for c in reply["plc"]["curved"] if c["surface"] == "torus"]
    assert [(c["tag"], c["sampling"]) for c in curved] == [("~body3|body51", "projection")]
    assert curved[0]["deviation_mm"] <= 0.02


def test_a_contact_on_a_loosely_fitted_torus_between_independent_bodies_is_refused(worker):
    """Section 6.3: the plate's hole is a second import's copy of the band, not the band's own face; on a face sampled
    on its spline that contact is refused `contact`, naming both bodies, the face and how far the torus lies off it. A curve
    tolerance above that distance, as the refusal asks for, samples the face on its torus, and the model meshes."""
    doc = band(20.014, second_import)
    doc["commands"] += plate_cut_by_second_import()
    out = subprocess.run([worker, "--plc", "--h-mm=20", "--curve-tolerance-mm=0.02"], input=json.dumps(doc).encode(),
                         capture_output=True, timeout=600)
    reply = json.loads(out.stdout)
    params = reply.get("params")
    distance = params.pop("distance_mm")
    assert (reply.get("ok"), reply.get("code"), params) == (
        False, "CAD_MESH_UNSUPPORTED", {"reason": "contact", "bodies": ["body3", "body24"], "cause": "loose_torus",
                                        "face": "body3/import2/face/412", "tolerance_mm": 0.02})
    assert 0.0275 < distance < 0.0285                       # 0.028 mm at the kernel's fitted points (module docstring)
    meshed = plc(worker, doc, 0.03)
    assert meshed.get("ok") is not False, meshed
    assert [c["surface"] for c in meshed["plc"]["curved"] if c["tag"] == "~body3|body24"] == ["torus"]


def test_a_contact_on_a_loosely_fitted_torus_in_the_hole_its_copy_cut_is_shared(worker):
    """Section 6.3: a block cut with a second import of the band, the band wholly inside it. The two imports are one solid to
    the last bit, so the hole's wall is the band's face, sampled on its spline once."""
    doc = band(20.014, second_import)
    doc["workplanes"] = [E.wp(30, -30)]
    doc["commands"] += [E.rect("s22", "wp30", -10, -10, 250, 250, "B"), E.ext("e23", "s22", "body24", "new", 60),
                        {"op": "boolean", "id": "b25", "body": "body24", "operation": "cut", "tools": ["body21"]}]
    reply = plc(worker, doc, 0.02)
    assert reply.get("ok") is not False, reply
    curved = [c for c in reply["plc"]["curved"] if c["surface"] == "torus"]
    assert [(c["tag"], c["sampling"]) for c in curved] == [("~body3|body24", "projection")]
    assert curved[0]["deviation_mm"] <= 0.02
    # the whole surface of the band is the contact
    table = next(b for b in reply["bodies"] if b["id"] == "body3")["face_table"]
    assert abs(reply["contacts"][0]["area_mm2"] / sum(f["area_mm2"] for f in table) - 1) < 1e-9


def test_a_plate_cut_by_a_well_fitted_torus_shares_its_edge_samples(worker):
    """The well-fitted band in a plate cut by its second import: the contact on the torus is meshed (an analytic face),
    and the plate's top edge across the band is one row of samples for both bodies, so neither face has a needle
    triangle there. With that edge sampled twice the band's face was refused `surface`, at 1.3e-5 degrees."""
    doc = band(20.0, second_import)
    doc["commands"] += plate_cut_by_second_import()
    reply = plc(worker, doc, 0.02)
    assert reply.get("ok") is not False, reply
    curved = {c["tag"]: c for c in reply["plc"]["curved"]}
    assert sorted(curved) == ["body3/import2/face/412", "~body3|body24"]
    for c in curved.values():
        assert c["surface"] == "torus" and c["sampling"] == "lattice"
        assert c["min_angle_deg"] > 10
