# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A narrow free-form band shaped as a cylinder is laid on the lattice of the cylinder fitted to it, each point on
its own surface (the public NIST FTC-07 e2 face 6691: a fillet of radius about 0.43 mm stored as a B-spline, 232 mm
long and 0.4 mm wide, laid in 154 triangles down to 0.56 degrees, which left flat tetrahedra).

The part: the profile of FTC-07 face 730 (2.225 mm wide, 1 mm high at its left, its top rising at 2 degrees, its
top-right corner rounded by a fillet of radius 0.15 mm) lofted to a copy of itself 232.166 mm away. A loft makes every
side a B-spline face, so the fillet is a free-form band shaped as a cylinder, its kernel triangles down to 0.93
degrees. The reference volume is the kernel's own. The test needs the CAD worker; without it it is skipped, not passed.
"""
import copy
import json
import subprocess

import pytest
import cad_worker

from simcase.studio import cad_replay

L, RF, H = 232.166, 0.15, 20.32


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def document():
    import test_studio_cad_plane_band as band
    saved = band.RF
    band.RF = RF
    try:
        strip = band.document()
    finally:
        band.RF = saved
    sketch = next(c for c in strip["commands"] if c["op"] == "sketch")

    def copy_of(tag, plane):
        sk = copy.deepcopy(sketch)
        sk["id"], sk["plane"] = f"sketch{tag}", plane
        names = {p["id"]: f"{p['id']}{tag}" for p in sk["points"]}
        for p in sk["points"]:
            p["id"] = names[p["id"]]
        for ln in sk["lines"]:
            ln["start"], ln["end"], ln["id"] = names[ln["start"]], names[ln["end"]], f"{ln['id']}{tag}"
        for ar in sk["arcs"]:
            ar["center"], ar["start"], ar["end"], ar["id"] = names[ar["center"]], names[ar["start"]], names[ar["end"]], f"{ar['id']}{tag}"
        for c in sk["constraints"]:
            c["point"], c["id"] = names[c["point"]], f"{c['id']}{tag}"
        return sk

    doc = {"format": "openphysics-cad", "version": 9, "name": "Loft band", "unit": "mm", "next_id": 6, "files": [],
           "workplanes": [{"id": "wp2", "origin": [0, 0, L], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}],
           "commands": [copy_of(1, "XY"), copy_of(3, "wp2"),
                        {"op": "loft", "id": "loft4", "body": "body5", "operation": "new",
                         "sections": [{"sketch": "sketch1"}, {"sketch": "sketch3"}]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def test_a_narrow_free_form_band_shaped_as_a_cylinder_is_laid_on_its_lattice(worker):
    """At h 20.32 with the default curve tolerance (0.1 mm) the fillet, a free-form face, is laid on the lattice of
    the cylinder fitted to it (fitted radius 0.150001, largest residual 0.00056 mm): sampling "lattice", surface still
    "other", smallest angle at least the lattice's 15 degrees (5,442 triangles at 22.6; the worker before: 436 at
    0.56), its points within the curve tolerance of the face (deviation_mm, measured on the face itself). The part
    meshes, its volume under the kernel's within 1e-2."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc = document()
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    ref = replay["bodies"][0]["measure"]["volume"]
    out = json.loads(subprocess.run([worker, "--plc", f"--h-mm={H}"], input=json.dumps(doc).encode(),
                                    capture_output=True, timeout=600, check=True).stdout)
    assert out["ok"], out
    fillet = next(c for c in out["plc"]["curved"] if c["tag"].endswith("/fil1"))
    assert fillet["surface"] == "other"
    assert fillet["sampling"] == "lattice", fillet
    assert fillet["min_angle_deg"] >= 15.0, fillet
    assert fillet["deviation_mm"] <= 0.1, fillet
    stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": H}).json().get("stats")
    assert stats, "refused"
    assert ref * (1 - 1e-2) < stats["volume_mm3"] < ref


def test_a_band_the_gates_leave_is_sampled_as_before(worker):
    """The fitted layout and its cap on the band's edges reach nothing else: the same loft with a fillet of radius
    0.4318 mm, whose kernel triangles are at 2.66 degrees (over the gate of 1.5), keeps its fillet on the version 6
    sampling ("projection") with no side under its triangles' own refinement capped (its longest side 7.26 mm, as the
    size refines it); and the extruded strip of test_studio_cad_plane_band, whose fillet is a true cylinder, keeps
    the cylinder's own lattice (surface "cylinder", smallest angle at least 15 degrees)."""
    import numpy as np
    import test_studio_cad_plane_band as band
    global RF
    saved = RF
    RF = 0.4318
    try:
        doc = document()
    finally:
        RF = saved
    out = json.loads(subprocess.run([worker, "--plc", f"--h-mm={H}"], input=json.dumps(doc).encode(),
                                    capture_output=True, timeout=600, check=True).stdout)
    assert out["ok"], out
    plc = out["plc"]
    fillet = next(c for c in plc["curved"] if c["tag"].endswith("/fil1"))
    assert fillet["sampling"] == "projection", fillet
    p = np.asarray(plc["vertices_mm"])
    tris = [f[0] for f, t in zip(plc["facets"], plc["tags"]) if t == fillet["tag"]]
    longest = max(float(np.linalg.norm(p[t[(k + 1) % 3]] - p[t[k]])) for t in tris for k in range(3))
    assert longest > 1.0, longest
    strip = json.loads(subprocess.run([worker, "--plc", f"--h-mm={H}"], input=json.dumps(band.document()).encode(),
                                      capture_output=True, timeout=600, check=True).stdout)
    cylinder = next(c for c in strip["plc"]["curved"] if c["tag"].endswith("/fil"))
    assert cylinder["surface"] == "cylinder" and cylinder["sampling"] == "lattice", cylinder
    assert cylinder["min_angle_deg"] >= 15.0, cylinder
