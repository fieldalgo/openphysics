# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A narrow cone band beside a finely sampled neighbour, which its lattice lays with a triangle under the lattice's
smallest angle, is laid again: at its boundary's spacing, and then with its rims sampled alike
(cad_document_v9.md section 7; the public NIST FTC-07 face 657). Only such a face is laid again; a face laid
within the angle is laid as before.

The part, from FTC-07 face 657 (in inches there): a cone of half angle 2 degrees between radii 0.283427 and
0.280368 in (7.1990 and 7.1213 mm) along a generator of 0.0876467 in (2.2262 mm), with a fillet of radius 0.3 mm
below it, a quarter circle tangent to the axis plane; the profile is closed by lines to the y axis and revolved
about it by 45 degrees. The fillet's small radius samples the band's lower rim in pieces of 0.35 mm, against a
step of 2.4 mm across the band. The reference volume is Pappus's, pi times the integral of x^2 dy around the
profile (the fillet by Simpson's rule on 20000 intervals), times 45 / 360. The tests need the CAD worker;
without it they are skipped, not passed.
"""
import json
import math
import subprocess

import pytest
import cad_worker

from simcase.studio import cad_replay

IN = 25.4
R1, R2, L = 0.283427 * IN, 0.280368 * IN, 0.0876467 * IN
HGT = math.sqrt(L * L - (R1 - R2) ** 2)
RF, ANGLE = 0.3, 45.0


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def document():
    pts = {"o": (0, -RF), "f": (R1 - RF, -RF), "p": (R1, 0), "q": (R2, HGT), "t": (0, HGT), "c": (R1 - RF, 0)}
    cons = []
    for k, (x, y) in pts.items():
        cons += [{"id": f"{k}x", "kind": "coordinate", "point": k, "axis": "x", "value": x},
                 {"id": f"{k}y", "kind": "coordinate", "point": k, "axis": "y", "value": y}]
    # the arc ties its centre to its ends: the centre's height is not given
    cons = [c for c in cons if c["id"] != "cy"]
    sketch = {"op": "sketch", "id": "sketch1", "plane": "XY",
              "points": [{"id": k, "xy": [x + 0.003, y - 0.002]} for k, (x, y) in pts.items()],
              "lines": [{"id": "l1", "start": "o", "end": "f"}, {"id": "cone", "start": "p", "end": "q"},
                        {"id": "l3", "start": "q", "end": "t"}, {"id": "l4", "start": "t", "end": "o"}],
              "arcs": [{"id": "fil", "center": "c", "start": "f", "end": "p"}], "circles": [], "constraints": cons}
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Band", "unit": "mm", "next_id": 4,
                                   "files": [], "workplanes": [],
                                   "commands": [sketch, {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3",
                                                         "operation": "new", "axis": "y", "angle": ANGLE, "flip": False}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def exact(n=20000):
    c = R1 - RF
    f = lambda th: (c + RF * math.cos(th)) ** 2 * RF * math.cos(th)
    a, b = -math.pi / 2, 0.0
    hh = (b - a) / n
    arc = hh / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * hh) for i in range(1, n)))
    cone = HGT * (R1 * R1 + R1 * R2 + R2 * R2) / 3
    return math.pi * (arc + cone) * ANGLE / 360


@pytest.mark.parametrize("tolerance", [None, 0.01, 0.005])
def test_a_narrow_cone_band_under_a_fillet_meshes(worker, tolerance):
    """At h 20.3 (FTC-07's), at the default curve tolerance (0.1 mm) and at 0.01 and 0.005 mm: the band's rims
    are sampled alike (its upper rim no coarser than twice its lower, which the fillet samples finely) and the
    band is laid at twice its boundary's median piece, so its smallest angle is at least the lattice's 15
    degrees (it was 9.17, the file's refusal, and 6.44 and 9.11 at the finer tolerances) and the part meshes;
    the kernel's volume is Pappus's to 1e-9, and the mesh's lies under it within 1e-2."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc = document()
    ref = exact()
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    assert replay["bodies"][0]["measure"]["volume"] == pytest.approx(ref, rel=1e-9)
    args = [worker, "--plc", "--h-mm=20.3"] + ([f"--curve-tolerance-mm={tolerance}"] if tolerance else [])
    plc = json.loads(subprocess.run(args, input=json.dumps(doc).encode(), capture_output=True, timeout=600, check=True).stdout)
    band = next(c for c in plc["plc"]["curved"] if c["tag"].endswith("/side/cone"))
    assert band["sampling"] == "lattice"
    assert band["min_angle_deg"] >= 15.0, band
    request = {"doc": doc, "h_mm": 20.3, **({"curve_tolerance_mm": tolerance} if tolerance else {})}
    stats = TestClient(app).post("/api/model3d/cad/mesh", json=request).json().get("stats")
    assert stats, "refused"
    assert ref * (1 - 1e-2) < stats["volume_mm3"] < ref
