# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A face of a spindle torus (major radius R below the tube's r) is meshed on the torus lattice, on its outer sheet
where the distance from the axis stays positive (cad_document_v9.md section 7, stage 5d2; the public NIST FTC-07
face 1889 has R 1.4819, r 3.0518).

The part is a profile revolved about y: a cylinder of radius R + r cos(p1) from y = 0 to the arc's start, the
arc of radius r about (R, 0) from angle p1 to p2, then a line to the axis. R = 1.5 and r = 3, so the arc's
distance from the axis stays above 0 up to 120 degrees. The reference volume is Pappus's, pi times the integral
of x^2 dy around the profile, the arc's part by Simpson's rule on 200000 intervals. The tests need the CAD
worker; without it they are skipped, not passed.
"""
import math

import pytest
import cad_worker

from simcase.studio import cad_replay

R, r = 1.5, 3.0


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def profile(p1, p2):
    a, b = math.radians(p1), math.radians(p2)
    pts = {"o": (0, 0), "q": (R + r * math.cos(a), 0), "s": (R + r * math.cos(a), r * math.sin(a)),
           "e": (R + r * math.cos(b), r * math.sin(b)), "t": (0, r * math.sin(b)), "c": (R, 0)}
    cons = []
    for k, (x, y) in pts.items():
        cons += [{"id": f"{k}x", "kind": "coordinate", "point": k, "axis": "x", "value": x},
                 {"id": f"{k}y", "kind": "coordinate", "point": k, "axis": "y", "value": y}]
    # the arc ties its centre to its ends: the centre's height is not given
    cons = [c for c in cons if c["id"] != "cy"]
    return {"op": "sketch", "id": "sketch1", "plane": "XY",
            "points": [{"id": k, "xy": [x + 0.003, y - 0.002]} for k, (x, y) in pts.items()],
            "lines": [{"id": "l1", "start": "o", "end": "q"}, {"id": "l2", "start": "q", "end": "s"},
                      {"id": "l3", "start": "e", "end": "t"}, {"id": "l4", "start": "t", "end": "o"}],
            "arcs": [{"id": "arc", "center": "c", "start": "s", "end": "e"}], "circles": [], "constraints": cons}


def document(angle, p1, p2):
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Spindle", "unit": "mm", "next_id": 4,
                                   "files": [], "workplanes": [],
                                   "commands": [profile(p1, p2), {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3",
                                                                  "operation": "new", "axis": "y", "angle": angle, "flip": False}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def exact(angle, p1, p2, n=200000):
    a, b = math.radians(p1), math.radians(p2)
    x0 = R + r * math.cos(a)
    f = lambda p: (R + r * math.cos(p)) ** 2 * r * math.cos(p)
    hh = (b - a) / n
    arc = hh / 3 * (f(a) + f(b) + sum((4 if i % 2 else 2) * f(a + i * hh) for i in range(1, n)))
    return math.pi * (x0 * x0 * r * math.sin(a) + arc) * angle / 360


@pytest.mark.parametrize("angle, p1, p2", [(360, 60, 100), (90, 60, 100), (90, 60, 118), (90, -30, 100)])
def test_a_spindle_torus_face_meshes(worker, angle, p1, p2):
    """The kernel's volume is Pappus's to 1e-9; the torus face is laid (it was refused `surface`), and the mesh
    volume lies under the reference within 2e-2 at h 1, its error falling at least 3 times as h halves."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc = document(angle, p1, p2)
    ref = exact(angle, p1, p2)
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    body = replay["bodies"][0]
    assert body["measure"]["volume"] == pytest.approx(ref, rel=1e-9)
    assert any(f["reference"] == "body3/revolve2/sketch1/side/arc" and f["surface"] == "torus" for f in body["face_table"])
    errors = []
    for h in (1.0, 0.5):
        stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": h}).json().get("stats")
        assert stats, (angle, p1, p2, h)
        assert stats["volume_mm3"] < ref
        errors.append((ref - stats["volume_mm3"]) / ref)
    assert errors[0] < 2e-2, errors
    assert errors[0] / errors[1] > 3, errors
