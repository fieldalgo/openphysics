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
import json
import math
import re
import subprocess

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


# NIST FTC-07 face 1889's torus: its axis and centre (mm)
FTC07_AXIS = (0.000484, 0.262104, 0.965039)
FTC07_CENTRE = (149.345791, -1.858005, -110.606352)


def turned(text):
    """STEP text with every 3D point and direction turned by the rotation taking +y to FTC-07's torus axis
    (about y x axis), and the points then moved by FTC-07's torus centre; 2D parameter-space points are kept."""
    n = math.sqrt(sum(x * x for x in FTC07_AXIS))
    ax = [x / n for x in FTC07_AXIS]
    k = [ax[2], 0.0, -ax[0]]
    s = math.sqrt(sum(x * x for x in k))
    k = [x / s for x in k]
    c = ax[1]

    def rot(v):
        kv = [k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0]]
        kd = sum(k[i] * v[i] for i in range(3))
        return [v[i] * c + kv[i] * s + k[i] * kd * (1 - c) for i in range(3)]

    def sub(m, move):
        v = [float(x) for x in m.group(3).split(",")]
        if len(v) != 3:
            return m.group(0)
        v = rot(v)
        if move:
            v = [v[i] + FTC07_CENTRE[i] for i in range(3)]
        return f"{m.group(1)}('{m.group(2)}',({','.join(repr(x) for x in v)}))"

    text = re.sub(r"(CARTESIAN_POINT)\('([^']*)',\(([^()]*)\)\)", lambda m: sub(m, True), text)
    return re.sub(r"(DIRECTION)\('([^']*)',\(([^()]*)\)\)", lambda m: sub(m, False), text)


def test_a_spindle_torus_face_on_a_tilted_axis_meshes(worker):
    """The 90-degree part (arc 60 to 100), exported to STEP, turned onto FTC-07 face 1889's torus axis and moved to
    its centre, then imported: its torus face is laid as on the y axis, at the same accuracy."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    exported = json.loads(subprocess.run([worker, "--step-export"], input=json.dumps(document(90, 60, 100)).encode(),
                                         capture_output=True, timeout=600, check=True).stdout)
    text = turned(next(v for v in exported.values() if isinstance(v, str) and v.startswith("ISO-10303")))
    listing = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                        capture_output=True, timeout=600, check=True).stdout)
    solid = listing["solids"][0]
    sha256, size = cad_replay.text_digest(text)
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Tilted", "unit": "mm", "next_id": 4,
                                   "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
                                   "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                                                   "item": solid["item"], "occurrence": solid["occurrence"]}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    doc = upgraded["document"]
    ref = exact(90, 60, 100)
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    assert replay["bodies"][0]["measure"]["volume"] == pytest.approx(ref, rel=1e-9)
    assert [f["surface"] for f in replay["bodies"][0]["face_table"]].count("torus") == 1
    errors = []
    for h in (1.0, 0.5):
        stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": h}).json().get("stats")
        assert stats, h
        assert stats["volume_mm3"] < ref
        errors.append((ref - stats["volume_mm3"]) / ref)
    assert errors[0] < 2e-2, errors
    assert errors[0] / errors[1] > 3, errors
