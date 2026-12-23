# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A narrow planar band on its lattice, whose one long side a fillet of small radius samples finely, samples its
other long side at the band's width (the public NIST FTC-07 rd faces 1528, 6605, 6374, 1430, 6496, 6472 and 632 at
h 20.32: one side every 0.5 mm, the other every 17.5 mm, triangles down to 0.80 degrees with up to 38 sides at a point).

The part, from FTC-07 face 730 (a strip 2.225 mm wide and 232.166 mm long): a profile 2.225 mm wide and 1 mm high at
its left whose top rises at 2 degrees, its top-right corner rounded by a fillet of radius 0.4318 mm, extruded
232.166 mm along z. The top is a band tilted off every axis (on its plane's lattice, a thin wall with the bottom), its
right side the fillet's, sampled every 0.5 mm or so, its left side the line it shares with the plane x = 0. The
reference volume is the profile's area (a trapezoid less the fillet's corner) times the length. The test needs the
CAD worker; without it it is skipped, not passed.
"""
import json
import math
import subprocess

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_replay

W, H0, L, TILT, RF, H = 2.225, 1.0, 232.166, 2.0, 0.4318, 20.32


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def profile():
    """The profile's points: o, a along the bottom; b, c the fillet's ends about its centre m; t the top's left end."""
    ta, ca, sa = math.tan(math.radians(TILT)), math.cos(math.radians(TILT)), math.sin(math.radians(TILT))
    cx = W - RF
    cy = H0 + cx * ta - RF / ca
    return {"o": (0.0, 0.0), "a": (W, 0.0), "b": (W, cy), "c": (cx - RF * sa, cy + RF * ca), "t": (0.0, H0), "m": (cx, cy)}


def document():
    pts = profile()
    cons = []
    for k, (x, y) in pts.items():
        cons += [{"id": f"{k}x", "kind": "coordinate", "point": k, "axis": "x", "value": x},
                 {"id": f"{k}y", "kind": "coordinate", "point": k, "axis": "y", "value": y}]
    # the arc ties its centre to its ends: the centre's height is not given
    cons = [c for c in cons if c["id"] != "my"]
    sketch = {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [{"id": k, "xy": [x, y]} for k, (x, y) in pts.items()],
              "lines": [{"id": "l1", "start": "o", "end": "a"}, {"id": "side", "start": "a", "end": "b"},
                        {"id": "top", "start": "c", "end": "t"}, {"id": "l4", "start": "t", "end": "o"}],
              "arcs": [{"id": "fil", "center": "m", "start": "b", "end": "c"}], "circles": [], "constraints": cons}
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Strip", "unit": "mm", "next_id": 4,
                                   "files": [], "workplanes": [],
                                   "commands": [sketch, {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3",
                                                         "operation": "new", "depth": L, "flip": False}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def exact():
    """The profile's area by the shoelace formula over o, a, b, c, t, plus the fillet's segment (the arc b-c bulges out
    of the chord b-c by r^2 (theta - sin theta) / 2), times the length."""
    p = profile()
    ring = [p[k] for k in ("o", "a", "b", "c", "t")]
    area = 0.5 * sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1]))
    theta = math.radians(90.0 + TILT)
    return (area + RF * RF * (theta - math.sin(theta)) / 2) * L


def test_a_narrow_planar_band_beside_a_fillet_samples_its_straight_side_at_its_width(worker):
    """At h 20.32 the band's left side (x = 0, y = 1) is sampled in pieces of at most the band's width, the largest
    distance of its vertices from that side's line (1.78 mm), not of the size: 612 triangles, smallest angle 13.8
    degrees, at most 6 triangles at a point (the worker before: 481 triangles, 0.65 degrees, 37 at a point, the side
    in pieces of 17.5 mm). The kernel's volume is the reference to 1e-9, and the mesh's lies under it within 1e-2."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc = document()
    ref = exact()
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    assert replay["bodies"][0]["measure"]["volume"] == pytest.approx(ref, rel=1e-9)
    out = json.loads(subprocess.run([worker, "--plc", f"--h-mm={H}"], input=json.dumps(doc).encode(),
                                    capture_output=True, timeout=600, check=True).stdout)
    assert out["ok"], out
    plc = out["plc"]
    p = np.asarray(plc["vertices_mm"])
    tris = [f[0] for f, t in zip(plc["facets"], plc["tags"]) if t.endswith("/top")]
    assert len(tris) > 1 and all(len(t) == 3 for t in tris), "the band is not on its lattice"
    used = sorted({v for t in tris for v in t})
    width = max(math.hypot(p[v][0], p[v][1] - H0) for v in used)   # distance from the line x = 0, y = 1 (along z)
    on_side = [float(np.linalg.norm(p[t[(k + 1) % 3]] - p[t[k]])) for t in tris for k in range(3)
               if max(abs(p[t[k]][0]), abs(p[t[(k + 1) % 3]][0]), abs(p[t[k]][1] - H0), abs(p[t[(k + 1) % 3]][1] - H0)) < 1e-9]
    assert on_side, "no side on x = 0, y = 1"
    assert max(on_side) <= width, (max(on_side), width)
    stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": H}).json().get("stats")
    assert stats, "refused"
    assert ref * (1 - 1e-2) < stats["volume_mm3"] < ref
