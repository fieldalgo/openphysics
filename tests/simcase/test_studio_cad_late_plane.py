# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A narrow tilted plane laid on its lattice late, after its neighbour's samples moved it off exact coplanarity, has
its straight edges sampled before the laying (the public NIST FTC-07 rd face 730 and STC-07 e3 face 8528 at h 20.32:
a 232 mm side never sampled, then 5,472 triangles refined into needles from its two ends).

The part, a hand-made STEP prism 256 mm long along x whose cross-section at x = 0 is A (0, 0, 0), D (0, 3, 1),
E (0, 2.1, -19.7), K (0, -30, -19.7), G (0, -30, 0):
- the strip S = A B C D, sqrt(10) = 3.16 mm wide, with C = B + (0, 3.1875, 1.0625): its four corners are exactly
  coplanar in doubles (every coordinate dyadic), so it starts as one facet; its slope of 1 in 3 (not a power of two)
  leaves points put along C-D by rounding off its plane;
- its neighbour N = D C F E, with F = E + (C - D) + 0.0013 (E - D), planar but not exactly so in doubles, so it is
  laid on its plane's lattice at once and samples the edge C-D at equal steps, at points that are not exactly in
  S's plane: S goes on its lattice late;
- S's other long edge A-B lies between S and the axis plane z = 0 (P, one facet), so nothing samples it.
The remaining faces close the prism: the end caps x = 0 and x = 256, the wall y = -30 and the bottom through E, F.
The reference volume is the divergence theorem's over the planar faces. The tests need the CAD worker; without it
they are skipped, not passed.
"""
import json
import math
import subprocess

import numpy as np
import pytest
import cad_worker
from cad_cleanup_steps import newell, write

from simcase.studio import cad_replay

L, D, BETA = 256.0, 0.0625, 0.0013
WIDTH = math.sqrt(10.0)


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def part():
    """The vertices and outward faces ({name: loop}) of the prism."""
    dp, cp, ep = np.array((0, 3, 1.0)), np.array((L, 3 + 3 * D, 1 + D)), np.array((0, 2.1, -19.7))
    fp = ep + (cp - dp) + BETA * (ep - dp)
    vertices = [(0.0, 0.0, 0.0), (L, 0.0, 0.0), tuple(cp), tuple(dp), tuple(ep), tuple(fp),
                (0.0, -30.0, -19.7), (L, -30.0, fp[2]), (0.0, -30.0, 0.0), (L, -30.0, 0.0)]
    faces = {"cap0": [0, 3, 4, 6, 8], "cap1": [1, 2, 5, 7, 9], "S": [0, 1, 2, 3], "N": [3, 2, 5, 4],
             "bottom": [4, 5, 7, 6], "wall": [6, 7, 9, 8], "P": [8, 9, 1, 0]}
    centre = np.mean(vertices, axis=0)
    for name, loop in faces.items():
        pts = [vertices[i] for i in loop]
        if np.dot(newell(pts), np.mean(pts, axis=0) - centre) < 0:
            faces[name] = loop[::-1]
    return vertices, faces


def volume(vertices, faces):
    """The divergence theorem over the planar faces: the sum of each face's fan of signed tetrahedra."""
    v = 0.0
    for loop in faces.values():
        p = [np.array(vertices[i]) for i in loop]
        for k in range(1, len(p) - 1):
            v += np.dot(p[0], np.cross(p[k], p[k + 1])) / 6
    return v


def document(worker):
    vertices, faces = part()
    text, numbers = write("late plane strip", vertices, faces)
    listing = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps({"protocol": 8, "text": text}).encode(),
                                        capture_output=True, timeout=600, check=True).stdout)
    solid = next(s for s in listing["solids"] if s["closed"])
    sha, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 9, "name": "Strip", "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": "strip.step", "sha256": sha, "bytes": size, "text": text}], "workplanes": [],
           "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                         "occurrence": solid["occurrence"]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    return upgraded["document"], numbers, volume(vertices, faces)


def strip(plc, number):
    """The strip's triangles: their count, longest side, smallest angle in degrees, and longest side on its straight
    edge A-B (y = z = 0)."""
    p = np.asarray(plc["vertices_mm"])
    tris = [f[0] for f, t in zip(plc["facets"], plc["tags"]) if t.endswith(f"/face/{number}")]
    assert all(len(t) == 3 for t in tris), "the strip is not on its lattice"
    longest, smallest, on_edge = 0.0, 180.0, 0.0
    for t in tris:
        for k in range(3):
            a, b, c = p[t[k]], p[t[(k + 1) % 3]], p[t[(k + 2) % 3]]
            u, v = b - a, c - a
            longest = max(longest, float(np.linalg.norm(u)))
            if max(abs(a[1]), abs(a[2]), abs(b[1]), abs(b[2])) < 1e-9:
                on_edge = max(on_edge, float(np.linalg.norm(u)))
            smallest = min(smallest, math.degrees(math.acos(np.clip(np.dot(u, v) / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))
    return len(tris), longest, smallest, on_edge


@pytest.mark.parametrize("h", [10.0, 20.0])
def test_a_late_planar_strip_samples_its_straight_edge_first(worker, h):
    """At h 10 and 20 the strip is laid on its lattice late with its straight edge A-B sampled first, at steps
    within the strip's width (3.16 mm, under the size): every side on A-B at most that width, every side within the
    size (119 triangles, smallest angle 20.2 degrees, at h 10; 107 at 7.2 at h 20, against the coarse steps the
    neighbour gives C-D; the worker before left A-B to the long-side splits: 1,143 triangles at 0.10 degrees and 223
    at 0.19, needles from A and B). The kernel's volume is the divergence theorem's to 1e-9, and the part meshes with
    the same volume to 1e-9 (planar faces only)."""
    from fastapi.testclient import TestClient
    from simcase.studio import app
    doc, numbers, ref = document(worker)
    replay = cad_replay.replay(doc)
    assert replay["ok"], replay
    assert replay["bodies"][0]["measure"]["volume"] == pytest.approx(ref, rel=1e-9)
    out = json.loads(subprocess.run([worker, "--plc", f"--h-mm={h}"], input=json.dumps(doc).encode(),
                                    capture_output=True, timeout=600, check=True).stdout)
    assert out["ok"], out
    count, longest, smallest, on_edge = strip(out["plc"], numbers["S"])
    assert count > 1
    assert longest <= h * (1 + 1e-9)
    assert 0 < on_edge <= WIDTH, (count, longest, smallest, on_edge)
    stats = TestClient(app).post("/api/model3d/cad/mesh", json={"doc": doc, "h_mm": h}).json().get("stats")
    assert stats, "refused"
    assert stats["volume_mm3"] == pytest.approx(ref, rel=1e-9)
