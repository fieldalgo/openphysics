# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two planes at one height, a hair apart, that share points are one plane (cad_document_v9.md section 7, stage 13).

A plate 60 x 40 x 20 mm with a hole of radius 6 and a pin of the same circle extruded 20 mm as a second body: the
kernel gives the plate's top z = 20 and the pin's z = 19.999999999999993 (7e-15 apart). Both snap the hole's rim, which
they share, to their own height; the last one won, the plate's top was then not exactly in one plane and was given as
22 locked triangles (smallest angle 1.5 degrees) at every size, its mesh 2,999 tetrahedra at h 4 mm (worst mean ratio
0.055) where a pin 5 mm longer gives 6,839 (0.441). Planes normal to one axis that share points within the pool's
tolerance now take the first one's height.

A planar face that is still given as triangles (its points not exactly in one plane, as NIST CTC-01 rd's tilted face
398 at h 7 and 5.5 mm) had no exact point for the edges inside it, so a curved study left the face straight and
refused a condition on a face beside it; the chord's midpoint, which lies on the plane, is now that point. The tests
need the CAD worker (and, for the meshes, the compiled mesher); without them they are skipped, not passed.
"""
import copy
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_mesh, cad_replay


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def coord(name, point, x, y):
    return [{"id": f"{name}x", "kind": "coordinate", "point": point, "axis": "x", "value": x},
            {"id": f"{name}y", "kind": "coordinate", "point": point, "axis": "y", "value": y}]


def document(pin=20.0):
    corners = [("a", 0, 0), ("b", 60, 0), ("c", 60, 40), ("d", 0, 40)]
    plate = {"op": "sketch", "id": "s1", "plane": "XY",
             "points": [{"id": p, "xy": [x, y]} for p, x, y in corners] + [{"id": "m", "xy": [30, 20]}],
             "lines": [{"id": p + q, "start": p, "end": q} for p, q in ("ab", "bc", "cd", "da")], "arcs": [],
             "circles": [{"id": "hole", "center": "m", "r": 6}],
             "constraints": sum((coord(f"k{p}", p, x, y) for p, x, y in corners), []) + coord("km", "m", 30, 20)
             + [{"id": "rad", "kind": "radius", "curve": "hole", "value": 6}]}
    rod = {"op": "sketch", "id": "s3", "plane": "XY", "points": [{"id": "n", "xy": [30, 20]}], "lines": [], "arcs": [],
           "circles": [{"id": "pin", "center": "n", "r": 6}],
           "constraints": coord("kn", "n", 30, 20) + [{"id": "rad2", "kind": "radius", "curve": "pin", "value": 6}]}
    upgraded = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Pin", "unit": "mm", "next_id": 10,
                                   "files": [], "workplanes": [],
                                   "commands": [plate, {"op": "extrude", "id": "e2", "sketch": "s1", "body": "body3", "operation": "new",
                                                        "depth": 20, "flip": False},
                                                rod, {"op": "extrude", "id": "e4", "sketch": "s3", "body": "body5", "operation": "new",
                                                      "depth": pin, "flip": False}],
                                   "materials": [], "bodies": [], "interfaces": [], "conditions": []})
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def quality(doc, h):
    cad_mesh._cache.clear()
    reply = cad_mesh.generate(doc, h, None, jobs=Jobs())
    assert reply["ok"], reply
    m = cad_mesh.unpack_mesh(reply["volume_mesh"])
    p = m["nodes_m"][m["tetrahedra"]] * 1e3
    v = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6
    l2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a in range(4) for b in range(a + 1, 4))
    return len(v), 12 * (3 * v) ** (2 / 3) / l2


@pytest.mark.parametrize("h", [10.0, 4.0, 2.0])
def test_a_plate_top_flush_with_a_pin_is_one_planar_facet(native, h):
    cad_mesh._cache.clear()
    prepared, refusal = cad_mesh.prepare(document(), h, None)
    assert refusal is None, refusal
    assert [c["tag"] for c in prepared["solid"]["plc"]["curved"] if c["surface"] == "plane"] == []


def test_a_flush_pin_meshes_as_one_a_hair_longer_does(native):
    """Measured at h 4: 6,543 tetrahedra, worst mean ratio 0.441 (before: 2,999 and 0.055); a pin 25 mm long 6,839 and
    0.441. Held: none under 0.05, and at least two thirds of the longer pin's count."""
    count, q = quality(document(), 4.0)
    longer, _ = quality(document(25.0), 4.0)
    assert (q < 0.05).sum() == 0, q.min()
    assert count >= 2 * longer / 3, (count, longer)


@pytest.mark.parametrize("h", [7.0, 5.5])
def test_every_locked_edge_of_a_planar_face_given_as_triangles_has_its_exact_point(h):
    """Measured on CTC-01 rd (solid 101): 49,198 edge points at h 7 and 50,822 at h 5.5, of which 3 were None before."""
    worker = cad_worker.worker_path()
    if not worker:
        pytest.skip("the CAD worker is not installed")
    path = Path(__file__).parent / "data" / "cad_step" / "nist" / "nist_ctc_01_asme1_rd.stp"
    text = path.read_bytes().decode()
    doc = {"format": "openphysics-cad", "version": 15, "name": path.name, "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": path.name, "sha256": hashlib.sha256(text.encode()).hexdigest(),
                      "bytes": len(text.encode()), "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 101,
                                           "occurrence": [0]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    job = subprocess.run([worker, "--plc", f"--h-mm={h!r}", "--edge-points"], input=json.dumps(doc).encode(),
                         capture_output=True, check=True)
    reply = json.loads(job.stdout)
    assert reply["ok"], reply
    missing = [row for row in reply["plc"]["edge_points"] if row[2] is None]
    assert missing == [], missing[:5]


@pytest.mark.slow
def test_a_curved_study_leaves_no_face_straight_beside_a_planar_face_given_as_triangles(native):
    """CTC-01 rd at h 7 mm, its edges placed for second-order elements (cad_curved.place): before, face 398's 3 edges
    without a point left it straight ("no_point") and its rim faces 358, 364, 396 and 400 partly so, and a condition
    on any of them was refused (CAD_ELEMENT_SHAPE); now no face stays straight. 327,604 tetrahedra, about 90 s."""
    from simcase.studio import cad_curved
    path = Path(__file__).parent / "data" / "cad_step" / "nist" / "nist_ctc_01_asme1_rd.stp"
    text = path.read_bytes().decode()
    doc = {"format": "openphysics-cad", "version": 15, "name": path.name, "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": path.name, "sha256": hashlib.sha256(text.encode()).hexdigest(),
                      "bytes": len(text.encode()), "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 101,
                                           "occurrence": [0]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    cad_mesh._cache.clear()
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), 7.0, None, edge_points=True)
    assert refusal is None, refusal
    mesh = cad_mesh.build(prepared["solid"], doc, prepared["settings"])
    points = mesh["edge_points"]
    placed = cad_curved.place(mesh["nodes_m"], mesh["tetrahedra"], mesh["faces"], (points["edges"], points["points_m"]),
                              points["round_faces"])
    assert placed.straight_faces == [], placed.straight_faces
