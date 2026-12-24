# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two planes at one height, a hair apart, that share points are one plane (cad_document_v9.md section 7, stage 13).

A plate 60 x 40 x 20 mm with a hole of radius 6 and a pin of the same circle extruded 20 mm as a second body: the
kernel gives the plate's top z = 20 and the pin's z = 19.999999999999993 (7e-15 apart). Both snap the hole's rim, which
they share, to their own height; the last one won, the plate's top was then not exactly in one plane and was given as
22 locked triangles (smallest angle 1.5 degrees) at every size, its mesh 2,999 tetrahedra at h 4 mm (worst mean ratio
0.055) where a pin 5 mm longer gives 6,839 (0.441). Planes normal to one axis that share points within the pool's
tolerance now take the first one's height. The test needs the CAD worker and the compiled mesher; without them it is
skipped, not passed.
"""
import copy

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
