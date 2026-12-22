# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A planar face normal to an axis whose plane point carries a rounding residue at zero is snapped to 0.

The worker snaps every point of a planar face normal to a coordinate axis to the plane's coordinate,
read from the plane's point. A public STEP part (NIST D2MI) has such a plane through the origin whose
point is -4.2e-47 instead of 0, and the snap moved every point of the face to it: the mesher refuses
coordinates below 2^-120 in magnitude other than 0 (InvalidPLC, an unexpected error in Studio). A
coordinate below 1e-30 in magnitude is now taken as 0. A box extruded from a workplane at z = -4.2e-47
reproduces it: its bottom face is that plane.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import cad_worker
import numpy as np
import pytest
from simcase.studio import cad_mesh

RESIDUE = -4.22927231897972e-47


def box_on(z0):
    corners = [(0, 0), (10, 0), (10, 5), (0, 5)]
    points = [{"id": f"P{i}", "xy": [x, y]} for i, (x, y) in enumerate(corners)]
    lines = [{"id": f"L{i}", "start": f"P{i}", "end": f"P{(i + 1) % 4}"} for i in range(4)]
    constraints = [c for i, (x, y) in enumerate(corners)
                   for c in ({"id": f"X{i}", "kind": "coordinate", "point": f"P{i}", "axis": "x", "value": x},
                             {"id": f"Y{i}", "kind": "coordinate", "point": f"P{i}", "axis": "y", "value": y})]
    sketch = {"op": "sketch", "id": "s1", "plane": "wp10", "points": points, "lines": lines, "arcs": [], "circles": [],
              "constraints": constraints}
    extrude = {"op": "extrude", "id": "e2", "sketch": "s1", "body": "body3", "operation": "new", "depth": 2, "flip": False}
    workplane = {"id": "wp10", "origin": [0, 0, z0], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}
    return {"format": "openphysics-cad", "version": 5, "name": "box", "unit": "mm", "next_id": 100,
            "workplanes": [workplane], "commands": [sketch, extrude], "conditions": []}


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def test_a_face_on_a_plane_through_the_origin_with_a_residue_has_points_at_zero(native):
    prepared, refusal = cad_mesh.prepare(box_on(RESIDUE), 1.0, None)
    assert refusal is None, refusal
    z = np.asarray(prepared["solid"]["plc"]["vertices_mm"], dtype=float)[:, 2]
    tiny = z[(z != 0) & (np.abs(z) < 2.0 ** -120)]
    assert tiny.size == 0, tiny
    assert np.count_nonzero(z == 0) >= 4


def test_the_box_meshes(native):
    prepared, refusal = cad_mesh.prepare(box_on(RESIDUE), 1.0, None)
    assert refusal is None, refusal
    mesh = cad_mesh.build(prepared["solid"], prepared["doc"], prepared["settings"])
    p = np.asarray(mesh["nodes_m"])[mesh["tetrahedra"]] * 1e3
    volume = float(np.sum(np.linalg.det(p[:, 1:] - p[:, :1]) / 6))
    assert abs(volume - 100.0) <= 1e-9 * 100.0, volume
