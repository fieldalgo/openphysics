# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A part inside an enclosing air or fluid body shares its faces conformally (stage 8d).

Each document of cad_enclosure_docs is replayed by the worker (``--plc``) and meshed by the CAD mesh
route's ``cad_mesh.build``. Checked: the worker lists every touching pair in ``contacts`` with the
exact contact area; the PLC holds the contact as facets tagged ``~a|b``, with no vertex given twice;
in the volume mesh every face lies on one or two tetrahedra, and the faces between two regions carry
exactly the contact facets' area (no gap and no doubled surface between the bodies); each body's
volume passes ``build``'s own check. Bodies that overlap are refused before meshing.

Tests need OPENPHYSICS_CAD_WORKER and the compiled meshloom kernel; without them they are skipped,
and a skip is not a pass.
"""
import math
import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_enclosure_docs as D

H_MM = 2.0
CONTACT_MM2 = {
    "box_in_box": 600.0, "box_in_box_boolean": 600.0, "box_in_sphere": 600.0,
    "two_parts_in_box": 2 * 384.0, "part_on_floor": 500.0,
    "cylinder_in_box": 2 * math.pi * 3.0 * 10.0 + 2 * math.pi * 9.0,
    "pipe_with_core": 2 * math.pi * 3.0 * 20.0,
    "sphere_in_sphere": 4 * math.pi * 25.0, "sphere_in_sphere_boolean": 4 * math.pi * 25.0,
}


@pytest.fixture
def native():
    if not os.environ.get("OPENPHYSICS_CAD_WORKER") or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def _tri_area(points, faces):
    p = points[faces]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


@pytest.mark.parametrize("case", sorted(CONTACT_MM2))
def test_the_enclosure_shares_the_part_s_faces(native, case):
    from simcase.studio import cad_mesh
    doc = D.CASES[case]()
    prepared, refusal = cad_mesh.prepare(doc, H_MM, None)
    assert refusal is None, refusal
    solid = prepared["solid"]
    plc = solid["plc"]
    contacts = solid.get("contacts", [])
    assert contacts, case
    assert sum(c["area_mm2"] for c in contacts) == pytest.approx(CONTACT_MM2[case], rel=1e-9)
    tags = plc["tags"]
    assert {c["tag"] for c in contacts} == {t for t in tags if t.startswith("~")}
    vertices = np.asarray(plc["vertices_mm"], dtype=float)
    assert len(np.unique(vertices, axis=0)) == len(vertices)
    mesh = cad_mesh.build(solid, doc, prepared["settings"])
    points = np.asarray(mesh["nodes_m"]) * 1e3
    tets = np.asarray(mesh["tetrahedra"])
    regions = np.asarray(mesh["regions"])
    faces = np.sort(np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]]), axis=1)
    owners = np.tile(np.arange(len(tets)), 4)
    order = np.lexsort(faces.T[::-1])
    faces, owners = faces[order], owners[order]
    same = np.all(faces[1:] == faces[:-1], axis=1)
    assert not np.any(same[1:] & same[:-1]), "a face on three tetrahedra"
    pair = np.flatnonzero(same)
    between = pair[regions[owners[pair]] != regions[owners[pair + 1]]]
    contact_area = sum(a for t, a in mesh["areas_mm2"].items() if t.startswith("~"))
    assert _tri_area(points, faces[between]).sum() == pytest.approx(contact_area, rel=1e-12)


def test_overlapping_bodies_are_refused(native):
    from simcase.studio import cad_mesh
    prepared, refusal = cad_mesh.prepare(D.part_overlapping(), H_MM, None)
    assert prepared is None
    assert refusal["code"] == "CAD_MESH_UNSUPPORTED" and refusal["params"]["reason"] == "overlap", refusal
