# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshloom's floor repair: after the other improvement passes, tetrahedra below q 0.30 or a dihedral angle of 15
degrees (the 3D plan's V9 floors) have their volume vertices moved by a compass search; a mesh without such a
tetrahedron is not changed. See docs/packages/meshloom/overview.md, "Floor repair"."""
import numpy as np
import pytest

import meshloom
from meshloom import builder

pytestmark = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom kernel not built")


def _floors(m):
    p = m["nodes"][m["tetrahedra"]]
    a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    v6 = np.einsum("ij,ij->i", a, np.cross(b, c))
    faces = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))                   # outward for v6 > 0
    normals = [np.cross(p[:, j] - p[:, i], p[:, k] - p[:, i]) for i, j, k in faces]
    r_in = v6 / sum(np.linalg.norm(n, axis=1) for n in normals)
    la, lb, lc = (a * a).sum(1), (b * b).sum(1), (c * c).sum(1)
    big_r = np.linalg.norm(la[:, None] * np.cross(b, c) + lb[:, None] * np.cross(c, a) + lc[:, None] * np.cross(a, b),
                           axis=1) / (2 * v6)
    unit = [n / np.linalg.norm(n, axis=1)[:, None] for n in normals]
    cos = np.max([-(unit[i] * unit[j]).sum(1) for i in range(4) for j in range(i + 1, 4)], axis=0)
    return (3 * r_in / big_r).min(), np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))).min()


def test_a_mesh_meeting_the_floors_is_not_moved():
    m = meshloom.generate3d(h=0.2, **builder.sphere(0.2))
    assert m["stats"]["floor_moves"] == 0
    q, theta = _floors(m)
    assert q >= 0.30 and theta >= 15.0


def test_the_torus_below_the_dihedral_floor_is_repaired():
    # torus(0.2) leaves the other passes with smallest dihedral angle 13.7 degrees; the repair lifts it to 15.0
    m = meshloom.generate3d(h=0.2, **builder.torus(0.2))
    assert m["stats"]["floor_moves"] > 0
    q, theta = _floors(m)
    assert q >= 0.30 and theta >= 15.0, (q, theta)
