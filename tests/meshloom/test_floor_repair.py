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


def _lattice_sphere(points, radius, n):
    """A sphere on n latitude bands and 2 n meridians, appended to ``points``; its triangles."""
    m, top = 2 * n, len(points)
    points.append((0.0, 0.0, radius))
    for i in range(1, n):
        t = np.pi * i / n
        points += [(radius * np.sin(t) * np.cos(np.pi * j / n), radius * np.sin(t) * np.sin(np.pi * j / n),
                    radius * np.cos(t)) for j in range(m)]
    points.append((0.0, 0.0, -radius))
    bottom = len(points) - 1

    def at(i, j):
        return top + 1 + (i - 1) * m + j % m

    triangles = []
    for j in range(m):
        triangles += [(top, at(1, j), at(1, j + 1)), (bottom, at(n - 1, j + 1), at(n - 1, j))]
        for i in range(1, n - 1):
            triangles += [(at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1))]
    return triangles


def test_a_vertex_is_not_searched_again_while_its_star_is_unchanged():
    # a shell between two lattice spheres: 654 searches for 301 moves; repeating the search of an unchanged star for
    # every low tetrahedron that shares the vertex made 1085, for the same mesh
    points = []
    outer = _lattice_sphere(points, 1.0, 12)
    inner = _lattice_sphere(points, 0.5, 12)
    m = meshloom.generate3d(np.array(points), [[list(t)] for t in outer + inner], h=2.0, quality="practical",
                            facet_tags=["outer"] * len(outer) + ["inner"] * len(inner),
                            region_points=[((0.75, 0.0, 0.0), "shell"), ((0.0, 0.0, 0.0), None)],
                            locked_facets=list(range(len(outer) + len(inner))))
    stats = m["stats"]
    assert stats["floor_moves"] > 100
    assert stats["floor_searches"] < 870, stats
