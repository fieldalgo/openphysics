# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A point moved off a locked facet is not put almost on top of another vertex.

Boundary recovery may need points on a locked facet; they are moved into the domain (``locked.rs``). The place was
chosen for positive volumes only, so two of them could end in one place: on a public CAD part 6.4e-4 mm apart, where
refinement then put 239 points within 1 mm of them and the mesh was refused for flat tetrahedra.

The surfaces are thin plates whose top and bottom are fans of needles, divided alike along the two long sides and not
between them. Of the first 3,082 random ones 14 had an edge under 1e-3 before the rule and none after it; the five
here had 2.8e-9 to 8.3e-6 and 7.6e-4. Plates are 3 to 8 long, 1 to 6 wide and 0.05 to 1.2 thick. No refinement: the
edge is there before it.
"""

import random

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from meshloom._core import mesh_plc  # noqa: E402


def needle_plate(seed):
    """``(points, triangles, volume)`` of a random thin plate, every face in triangles wound outward."""
    rng = random.Random(seed)
    n, m = rng.randint(4, 14), rng.randint(1, 4)
    length, width, thickness = rng.uniform(3, 8), rng.uniform(1, 6), rng.uniform(.05, 1.2)
    skew = rng.uniform(-.5, .5)
    points = []

    def side(y, k, z):
        points.extend((round(length * i / k + skew * y, 6), y, z) for i in range(k + 1))
        return list(range(len(points) - k - 1, len(points)))

    a, b = side(0., n, 0.), side(width, m, 0.)
    c, d = side(0., n, thickness), side(width, m, thickness)

    def face(p, q, up, other):
        out, i, j = [], 0, 0
        while i < len(p) - 1 or j < len(q) - 1:
            if j == len(q) - 1 or (i < len(p) - 1 and ((i + 1) / (len(p) - 1) <= (j + 1) / (len(q) - 1)) != other):
                out.append((p[i], p[i + 1], q[j]))
                i += 1
            else:
                out.append((p[i], q[j + 1], q[j]))
                j += 1
        return [t if up else t[::-1] for t in out]

    def wall(p, q, outward):
        out = []
        for i in range(len(p) - 1):
            r, s, t, u = p[i], p[i + 1], q[i + 1], q[i]
            out += [(r, s, t), (r, t, u)] if rng.random() < .5 else [(r, s, u), (s, t, u)]
        return [t if outward else t[::-1] for t in out]

    triangles = face(a, b, False, False) + face(c, d, True, rng.random() < .7)
    triangles += wall(a, c, True) + wall(b, d, False)
    triangles += wall([a[-1], b[-1]], [c[-1], d[-1]], True) + wall([a[0], b[0]], [c[0], d[0]], False)
    return np.array(points), triangles, length * width * thickness


@pytest.mark.parametrize("seed", [287, 670, 857, 1681, 2068])
def test_moved_points_stay_apart(seed):
    points, triangles, volume = needle_plate(seed)
    m = mesh_plc(points, [[list(t)] for t in triangles], locked_facets=list(range(len(triangles))))
    assert m["stats"]["locked_points_moved"] > 0
    x, cells = m["nodes"], np.asarray(m["tetrahedra"], dtype=np.int64)
    e = np.unique(np.sort(np.concatenate([cells[:, [i, j]] for i in range(4) for j in range(i + 1, 4)]), axis=1), axis=0)
    assert np.linalg.norm(x[e[:, 0]] - x[e[:, 1]], axis=1).min() > 1e-3
    six = np.einsum("ij,ij->i", x[cells[:, 1]] - x[cells[:, 0]],
                    np.cross(x[cells[:, 2]] - x[cells[:, 0]], x[cells[:, 3]] - x[cells[:, 0]]))
    assert six.min() > 0 and six.sum() / 6 == pytest.approx(volume, rel=1e-6)
    source = np.asarray(m["node_source"])
    boundary = np.concatenate([np.asarray(f).reshape(-1, 3) for f in m["boundary_faces"].values()])
    assert (source[boundary] < len(points)).all() and len(boundary) == len(triangles)
