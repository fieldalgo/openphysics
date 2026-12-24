# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Refinement puts no point next to an existing one inside a body.

A stepped shaft with two fillets, its surface fixed as Studio CAD gives it: triangles as long as the size allows
along the cylinders and short round the fillets. Before 2026-12-24 a circumcentre landed 1e-4 of its circumradius
from a point already there, and the ratio bound filled the space round that edge with thousands of tetrahedra too
small for Studio's sliver check (1e-12 h^3). The public part that showed it first is not in the repository.
"""

import itertools
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

#: radius and height of each ring of points
PROFILE = [(5.5142, 0.0), (5.5142, 6.657), (5.5142, 13.314), (5.2921, 13.8502), (4.756, 14.0723), (4.0417, 14.0723),
           (4.0417, 18.995), (4.0417, 23.9177), (4.0794, 24.2039), (4.1898, 24.4706), (4.3655, 24.6996),
           (4.5945, 24.8753), (4.8612, 24.9857), (5.1474, 25.0234), (6.2713, 25.0234), (6.2713, 27.9494),
           (6.2713, 30.8754), (6.2713, 33.8014)]
ROUND, H = 25, 10.1


def shaft(turn):
    """Points and outward triangles: each ring turned half a step from the one below, a fan at each end."""
    points = [(round(r * math.cos(a), 4), round(r * math.sin(a), 4), z) for i, (r, z) in enumerate(PROFILE)
              for a in (2 * math.pi * (j + turn + 0.5 * (i % 2)) / ROUND for j in range(ROUND))]
    low, high, last = len(points), len(points) + 1, ROUND * (len(PROFILE) - 1)
    points += [(0.0, 0.0, PROFILE[0][1]), (0.0, 0.0, PROFILE[-1][1])]
    triangles = []
    for i, j in itertools.product(range(len(PROFILE) - 1), range(ROUND)):
        k = (j + 1) % ROUND
        a, b, c, d = i * ROUND + j, i * ROUND + k, (i + 1) * ROUND + j, (i + 1) * ROUND + k
        triangles += [(a, b, d), (a, d, c)] if i % 2 else [(a, b, c), (b, d, c)]
    for j in range(ROUND):
        k = (j + 1) % ROUND
        triangles += [(low, k, j), (high, last + j, last + k)]
    return points, [[list(t)] for t in triangles]


@pytest.mark.parametrize("turn", [0.25, 0.63])
def test_no_point_is_placed_next_to_another(turn):
    """Before: 7,641 and 6,207 tetrahedra, the least 1.3e-19 and 7.7e-16 h^3. After: 2,774 and 2,546, 5.5e-6 and 1.6e-5."""
    points, facets = shaft(turn)
    mesh = meshloom.generate3d(points=points, facets=facets, h=H, locked_facets=list(range(len(facets))), quality="practical")
    x, cells = np.asarray(mesh["nodes"]), np.asarray(mesh["tetrahedra"])
    volume = np.linalg.det(x[cells][:, 1:] - x[cells][:, :1]) / 6
    assert volume.min() > 1e-9 * H ** 3
    edges = np.concatenate([x[cells[:, i]] - x[cells[:, j]] for i, j in itertools.combinations(range(4), 2)])
    given = min(math.dist(points[t[i]], points[t[i - 1]]) for (t,) in facets for i in range(3))
    assert np.linalg.norm(edges, axis=1).min() > 0.1 * given
    assert mesh["stats"]["near_vertex_skips"] >= 1
