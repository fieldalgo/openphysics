# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The compiled exact legalization (meshine._exact) gives the rational path's canonical topology."""
import numpy as np
import pytest
from scipy.spatial import Delaunay

import meshine._canonical_delaunay as cd

pytestmark = pytest.mark.skipif(cd._canonical is None, reason="meshine._exact is not built")


def point_sets():
    rng = np.random.default_rng(20261227)
    g = np.arange(7, dtype=float)
    yield 'grid (exact ties)', np.array([(x, y) for x in g for y in g]) * 0.1
    angles = 2 * np.pi * np.arange(32) / 32
    yield 'circle and centre', np.vstack([np.c_[np.cos(angles), np.sin(angles)], [[0.0, 0.0]]])
    yield 'random', rng.random((400, 2))
    yield 'grid and random', np.vstack([np.array([(x, y) for x in g for y in g]), rng.random((60, 2)) * 6])
    yield 'rings', np.vstack([r * np.c_[np.cos(angles), np.sin(angles)] for r in (1.0, 2.0, 3.0)])


@pytest.mark.parametrize('name,points', list(point_sets()), ids=lambda v: v if isinstance(v, str) else '')
def test_compiled_equals_rational(name, points, monkeypatch):
    tri = Delaunay(points)
    fast = cd.canonical_topology(points, tri.simplices, tri.neighbors)
    monkeypatch.setattr(cd, '_PYTHON_ONLY', True)
    slow = cd.canonical_topology(points, tri.simplices, tri.neighbors)
    np.testing.assert_array_equal(fast.simplices, slow.simplices)
    np.testing.assert_array_equal(fast.neighbors, slow.neighbors)
    for a, b in zip(fast.vertex_neighbor_vertices, slow.vertex_neighbor_vertices):
        np.testing.assert_array_equal(a, b)


def test_independent_of_the_starting_triangulation():
    # Two triangulations of one point set with many exact ties end in the same canonical topology.
    g = np.arange(6, dtype=float)
    points = np.array([(x, y) for x in g for y in g])
    tri = Delaunay(points)
    other = Delaunay(points[::-1].copy())
    back = (len(points) - 1) - other.simplices          # the same points under their original indices
    a = cd.canonical_topology(points, tri.simplices, tri.neighbors)
    b = cd.canonical_topology(points, back, other.neighbors)
    np.testing.assert_array_equal(a.simplices, b.simplices)
