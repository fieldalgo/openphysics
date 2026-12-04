# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Equal-radius conflicts must not depend on NumPy's platform-specific quicksort."""

import numpy as np
import pytest

from meshine import Domain, generate, rectangle
from meshine.refine import _separate


@pytest.mark.parametrize("factor", [0.4, 0.7, 1.0])
def test_radius_priority_and_input_order_against_pairwise_filter(factor):
    # Many ties, with neighboring candidates competing for acceptance. Python's
    # tuple order is an independent specification of radius, then original index.
    radii = np.tile([1.0, 2.0, 1.0, 3.0], 16)
    candidates = np.column_stack((np.arange(len(radii)) * 0.4, np.zeros(len(radii))))
    kept = []
    for i in sorted(range(len(radii)), key=lambda i: (-radii[i], i)):
        if all(np.linalg.norm(candidates[i] - candidates[j]) > factor * radii[i] for j in kept):
            kept.append(i)
    expected = np.zeros(len(radii), dtype=bool)
    expected[kept] = True
    np.testing.assert_array_equal(_separate(candidates, radii, factor, stable=True), expected)


def test_larger_radius_wins_and_ties_keep_first_candidate():
    candidates = np.array([[0.0, 0.0], [0.1, 0.0], [10.0, 0.0], [10.1, 0.0]])
    radii = np.array([1.0, 2.0, 3.0, 3.0])
    np.testing.assert_array_equal(_separate(candidates, radii, stable=True), [False, True, True, False])


@pytest.mark.parametrize("order", ["legacy", "stable", "canonical"])
def test_candidate_order_preserves_region_area_and_quality(order):
    domain = Domain(size=0.15)
    domain.add_region("square", rectangle(0, 0, 1, 1))
    mesh = generate(domain, candidate_order=order)
    assert mesh.region_area("square") == pytest.approx(1.0, abs=1e-12)
    assert mesh.min_angle() >= 28 - 1e-8


@pytest.mark.parametrize("order", [None, True, 0, "", "quick", ["stable"]])
def test_invalid_candidate_order_is_rejected_before_domain_build(order):
    with pytest.raises(ValueError, match="candidate_order"):
        generate(None, candidate_order=order)


def test_canonical_diagonal_and_neighbors_are_independent_of_qhull_tie_order():
    from meshine._canonical_delaunay import canonical_topology
    points = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    triangulations = [[[3, 0, 1], [2, 3, 1]], [[2, 3, 0], [1, 2, 0]]]
    for triangles in triangulations:
        mesh = canonical_topology(points, np.array(triangles))
        np.testing.assert_array_equal(mesh.simplices, [[0, 1, 2], [0, 2, 3]])
        np.testing.assert_array_equal(mesh.neighbors, [[-1, 1, -1], [-1, -1, 0]])
        start, adjacent = mesh.vertex_neighbor_vertices
        assert set(adjacent[start[0]:start[1]]) == {1, 2, 3}
        assert set(adjacent[start[1]:start[2]]) == {0, 2}


def test_nearly_cocircular_cell_uses_exact_sign_before_diagonal_preference():
    from meshine._canonical_delaunay import canonical_topology
    points = np.array([[0., 0.], [1., 0.], [1., np.nextafter(1., 2.)], [0., 1.]])
    mesh = canonical_topology(points, np.array([[0, 1, 2], [0, 2, 3]]))
    np.testing.assert_array_equal(mesh.simplices, [[0, 1, 3], [1, 2, 3]])
