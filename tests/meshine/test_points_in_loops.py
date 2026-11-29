# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``points_in_loops`` sorts the points by y and visits, per edge, only the points in its
y-range; it must answer exactly as the edge-by-edge scan it replaced.

The scan is kept here as the reference. Inputs are chosen to make the two crossing rules
meet their boundaries: integer coordinates put many points at the height of a polygon
vertex or edge (ties in y, horizontal edges), and some points sit on vertices and edges.
"""

import numpy as np
import pytest

from meshine.geometry import points_in_loops


def _scan(pts, polys):
    """``points_in_loops`` before this change: every edge against every point."""
    inside = np.zeros(len(pts), dtype=bool)
    x, y = pts[:, 0], pts[:, 1]
    with np.errstate(divide="ignore", invalid="ignore"):
        for poly in polys:
            px, py = poly[:, 0], poly[:, 1]
            qx, qy = np.roll(px, -1), np.roll(py, -1)
            for i in range(len(poly)):
                cond = (py[i] > y) != (qy[i] > y)
                if not cond.any():
                    continue
                xs = (qx[i] - px[i]) * (y - py[i]) / (qy[i] - py[i]) + px[i]
                inside ^= cond & (x < xs)
    return inside


def _star(rng, n, center, radius):
    angle = np.sort(rng.uniform(0, 2 * np.pi, n))
    r = radius * rng.uniform(0.3, 1.0, n)
    return np.column_stack([center[0] + r * np.cos(angle), center[1] + r * np.sin(angle)])


@pytest.mark.parametrize("seeds", [range(0, 150), range(150, 300)])
def test_the_sorted_test_equals_the_edge_scan(seeds):
    for seed in seeds:
        _check_random_case(seed)


def _check_random_case(seed):
    rng = np.random.default_rng(seed)
    grid = seed % 2 == 0                       # integer lattice: ties in y and on edges
    polys = []
    for _ in range(rng.integers(1, 4)):
        poly = _star(rng, int(rng.integers(3, 12)), rng.uniform(-5, 5, 2), rng.uniform(1, 6))
        polys.append(np.round(poly) if grid else poly)
    pts = rng.uniform(-12, 12, (int(rng.integers(1, 400)), 2))
    if grid:
        pts = np.round(pts * 2) / 2
    on = np.concatenate(polys)                 # points on vertices and edge midpoints
    mids = 0.5 * (on + np.concatenate([np.roll(p, -1, axis=0) for p in polys]))
    pts = np.vstack([pts, on, mids])
    np.testing.assert_array_equal(points_in_loops(pts, polys), _scan(pts, polys))


def test_the_crossing_rule_at_vertices_and_horizontal_edges():
    square = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]])
    pts = np.array([[1, 1], [1, 0], [1, 2], [0, 1], [2, 1], [-1, 0], [-1, 2], [3, 1], [0, 0], [2, 2]], float)
    np.testing.assert_array_equal(points_in_loops(pts, [square]), _scan(pts, [square]))
    # a hole flips the parity back
    hole = square * 0.5 + 0.5
    pts = np.array([[1.0, 1.0], [0.25, 0.25], [1.75, 1.75]])
    assert points_in_loops(pts, [square, hole]).tolist() == [False, True, True]


def test_empty_inputs():
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    assert points_in_loops(np.zeros((0, 2)), [square]).shape == (0,)
    assert not points_in_loops(np.array([[0.5, 0.5]]), []).any()
