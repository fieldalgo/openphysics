# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The broad-phase contact search (galerkin._contact_search) against brute force.

The grid search must return exactly the pairs of the all-pairs test, on random boxes of mixed sizes, on points
placed on box faces and corners, on zero-size boxes, far from the origin, and on the capture boxes of a real
surface. Its cost against N is measured in a slow test (reported; the bound of the deformable-contact
registration is not asserted before that registration is approved).
"""

import time
import tracemalloc

import numpy as np
import pytest

from galerkin import _contact_search as cs
from galerkin.mesh3d import box_mesh


def _same(points, lo, hi, **kw):
    got = cs.points_in_boxes(points, lo, hi, **kw)
    want = cs.brute_force_pairs(points, lo, hi)
    assert got[0].dtype == got[1].dtype == np.int64
    assert np.array_equal(got[0], want[0]) and np.array_equal(got[1], want[1])
    return len(want[0])


def _random_boxes(rng, n_boxes, scale, offset=0.0):
    centre = rng.uniform(-1.0, 1.0, (n_boxes, 3)) + offset
    half = scale*rng.uniform(0.0, 1.0, (n_boxes, 3))**3      # mixed sizes, many small, a few large
    return centre - half, centre + half


@pytest.mark.parametrize("seed", range(8))
def test_random_boxes_give_the_brute_force_pairs(seed):
    rng = np.random.default_rng(seed)
    points = rng.uniform(-1.1, 1.1, (int(rng.integers(1, 400)), 3))
    lo, hi = _random_boxes(rng, int(rng.integers(1, 300)), float(rng.uniform(0.01, 0.6)))
    assert _same(points, lo, hi) > 0 or seed > 4


def test_a_smaller_cell_gives_the_same_pairs():
    rng = np.random.default_rng(20)
    points = rng.uniform(-1, 1, (500, 3))
    lo, hi = _random_boxes(rng, 200, 0.3)
    for cell in (1e-30, 0.01, 0.05, 0.3, 2.0, 50.0):            # 1e-30 is raised to 1/16 of the largest box
        _same(points, lo, hi, cell=cell)


def test_points_on_faces_edges_and_corners_are_inside_closed_boxes():
    # a lattice of points with spacing 0.25 and boxes whose faces lie on the lattice planes
    g = np.arange(-1.0, 1.0001, 0.25)
    points = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
    rng = np.random.default_rng(3)
    a = rng.integers(0, len(g), (300, 3))
    b = rng.integers(0, len(g), (300, 3))
    lo, hi = g[np.minimum(a, b)], g[np.maximum(a, b)]
    _same(points, lo, hi)
    # every corner point of a box is found
    box, point = cs.points_in_boxes(points, lo, hi)
    for k in range(20):
        corner = np.flatnonzero(np.all(points == lo[k], axis=1))
        assert corner.size == 1 and corner[0] in point[box == k]


def test_zero_size_boxes_and_repeated_points():
    rng = np.random.default_rng(5)
    base = rng.uniform(-1, 1, (50, 3))
    points = np.concatenate([base, base, base])                  # every point three times
    lo = hi = base[:30].copy()                                   # boxes that are single points
    assert _same(points, lo, hi) == 90


def test_far_from_the_origin():
    rng = np.random.default_rng(6)
    offset = 1e6
    points = rng.uniform(-1, 1, (300, 3)) + offset
    lo, hi = _random_boxes(rng, 200, 0.2, offset)
    _same(points, lo, hi)


def test_the_capture_boxes_of_a_surface_against_the_nodes_of_another():
    # the use in contact: the top faces of one block, moved over a step, against the bottom nodes of a block above
    lower = box_mesh(1.0, 1.0, 0.5, 8, 8, 2)
    upper = box_mesh(1.0, 1.0, 0.5, 11, 11, 2)
    upper.nodes[:, 2] += 0.5 + 1e-3
    faces = lower.tagged_faces["z1"]
    moved = lower.nodes + np.array([0.0, 0.0, 2e-3])
    lo, hi = cs.boxes_of_triangles(lower.nodes, faces, moved=moved, inflation=1e-3)
    nodes = np.unique(upper.tagged_faces["z0"].ravel())
    n = _same(upper.nodes[nodes], lo, hi)
    # every bottom node of the upper block lies over some top face of the lower one, within the inflated step
    box, point = cs.points_in_boxes(upper.nodes[nodes], lo, hi)
    assert n > 0 and np.unique(point).size == nodes.size


def test_empty_inputs_and_refusals():
    e = np.zeros((0, 3))
    for args in ((e, np.zeros((2, 3)), np.ones((2, 3))), (np.ones((3, 3)), e, e)):
        box, point = cs.points_in_boxes(*args)
        assert box.size == point.size == 0
    with pytest.raises(ValueError, match="lo <= hi"):
        cs.points_in_boxes(np.zeros((1, 3)), np.ones((1, 3)), np.zeros((1, 3)))
    with pytest.raises(ValueError, match="finite"):
        cs.points_in_boxes(np.full((1, 3), np.nan), np.zeros((1, 3)), np.ones((1, 3)))
    with pytest.raises(ValueError, match=r"\(n, 3\)"):
        cs.points_in_boxes(np.zeros((2, 2)), np.zeros((1, 3)), np.ones((1, 3)))
    with pytest.raises(ValueError, match="cell"):
        cs.points_in_boxes(np.zeros((1, 3)), np.zeros((1, 3)), np.ones((1, 3)), cell=0.0)
    with pytest.raises(ValueError, match="out of range"):
        cs.boxes_of_triangles(np.zeros((3, 3)), np.array([[0, 1, 3]]))
    with pytest.raises(ValueError, match="inflation"):
        cs.boxes_of_triangles(np.zeros((3, 3)), np.array([[0, 1, 2]]), inflation=-1.0)


def test_the_result_does_not_depend_on_the_input_order():
    rng = np.random.default_rng(8)
    points = rng.uniform(-1, 1, (400, 3))
    lo, hi = _random_boxes(rng, 250, 0.3)
    box, point = cs.points_in_boxes(points, lo, hi)
    pp, pb = rng.permutation(len(points)), rng.permutation(len(lo))
    box2, point2 = cs.points_in_boxes(points[pp], lo[pb], hi[pb])
    pairs = {(int(b), int(p)) for b, p in zip(box, point)}
    assert {(int(pb[b]), int(pp[p])) for b, p in zip(box2, point2)} == pairs


def test_a_crowded_cell_costs_time_and_not_memory(monkeypatch):
    # one box far larger than the others sets the cell, and every point lies in it: nine million candidates, whose one
    # table took 0.77 GB. The pairs are those of brute force, whatever the size of a piece
    rng = np.random.default_rng(12)
    points = rng.uniform(0, 1e-3, (3000, 3))
    lo, hi = _random_boxes(rng, 3000, 3e-4)
    lo, hi = np.vstack([lo*1e-3, [[-0.5]*3]]), np.vstack([lo*1e-3 + (hi - lo), [[0.5]*3]])
    tracemalloc.start()
    try:
        box, point, tested = cs.points_in_boxes(points, lo, hi, count=True)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert tested > 8_000_000 and peak < 0.25e9
    expected = cs.brute_force_pairs(points, lo, hi)
    assert np.sum(expected[0] < 3000) > 1000              # pairs of the small boxes
    for size in (cs.CANDIDATES, 100_000, 10**9):
        monkeypatch.setattr(cs, "CANDIDATES", size)
        for got, want in zip(cs.points_in_boxes(points, lo, hi), expected):
            np.testing.assert_array_equal(got, want)


def _surface_case(n):
    """A quasi-uniform contact case with about 2 n^2 triangles: the top faces of an n x n block (with a step of
    motion and a tolerance) against the bottom nodes of a 1.3 n x 1.3 n block above it."""
    lower = box_mesh(1.0, 1.0, 0.2, n, n, 1)
    m = int(round(1.3*n))
    upper = box_mesh(1.0, 1.0, 0.2, m, m, 1)
    upper.nodes[:, 2] += 0.2 + 0.1/n
    faces = lower.tagged_faces["z1"]
    lo, hi = cs.boxes_of_triangles(lower.nodes, faces, moved=lower.nodes + [0.0, 0.0, 0.05/n], inflation=0.1/n)
    nodes = np.unique(upper.tagged_faces["z0"].ravel())
    return upper.nodes[nodes], lo, hi


def test_the_inflation_holds_the_current_penetration():
    # amendment 1, change 8: a node already inside the body by d stays in its face's box when d is added
    vertices = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    node = np.array([[0.2, 0.2, -0.05]])
    lo, hi = cs.boxes_of_triangles(vertices, np.array([[0, 1, 2]]), inflation=0.01)
    assert cs.points_in_boxes(node, lo, hi)[0].size == 0
    lo, hi = cs.boxes_of_triangles(vertices, np.array([[0, 1, 2]]), inflation=0.01, penetration=0.05)
    assert cs.points_in_boxes(node, lo, hi)[0].size == 1
    with pytest.raises(ValueError, match="penetration"):
        cs.boxes_of_triangles(vertices, np.array([[0, 1, 2]]), penetration=-1.0)


@pytest.mark.slow
def test_d9b_the_candidates_per_triangle_do_not_grow_with_the_surface():
    # D9-b (amendment 1, change 10): the candidates tested per triangle at 1.3e5 triangles are at most 1.1 times
    # those at 2e3, on the quasi-uniform surface case. The time per search is reported (linear growth is 4 per
    # step of four times the triangles, N log N about 4.6, quadratic 16).
    rows = []
    for n in (32, 64, 128, 256):
        points, lo, hi = _surface_case(n)
        box, point, tested = cs.points_in_boxes(points, lo, hi, count=True)
        best = np.inf
        for _ in range(3):
            start = time.perf_counter()
            cs.points_in_boxes(points, lo, hi)
            best = min(best, time.perf_counter() - start)
        rows.append((len(lo), len(points), len(box), tested, best))
    print("\ntriangles, points, pairs, candidates, seconds:", rows)
    per_triangle = [r[3]/r[0] for r in rows]
    print("candidates per triangle:", [round(x, 3) for x in per_triangle],
          "time growth per 4x:", [round(rows[i + 1][4]/rows[i][4], 2) for i in range(len(rows) - 1)])
    assert per_triangle[-1] <= 1.1*per_triangle[0]
