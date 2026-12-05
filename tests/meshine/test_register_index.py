# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``Domain._register`` with its grid index returns what the linear scan it replaced returned.

The reference below is the old code: the first registered point (lowest index) within
``point_tol`` of the new one on both axes, else the new point appended. Every case
registers the same sequence through both and compares every returned index and the
final point list, bit for bit.
"""

import numpy as np
import pytest

from meshine import Domain


def _linear(points: list, tol: float, p) -> int:
    p = np.asarray(p, dtype=float)
    for i, q in enumerate(points):
        if abs(q[0] - p[0]) <= tol and abs(q[1] - p[1]) <= tol:
            return i
    points.append(p)
    return len(points) - 1


def _same(seq: np.ndarray, tol: float) -> None:
    d = Domain(size=1.0)
    d.point_tol = tol
    d._reset_points()
    ref: list = []
    for p in seq:
        assert d._register(p) == _linear(ref, tol, p)
    assert len(d.points) == len(ref)
    assert np.array_equal(np.array(d.points), np.array(ref))


def _near_tolerance(rng, tol: float, n: int, centre=(0.0, 0.0), spread=None) -> np.ndarray:
    """Points from a few seeds, each copied at offsets of exactly, just inside and just
    outside ``tol`` on one or both axes, shuffled, so many pairs sit on the boundary."""
    spread = 6 * tol if spread is None else spread
    seeds = np.asarray(centre) + rng.uniform(-spread, spread, (max(n // 8, 1), 2))
    offs = []
    for f in (0.0, 1.0, np.nextafter(1.0, 0.0), np.nextafter(1.0, 2.0), 0.5, 2.0, 3.999, 4.0, 4.001):
        for sx, sy in ((1, 0), (0, 1), (1, 1), (-1, 1), (-1, -1)):
            offs.append((sx * f * tol, sy * f * tol))
    offs = np.array(offs)
    pts = seeds[rng.integers(0, len(seeds), n)] + offs[rng.integers(0, len(offs), n)]
    return pts


@pytest.mark.parametrize("seed", range(40))
def test_random_points_near_the_tolerance(seed):
    rng = np.random.default_rng(seed)
    tol = float(10.0 ** rng.uniform(-12, 0))
    centre = rng.uniform(-1e3, 1e3, 2) * tol * rng.choice([0, 1, 1e4])
    _same(_near_tolerance(rng, tol, 400, centre), tol)


@pytest.mark.parametrize("seed", range(10))
def test_points_on_cell_boundaries(seed):
    """Coordinates on and one ulp beside the multiples of the cell width (4 * tol)."""
    rng = np.random.default_rng(100 + seed)
    tol = float(rng.choice([1e-9, 0.25, 1.0, 3.0e-7]))
    k = rng.integers(-20, 20, (300, 2)).astype(float) * 4 * tol
    nudge = rng.choice([-1, 0, 1], (300, 2))
    pts = np.where(nudge < 0, np.nextafter(k, -np.inf), np.where(nudge > 0, np.nextafter(k, np.inf), k))
    pts = np.concatenate([pts, pts + tol, pts - tol])
    rng.shuffle(pts)
    _same(pts, tol)


def test_zero_tolerance_merges_equal_points_only():
    rng = np.random.default_rng(7)
    base = rng.integers(-5, 5, (200, 2)).astype(float)
    pts = np.concatenate([base, base, np.nextafter(base, np.inf), [[0.0, -0.0], [-0.0, 0.0]]])
    rng.shuffle(pts)
    _same(pts, 0.0)


@pytest.mark.parametrize("offset", [1e12, -3e15, 1e300])
def test_far_from_the_origin_falls_back_to_the_scan(offset):
    """Coordinates over 2**40 cells from the origin take the linear scan: same answers."""
    rng = np.random.default_rng(3)
    tol = 1e-6
    pts = _near_tolerance(rng, tol, 200)
    pts[100:] += offset
    _same(pts, tol)


def test_huge_tolerance():
    rng = np.random.default_rng(5)
    _same(rng.uniform(-1.0, 1.0, (100, 2)) * 4e307, 1e308)   # cell width 4e308 is inf
