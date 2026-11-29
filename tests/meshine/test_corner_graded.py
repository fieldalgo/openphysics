# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""shapes.corner_graded: algebraic grading toward singular corners, measured on generated meshes."""
import numpy as np
import pytest

from meshine import Domain, generate, rectangle, shapes
from meshine.refine import _refuse_unresolved_points


def _square():
    domain = Domain(size=0.1)
    domain.add_region("a", rectangle(0.0, 0.0, 1.0, 1.0))
    return domain


def _edges(mesh):
    t = mesh.triangles
    e = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    p = mesh.nodes
    return np.linalg.norm(p[e[:, 0]] - p[e[:, 1]], axis=1), np.hypot(*(0.5*(p[e[:, 0]] + p[e[:, 1]])).T)


@pytest.mark.parametrize("order, mu", [(2, 0.75), (1, 0.5)])
def test_edge_lengths_follow_the_grading_exponent(order, mu):
    size_fn = shapes.corner_graded(0.1, [(0.0, 0.0)], length=1.0, alpha=0.5, order=order)
    mesh = generate(_square(), size_fn=size_fn)
    length, distance = _edges(mesh)
    bins = np.geomspace(3e-3, 0.3, 9)
    centers, means = [], []
    for lo, hi in zip(bins, bins[1:]):
        inside = (distance >= lo) & (distance < hi)
        if inside.sum() >= 5:
            centers.append(np.sqrt(lo*hi))
            means.append(np.exp(np.mean(np.log(length[inside]))))
    slope = np.polyfit(np.log(centers), np.log(means), 1)[0]
    assert abs(slope - mu) < 0.1, (slope, mu)


def test_the_floor_is_kept():
    floor = 1e-4
    size_fn = shapes.corner_graded(0.1, [(0.0, 0.0)], length=1.0, alpha=0.5, order=2, floor=floor)
    length, _ = _edges(generate(_square(), size_fn=size_fn))
    assert 0.1*floor < length.min() < 3*floor
    coarse = shapes.corner_graded(0.1, [(0.0, 0.0)], length=1.0, alpha=0.5, order=2, floor=1e-3)
    assert _edges(generate(_square(), size_fn=coarse))[0].min() > 0.1e-3


def test_no_corners_is_the_uniform_mesh():
    plain = generate(_square())
    graded = generate(_square(), size_fn=shapes.corner_graded(0.1, [], length=1.0))
    assert np.array_equal(plain.nodes, graded.nodes) and np.array_equal(plain.triangles, graded.triangles)
    assert np.all(shapes.corner_graded(0.1, [], length=1.0)(np.zeros(3), np.ones(3)) == 0.1)


def test_values_floor_and_domain_bound():
    f = shapes.corner_graded(0.1, [(0.0, 0.0)], length=1.0, alpha=0.5, order=2)
    assert np.allclose(f(np.array([1e-9, 1e-2, 1.0, 5.0]), np.zeros(4)), [1e-4, 0.1*1e-2**0.75, 0.1, 0.1])
    # per-corner alpha: the smallest mu (largest alpha) wins near its own corner
    g = shapes.corner_graded(0.1, [(0.0, 0.0), (1.0, 0.0)], length=1.0, alpha=[0.5, 2/3], order=1)
    assert np.isclose(g(np.array([0.99]), np.array([0.0]))[0], 0.1*0.01**(1/3))
    big = Domain(size=1.0)
    big.add_region("a", rectangle(0.0, 0.0, 3e3, 4e3))                      # extent 5e3
    bounded = shapes.corner_graded(10.0, [(0.0, 0.0)], length=1e3, alpha=0.5, order=2, floor=1e-9, domain=big)
    assert np.isclose(bounded(np.zeros(1), np.zeros(1))[0], shapes.QHULL_SAFE_FRACTION*5e3)
    assert bounded.floor == shapes.QHULL_SAFE_FRACTION*5e3 and bounded.size == 10.0
    assert np.isclose(f.floor, 1e-4) and shapes.corner_graded(0.1, [], length=1.0).floor == 0.1


@pytest.mark.parametrize("kwargs", [dict(size=0.0), dict(length=-1.0), dict(order=0), dict(order=True),
                                    dict(alpha=0.0), dict(alpha=1.5), dict(alpha=np.nan), dict(floor=1.0),
                                    dict(corners=[(np.inf, 0.0)])])
def test_refusals(kwargs):
    base = dict(size=0.1, corners=[(0.0, 0.0)], length=1.0)
    with pytest.raises(ValueError):
        shapes.corner_graded(**{**base, **kwargs})


def test_the_unresolved_point_message_states_the_limit():
    domain = _square()
    domain.build()
    points = np.array([[0.5, 0.5], [0.5 + 1e-12, 0.5]])
    with pytest.raises(RuntimeError, match=r"1e-7 of the extent \(1\.41e-07 here\).*above 1e-6 of the extent"):
        _refuse_unresolved_points(points, np.array([[1, 0, 0]]), domain)
