# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pruned distance and inside test of a triangle surface give the answers of measuring every triangle, bit for bit."""
import math
import time
from types import SimpleNamespace

import numpy as np
import pytest

from simcase.studio import cad_mesh, cad_near


def tube(radius, length, around, along, centre=(0.0, 0.0, 0.0)):
    """A closed cylinder surface: points and triangles, outward."""
    turn = 2 * math.pi * np.arange(around) / around
    points = [[radius * math.cos(t), radius * math.sin(t), length * k / along] for k in range(along + 1) for t in turn]
    points += [[0, 0, 0], [0, 0, length]]
    rows, low, high = [], len(points) - 2, len(points) - 1
    for i in range(around):
        j = (i + 1) % around
        for k in range(along):
            a, b, c, d = k * around + i, k * around + j, (k + 1) * around + i, (k + 1) * around + j
            rows += [[a, b, d], [a, d, c]]
        rows += [[low, j, i], [high, along * around + i, along * around + j]]
    return np.array(points) + np.array(centre), np.array(rows)


def box(low, high):
    points = np.array([[(low, high)[i >> k & 1][k] for k in range(3)] for i in range(8)], dtype=float)
    return points, np.array([[0, 2, 3], [0, 3, 1], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 6, 7], [2, 7, 3], [0, 4, 6],
                             [0, 6, 2], [1, 3, 7], [1, 7, 5]])


def surfaces():
    rng = np.random.default_rng(7)
    soup = rng.uniform(-5, 5, (300, 1, 3)) + rng.uniform(-1, 1, (300, 3, 3)) * 10.0 ** rng.uniform(-3, 1, (300, 1, 1))
    yield "soup", soup
    points, rows = tube(5.0, 40.0, 48, 12)
    yield "tube", points[rows]
    points, rows = tube(0.4, 900.0, 200, 1, (1e4, -3e3, 7.0))               # strips 900 long and 0.013 wide, far from the origin
    yield "needles", points[rows]
    points, rows = box((0, 0, 0), (30, 20, 1))
    yield "box", points[rows]
    yield "one", soup[:1]
    line = np.zeros((40, 3, 3))
    line[:, :, 0] = rng.uniform(0, 9, (40, 3))                               # no area: three corners on a line
    yield "no area", np.concatenate([line, np.repeat(rng.uniform(0, 9, (5, 1, 3)), 3, axis=1), soup[:20]])
    turned = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    yield "nearly no area", line[:30] @ turned.T * [1, 1, 1 + 1e-13]
    yield "repeated", np.concatenate([soup[:50], soup[:50], soup[:7, [2, 0, 1]]])


def queries(tri, count=400):
    rng = np.random.default_rng(11)
    low, high = tri.min(axis=(0, 1)), tri.max(axis=(0, 1))
    edge = float((high - low).max()) or 1.0
    some = tri[rng.integers(len(tri), size=count)]
    share = rng.dirichlet([1, 1, 1], count)
    on = (some * share[:, :, None]).sum(axis=1)
    grid = np.stack(np.meshgrid(*[np.linspace(0, 1, 6)] * 3, indexing="ij"), axis=-1).reshape(-1, 3)
    turn = rng.normal(size=(count, 3))
    turn /= np.linalg.norm(turn, axis=1)[:, None]
    return np.concatenate([
        rng.uniform(low - edge, high + edge, (count, 3)), on, on + turn * 1e-9 * edge, on + turn * 1e-3 * edge,      # on and beside
        tri.reshape(-1, 3)[:count], (tri + np.roll(tri, 1, axis=1)).reshape(-1, 3)[:count] / 2,                      # corners, edges
        low + grid * edge, (low + high) / 2 + turn * 1e3 * edge, (low + high) / 2 + turn * 1e7 * edge,              # an octree's, far
        np.repeat((low + high)[None] / 2, 5, axis=0)])


@pytest.mark.parametrize("name, tri", list(surfaces()), ids=lambda v: v if isinstance(v, str) else "")
def test_the_nearest_distance_is_the_least_of_all_bit_for_bit(name, tri):
    x = queries(tri)
    assert cad_near.Nearest(tri)(x).tobytes() == cad_mesh.point_triangle_distance(x, tri).tobytes()


def test_a_point_as_near_to_every_triangle_measures_them_all():
    points, rows = tube(5.0, 1.0, 3000, 1)
    tri = points[rows[2::4]]                                                 # caps and walls, seen from the axis
    x = np.array([[0.0, 0.0, 0.25 * i] for i in range(-8, 9)])
    assert cad_near.Nearest(tri)(x).tobytes() == cad_mesh.point_triangle_distance(x, tri).tobytes()


def test_the_split_into_parts_does_not_change_a_distance(monkeypatch):
    tri = dict(surfaces())["tube"]
    x = queries(tri)
    whole = cad_near.Nearest(tri)(x)
    points, rows = tube(5.0, 40.0, 48, 12)
    every = lambda y: cad_mesh.winding_inside(y, tri)                       # noqa: E731
    inside = cad_near.Inside(points, rows, every)(x)
    monkeypatch.setattr(cad_near, "PAIRS", 37)
    monkeypatch.setattr(cad_near, "POINTS", 97)
    assert cad_near.Nearest(tri)(x).tobytes() == whole.tobytes()
    assert np.array_equal(cad_near.Inside(points, rows, every)(x), inside)
    assert cad_near.Nearest(tri)(x[:0]).shape == cad_near.Inside(points, rows, every)(x[:0]).shape == (0,)


def test_the_size_field_joins_faces_of_one_size():
    (p, rows), (q, more) = tube(5.0, 40.0, 24, 6), box((20, 0, 0), (30, 20, 1))
    faces = [(0.5, p[rows]), (0.25, q[more]), (0.5, q[more[:2]] + 3.0)]
    sizes = cad_mesh.SizeField({}, SimpleNamespace(contacts={}), 4.0)
    sizes.faces = faces
    x = queries(p[rows])
    least = np.full(len(x), np.inf)
    for size, tri in faces:
        least = np.minimum(least, size + cad_mesh.point_triangle_distance(x, tri) / 2)
    assert sizes.faces_at(x).tobytes() == least.tobytes()


@pytest.mark.parametrize("points, rows", [tube(5.0, 40.0, 48, 12), tube(0.4, 900.0, 200, 1, (1e4, -3e3, 7.0)),
                                          box((0, 0, 0), (30, 20, 1))], ids=["tube", "needles", "box"])
def test_inside_is_the_winding_number_of_every_triangle(points, rows):
    # a hole and a second lump: two more closed surfaces, one turned inward
    hole, inward = box(points.mean(axis=0) - 0.1, points.mean(axis=0) + 0.1)
    lump, outward = box(points.max(axis=0) + 1, points.max(axis=0) + 2)
    rows = np.concatenate([rows, inward[:, ::-1] + len(points), outward + len(points) + len(hole)])
    points = np.concatenate([points, hole, lump])
    tri, asked = points[rows], []

    def every(x):
        asked.append(len(x))
        return cad_mesh.winding_inside(x, tri)
    x = queries(tri)
    inside = cad_near.Inside(points, rows, every)(x)
    assert np.array_equal(inside, cad_mesh.winding_inside(x, tri))
    assert inside.any() and not inside.all()
    rng = np.random.default_rng(3)
    asked.clear()
    off = rng.uniform(points.min(axis=0), points.max(axis=0), (2000, 3))
    assert np.array_equal(cad_near.Inside(points, rows, every)(off), cad_mesh.winding_inside(off, tri))
    assert sum(asked) < 20                                                  # a point off the surface needs no such sum


def test_an_open_surface_is_summed_over_every_triangle():
    points, rows = box((0, 0, 0), (30, 20, 1))
    x = queries(points[rows])
    open_, asked = rows[:-1], []

    def every(x):
        asked.append(len(x))
        return cad_mesh.winding_inside(x, points[open_])
    assert np.array_equal(cad_near.Inside(points, open_, every)(x), cad_mesh.winding_inside(x, points[open_]))
    assert asked == [len(x)]


def test_the_time_does_not_grow_with_the_triangles():
    points, rows = tube(5.0, 40.0, 256, 40)                                 # 20,992 triangles
    tri, x = points[rows], np.random.default_rng(5).uniform(-40, 40, (20_000, 3))
    nearest = cad_near.Nearest(tri)
    begun = time.process_time()
    nearest(x)
    fast = time.process_time() - begun
    begun = time.process_time()
    cad_mesh.point_triangle_distance(x[:200], tri)
    assert fast < 100 * (time.process_time() - begun) / 5                   # a fifth of the time of every triangle
