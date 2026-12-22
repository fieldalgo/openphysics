# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._mesh_walk: segments through a tetrahedral mesh to their first wall (registered check P1).

The box makes every answer closed form: a segment inside arrives, one that leaves meets the plane its
largest ratio names. Segments are random, and also aimed through vertices, edges and faces."""
import numpy as np
import pytest

from galerkin import _mesh_walk
from galerkin._mesh_walk import ARRIVED, LOST, WALL, MeshWalk
from galerkin.mesh3d import Mesh3D, box_mesh, tag_faces_by_node_sets

SIZE = np.array([1.0, 0.7, 0.5])


def jittered(n=(7, 5, 4), amount=0.25, seed=3):
    """The box with its interior nodes moved, tags kept."""
    box = box_mesh(*SIZE, *n)
    nodes = box.nodes.copy()
    inner = np.all((nodes > 1e-12) & (nodes < SIZE - 1e-12), axis=1)
    nodes[inner] += np.random.default_rng(seed).uniform(-amount, amount, (inner.sum(), 3)) * SIZE / n
    mesh = Mesh3D(nodes, box.tets.copy(), box.boundary, regions=box.regions, region_names=box.region_names)
    assert mesh.volumes().min() > 0 and np.isclose(mesh.volumes().sum(), SIZE.prod(), rtol=1e-12)
    mesh.tagged_faces = tag_faces_by_node_sets(mesh, box.boundary)
    return mesh


def segments(mesh, count, seed):
    """Random segments, then segments through vertices, edge midpoints and face centres, and along edges."""
    rng = np.random.default_rng(seed)
    start = rng.uniform(0, 1, (count, 3)) * SIZE
    move = rng.normal(size=(count, 3)) * rng.choice([0.05, 0.3, 1.5], (count, 1))
    corner = mesh.nodes[mesh.tets[rng.integers(0, len(mesh.tets), 6000)]]
    aim = np.concatenate([corner[:2000, 0], corner[2000:4000, :2].mean(1), corner[4000:, :3].mean(1)])
    special = rng.uniform(0, 1, (6000, 3)) * SIZE
    edge = mesh.nodes[mesh.tets[rng.integers(0, len(mesh.tets), 3000)][:, :2]]
    along = edge[:, 1] - edge[:, 0]
    return (np.concatenate([start, special, edge[:, 0], edge.mean(1)]),
            np.concatenate([move, 2.0 * (aim - special), 3.0 * along, along]))


@pytest.mark.parametrize("make", [lambda: box_mesh(*SIZE, 7, 5, 4), jittered], ids=["aligned", "jittered"])
def test_segments_end_where_the_box_says(make):
    mesh = make()
    walk = MeshWalk(mesh)
    x, d = segments(mesh, 100_000, 5)
    state, tet, fraction, wall = walk.advance(walk.locate(x), x, d)
    assert not np.any(state == LOST)
    end = x + fraction[:, None] * d
    assert walk.barycentric(tet, end).min() >= -1e-12
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(d > 0, (SIZE - x) / d, np.where(d < 0, -x / d, np.inf))
    # a segment sliding in a wall (or within rounding of one end of it) has no single answer
    exact = np.maximum(ratio.min(axis=1), 0.0)
    clear = np.abs(exact - 1.0) > 1e-9
    leaves = exact < 1.0
    sliding = np.any((np.abs(d) < 1e-12) & ((np.abs(x) < 1e-12) | (np.abs(x - SIZE) < 1e-12)), axis=1)
    ordinary = clear & ~sliding
    assert ordinary.sum() > 100_000
    np.testing.assert_array_equal(state[ordinary] == WALL, leaves[ordinary])
    gone = ordinary & leaves
    place = np.linalg.norm(end[gone] - (x + exact[:, None] * d)[gone], axis=1)
    assert place.max() <= 1e-12 * np.linalg.norm(SIZE)
    # the wall's outward normal is the plane crossed (a corner may name either of its planes)
    axis = np.argmax(np.abs(walk.wall_normal[wall[gone]]), axis=1)
    rows = np.arange(gone.sum())
    np.testing.assert_allclose(ratio[gone][rows, axis], exact[gone], rtol=0, atol=1e-12)
    assert np.all(np.sign(walk.wall_normal[wall[gone]][rows, axis]) == np.sign(d[gone][rows, axis]))


def test_neighbours_and_walls_cover_every_face():
    mesh = jittered()
    walk = MeshWalk(mesh)
    t, i = np.nonzero(walk.neighbour >= 0)
    back = walk.neighbour[walk.neighbour[t, i]]
    assert np.all((back == t[:, None]).sum(axis=1) == 1)
    assert len(walk.wall_faces) == len(mesh.boundary_faces())
    p = mesh.nodes[walk.wall_faces]
    area = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]) / 2
    np.testing.assert_allclose(np.linalg.norm(area, axis=1)[:, None] * walk.wall_normal, area, atol=1e-15)


def test_a_hole_is_a_wall():
    """A segment across a cavity stops at its near side though its end lies in the mesh."""
    box = box_mesh(3.0, 1.0, 1.0, 3, 1, 1)
    centre = box.nodes[box.tets].mean(1)[:, 0]
    mesh = Mesh3D(box.nodes, box.tets[(centre < 1) | (centre > 2)])
    walk = MeshWalk(mesh)
    x, d = np.array([[0.2, 0.41, 0.33]]), np.array([[2.5, 0.0, 0.0]])
    for settle in (False, True):
        walk.crossing_limit = 0 if settle else walk.crossing_limit
        state, _, fraction, _ = walk.advance(walk.locate(x), x, d)
        assert state[0] == WALL and fraction[0] == pytest.approx(0.8 / 2.5, rel=1e-13)


def test_the_fallback_agrees_and_reports_what_it_cannot_place(monkeypatch):
    mesh = jittered()
    walk = MeshWalk(mesh)
    x, d = segments(mesh, 300, 8)
    x, d = x[:300], d[:300]
    tet = walk.locate(x)
    walked = walk.advance(tet, x, d)
    walk.crossing_limit = 0
    state, _, fraction, wall = walk.advance(tet, x, d)
    np.testing.assert_array_equal(state, walked[0])
    np.testing.assert_allclose(fraction, walked[2], atol=1e-12)
    np.testing.assert_array_equal(wall, walked[3])
    monkeypatch.setattr(walk, "locate", lambda p: np.full(len(p), -1))
    state = walk.advance(tet, x, d)[0]
    assert set(state[walked[0] == ARRIVED]) == {LOST}
    assert _mesh_walk.LOST not in walked[0]
