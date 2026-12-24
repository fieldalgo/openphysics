# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``RoundSurfaceWarning`` of a mesh file: the volume that flat faces cut off a round shape, against the shape's own volume."""
import math
import re
import warnings

import numpy as np
import pytest

from galerkin import Mesh3D, RoundSurfaceWarning, read_msh, write_msh
from galerkin import round_surfaces


def octahedron(n):
    """Points and outward triangles of an octahedron |x| + |y| + |z| = 1 with n divisions of an edge."""
    index, points, faces = {}, [], []

    def at(p):
        if p not in index:
            index[p] = len(points)
            points.append(p)
        return index[p]
    for sx, sy, sz in np.ndindex(2, 2, 2):
        s = 1 - 2 * np.array([sx, sy, sz])

        def corner(i, j, s=s):
            return at(tuple(int(v) for v in s * (i, j, n - i - j)))
        for i in range(n):
            for j in range(n - i):
                cells = [(corner(i, j), corner(i + 1, j), corner(i, j + 1))]
                if i + j < n - 1:
                    cells.append((corner(i + 1, j), corner(i + 1, j + 1), corner(i, j + 1)))
                faces += [c if s.prod() > 0 else c[::-1] for c in cells]
    return np.array(points) / n, np.array(faces)


def star(points, faces):
    """The tetrahedra between a centre and the faces of a surface around it."""
    return np.vstack([points, np.zeros(3)]), np.column_stack([faces[:, [0, 2, 1]], np.full(len(faces), len(points))])


def ball(n, scale=(1, 1, 1)):
    p, f = octahedron(n)
    return star(p / np.linalg.norm(p, axis=1)[:, None] * scale, f)


def column(sides, rings, top=1.0, shift=0.0):
    """A regular prism (or a cone's frustum) of radius 1 to ``top`` between z = -1 and 1, every ring turned by ``shift`` steps."""
    z, points, faces = np.linspace(-1, 1, rings), [], []
    for k, h in enumerate(z):
        a = 2 * math.pi * (np.arange(sides) + shift * k) / sides
        r = 1 + (top - 1) * (h + 1) / 2
        points += [(r * math.cos(t), r * math.sin(t), h) for t in a]
    for k in range(rings - 1):
        for i in range(sides):
            a, b, c, d = (k * sides + i, k * sides + (i + 1) % sides, (k + 1) * sides + i, (k + 1) * sides + (i + 1) % sides)
            faces += [(a, b, c), (b, d, c)]
    low, high = len(points), len(points) + 1
    points += [(0, 0, -1), (0, 0, 1)]
    for i in range(sides):
        faces += [(low, (i + 1) % sides, i), (high, (rings - 1) * sides + i, (rings - 1) * sides + (i + 1) % sides)]
    return star(np.array(points, dtype=float), np.array(faces))


def read(tmp_path, nodes, tets):
    path = tmp_path / "m.msh"
    write_msh(Mesh3D(nodes, tets), path)
    with warnings.catch_warnings(record=True) as found:
        warnings.simplefilter("always")
        out = read_msh(path)
    return out, [str(w.message) for w in found if w.category is RoundSurfaceWarning], found


@pytest.mark.parametrize("shape, exact, words", [
    (ball(3), 4 * math.pi / 3, "a sphere of radius 1 m"), ((ball(6)[0], ball(6)[1][:, [0, 1, 3, 2]]), 4 * math.pi / 3, "a sphere of radius 1 m"),
    (column(12, 4, shift=0.5), 2 * math.pi, "a cylinder of radius 1 m"), (column(14, 3, top=0.5), 2 * math.pi * 1.75 / 3, "a cone")])
def test_a_known_surface_gives_the_lost_volume(tmp_path, shape, exact, words):
    mesh, (text,), found = read(tmp_path, *shape)
    lost = 100 * (1 - np.abs(mesh.volumes()).sum() / exact)
    assert lost > 2 and words in text and "If that surface was meant and not a polygon" in text
    assert float(re.search(r"the mesh is (\S+) % smaller", text)[1]) == pytest.approx(lost, rel=0.05, abs=0.06)
    assert found[0].filename == __file__                             # the warning points at the caller


def test_an_unknown_surface_is_estimated_from_its_angles(tmp_path):
    scale = (1.8, 1.2, 0.8)
    mesh, (text,), _found = read(tmp_path, *ball(6, scale))
    lost = 100 * (1 - np.abs(mesh.volumes()).sum() / (4 * math.pi / 3 * np.prod(scale)))
    assert "join at small angles. If they stand for a round surface" in text and "estimated from the angles alone" in text
    assert float(re.search(r"about (\S+) % smaller", text)[1]) == pytest.approx(lost, rel=0.25)


@pytest.mark.parametrize("shape", [star(*octahedron(4)), column(4, 3), column(6, 3), column(8, 4), column(9, 3), ball(12), column(40, 5)])
def test_flat_shapes_and_fine_meshes_are_quiet(tmp_path, shape):
    assert not read(tmp_path, *shape)[1]


def test_a_prism_of_nine_sides_is_quiet_in_every_direction():
    """Its sides turn by 40 degrees; the bound was that number too, and rounding decided (33 of 40 directions warned)."""
    nodes, tets = column(9, 3)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RoundSurfaceWarning)
        for seed in range(40):
            turn = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))[0]
            round_surfaces.check_round_surfaces(nodes @ turn, tets, where="here")


def tube(outer, inner, radius):
    """A tube between a regular polygon of ``outer`` sides in the unit circle and one of ``inner`` sides in a circle of ``radius``."""
    m = math.lcm(outer, inner)
    t = 2 * math.pi * np.arange(m) / m
    size = [r * math.cos(math.pi / s) / np.cos(t % (2 * math.pi / s) - math.pi / s) for s, r in ((outer, 1.0), (inner, radius))]
    nodes = np.vstack([np.column_stack([q * np.cos(t), q * np.sin(t), np.full(m, z)]) for z in (0.0, 1.0) for q in size])
    i = np.arange(m)
    j = (i + 1) % m
    a, b, c = np.sort(np.vstack([np.column_stack([i, j, m + j]), np.column_stack([i, m + j, m + i])]), axis=1).T
    up = 2 * m
    return nodes, np.concatenate([np.column_stack(q) for q in ((a, b, c, c + up), (a, b, b + up, c + up), (a, a + up, b + up, c + up))])


@pytest.mark.parametrize("sides, uncounted, twice", [
    ((16, 8, 0.8), True, False),                                     # 11 % larger, and the outside alone says 6 % smaller
    ((12, 12, 0.6), False, False),                                   # both counted, against each other
    ((16, 4, 0.5), False, True)])                                    # a square hole was drawn
def test_a_tube_whose_two_surfaces_act_against_each_other(sides, uncounted, twice):
    nodes, tets = tube(*sides)
    with pytest.warns(RoundSurfaceWarning) as found:
        round_surfaces.check_round_surfaces(nodes, tets, where="here")
    text = str(found[0].message)
    assert ("Not counted: faces that meet at 39 to 75 degrees; if they stand for a round hole" in text) == uncounted
    assert ("or the mesh larger than the shape" in text) == uncounted and ("by twice as much" in text) == twice


def test_a_polygon_of_many_sides_cannot_be_told_from_a_round_bar(tmp_path):
    """One element per side: a known false alarm, said on the page. With two per side the nodes are off the circle and it is quiet."""
    assert len(read(tmp_path, *column(16, 3))[1]) == 1
    points, tets = column(16, 3)
    halves = points[np.arange(16)][:, :2]
    doubled, faces = column(32, 3)
    for ring in range(3):
        doubled[ring * 32:(ring + 1) * 32:2, :2] = halves
        doubled[ring * 32 + 1:(ring + 1) * 32:2, :2] = (halves + np.roll(halves, -1, axis=0)) / 2
    assert not read(tmp_path, doubled, faces)[1]


def test_a_round_region_and_the_body_around_it(tmp_path):
    """A ball of radius 0.5 in an octahedron: the ball is smaller; without it the body around the hole is larger."""
    p, f = octahedron(3)
    n = len(p)
    inner = 0.5 * p / np.linalg.norm(p, axis=1)[:, None]
    a, b, c = np.sort(f, axis=1).T                                    # so that neighbouring prisms are cut alike
    shell = np.concatenate([np.column_stack(t) for t in ((a, b, c, c + n), (a, b, c + n, b + n), (a, b + n, c + n, a + n))])
    nodes = np.vstack([p, inner, np.zeros(3)])
    core = np.column_stack([f + n, np.full(len(f), 2 * n)])
    tets, regions = np.vstack([shell, core]), np.repeat([0, 1], [len(shell), len(core)])
    around = np.abs(Mesh3D(nodes, shell).volumes()).sum() / (4 / 3 - math.pi / 6) - 1
    with pytest.warns(RoundSurfaceWarning) as found:                 # write_msh keeps no regions of a 3D mesh
        round_surfaces.check_round_surfaces(nodes, tets, regions, ["around", "ball"], where="here")
    text = str(found[0].message)
    assert "region 'ball': the nodes of its smooth faces lie on a sphere of radius 0.5 m" in text and "region 'around'" in text
    assert f"{100 * around:.2g} % larger" in text and "15 % smaller" in text
    _mesh, texts, _found = read(tmp_path, nodes[:-1], shell)
    assert len(texts) == 1 and f"{100 * around:.2g} % larger in volume" in texts[0]


def test_the_mesh_is_the_same_and_a_filter_silences(tmp_path, monkeypatch):
    mesh, texts, _found = read(tmp_path, *ball(3))
    monkeypatch.setattr("galerkin.gmsh.check_round_surfaces", lambda *a, **k: None)
    plain, none, _found = read(tmp_path, *ball(3))
    assert texts and not none
    for name in ("nodes", "tets"):
        assert getattr(mesh, name).tobytes() == getattr(plain, name).tobytes()


def test_the_surface_of_a_mesh_of_many_nodes_is_found_the_same_way():
    """Above two million nodes the three node numbers of a face do not fit one int64."""
    nodes, tets = ball(3)
    regions = np.zeros(len(tets), dtype=np.int64)
    small, _of = round_surfaces._region_faces(tets, regions)
    large, _of = round_surfaces._region_faces(tets + 3_000_000, regions)
    canonical = [sorted(map(tuple, np.sort(f, axis=1).tolist())) for f in (small, large - 3_000_000)]
    assert canonical[0] == canonical[1] and len(small) == len(tets)
    p = nodes[small]
    assert (np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p.mean(axis=1)) > 0).all()      # outward
