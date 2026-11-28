# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The public curved-surface samplers of ``meshloom.builder`` (requests R1 and R3 of the
3D geometry engine): ``sphere_patch``, ``cylinder_side``, ``sphere_frequency`` and
``circle_segments``.

They must give the builders' own surfaces bit for bit (``sphere``, ``via_in_slab``), put
every point on its surface to rounding and every ring at its height exactly, and combine
with other facets: a cylinder through a layered slab, its rings the holes of the layer
planes, and a sphere inside a box mesh with the samplers' triangles locked, no point added
on the curved surface, V1, the V2 contract and the slab's volume.
"""

from fractions import Fraction as F
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
from meshloom import builder as B  # noqa: E402

needs_kernel = pytest.mark.skipif(not meshloom.kernel_available(),
                                  reason="meshloom's compiled kernel is not built in this environment")


def ulps(x):
    return np.spacing(np.abs(np.asarray(x, dtype=float)))


@pytest.mark.parametrize("h", [0.5, 0.2, 0.1])
def test_sphere_patch_is_the_builders_sphere(h):
    s = B.sphere(h, center=(0.25, -0.5, 1.0), radius=0.75)
    p = B.sphere_patch((0.25, -0.5, 1.0), 0.75, h)
    assert np.array_equal(s["points"], p["points"])
    assert [f[0] for f in s["facets"]] == p["triangles"].tolist()
    assert p["frequency"] == B.sphere_frequency(0.75, h)
    n = p["frequency"]
    assert len(p["points"]) == 10 * n * n + 2 and len(p["triangles"]) == 20 * n * n


@pytest.mark.parametrize("h", [0.2, 0.1, 0.05])
def test_cylinder_side_is_the_via_side(h):
    v = B.via_in_slab(h)                     # C4: r = 0.3 through [-1, 1]^2 x [0, 1]
    c = B.cylinder_side((0.0, 0.0), 0.3, (0.0, 1.0), h)
    n = len(c["points"])
    assert np.array_equal(v["points"][:n], c["points"])
    assert [v["facets"][i][0] for i in v["locked_facets"]] == c["triangles"].tolist()
    assert v["facets"][0][1] == c["rings"][0][::-1].tolist() and v["facets"][1][1] == c["rings"][1].tolist()
    assert c["segments"] == B.circle_segments(0.3, h) == len(c["rings"][0])


def test_points_lie_on_their_surfaces():
    p = B.sphere_patch((1.0, 2.0, -3.0), 0.37, 0.05)
    r = np.linalg.norm(p["points"] - np.array([1.0, 2.0, -3.0]), axis=1)
    assert np.all(np.abs(r - 0.37) <= 4 * ulps(0.37) + 4 * ulps(3.0))
    levels = (-0.25, 0.1, 0.4, 1.3)
    c = B.cylinder_side((0.5, -0.75), 0.21, levels, 0.04)
    xy = c["points"][:, :2] - np.array([0.5, -0.75])
    assert np.all(np.abs(np.hypot(xy[:, 0], xy[:, 1]) - 0.21) <= 4 * ulps(0.21) + 4 * ulps(0.75))
    for z, ring in zip(levels, c["rings"]):
        assert np.all(c["points"][ring, 2] == z)          # bit for bit
        a = np.unwrap(np.arctan2(xy[ring, 1], xy[ring, 0]))
        assert np.all(np.diff(a) > 0)                     # counter-clockwise seen from +z
    zs = np.unique(c["points"][:, 2])
    assert zs[0] == levels[0] and zs[-1] == levels[-1]


def test_triangles_face_outward():
    p = B.sphere_patch((0.0, 0.0, 0.0), 1.0, 0.3)
    x = p["points"][p["triangles"]]
    nrm = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    assert np.all(np.einsum("ij,ij->i", nrm, x.sum(1)) > 0)
    c = B.cylinder_side((0.0, 0.0), 0.5, (0.0, 0.3, 1.0), 0.1)
    x = c["points"][c["triangles"]]
    nrm = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    out = x.sum(1)
    out[:, 2] = 0
    assert np.all(np.einsum("ij,ij->i", nrm, out) > 0)


def test_a_thin_interval_raises_the_segments():
    """A layer far thinner than the chord: segments grow until every interval is at least
    half a ring spacing (sqrt 3 / 2 chord) high."""
    levels = (0.0, 0.02, 1.0)
    c = B.cylinder_side((0.0, 0.0), 0.3, levels, 0.1)
    assert c["segments"] > B.circle_segments(0.3, 0.1) and c["segments"] % 8 == 0
    spacing = math.sqrt(3.0) / 2.0 * 2 * math.pi * 0.3 / c["segments"]
    assert min(b - a for a, b in zip(levels, levels[1:])) / spacing >= 0.5
    fixed = B.cylinder_side((0.0, 0.0), 0.3, levels, segments=32)
    assert fixed["segments"] == 32 and len(fixed["rings"][1]) == 32


def test_explicit_counts():
    assert B.sphere_patch((0, 0, 0), 1.0, frequency=3)["frequency"] == 3
    assert len(B.sphere_patch((0, 0, 0), 1.0, frequency=3)["points"]) == 92
    assert B.sphere_patch((0, 0, 0), 1.0, 0.1, frequency=2)["frequency"] == 2   # the count wins over h
    assert B.circle_segments(0.3, 0.1) == 24 and B.sphere_frequency(1.0, 0.2) == 6


@pytest.mark.parametrize("call", [
    lambda: B.sphere_patch((0, 0, 0), -1.0, 0.1),
    lambda: B.sphere_patch((0, 0, 0), 1.0, 0.0),
    lambda: B.sphere_patch((0, 0, 0), 1.0),
    lambda: B.sphere_patch((0, 0, 0), 1.0, frequency=0),
    lambda: B.sphere_patch((0, 0, math.nan), 1.0, 0.1),
    lambda: B.cylinder_side((0, 0), 0.3, (1.0, 0.0), 0.1),
    lambda: B.cylinder_side((0, 0), 0.3, (0.0,), 0.1),
    lambda: B.cylinder_side((0, 0), 0.3, (0.0, 1.0), 0.1, segments=12),
    lambda: B.cylinder_side((0, 0), 0.3, (0.0, 1.0)),
    lambda: B.circle_segments(0.0, 0.1),
    lambda: B.sphere_frequency(1.0, -1.0),
])
def test_bad_arguments(call):
    with pytest.raises(ValueError):
        call()


def layered_via(levels, h, radius=0.3):
    """The slab [-1, 1]^2 x [levels[0], levels[-1]] with layer planes at the inner levels and
    a z-axis cylinder of ``radius`` through all of them, its rings the layer planes' holes."""
    c = B.cylinder_side((0.0, 0.0), radius, levels, h)
    pts = [tuple(p) for p in c["points"].tolist()]

    def add(p):
        pts.append(p)
        return len(pts) - 1

    corners = {(sx, sy, j): add((float(sx), float(sy), float(z))) for j, z in enumerate(levels)
               for sx in (-1, 1) for sy in (-1, 1)}
    facets, tags, locked = [], [], []
    for j, ring in enumerate(c["rings"]):
        square = [corners[-1, -1, j], corners[1, -1, j], corners[1, 1, j], corners[-1, 1, j]]
        facets.append([square, ring.tolist()])
        tags.append(f"plane{j}")
    for j in range(len(levels) - 1):
        for (ax, ay), (bx, by) in (((-1, -1), (1, -1)), ((1, -1), (1, 1)), ((1, 1), (-1, 1)), ((-1, 1), (-1, -1))):
            facets.append([[corners[ax, ay, j], corners[bx, by, j], corners[bx, by, j + 1], corners[ax, ay, j + 1]]])
            tags.append(f"wall{j}")
    facets.append([c["rings"][0].tolist()])
    tags.append("via_bottom")
    facets.append([c["rings"][-1].tolist()])
    tags.append("via_top")
    for t in c["triangles"].tolist():
        locked.append(len(facets))
        facets.append([t])
        tags.append("via_side")
    seeds = [((0.0, 0.0, 0.5 * (levels[0] + levels[1])), "via")]
    seeds += [((0.8, 0.8, 0.5 * (a + b)), f"layer{j}") for j, (a, b) in enumerate(zip(levels, levels[1:]))]
    return c, dict(points=np.array(pts), facets=facets, facet_tags=tags, region_points=seeds, locked_facets=locked)


def check(m, kw, surface_points, on_surface, volume):
    """V1 (exact), the V2 contract, no node added on the curved surface, the total volume."""
    q = [[F(x) for x in p] for p in m["nodes"].tolist()]
    tets = m["tetrahedra"].tolist()

    def det(a, b, c, d):
        u, v, w = ([q[x][i] - q[a][i] for i in range(3)] for x in (b, c, d))
        return u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + \
            u[2] * (v[0] * w[1] - v[1] * w[0])

    vols = [det(*t) for t in tets]
    assert all(v > 0 for v in vols), "V1"
    owners = {}
    for t in tets:
        for i in range(4):
            owners.setdefault(tuple(sorted(t[:i] + t[i + 1:])), []).append(t[i])
    assert all(len(o) <= 2 for o in owners.values()), "V2 faces"
    exterior = sorted(f for f, o in owners.items() if len(o) == 1)
    tagged = sorted(tuple(sorted(f)) for fs in m["boundary_faces"].values() for f in fs.tolist())
    assert exterior == tagged, "V2 boundary faces"
    assert sorted(np.unique(m["tetrahedra"]).tolist()) == list(range(len(q))), "V2 orphans"
    assert set(m["regions"].tolist()) == set(range(len(m["region_names"]))), "V2 regions"
    nodes = m["nodes"]
    near = nodes[on_surface(nodes)]
    given = {tuple(p) for p in surface_points.tolist()}
    assert {tuple(p) for p in near.tolist()} == given, "a node was added on the curved surface"
    assert m["stats"]["locked_points_moved"] == 0
    total = float(sum(vols)) / 6
    assert abs(total - volume) <= 1e-12 * volume
    assert len(m["region_names"]) == len(kw["region_points"])


@needs_kernel
@pytest.mark.parametrize("levels, h", [((0.0, 0.4, 1.0), 0.2), ((0.0, 0.4, 1.0), 0.1), ((0.0, 0.02, 1.0), 0.1)])
def test_a_cylinder_through_layer_planes_meshes(levels, h):
    c, kw = layered_via(levels, h)
    m = meshloom.generate3d(h=h, **kw)

    def on_cylinder(x):
        return np.abs(np.hypot(x[:, 0], x[:, 1]) - 0.3) <= 1e-12

    check(m, kw, c["points"], on_cylinder, 4.0 * (levels[-1] - levels[0]))


@needs_kernel
@pytest.mark.parametrize("h", [0.3, 0.15])
def test_a_sphere_patch_inside_a_box_meshes(h):
    center, radius = (0.1, -0.2, 0.05), 0.5
    p = B.sphere_patch(center, radius, h)
    pts = [tuple(x) for x in p["points"].tolist()]
    corner = {}
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                corner[sx, sy, sz] = len(pts)
                pts.append((float(sx), float(sy), float(sz)))
    c = corner
    facets = [[[c[-1, -1, -1], c[-1, 1, -1], c[1, 1, -1], c[1, -1, -1]]], [[c[-1, -1, 1], c[1, -1, 1], c[1, 1, 1], c[-1, 1, 1]]],
              [[c[-1, -1, -1], c[1, -1, -1], c[1, -1, 1], c[-1, -1, 1]]], [[c[-1, 1, -1], c[-1, 1, 1], c[1, 1, 1], c[1, 1, -1]]],
              [[c[-1, -1, -1], c[-1, -1, 1], c[-1, 1, 1], c[-1, 1, -1]]], [[c[1, -1, -1], c[1, 1, -1], c[1, 1, 1], c[1, -1, 1]]]]
    tags = ["z0", "z1", "y0", "y1", "x0", "x1"]
    locked = []
    for t in p["triangles"].tolist():
        locked.append(len(facets))
        facets.append([t])
        tags.append("sphere")
    kw = dict(points=np.array(pts), facets=facets, facet_tags=tags,
              region_points=[(center, "ball"), ((0.9, 0.9, 0.9), "box")], locked_facets=locked)
    m = meshloom.generate3d(h=h, **kw)

    def on_sphere(x):
        return np.abs(np.linalg.norm(x - np.array(center), axis=1) - radius) <= 1e-12

    check(m, kw, p["points"], on_sphere, 8.0)
