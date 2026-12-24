# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The surface grading term of the expected tetrahedron count (cad_stage7c.md section 3.1).

A face sampled finer than the size keeps its boundary triangles, and the mesher grades the volume
from them up to the size. The expected count (cad_document_v16.md section 21.3) adds K × G, with G the sum over each body's boundary
triangles of A (1 / s² - 1 / h_b²) / 2 (s the longest edge capped at the body's size h_b) and K =
cad_mesh.SURFACE_GRADING_TETRAHEDRA. Hand-built PLCs whose facets are all triangles, so G is known in
closed form; no worker needed.
"""
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_plc_v2 import Builder, add_box, single_box  # noqa: E402

from simcase import TETRAHEDRA_PER_VOLUME  # noqa: E402
from simcase.studio import cad_mesh  # noqa: E402

DOC = {"unit": "mm", "conditions": [], "bodies": []}


def prism(n, r=5.0, height=10.0, layers=1, body="A", builder=None, x0=0.0):
    """A regular n-gon prism of circumradius ``r`` about the axis x = ``x0``, y = 0: each cap a fan of
    n triangles about its centre, the side ``layers`` rows of 2n right triangles (chord c by height /
    layers). Every facet is a triangle, so the PLC's triangles are these. Added to ``builder`` when one
    is given. Returns the solid (or the builder) and the prism's exact volume."""
    b = builder or Builder()
    ring = lambda z: [(x0 + r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n), z)
                      for i in range(n)]
    for z, flip, name in ((0.0, True, "start"), (height, False, "end")):
        pts = ring(z)
        for i in range(n):
            tri = [(x0, 0.0, z), pts[i], pts[(i + 1) % n]]
            b.facet(f"{body}/p/{name}", tri[::-1] if flip else tri)
    zs = [height * k / layers for k in range(layers + 1)]
    for k in range(layers):
        lo, hi = ring(zs[k]), ring(zs[k + 1])
        for i in range(n):
            j = (i + 1) % n
            b.facet(f"{body}/p/side", [lo[i], lo[j], hi[j]], locked=True)
            b.facet(f"{body}/p/side", [lo[i], hi[j], hi[i]], locked=True)
    area_cap = n * r * r * math.sin(2 * math.pi / n) / 2
    chord = 2 * r * math.sin(math.pi / n)
    volume = area_cap * height
    faces = [(f"{body}/p/start", area_cap, None), (f"{body}/p/end", area_cap, None),
             (f"{body}/p/side", n * chord * height, None)]
    b.body(body, volume, (x0 - r, -r, 0), (x0 + r, r, height), faces, seed=(x0, 0, height / 2))
    return (b if builder else b.solid()), volume


def grading_of_prism(n, r, height, layers, h):
    """G in closed form: a cap triangle has sides r, r and the chord c (area r² sin(2π/n) / 2,
    longest edge max(r, c)); a side triangle has legs c and height / layers (area c dz / 2, longest
    edge the diagonal)."""
    c, dz = 2 * r * math.sin(math.pi / n), height / layers
    term = lambda area, longest: area * (1 / min(longest, h) ** 2 - 1 / h ** 2) / 2
    caps = 2 * n * term(r * r * math.sin(2 * math.pi / n) / 2, max(r, c))
    side = 2 * n * layers * term(c * dz / 2, math.hypot(c, dz))
    return caps + side


def beside_the_grading(n, r, height, layers, h):
    """The prism's other terms: its volume, its two caps (the mesher may cut them) and its 2 n layers locked side triangles."""
    caps = n * r * r * math.sin(2 * math.pi / n)
    return (cad_mesh.TETRAHEDRA_PER_BODY_VOLUME * caps / 2 * height / h ** 3 + cad_mesh.TETRAHEDRA_PER_SURFACE * caps / h ** 2
            + cad_mesh.LOCKED_TETRAHEDRA * 2 * n * layers)


@pytest.mark.parametrize("n, layers, h", [(64, 20, 4.0), (128, 40, 8.0), (64, 20, 0.4)])
def test_the_grading_of_a_finely_sampled_prism_is_its_closed_form(n, layers, h):
    """At h 4 and 8 the side's triangles (diagonal 0.7 and 0.4 mm) are finer than the size and the
    caps' (longest edge r = 5 mm) are not: G is the side's term alone. At h 0.4 nothing is finer
    than the size and G is 0."""
    solid, _ = prism(n, layers=layers)
    plc = cad_mesh.Plc(solid)
    got = cad_mesh.surface_grading(plc, "A", h)
    assert got == pytest.approx(grading_of_prism(n, 5.0, 10.0, layers, h), rel=1e-12, abs=1e-9)
    if h < 0.5:
        assert got == 0.0
    else:
        assert got > 0


def test_a_box_triangulated_at_the_size_has_no_grading():
    """A 10 × 10 × 5 box: its facets' triangles are far longer than h 2, so the estimate is the
    volume and surface terms, V 500 mm³ and A 400 mm²."""
    solid = single_box()
    plc = cad_mesh.Plc(solid)
    assert cad_mesh.surface_grading(plc, "A", 2.0) == 0.0
    got = cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(DOC, plc, 2.0))
    assert got == pytest.approx(4.734 * 500 / 8 + 2.415 * 400 / 4)


def test_the_estimate_adds_k_times_the_grading():
    """Without mesh_size faces the estimate is the volume and surface terms + K G exactly (the prism is no
    thin wall at h 4: 10 mm across)."""
    n, layers, h = 64, 20, 4.0
    solid, volume = prism(n, layers=layers)
    plc = cad_mesh.Plc(solid)
    assert cad_mesh.thin_wall_excess(plc, "A", h) == (0.0, 0)
    got = cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(DOC, plc, h))
    want = (beside_the_grading(n, 5.0, 10.0, layers, h)
            + cad_mesh.SURFACE_GRADING_TETRAHEDRA * grading_of_prism(n, 5.0, 10.0, layers, h))
    assert got == pytest.approx(want, rel=1e-12)
    assert volume == pytest.approx(5 * n * 25 * math.sin(2 * math.pi / n))
    assert (cad_mesh.TETRAHEDRA_PER_BODY_VOLUME, cad_mesh.TETRAHEDRA_PER_SURFACE, cad_mesh.LOCKED_TETRAHEDRA,
            cad_mesh.SURFACE_GRADING_TETRAHEDRA) == (4.734, 2.415, 0.621, 14.859)


def test_each_body_is_graded_at_its_own_size():
    """A body mesh_size below h caps that body's size: G is taken at it."""
    n, layers = 64, 20
    solid, volume = prism(n, layers=layers)
    plc = cad_mesh.Plc(solid)
    doc = dict(DOC, bodies=[dict(body="A", mesh_size=2.0)])
    got = cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(doc, plc, 8.0))
    want = (beside_the_grading(n, 5.0, 10.0, layers, 2.0)
            + cad_mesh.SURFACE_GRADING_TETRAHEDRA * grading_of_prism(n, 5.0, 10.0, layers, 2.0))
    assert got == pytest.approx(want, rel=1e-12)


@pytest.mark.parametrize("size", [0.15, 1.5])
def test_a_mesh_size_face_adds_what_it_has_above_the_grading(monkeypatch, size):
    """With a mesh_size face the fine triangles are counted by both the octree excess and G, so only
    what the octree excess has above 20 G is added to the grading: at size 0.15 on a cap it is larger (about 21 900
    against 6 200), at 1.5 it is not (about 155)."""
    n, layers, h = 64, 20, 4.0
    solid, volume = prism(n, layers=layers)
    plc = cad_mesh.Plc(solid)
    doc = dict(DOC, conditions=[dict(id="bc1", kind="mesh_size", size=size, faces=["A/p/start"], unresolved=[])])
    sizes = cad_mesh.SizeField(doc, plc, h)
    base = beside_the_grading(n, 5.0, 10.0, layers, h)
    graded = 20.0 * grading_of_prism(n, 5.0, 10.0, layers, h)
    grading = cad_mesh.SURFACE_GRADING_TETRAHEDRA * grading_of_prism(n, 5.0, 10.0, layers, h)
    got = cad_mesh.estimate_tetrahedra(plc, sizes, limit=math.inf)
    monkeypatch.setattr(cad_mesh, "SURFACE_GRADING_TETRAHEDRA", 0.0)
    monkeypatch.setattr(cad_mesh, "FACE_GRADING_TETRAHEDRA", 0.0)
    octree = cad_mesh.estimate_tetrahedra(plc, sizes, limit=math.inf) - base
    assert octree > 0
    assert got == pytest.approx(base + grading + max(0.0, octree - graded), rel=1e-12)
    assert (octree > graded) == (size < 1.0)  # both branches are taken


def test_each_body_s_mesh_size_faces_are_compared_with_its_own_grading(monkeypatch):
    """Body A, a 10 x 10 x 5 box, has a mesh_size 0.15 face (its left side) and no grading (its
    triangles are longer than h 4). Body B, the finely sampled prism 40 mm away, has grading and no
    mesh_size face near it (the face's zone reaches 2 (4 - 0.15) = 7.7 mm). A body's octree excess is
    compared with its own grading, so A's is added in full: base + 6.3 E_A + K G_B. Comparing the two totals instead would
    take 20 G_B (about 6 200) from A's."""
    n, layers, h = 64, 20, 4.0
    b = Builder()
    add_box(b, "A", (0, 0, 0), (10, 10, 5))
    b, prism_volume = prism(n, layers=layers, body="B", builder=b, x0=50.0)
    plc = cad_mesh.Plc(b.solid())
    doc = dict(DOC, conditions=[dict(id="bc1", kind="mesh_size", size=0.15, faces=["A/box/left"], unresolved=[])])
    sizes = cad_mesh.SizeField(doc, plc, h)
    assert prism_volume == pytest.approx(5 * n * 25 * math.sin(2 * math.pi / n))
    base = 4.734 * 500 / h ** 3 + 2.415 * 400 / h ** 2 + beside_the_grading(n, 5.0, 10.0, layers, h)
    assert cad_mesh.surface_grading(plc, "A", h) == 0.0
    grading_b = cad_mesh.SURFACE_GRADING_TETRAHEDRA * grading_of_prism(n, 5.0, 10.0, layers, h)
    got = cad_mesh.estimate_tetrahedra(plc, sizes, limit=math.inf)
    monkeypatch.setattr(cad_mesh, "SURFACE_GRADING_TETRAHEDRA", 0.0)
    octree_a = cad_mesh.estimate_tetrahedra(plc, sizes, limit=math.inf) - base
    assert octree_a > grading_b > 0
    assert got == pytest.approx(base + octree_a + grading_b, rel=1e-12)
    assert octree_a == pytest.approx(TETRAHEDRA_PER_VOLUME * cad_mesh._face_excess(plc, sizes, lambda e: 0.0, math.inf)["A"], rel=1e-12)
