# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thin walls in the tetrahedron estimate (cad_document_v8.md section 7).

meshloom refines a facet that the opposite wall of a thin wall encroaches, so a wall thinner than
about the size is meshed with cells of about its thickness, and the count grows as (size / t)²
whatever the size. The estimate before meshing counts that (cad_mesh.thin_wall_excess), so a model
over the element limit is refused with CAD_MESH_LIMIT before any meshing, not after the mesher runs
into its point cap. Hand-built PLCs; no worker needed (the meshing test needs the compiled mesher).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent / "lib"))
from cad_plc_v2 import open_cup, single_box, slotted_block, wedge_prism  # noqa: E402

from simcase import DEFAULT_ELEMENT_COUNT_LIMIT, TETRAHEDRA_PER_VOLUME  # noqa: E402
from simcase.studio import cad_mesh  # noqa: E402

DOC = {"unit": "mm", "conditions": [], "bodies": []}


def estimate(solid, h):
    plc = cad_mesh.Plc(solid)
    return cad_mesh.estimate_tetrahedra(plc, cad_mesh.SizeField(DOC, plc, h)), plc


@pytest.mark.parametrize("t", [0.1, 0.25, 0.5])
@pytest.mark.parametrize("h", [1.0, 2.0])
def test_a_thin_plate_counts_its_volume_at_cells_of_its_thickness(t, h):
    """A plate 20 x 20 x t: every point lies in the wall, so the excess is V (1 / (1.26 t)³ - 1 / h³)
    (the side rims look across 20 mm and are no wall); within 5 % for the sampling of its faces."""
    plc = cad_mesh.Plc(single_box((0, 0, 0), (20, 20, t)))
    excess, samples = cad_mesh.thin_wall_excess(plc, "A", h)
    volume = 400 * t
    want = volume * (1 / (cad_mesh.THIN_SIZE * t) ** 3 - 1 / h ** 3)
    assert samples > 0
    assert excess == pytest.approx(want, rel=0.05)


@pytest.mark.parametrize("solid, area", [(single_box((0, 0, 0), (20, 20, 5)), 1200.0),
                                         # the block's 2400, the slot's two walls and floor in, its mouths out
                                         (slotted_block(0.5), 2400.0 + 2 * 10 * 20 - 2 * 0.5 * 10)],
                         ids=["thick block", "slot of air"])
def test_no_thin_wall_adds_nothing(solid, area):
    """A 5 mm plate at size 2 is no thin wall; a 0.5 mm slot is air between thick prongs, not a wall
    (its sides' inward normals point apart). The count is the volume and surface terms alone."""
    plc = cad_mesh.Plc(solid)
    assert cad_mesh.thin_wall_excess(plc, "A", 2.0) == (0.0, 0)
    got, _ = estimate(solid, 2.0)
    assert got == pytest.approx(4.734 * plc.measures["A"]["volume"] / 8 + 2.415 * area / 4)


def test_a_wall_at_the_threshold_is_not_thin():
    """The wall counts only below size / 1.26: a 2 mm cup at size 2 is estimated as before."""
    solid = open_cup(2.0)
    plc = cad_mesh.Plc(solid)
    assert cad_mesh.thin_wall_excess(plc, "A", 2.0) == (0.0, 0)


def test_the_estimate_refuses_a_thin_shell_before_meshing(monkeypatch):
    """A 0.1 mm cup at size 2: the mesher would insert more points than its cap (measured: refused
    after 34 s); the estimate is above the element limit, so meshing never starts."""
    def unexpected(*args, **kwargs):
        pytest.fail("a model over the limit reached the mesh worker")
    monkeypatch.setattr(cad_mesh.subprocess, "run", unexpected)
    solid = open_cup(0.1)
    count, _ = estimate(solid, 2.0)
    assert count > DEFAULT_ELEMENT_COUNT_LIMIT
    prepared = dict(doc=DOC, solid=solid, settings=dict(h_mm=2.0, quality="practical", alpha=1.0))
    started = time.perf_counter()
    reply = cad_mesh.mesh(prepared, jobs=None)
    assert reply["ok"] is False and reply["code"] == "CAD_MESH_LIMIT"
    assert time.perf_counter() - started < 5


def test_the_estimate_follows_the_mesher_on_a_thin_cup():
    """A 0.5 mm cup at size 2 (measured 24,421 tetrahedra, against 756 for the volume at the size
    alone): the estimate is within 0.8 to 1.3 of the count meshloom gives."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("compiled meshloom kernel required")
    solid = open_cup(0.5)
    count, plc = estimate(solid, 2.0)
    raw = meshloom.generate3d(plc.points, plc.facets, h=2.0, facet_tags=plc.tags,
                              region_points=[(plc.seeds["A"], "A")], quality="practical", alpha=meshloom.ALPHA)
    tets = len(raw["tetrahedra"])
    assert tets > 20 * TETRAHEDRA_PER_VOLUME * plc.measures["A"]["volume"] / 8     # the size alone misses it
    assert 0.8 <= tets / count <= 1.3, (tets, count)


@pytest.mark.parametrize("angle", [45.0, 30.0])
def test_a_wedge_is_no_thin_wall(angle):
    """Two faces meeting at 45 or 30 degrees approach each other only at their edge, where the mesher
    grades its cells (a cone head meeting its top face at 45 degrees was refused as over the limit by
    a rule that took any facing faces for a wall): no excess."""
    plc = cad_mesh.Plc(wedge_prism(angle))
    assert cad_mesh.thin_wall_excess(plc, "A", 2.0) == (0.0, 0)


def test_a_sharp_wedge_stays_finite():
    """At 10 degrees the faces are within the facing angle near the edge; the thickness floor
    (THIN_FLOOR of the size) keeps the excess finite and below the limit for this 20 mm prism."""
    plc = cad_mesh.Plc(wedge_prism(10.0))
    excess, samples = cad_mesh.thin_wall_excess(plc, "A", 2.0)
    assert samples > 0 and 0 < TETRAHEDRA_PER_VOLUME * excess < DEFAULT_ELEMENT_COUNT_LIMIT


def _walls(n, seed=3):
    """``n`` samples on two faces a varying distance apart, a side at right angles and a tilted one, in random
    order, with their unit inward normals."""
    rng = np.random.default_rng(seed)
    kind, x = rng.integers(0, 4, n), rng.uniform(0, 4, (n, 3))
    tilt = np.radians(rng.uniform(15, 35, n))                            # about the facing angle of 26 degrees
    points = np.where((kind == 0)[:, None], x * [1, 1, 0], np.where((kind == 1)[:, None], x * [1, 1, 0.1] + [0, 0, 0.3], x))
    zero = np.zeros(n)
    normals = np.select([(kind == k)[:, None] for k in range(4)],
                        [np.tile([0.0, 0, 1], (n, 1)), np.tile([0.0, 0, -1], (n, 1)), np.tile([1.0, 0, 0], (n, 1)),
                         np.stack([np.sin(tilt), zero, -np.cos(tilt)], axis=1)])
    return points, normals


def test_a_closed_body_finds_its_inward_side_without_measuring_every_triangle_for_each_tag(monkeypatch):
    plc = cad_mesh.Plc(open_cup(0.5))
    tri, inward, names, owner = cad_mesh._inward_surface(plc, "A")
    whole, middle = plc.body_triangles("A"), tri.mean(axis=1)
    assert len(names) > 5 and len(names) == owner[-1] + 1
    assert cad_mesh.winding_inside(middle + 1e-3 * inward, whole).all()
    assert not cad_mesh.winding_inside(middle - 1e-3 * inward, whole).any()
    monkeypatch.setattr(cad_mesh, "winding_inside", lambda *a: pytest.fail("every triangle measured"))
    assert all(np.array_equal(a, b) for a, b in zip(cad_mesh._inward_surface(plc, "A"), (tri, inward, names, owner)))


@pytest.mark.parametrize("block", [1, 700, 10**9])
def test_the_thickness_is_that_of_every_pair_whatever_the_block(monkeypatch, block):
    """Against the definition, pair by pair: the nearest facing sample ahead within reach."""
    monkeypatch.setattr(cad_mesh, "PAIRS_AT_ONCE", block)
    points, normals = _walls(400)
    want = np.full(len(points), np.inf)
    for i, (x, n) in enumerate(zip(points, normals)):
        for y, m in zip(points, normals):
            d = y - x
            if np.dot(d, d) <= 0.81 and np.dot(n, m) < -0.9 and np.dot(d, n) > 1e-9:
                want[i] = min(want[i], np.dot(d, n))
    assert 50 < np.isfinite(want).sum() < 350
    np.testing.assert_allclose(
        cad_mesh._wall_thickness(points, normals, 0.9, 1e-9), want, rtol=0, atol=1e-14)


def test_many_small_triangles_do_not_hold_every_pair_at_once(monkeypatch):
    """12,000 samples all within reach of each other make 72 million pairs, 1.1 GB as they were kept; the search
    must return blocks near PAIRS_AT_ONCE instead."""
    import scipy.spatial

    held = []

    class Tree(scipy.spatial.cKDTree):
        def query_pairs(self, *args, **kwargs):
            pytest.fail("every pair at once")

        def sparse_distance_matrix(self, *args, **kwargs):
            out = super().sparse_distance_matrix(*args, **kwargs)
            held.append(len(out))
            return out

    monkeypatch.setattr(scipy.spatial, "cKDTree", Tree)
    points, normals = _walls(12_000)
    thickness = cad_mesh._wall_thickness(points * 0.1, normals, 0.9, 1e-9)
    assert np.isfinite(thickness).sum() > 3000
    assert len(held) > 10 and max(held) <= cad_mesh.PAIRS_AT_ONCE
