# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes (galerkin.coupling.transfer3d, CAD stage 7d prototype):
point location, P1 interpolation, the conservative L2 projection and points outside the source.
Expected values are closed forms: linear fields are reproduced to rounding, the integral of a linear
field over a box is its value at the centre times the volume, and distances to a box are by hand."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.coupling import transfer3d as T

L = (1.0, 0.5, 0.3)


def linear(x):
    return 2.0 + 3.0 * x[:, 0] - 1.0 * x[:, 1] + 0.5 * x[:, 2]


@pytest.fixture(scope="module")
def meshes():
    return box_mesh(*L, 7, 5, 4), box_mesh(*L, 11, 6, 5)


def test_every_source_node_and_centroid_is_located_with_barycentric_coordinates(meshes):
    src, _ = meshes
    centroid = src.nodes[src.tets].mean(axis=1)
    loc = T.locate(src, centroid)
    assert (loc.tet == np.arange(len(src.tets))).all()
    assert np.allclose(loc.bary, 0.25, atol=1e-12)
    nodes = T.locate(src, src.nodes)
    assert (nodes.tet >= 0).all()
    # a node is a vertex of the tetrahedron found: one coordinate 1, the others 0
    assert np.allclose(np.sort(nodes.bary, axis=1), [0, 0, 0, 1], atol=1e-12)
    assert np.allclose(np.einsum("na,nab->nb", nodes.bary, src.nodes[src.tets[nodes.tet]]), src.nodes, atol=1e-14)


def test_a_point_on_shared_faces_and_edges_goes_to_the_lowest_holder_of_greatest_depth(meshes):
    src, _ = meshes
    # the midpoints of every edge and the centroids of every face: on faces and edges shared by several
    # tetrahedra, at depth 0 in each up to rounding
    x = src.nodes[src.tets]
    pts = np.concatenate([0.5 * (x[:, i] + x[:, j]) for i in range(4) for j in range(i + 1, 4)]
                         + [x[:, list(f)].mean(axis=1) for f in T.FACES])
    loc = T.locate(src, pts)
    lam = _bary_all(src, pts)
    least = lam.min(axis=2)
    best = least.max(axis=1)
    want = np.array([np.flatnonzero(least[p] >= best[p] - T.EPS)[0] for p in range(len(pts))])
    assert (loc.tet == want).all()
    # held by several tetrahedra: the rule decides (ties exist)
    assert ((least >= -T.EPS).sum(axis=1) > 1).any()
    # the same answer however the points are ordered
    perm = np.random.default_rng(3).permutation(len(pts))
    again = T.locate(src, pts[perm])
    assert (again.tet == loc.tet[perm]).all()


def _bary_all(mesh, points):
    x = mesh.nodes[mesh.tets]
    e = np.transpose(x[:, 1:] - x[:, :1], (0, 2, 1))
    inv = np.linalg.inv(e)
    d = points[:, None, :] - x[None, :, 0, :]
    lam = np.einsum("tij,ptj->pti", inv, d)
    return np.concatenate([1 - lam.sum(axis=2, keepdims=True), lam], axis=2)


def test_p1_interpolation_reproduces_a_linear_field_to_rounding(meshes):
    src, tgt = meshes
    u = T.interpolate_p1(src, linear(src.nodes), tgt)
    assert np.abs(u - linear(tgt.nodes)).max() <= 1e-14 * np.abs(linear(tgt.nodes)).max()
    # several components at once
    v = T.interpolate_p1(src, np.column_stack([linear(src.nodes), 2 * linear(src.nodes)]), tgt)
    assert np.allclose(v[:, 1], 2 * v[:, 0], rtol=0, atol=1e-13)


@pytest.mark.parametrize("refine", [0, 1])
def test_the_projection_reproduces_a_linear_field_and_keeps_its_integral(meshes, refine):
    src, tgt = meshes
    f = linear(src.nodes)
    u = T.project_l2(src, f, tgt, refine=refine)
    assert np.abs(u - linear(tgt.nodes)).max() <= 1e-11
    rep = T.projection_report(src, f, tgt, u, refine=refine, reference_refine=2)
    vol = L[0] * L[1] * L[2]
    centre = linear(np.array([[L[0] / 2, L[1] / 2, L[2] / 2]]))[0]
    for key in ("source", "target_rule", "target_reference", "projected"):
        assert rep[key] == pytest.approx(centre * vol, rel=1e-12), key


def test_an_element_field_is_projected_conservatively(meshes):
    src, tgt = meshes
    rng = np.random.default_rng(7)
    f = rng.uniform(1.0, 2.0, len(src.tets))
    u = T.project_l2(src, f, tgt, kind="element", refine=1)
    rep = T.projection_report(src, f, tgt, u, kind="element", refine=1, reference_refine=2)
    # the projection keeps the integral its own rule gives, to the solver's tolerance
    assert rep["projected"] == pytest.approx(rep["target_rule"], rel=1e-11)
    # the rule's error against the exact source integral (a discontinuous field across source faces)
    assert abs(rep["target_rule"] - rep["source"]) <= 2e-3 * rep["source"]


def test_points_outside_are_refused_beyond_max_distance_and_moved_within_it(meshes):
    src, _ = meshes
    f = linear(src.nodes)
    out = np.array([[1.1, 0.2, 0.1], [0.5, 0.25, 0.15], [0.5, -0.05, 0.35]])
    with pytest.raises(T.TransferRefused) as e:
        T.interpolate_p1(src, f, out)
    assert list(e.value.nodes) == [0, 2]
    assert e.value.distances == pytest.approx([0.1, np.hypot(0.05, 0.05)], abs=1e-15)
    # within reach: the value at the nearest boundary point
    got = T.interpolate_p1(src, f, out, max_distance=0.1 + 1e-12)
    near = np.array([[1.0, 0.2, 0.1], [0.5, 0.25, 0.15], [0.5, 0.0, 0.3]])
    assert got == pytest.approx(linear(near), abs=1e-14)
    # just short of the farthest: that one alone is refused
    with pytest.raises(T.TransferRefused) as e:
        T.interpolate_p1(src, f, out, max_distance=0.0999)
    assert list(e.value.nodes) == [0]


def test_boundary_distance_is_exact_to_faces_edges_and_corners(meshes):
    src, _ = meshes
    p = np.array([[0.5, 0.25, 0.15], [-0.2, 0.25, 0.15], [1.3, 0.9, 0.15], [-0.3, -0.4, -1.2]])
    want = [0.15, 0.2, np.hypot(0.3, 0.4), np.sqrt(0.3 ** 2 + 0.4 ** 2 + 1.2 ** 2)]
    assert T.boundary_distance(src, p) == pytest.approx(want, abs=1e-15)
