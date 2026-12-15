# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes of the same bodies (galerkin.coupling.transfer3d,
CAD stage 7d prototype, cad_document_v15.md section 9): point location, P1 interpolation per body, the
conservative transfer of a per-tetrahedron density with its per-body rescale, and points outside the
source. Expected values are closed forms: linear fields are reproduced to rounding, a uniform density
is moved exactly, totals are volumes times values, and distances to a box are by hand."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh, Mesh3D
from galerkin.coupling import transfer3d as T

L = (1.0, 0.5, 0.3)


def linear(x):
    return 2.0 + 3.0 * x[:, 0] - 1.0 * x[:, 1] + 0.5 * x[:, 2]


def two_bodies(mesh):
    """The box split at x = 0.5 into body 0 (x < 0.5) and body 1: a plane of grid nodes of both meshes."""
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    return Mesh3D(mesh.nodes, mesh.tets, regions=(centroid[:, 0] > 0.5).astype(int), region_names=["a", "b"])


@pytest.fixture(scope="module")
def meshes():
    return box_mesh(*L, 8, 5, 4), box_mesh(*L, 12, 6, 5)


def _bary_all(mesh, points):
    x = mesh.nodes[mesh.tets]
    inv = np.linalg.inv(np.transpose(x[:, 1:] - x[:, :1], (0, 2, 1)))
    lam = np.einsum("tij,ptj->pti", inv, points[:, None, :] - x[None, :, 0, :])
    return np.concatenate([1 - lam.sum(axis=2, keepdims=True), lam], axis=2)


def test_every_source_node_and_centroid_is_located_with_barycentric_coordinates(meshes):
    src, _ = meshes
    centroid = src.nodes[src.tets].mean(axis=1)
    loc = T.locate(src, centroid)
    assert (loc.tet == np.arange(len(src.tets))).all()
    assert np.allclose(loc.bary, 0.25, atol=1e-12)
    nodes = T.locate(src, src.nodes)
    assert (nodes.tet >= 0).all()
    assert np.allclose(np.sort(nodes.bary, axis=1), [0, 0, 0, 1], atol=1e-12)
    assert np.allclose(np.einsum("na,nab->nb", nodes.bary, src.nodes[src.tets[nodes.tet]]), src.nodes, atol=1e-14)


def test_a_point_on_shared_faces_and_edges_goes_to_the_lowest_holder_of_greatest_depth(meshes):
    src, _ = meshes
    x = src.nodes[src.tets]
    pts = np.concatenate([0.5 * (x[:, i] + x[:, j]) for i in range(4) for j in range(i + 1, 4)]
                         + [x[:, list(f)].mean(axis=1) for f in T.FACES])
    loc = T.locate(src, pts)
    least = _bary_all(src, pts).min(axis=2)
    best = least.max(axis=1)
    want = np.array([np.flatnonzero(least[p] >= best[p] - T.EPS)[0] for p in range(len(pts))])
    assert (loc.tet == want).all()
    assert ((least >= -T.EPS).sum(axis=1) > 1).any()        # ties exist: the rule decides
    perm = np.random.default_rng(3).permutation(len(pts))
    assert (T.locate(src, pts[perm]).tet == loc.tet[perm]).all()


def test_p1_interpolation_reproduces_a_linear_field_to_1e_12(meshes):
    src, tgt = meshes
    got = T.interpolate_p1(src, linear(src.nodes), tgt, outside_distance_limit=0.0)
    want = linear(tgt.nodes)
    assert np.abs(got.values - want).max() <= 1e-12 * np.abs(want).max()
    assert got.nodes_outside == 0 and got.max_outside == 0.0


def test_a_node_is_located_in_its_own_body_and_an_interface_node_in_the_first(meshes):
    src, tgt = (two_bodies(m) for m in meshes)
    assert set(T.tet_bodies(src).tolist()) == {0, 1}
    body = T.node_bodies(tgt)
    on = np.isclose(tgt.nodes[:, 0], 0.5)
    assert on.any() and (body[on] == 0).all() and (body[tgt.nodes[:, 0] > 0.5 + 1e-12] == 1).all()
    tet, bary, dist = T.evaluate_at(T.Source(src), tgt.nodes, body)
    assert (T.tet_bodies(src)[tet] == body).all() and (dist == 0).all()


def test_a_uniform_density_moves_exactly_and_each_body_keeps_its_total(meshes):
    src, tgt = (two_bodies(m) for m in meshes)
    q = np.where(T.tet_bodies(src) == 0, 3.0, 7.0)
    out = T.transfer_conservative(src, q, tgt, outside_distance_limit=0.0)
    want = np.where(T.tet_bodies(tgt) == 0, 3.0, 7.0)
    assert np.abs(out.raw - want).max() <= 1e-14 * 7 and np.abs(out.density - want).max() <= 1e-14 * 7
    vol = L[0] * L[1] * L[2]
    assert out.bodies[0]["total_source"] == pytest.approx(3.0 * vol / 2, rel=1e-14)
    assert out.bodies[1]["total_source"] == pytest.approx(7.0 * vol / 2, rel=1e-14)
    assert abs(out.relative_error_raw) <= 1e-14 and abs(out.relative_error) <= 1e-14
    assert out.points_outside == 0 and out.max_outside == 0.0


def test_a_varying_density_keeps_each_body_total_after_the_rescale_and_reports_the_raw_error(meshes):
    src, tgt = (two_bodies(m) for m in meshes)
    centroid = src.nodes[src.tets].mean(axis=1)
    q = 1.0 + centroid[:, 0] ** 2 + np.where(T.tet_bodies(src) == 0, 0.0, 5.0)
    out = T.transfer_conservative(src, q, tgt, outside_distance_limit=0.0)
    vs, vt = T.volumes(src), T.volumes(tgt)
    for b in (0, 1):
        s = float(vs[T.tet_bodies(src) == b] @ q[T.tet_bodies(src) == b])
        assert out.bodies[b]["total_source"] == pytest.approx(s, rel=1e-14)
        assert out.bodies[b]["total_target"] == pytest.approx(s, rel=1e-14)
        assert out.bodies[b]["total_raw"] == pytest.approx(
            float(vt[T.tet_bodies(tgt) == b] @ out.raw[T.tet_bodies(tgt) == b]), rel=1e-14)
    assert abs(out.relative_error) <= 1e-14
    # the quadrature of a piecewise-constant source errs a little, and the result keeps it
    assert 0 < abs(out.relative_error_raw) <= 1e-2
    assert out.total_raw == pytest.approx(out.total_source * (1 + out.relative_error_raw), rel=1e-14)


def test_points_outside_are_refused_beyond_the_body_limit_and_moved_within_it(meshes):
    src, _ = meshes
    f = linear(src.nodes)
    out = np.array([[1.1, 0.2, 0.1], [0.5, 0.25, 0.15], [0.5, -0.05, 0.35]])
    target = Mesh3D(np.vstack([out, out[0] + [0, 0, 1e-3]]), np.array([[0, 1, 2, 3]]))
    with pytest.raises(T.TransferRefused) as e:
        T.interpolate_p1(src, f, target, outside_distance_limit=0.0)
    assert list(e.value.nodes) == [0, 2, 3] and list(e.value.bodies) == [0, 0, 0]
    assert e.value.distances[:2] == pytest.approx([0.1, np.hypot(0.05, 0.05)], abs=1e-15)
    assert list(e.value.limits) == [0.0, 0.0, 0.0]
    assert np.allclose(e.value.points[0], out[0])
    # within reach (a per-body limit): the value at the nearest boundary point
    got = T.interpolate_p1(src, f, target, outside_distance_limit={0: 0.1 + 1e-12})
    near = np.array([[1.0, 0.2, 0.1], [0.5, 0.25, 0.15], [0.5, 0.0, 0.3], [1.0, 0.2, 0.101]])
    assert got.values == pytest.approx(linear(near), abs=1e-14)
    assert got.nodes_outside == 3 and got.max_outside == pytest.approx(0.1, abs=1e-15)
    with pytest.raises(T.TransferRefused) as e:
        T.interpolate_p1(src, f, target, outside_distance_limit=0.0999)
    assert list(e.value.nodes) == [0, 3]


def test_boundary_distance_is_exact_to_faces_edges_and_corners(meshes):
    src, _ = meshes
    p = np.array([[0.5, 0.25, 0.15], [-0.2, 0.25, 0.15], [1.3, 0.9, 0.15], [-0.3, -0.4, -1.2]])
    want = [0.15, 0.2, np.hypot(0.3, 0.4), np.sqrt(0.3 ** 2 + 0.4 ** 2 + 1.2 ** 2)]
    assert T.boundary_distance(src, p) == pytest.approx(want, abs=1e-15)


def test_the_outside_distance_limit_refuses_text_and_negative_values(meshes):
    src, tgt = meshes
    f = linear(src.nodes)
    for bad in ("0.1", b"0.1", None, True, {0: "0.1"}):
        with pytest.raises(TypeError):
            T.interpolate_p1(src, f, tgt, outside_distance_limit=bad)
        with pytest.raises(TypeError):
            T.transfer_conservative(src, np.ones(len(src.tets)), tgt, outside_distance_limit=bad)
    for bad in (-1e-9, {0: -1.0}, float("nan")):
        with pytest.raises(ValueError):
            T.interpolate_p1(src, f, tgt, outside_distance_limit=bad)
    with pytest.raises(TypeError):
        T.interpolate_p1(src, f, tgt)    # keyword-only and required: no silent default
