# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductor motion in the 3D eddy-current engine: the motion checks and the motional matrix."""
from __future__ import annotations

import numpy as np
import pytest
from galerkin._eddy3d_motion import (
    Motion,
    Rotation,
    Translation,
    check_motion,
    motional_matrix,
    peclet_numbers,
)
from galerkin.core.spaces import TET_LOCAL_EDGES, EdgeSpace3D
from galerkin.core.tets import tet_gradients
from galerkin.mesh3d import Mesh3D, box_mesh
from scipy.constants import mu_0

# the degree-2 four-point rule on the reference tetrahedron (exact for C's linear-times-linear integrand)
_A, _B = 0.5854101966249685, 0.1381966011250105
RULE = np.full((4, 4), _B) + np.eye(4) * (_A - _B)


def tagged(mesh, inside):
    """The mesh with two regions: 'body' where ``inside`` (T,) and 'air' elsewhere."""
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces,
                  regions=np.where(inside, 1, 0), region_names=["air", "body"])


def centroids(mesh):
    return mesh.nodes[mesh.tets].mean(axis=1)


def box_with(test, n=6):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return tagged(mesh, test(centroids(mesh)))


def polar_prism(n_sector=24, rings=(0.3, 0.6, 1.0), layers=3, height=0.6, body_ring=1):
    """A disk of radius rings[-1] (a centre and rings of n_sector points) extruded in z; the body is the
    disk of radius rings[body_ring], a regular n_sector-gon prism. Prisms split by global vertex rank."""
    pts, tri = [(0.0, 0.0)], []
    ang = 2 * np.pi * np.arange(n_sector) / n_sector
    for r in rings:
        pts += [(r * np.cos(a), r * np.sin(a)) for a in ang]
    ring = lambda i, j: 1 + i * n_sector + (j % n_sector)           # noqa: E731
    for j in range(n_sector):
        tri.append((0, ring(0, j), ring(0, j + 1)))
        for i in range(len(rings) - 1):
            a, b, c, d = ring(i, j), ring(i, j + 1), ring(i + 1, j), ring(i + 1, j + 1)
            tri += [(a, b, d), (a, d, c)]
    p2, tri = np.array(pts), np.array(tri)
    n2 = len(p2)
    z = np.linspace(0.0, height, layers + 1)
    nodes = np.concatenate([np.column_stack([p2, np.full(n2, zk)]) for zk in z])
    tri = np.sort(tri, axis=1)                                      # rank = index: shared diagonals agree
    tets = []
    for k in range(layers):
        a, b, c = tri.T
        lo, hi = k * n2, (k + 1) * n2
        tets += [np.stack([a + lo, b + lo, c + lo, c + hi], 1), np.stack([a + lo, b + lo, b + hi, c + hi], 1),
                 np.stack([a + lo, a + hi, b + hi, c + hi], 1)]
    mesh = Mesh3D(nodes, np.vstack(tets))
    r = np.hypot(*centroids(mesh)[:, :2].T)
    return tagged(mesh, r < rings[body_ring])


def brute_force(space, sigma, vel):
    """C by the four-point rule on every tetrahedron, from the Whitney functions themselves."""
    mesh = space.mesh
    g, vol = tet_gradients(mesh)
    E = space.num_edges
    C = np.zeros((E, E))
    for t in range(mesh.num_tets):
        if not np.any(vel[t]):
            continue
        W = lambda lam: np.array([s * (lam[i] * g[t, j] - lam[j] * g[t, i])          # noqa: E731
                                  for (i, j), s in zip(TET_LOCAL_EDGES, space.signs[t])])
        curl = np.array([2 * s * np.cross(g[t, i], g[t, j]) for (i, j), s in zip(TET_LOCAL_EDGES, space.signs[t])])
        local = np.zeros((6, 6))
        for lam in RULE:
            v = lam @ vel[t]
            local += 0.25 * vol[t] * sigma[t] * W(lam) @ np.cross(v, curl).T
        ids = space.tet_edges[t]
        C[np.ix_(ids, ids)] += local
    return C


def _sigma(mesh, value=2.0e6):
    return np.where(mesh.regions == 1, value, 0.0)


@pytest.mark.parametrize("kind", ["translation", "rotation"])
def test_motional_matrix_against_a_quadrature_of_the_whitney_functions(kind):
    mesh = box_with(lambda c: (c[:, 2] > 0.3) & (c[:, 2] < 0.7), n=3)
    rng = np.random.default_rng(7)
    mesh = Mesh3D(mesh.nodes + 0.05 * rng.standard_normal(mesh.nodes.shape) * (mesh.nodes % 1 != 0),
                  mesh.tets, regions=mesh.regions, region_names=mesh.region_names)
    sigma = _sigma(mesh) * (1 + rng.random(mesh.num_tets))
    space = EdgeSpace3D(mesh)
    if kind == "translation":
        vel = np.where(mesh.regions[:, None, None] == 1, np.array([3.0, -1.0, 2.0]), 0.0) * np.ones((1, 4, 1))
    else:
        x = mesh.nodes[mesh.tets]
        w = np.array([0.2, -0.4, 1.0]) * 50.0
        vel = np.where(mesh.regions[:, None, None] == 1, np.cross(w, x - np.array([0.4, 0.5, 0.1])), 0.0)
    motion = Motion(mesh.regions == 1, np.where(mesh.regions == 1, 0, -1), vel, [0.0], False)
    C = motional_matrix(space, sigma, motion).toarray()
    ref = brute_force(space, sigma, vel)
    assert np.max(np.abs(C - ref)) <= 1e-12 * np.max(np.abs(ref))
    assert np.max(np.abs(C - C.T)) > 1e-3 * np.max(np.abs(C))       # not symmetric


def test_motional_matrix_annihilates_gradients():
    mesh = box_with(lambda c: c[:, 0] < 2.0, n=4)                   # everything conducts
    space = EdgeSpace3D(mesh)
    m = check_motion(mesh, [Translation("body", (1.0, 2.0, 0.5))], _sigma(mesh))
    C = motional_matrix(space, _sigma(mesh), m)
    phi = np.random.default_rng(3).standard_normal(mesh.num_nodes)
    grad = phi[space.edges[:, 1]] - phi[space.edges[:, 0]]
    assert np.max(np.abs(C @ grad)) <= 1e-12 * np.abs(C).max() * np.abs(grad).max() * 6


def test_zero_velocity_is_marked_for_skipping():
    mesh = box_with(lambda c: c[:, 2] < 0.5)
    for motion in ([Translation("body", (0.0, 0.0, 0.0))], [Rotation("body", (0, 0, 0), (0, 0, 1), 0.0)], []):
        m = check_motion(mesh, motion, _sigma(mesh))
        assert m.is_zero
    m = check_motion(mesh, [Translation("body", (1.0, 0.0, 0.0))], _sigma(mesh))
    assert not m.is_zero


def test_a_plate_through_the_domain_translates_along_its_plane():
    mesh = box_with(lambda c: (c[:, 2] > 1 / 3) & (c[:, 2] < 2 / 3))
    for v in [(5.0, 0.0, 0.0), (0.0, -2.0, 0.0), (1.0, 1.0, 0.0)]:
        m = check_motion(mesh, [Translation("body", v)], _sigma(mesh))
        assert m.interface_flux[0] <= 1e-12
        assert np.allclose(m.vertex_velocity[mesh.regions == 1], v)
        assert not np.any(m.vertex_velocity[mesh.regions == 0])
    with pytest.raises(ValueError, match="shape changes under the motion"):
        check_motion(mesh, [Translation("body", (1.0, 0.0, 0.1))], _sigma(mesh))


def test_a_block_inside_the_domain_cannot_translate():
    mesh = box_with(lambda c: np.all(np.abs(c - 0.5) < 0.25, axis=1), n=8)
    with pytest.raises(ValueError, match=r"constant cross-section along the velocity or end on the domain"):
        check_motion(mesh, [Translation("body", (1.0, 0.0, 0.0))], _sigma(mesh))


def test_a_regular_prism_rotates_about_its_axis_and_a_box_does_not():
    mesh = polar_prism()
    m = check_motion(mesh, [Rotation("body", (0, 0, 0), (0, 0, 2.0), 30.0)], _sigma(mesh))
    assert m.interface_flux[0] <= 1.0
    x = mesh.nodes[mesh.tets[mesh.regions == 1]]
    assert np.allclose(m.vertex_velocity[mesh.regions == 1], np.cross([0, 0, 30.0], x))
    for axis_point, axis in [((0.2, 0.0, 0.0), (0, 0, 1)), ((0, 0, 0), (1, 0, 0))]:     # eccentric; tilted
        with pytest.raises(ValueError, match="body of revolution about the axis"):
            check_motion(mesh, [Rotation("body", axis_point, axis, 30.0)], _sigma(mesh))
    box = box_with(lambda c: np.all(np.abs(c[:, :2] - 0.5) < 0.25, axis=1), n=8)       # a square bar
    with pytest.raises(ValueError, match="body of revolution about the axis"):
        check_motion(box, [Rotation("body", (0.5, 0.5, 0.0), (0, 0, 1), 30.0)], _sigma(box))


def test_a_cube_does_not_rotate_about_its_axis():
    cube = box_with(lambda c: np.all(np.abs(c - 0.5) < 0.25, axis=1), n=8)
    with pytest.raises(ValueError, match="body of revolution about the axis"):
        check_motion(cube, [Rotation("body", (0.5, 0.5, 0.5), (0, 0, 1), 10.0)], _sigma(cube))


def test_a_sliding_contact_is_refused():
    mesh = box_with(lambda c: (c[:, 2] > 1 / 3) & (c[:, 2] < 2 / 3))
    sigma = np.where(centroids(mesh)[:, 2] < 2 / 3, 1e6, 0.0)       # a conductor at rest under the plate
    with pytest.raises(ValueError, match="sliding contact"):
        check_motion(mesh, [Translation("body", (1.0, 0.0, 0.0))], sigma)


@pytest.mark.parametrize("motion, error, match", [
    (Translation("body", (1, 0, 0)), TypeError, "a sequence"),
    (["body"], TypeError, r"motion\[0\] must be a Translation or a Rotation"),
    ([Translation("air", (1, 0, 0))], ValueError, "zero conductivity"),
    ([Translation("body", (1, 0)), ], ValueError, "three finite numbers"),
    ([Translation("body", (np.nan, 0, 0))], ValueError, "finite"),
    ([Rotation("body", (0, 0, 0), (0, 0, 0), 1.0)], ValueError, "zero length"),
    ([Rotation("body", (0, 0, 0), (0, 0, 1), np.inf)], ValueError, "finite"),
    ([Translation("body", (1, 0, 0)), Translation("body", (2, 0, 0))], ValueError, "overlaps"),
    ([Translation("nowhere", (1, 0, 0))], ValueError, "unknown regions"),
])
def test_refusals(motion, error, match):
    mesh = box_with(lambda c: (c[:, 2] > 1 / 3) & (c[:, 2] < 2 / 3))
    with pytest.raises(error, match=match):
        check_motion(mesh, motion, _sigma(mesh))


def test_peclet_number():
    mesh = box_with(lambda c: (c[:, 2] > 1 / 3) & (c[:, 2] < 2 / 3), n=6)
    sigma = _sigma(mesh, 1e6)
    mu = np.full(mesh.num_tets, mu_0)
    m = check_motion(mesh, [Translation("body", (10.0, 0.0, 0.0))], sigma)
    pe = peclet_numbers(mesh, sigma, mu, m)
    body = mesh.regions == 1
    x = mesh.nodes[mesh.tets[body]][:, :, 0]
    assert np.allclose(pe[body], mu_0 * 1e6 * 10.0 * (x.max(1) - x.min(1)) / 2)
    assert np.allclose(pe[body], mu_0 * 1e6 * 10.0 / 6 / 2)     # every Kuhn tetrahedron spans one cell in x
    assert not np.any(pe[~body])
