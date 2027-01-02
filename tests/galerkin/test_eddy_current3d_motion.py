# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductor motion in the 3D eddy-current engine: the motion checks and the motional matrix."""
from __future__ import annotations

import warnings

import numpy as np
import pytest
from galerkin._eddy3d_motion import (
    Motion,
    MovingConductorBoundaryWarning,
    MovingConductorPecletWarning,
    Rotation,
    Translation,
    check_motion,
    flux_wall_exits,
    motional_matrix,
    peclet_numbers,
    skin_cells,
)
from galerkin.core.spaces import TET_LOCAL_EDGES, EdgeSpace3D
from galerkin.core.tets import tet_gradients
from galerkin.eddy_current3d import Conductor, StrandedCoil, solve_eddy_current_3d
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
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


def test_the_coarsest_cube_does_not_rotate_either():
    """Two triangles per face: |v_hat . n| = 0.71 at the corners, within 2 l_F/(2r) = 1.41, beyond the cap 0.3."""
    cube = box_with(lambda c: np.all(np.abs(c - 0.5) < 1 / 6, axis=1), n=3)      # the middle cell of 3 x 3 x 3
    with pytest.raises(ValueError, match="body of revolution about the axis"):
        check_motion(cube, [Rotation("body", (0.5, 0.5, 0.5), (0, 0, 1), 10.0)], _sigma(cube))


def test_a_magnetised_moving_body_warns_that_the_force_is_lorentz():
    mesh, sigma, coil = plate_and_coil()
    with pytest.warns(UserWarning, match="without the force on the magnetisation"):
        solve_eddy_current_3d(mesh, angular_frequency=300.0, electrical_conductivity=sigma, flux_walls=WALLS,
                              stranded_coils=[coil], relative_permeability=np.where(mesh.regions == 1, 50.0, 1.0),
                              motion=[Translation("body", (0.01, 0.0, 0.0))])


def test_a_sliding_contact_is_refused():
    mesh = box_with(lambda c: (c[:, 2] > 1 / 3) & (c[:, 2] < 2 / 3))
    sigma = np.where(centroids(mesh)[:, 2] < 2 / 3, 1e6, 0.0)       # a conductor at rest under the plate
    with pytest.raises(ValueError, match="sliding contact"):
        check_motion(mesh, [Translation("body", (1.0, 0.0, 0.0))], sigma)


def _bar_and_blocks(gap):
    """A bar 3/8 < y, z < 5/8 along x through the unit box (8 cells) and two conducting blocks above it, at
    y < 3/8 and y > 5/8, z > 5/8 + gap: with gap 0 each block touches one of the bar's top edges only."""
    mesh = box_with(lambda c: (np.abs(c[:, 1] - 0.5) < 1 / 8) & (np.abs(c[:, 2] - 0.5) < 1 / 8), n=8)
    c = centroids(mesh)
    blocks = (np.abs(c[:, 1] - 0.5) > 1 / 8) & (c[:, 2] > 5 / 8 + gap)
    return mesh, np.where((mesh.regions == 1) | blocks, 1e6, 0.0), blocks


def test_a_contact_along_an_edge_is_refused_and_one_cell_of_air_is_not():
    mesh, sigma, _ = _bar_and_blocks(0.0)
    with pytest.raises(ValueError, match="shared face, edge or node"):
        check_motion(mesh, [Translation("body", (0.02, 0.0, 0.0))], sigma)
    mesh, sigma, _ = _bar_and_blocks(1 / 8)
    check_motion(mesh, [Translation("body", (0.02, 0.0, 0.0))], sigma)


def test_two_moving_bodies_sharing_an_edge_are_refused():
    mesh, sigma, blocks = _bar_and_blocks(0.0)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces,
                  regions=np.where(blocks, 2, mesh.regions), region_names=["air", "body", "blocks"])
    with pytest.raises(ValueError, match="sliding contact"):
        check_motion(mesh, [Translation("body", (0.02, 0.0, 0.0)), Translation("blocks", (0.0, 0.0, 0.0))],
                     sigma)


def test_the_motional_layer_is_measured_along_the_source_not_the_box():
    """A plate through boxes 1 and 2 long with the same cells and source: the same skin cells; without a source
    the plate's own extent (the box length) is used."""
    cells = []
    for length, n in ((1.0, 8), (2.0, 16)):
        mesh = box_mesh(length, 1.0, 1.0, n, 8, 8)
        c = centroids(mesh)
        mesh = tagged(mesh, (c[:, 2] > 3 / 8) & (c[:, 2] < 5 / 8))
        source = (np.abs(c[:, 0] - length / 2) < 0.25) & (c[:, 2] > 6 / 8)
        sigma, mu = _sigma(mesh, 1e6), np.full(mesh.num_tets, mu_0)
        m = check_motion(mesh, [Translation("body", (1.0, 0.0, 0.0))], sigma)
        cells.append((skin_cells(mesh, sigma, mu, m, 0.0, source), skin_cells(mesh, sigma, mu, m, 0.0)))
    assert cells[0][0] == pytest.approx(cells[1][0], rel=1e-12)
    assert cells[1][1] == pytest.approx(np.sqrt(2) * cells[0][1], rel=1e-12)


def test_the_kind_of_motion_comes_from_the_entry_not_the_mean_velocity():
    """Moving an inner node of a tall rotating prism by 1e-6 does not turn it into a translation (whose layer would
    use the extent across the axis, 1.2, not the height, 3)."""
    mesh = polar_prism(height=3.0)
    sigma, mu = _sigma(mesh, 1e6), np.full(mesh.num_tets, mu_0)
    rot = [Rotation("body", (0, 0, 0), (0, 0, 1), 30.0)]
    a = skin_cells(mesh, sigma, mu, check_motion(mesh, rot, sigma), 0.0)
    nodes = mesh.nodes.copy()
    inner = np.flatnonzero((np.hypot(*nodes[:, :2].T) < 0.31) & (nodes[:, 2] > 0) & (nodes[:, 2] < 3.0))[0]
    nodes[inner, 0] += 1e-6
    moved = Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names)
    b = skin_cells(moved, sigma, mu, check_motion(moved, rot, sigma), 0.0)
    assert b == pytest.approx(a, rel=1e-4)


def test_a_rotating_body_sliding_along_a_flux_wall_does_not_cross_it():
    """The whole disk of a regular prism rotates; its faceted side (144 faces) is the wall."""
    mesh = polar_prism(body_ring=2)
    sigma = _sigma(mesh, 1e6)
    m = check_motion(mesh, [Rotation("body", (0, 0, 0), (0, 0, 1), 30.0)], sigma)
    side = mesh.boundary_faces()
    side = side[np.all(np.hypot(*mesh.nodes[side][:, :, :2].transpose(2, 0, 1)) > 0.99, axis=1)]
    assert len(side) == 144
    assert flux_wall_exits(mesh, m, side) == (0, 0.0)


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


# ---------------------------------------------------------------------------------------------- the solve

WALLS = ["x0", "x1", "y0", "y1", "z0", "z1"]


def plate_and_coil(n=8, sigma_value=4.0e5):
    """A plate 3/8 < z < 5/8 through the unit box and a loop of current (curl of a bump) above it."""
    mesh = box_with(lambda c: (c[:, 2] > 3 / 8) & (c[:, 2] < 5 / 8), n=n)
    sigma = _sigma(mesh, sigma_value)

    def T(P):
        r2 = (P[:, 0] - 0.5) ** 2 + (P[:, 1] - 0.5) ** 2
        g = np.clip(1 - r2 / 0.3 ** 2, 0, None) ** 2
        h = np.clip(1 - ((P[:, 2] - 0.8125) / 0.07) ** 2, 0, None) ** 2
        return np.column_stack([0 * g, 0 * g, g * h])
    J = curl_current_density(mesh, T)
    return mesh, sigma, StrandedCoil(J, 0.0)


def test_steady_translation_in_a_uniform_field():
    """J = sigma v x B in a plate shorted through the walls: P = sigma |v x B|^2 V = -F . v."""
    mesh = box_with(lambda c: (c[:, 2] > 3 / 8) & (c[:, 2] < 5 / 8), n=8)
    v = np.array([0.3, 0.1, 0.0])

    def wall(P):                                                   # B = z_hat
        return np.column_stack([-0.5 * (P[:, 1] - 0.5), 0.5 * (P[:, 0] - 0.5), 0 * P[:, 0]]) + 0j
    r = solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=_sigma(mesh, 1.0),
                              flux_walls=WALLS, wall_vector_potential=wall, motion=[Translation("body", v)])
    P, F = r.body_loss[0, 0], r.lorentz_force[0, :, 0]
    assert P == pytest.approx(0.25 * (0.1 ** 2 + 0.3 ** 2), rel=1e-12)
    assert abs(P + F @ v) <= 1e-12 * P
    assert r.motion_info["formulation"] == "A-phi steady"


def test_steady_rotation_power_identity():
    mesh = polar_prism()
    faces = mesh.boundary_faces()
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"outer": faces}, regions=mesh.regions,
                  region_names=mesh.region_names)

    def wall(P):                                                   # B = x_hat: A = (0, -z, 0) ... curl = x_hat
        return np.column_stack([0 * P[:, 0], -P[:, 2], 0 * P[:, 0]]) + 0j
    omega = 40.0
    r = solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=_sigma(mesh, 1e4),
                              flux_walls=["outer"], wall_vector_potential=wall,
                              motion=[Rotation("body", (0, 0, 0), (0, 0, 1), omega)])
    P, T = r.body_loss[0, 0], r.lorentz_torque[0, :, 0]
    assert P > 0
    assert abs(P + omega * T[2]) <= 1e-12 * P


@pytest.mark.parametrize("v", [(2.0, 0.0, 0.0), (0.0, -3.0, 0.0)])
def test_time_harmonic_power_identity_with_a_coil(v):
    """1/2 Re(V I*) of the coil (no resistance) = the conductor's loss + F . v."""
    mesh, sigma, coil = plate_and_coil()
    r = solve_eddy_current_3d(mesh, angular_frequency=300.0, electrical_conductivity=sigma, flux_walls=WALLS,
                              stranded_coils=[coil], motion=[Translation("body", v)])
    supplied = 0.5 * np.real(r.stranded_voltage[0, 0])
    P, F = r.body_loss[0, 0], r.lorentz_force[0, :, 0]
    assert abs(supplied - (P + F @ np.asarray(v))) <= 1e-10 * P
    assert r.dissipated_power[0] == pytest.approx(P, rel=1e-12)


def test_steady_without_motion_is_magnetostatics():
    mesh, sigma, coil = plate_and_coil()
    r = solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=WALLS,
                              stranded_coils=[coil])
    m = solve_magnetostatics_3d(mesh, current_density=coil.current_density, flux_walls=WALLS)
    B, Bm = r.magnetic_flux_density[:, :, 0].real, m.magnetic_flux_density
    assert np.max(np.abs(B - Bm)) <= 1e-12 * np.max(np.abs(Bm))
    assert r.dissipated_power[0] == 0.0


def test_zero_velocity_gives_the_bytes_of_no_motion():
    mesh, sigma, coil = plate_and_coil(n=8)
    kw = dict(angular_frequency=300.0, electrical_conductivity=sigma, flux_walls=WALLS, stranded_coils=[coil])
    r0 = solve_eddy_current_3d(mesh, **kw)
    for motion in ([Translation("body", (0.0, 0.0, 0.0))], [Rotation("body", (0, 0, 0), (0, 0, 1), 0.0)]):
        r1 = solve_eddy_current_3d(mesh, motion=motion, **kw)
        for name in ("vector_potential", "electric_field", "magnetic_flux_density", "dissipated_power", "impedance"):
            assert getattr(r0, name).tobytes() == getattr(r1, name).tobytes()
        assert r1.lorentz_force is None and r1.motion_info["peclet_max"] == 0.0


def test_peclet_above_one_is_refused_unless_accepted():
    mesh, sigma, coil = plate_and_coil(n=8, sigma_value=4.0e7)
    kw = dict(angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=WALLS, stranded_coils=[coil],
              motion=[Translation("body", (1.0, 0.0, 0.0))])     # Pe = mu0 sigma v h/2 = 3.14 at h = 1/8
    with pytest.raises(ValueError, match=r"Peclet number .* reaches 3.14.*accept_peclet=True"):
        solve_eddy_current_3d(mesh, **kw)
    with pytest.warns(MovingConductorPecletWarning, match="reaches 3.14"):
        r = solve_eddy_current_3d(mesh, accept_peclet=True, **kw)
    assert r.motion_info["peclet_accepted"] and r.motion_info["peclet_max"] == pytest.approx(np.pi, rel=1e-6)


def test_solve_refusals():
    mesh, sigma, coil = plate_and_coil(n=8)
    kw = dict(electrical_conductivity=sigma, flux_walls=WALLS, stranded_coils=[coil])
    with pytest.raises(ValueError, match='solver="hx-pcg" takes neither motion'):
        solve_eddy_current_3d(mesh, angular_frequency=1.0, solver="hx-pcg",
                              motion=[Translation("body", (1.0, 0, 0))], **kw)
    term = (mesh.faces_tagged("x0"), mesh.faces_tagged("x1"))
    with pytest.raises(ValueError, match="angular_frequency=0 takes no voltage-driven conductors"):
        solve_eddy_current_3d(mesh, angular_frequency=0.0, conductors=[Conductor("body", term)], **kw)
    with pytest.raises(ValueError, match=r"angular_frequency must be a real scalar >= 0"):
        solve_eddy_current_3d(mesh, angular_frequency=-1.0, **kw)
    for bad in (None, 3):
        with pytest.raises(TypeError, match=r"motion must be a sequence of Translation / Rotation entries \(\(\) for"):
            solve_eddy_current_3d(mesh, angular_frequency=1.0, motion=bad, **kw)


def test_a_motion_given_as_a_generator_is_read_once():
    mesh, sigma, coil = plate_and_coil()
    kw = dict(angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=WALLS, stranded_coils=[coil])
    a = solve_eddy_current_3d(mesh, motion=[Translation("body", (0.01, 0.0, 0.0))], **kw)
    b = solve_eddy_current_3d(mesh, motion=(m for m in [Translation("body", (0.01, 0.0, 0.0))]), **kw)
    assert a.lorentz_force.tobytes() == b.lorentz_force.tobytes()


def test_a_rotating_body_cut_by_the_domain_boundary_is_refused():
    """Half of a regular prism on the plane y = 0 through its axis: the cut faces have v_hat . n = 1."""
    full = polar_prism()
    keep = centroids(full)[:, 1] > 0
    used = np.unique(full.tets[keep])
    remap = np.full(full.num_nodes, -1)
    remap[used] = np.arange(len(used))
    half = Mesh3D(full.nodes[used], remap[full.tets[keep]], regions=full.regions[keep],
                  region_names=full.region_names)
    with pytest.raises(ValueError, match="body of revolution about the axis"):
        check_motion(half, [Rotation("body", (0, 0, 0), (0, 0, 1), 30.0)], _sigma(half))


def test_a_flux_wall_the_conductor_crosses_warns_and_a_natural_face_does_not():
    mesh, sigma, coil = plate_and_coil()
    kw = dict(angular_frequency=0.0, electrical_conductivity=sigma, stranded_coils=[coil],
              motion=[Translation("body", (0.01, 0.0, 0.0))])
    with pytest.warns(MovingConductorBoundaryWarning, match="crosses a flux wall on 64 faces"):
        r = solve_eddy_current_3d(mesh, flux_walls=WALLS, **kw)
    assert r.motion_info["flux_wall_exits"] == 64
    with warnings.catch_warnings():
        warnings.simplefilter("error", MovingConductorBoundaryWarning)
        warnings.filterwarnings("ignore", "a moving conductor's skin layer")
        r = solve_eddy_current_3d(mesh, flux_walls=["y0", "y1", "z0", "z1"], **kw)
    assert r.motion_info["flux_wall_exits"] == 0 and np.isfinite(r.motion_info["skin_cells"])


def test_separate_flux_walls_float_at_omega_zero_as_they_do_at_low_frequency():
    """Walls x0 and x1 only (two components, not shorted to each other), the plate moving along y: the steady
    force equals twice the time average of the AC force at a/delta -> 0."""
    mesh, sigma, coil = plate_and_coil()
    kw = dict(electrical_conductivity=sigma, flux_walls=["x0", "x1"], stranded_coils=[coil],
              motion=[Translation("body", (0.0, 0.01, 0.0))])
    steady = solve_eddy_current_3d(mesh, angular_frequency=0.0, **kw).lorentz_force[0, :, 0]
    omega = 2 / (mu_0 * 4.0e5 * (0.25 / 0.005) ** 2)                # a/delta = 0.005 over the plate's thickness
    ac = 2 * solve_eddy_current_3d(mesh, angular_frequency=omega, **kw).lorentz_force[0, :, 0]
    assert np.max(np.abs(ac - steady)) <= 1e-3 * np.max(np.abs(steady))


def test_a_wall_potential_that_is_not_finite_is_refused_by_name():
    mesh, sigma, _ = plate_and_coil(n=4)
    with pytest.raises(ValueError, match="wall_vector_potential returned values that are not finite"):
        solve_eddy_current_3d(mesh, angular_frequency=1.0, electrical_conductivity=sigma, flux_walls=WALLS,
                              wall_vector_potential=lambda p: np.full(p.shape, np.nan))


def test_a_permeable_moving_body_near_the_walls_warns():
    """chi (rho/d)^2 for the plate body (mu_r 50): rho = half the box, d = 1/8 to the z walls; mu_r 1 does not warn."""
    mesh, sigma, coil = plate_and_coil()
    kw = dict(angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=["z0", "z1"], stranded_coils=[coil],
              motion=[Translation("body", (0.001, 0.0, 0.0))])
    with pytest.warns(MovingConductorBoundaryWarning, match="close to the flux walls"):
        r = solve_eddy_current_3d(mesh, relative_permeability=np.where(mesh.regions == 1, 50.0, 1.0), **kw)
    assert r.motion_info["wall_image"] > 0.03
    r = solve_eddy_current_3d(mesh, **kw)
    assert r.motion_info["wall_image"] == 0.0


# ---------------------------------------------------------------------------------------------- the factor of the steady system

def _moved(fail=None, small=False):
    """(the result, the orders of its factors) of a plate under a coil at 30 m/s, a mesh that counts as large; ``fail`` spoils
    the dissected factor."""
    from galerkin import eddy_current3d as engine
    from scipy.sparse.linalg import splu
    seen = []

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U, self.nnz = lu, lu.U, lu.nnz

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def factor(matrix, **options):
        seen.append(options["permc_spec"])
        if seen[-1] == "NATURAL" and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if seen[-1] == "NATURAL" and fail == "residual" else lu
    mesh, sigma, coil = plate_and_coil()
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(engine.spla, "splu", factor)
        if not small:
            patch.setattr(engine, "DISSECTION_LAYERS", 1)
            patch.setattr(engine, "DISSECTION_COUPLINGS", 1)
        if fail == "before":
            patch.setattr(engine, "_dissects", lambda matrix, points: False)
        r = solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=WALLS, stranded_coils=[coil],
                                  motion=[Translation("body", (30.0, 0.0, 0.0))], accept_peclet=True)
    return r, seen


def test_a_large_moving_system_is_dissected_and_agrees_with_the_order_of_before():
    before, old = _moved(fail="before")
    after, new = _moved()
    assert (old, new) == (["COLAMD"], ["NATURAL"])
    for name in ("vector_potential", "magnetic_flux_density", "electric_field", "body_loss", "lorentz_force"):
        one, other = np.asarray(getattr(before, name)), np.asarray(getattr(after, name))
        assert np.max(np.abs(one - other)) <= 1e-10*np.max(np.abs(one)), name
    for fail in ("zero pivot", "residual"):                          # then the order of before, and its bits
        back, seen = _moved(fail=fail)
        assert seen == ["NATURAL", "COLAMD"]
        assert back.vector_potential.tobytes() == before.vector_potential.tobytes()


def test_a_small_moving_system_keeps_its_order():
    assert _moved(small=True)[1] == ["COLAMD"]


def test_the_nodes_of_a_conductor_are_not_joined_to_each_other():
    """Their parts are found without a matrix of every pair of nodes, 12 bytes each: 290 MB here, 3.2 GB in an example."""
    import tracemalloc
    from galerkin import eddy_current3d as engine
    mesh = box_with(lambda c: c[:, 2] > 1/8, n=16)

    class Made(Exception):
        pass

    def stop(matrix, points):
        raise Made
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(engine, "_moving_factor", stop)
        tracemalloc.start()
        try:
            with pytest.raises(Made):
                solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=_sigma(mesh, 1.0), flux_walls=WALLS,
                                      wall_vector_potential=lambda P: np.column_stack([-P[:, 1], P[:, 0], 0*P[:, 0]]) + 0j,
                                      motion=[Translation("body", (0.3, 0.1, 0.0))])
            assert tracemalloc.get_traced_memory()[1] < 150e6
        finally:
            tracemalloc.stop()
