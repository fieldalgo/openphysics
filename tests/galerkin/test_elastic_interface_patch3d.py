# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact traction and moment on selected triangles of a reversible interface."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from test_bonded_thermoelasticity3d import BOND, layer_pair
from test_elastic_interface3d import ROTATION, clamp, stiffness


def prescribed_jump(mesh, upper_nodes, jump, **interface):
    u = np.zeros_like(mesh.nodes)
    u[upper_nodes] = jump(mesh.nodes[upper_nodes])
    return solve_elasticity_3d(
        mesh, youngs_modulus=2e6, poisson_ratio=0.2,
        prescribed_displacement={(i, j): value for i, vector in enumerate(u) for j, value in enumerate(vector)},
        traction={"upper_y1": (7., -13., 5.)}, **interface,
    )


def triangle_quadrature(vertices, traction, position):
    # The three edge midpoints integrate an affine traction and its quadratic
    # moment density exactly. This rule is independent of nodal equivalent loads.
    areas = np.linalg.norm(np.cross(vertices[:, 1] - vertices[:, 0],
                                    vertices[:, 2] - vertices[:, 0]), axis=1) / 2
    midpoints = (vertices + np.roll(vertices, 1, axis=1)) / 2
    weighted = areas[:, None, None] / 3 * traction(midpoints)
    return areas.sum(), weighted.sum(axis=(0, 1)), np.cross(midpoints - position, weighted).sum(axis=(0, 1))


def test_affine_traction_on_oblique_unequal_triangles_integrates_exactly():
    box = layer_pair(1., 0.5, [0.25, 0.125], 4, 2, 1)
    points = box.nodes.copy()
    points[:, 0] = points[:, 0]**2 + 0.375 * points[:, 1]
    shift = np.array([0.7, -0.3, 1.2])
    faces = dict(box.tagged_faces)
    faces[BOND[0]] = np.roll(faces[BOND[0]], 3, axis=0)
    faces[BOND[1]] = np.roll(faces[BOND[1]][::-1], 2, axis=1)
    mesh = Mesh3D(points @ ROTATION.T + shift, box.tets, tagged_faces=faces)
    kn, kt = 3e6, 7e5
    normal = ROTATION[:, 2]

    def jump(world):
        x = (world - shift) @ ROTATION
        return 1e-5 * (np.array([1.5, -2., 1.]) + x @ [[-3., 4., 2.], [1., -2., 8.], [0., 0., 0.]])

    def traction(world):
        u = jump(world)
        return kt * u + (kn - kt) * (u @ normal)[..., None] * normal

    upper = np.unique(box.tets[box.regions == 1])
    state = prescribed_jump(mesh, upper, jump, **stiffness(kn, kt, BOND[::-1]))
    position = np.array([1.125, -0.875, 0.625])
    delta = np.array([-0.5, 0.125, 2.])
    # Select disconnected triangles, shuffle them, then take the corresponding
    # physical triangles on the oppositely wound and independently ordered tag.
    selected_centers = mesh.nodes[faces[BOND[0]][[7, 0, 13]]].sum(axis=1)
    patches = []
    for sign, tag in zip((1, -1), BOND):
        vertices = mesh.nodes[faces[tag]]
        same = np.isclose(vertices.sum(axis=1)[:, None, :], selected_centers, atol=1e-14, rtol=0).all(axis=2)
        subset = np.flatnonzero(same.any(axis=1))[::-1]
        assert len(subset) == len(selected_centers)
        patch = state.bond_resultant(tag, position=position, face_indices=subset)
        area, force, moment = triangle_quadrature(vertices[subset], traction, position)
        assert patch.area == pytest.approx(area, rel=1e-14)
        np.testing.assert_allclose(patch.force, sign * force, rtol=2e-13, atol=1e-13)
        np.testing.assert_allclose(patch.moment, sign * moment, rtol=2e-13, atol=1e-13)
        np.testing.assert_allclose(patch.outward_normal, sign * normal, atol=1e-14)
        assert patch.normal_force == pytest.approx(force @ normal, rel=2e-13)
        np.testing.assert_allclose(patch.tangential_force, sign * (force - (force @ normal)*normal), atol=1e-13)
        other_rows = np.setdiff1d(np.arange(len(vertices)), subset)
        other = state.bond_resultant(tag, position=position, face_indices=other_rows)
        whole = state.bond_resultant(tag, position=position)
        np.testing.assert_allclose(patch.force + other.force, whole.force, atol=2e-13)
        np.testing.assert_allclose(patch.moment + other.moment, whole.moment, atol=2e-13)
        moved = state.bond_resultant(tag, position=position + delta, face_indices=subset)
        np.testing.assert_allclose(moved.moment, patch.moment - np.cross(delta, patch.force), atol=2e-13)
        patches.append(patch)
    np.testing.assert_allclose(patches[0].force, -patches[1].force, atol=1e-13)
    np.testing.assert_allclose(patches[0].moment, -patches[1].moment, atol=1e-13)


def test_pure_couple_and_free_half_have_closed_form_force_and_moment():
    mesh = layer_pair(1., 0.5, [0.25, 0.125], 4, 2, 1)
    kn = 2.**20

    def jump(points):
        # On a 1 x 0.5 m rectangle, t_z=12(x-1/2) Pa integrates to zero.
        return (12/kn * (points[:, 0] - 0.5))[:, None] * [0., 0., 1.]

    state = prescribed_jump(mesh, np.unique(mesh.tets[mesh.regions == 1]), jump, **stiffness(kn, kn))
    position = np.array([0.5, 0.25, 0.25])
    for origin in (position, [2.**35, -2.**36, 2.**37]):
        whole = state.bond_resultant(BOND[0], position=origin)
        np.testing.assert_allclose(whole.force, 0., atol=1e-15)
        np.testing.assert_allclose(whole.moment, [0., -0.5, 0.], atol=1e-13)
    right = np.flatnonzero(mesh.nodes[mesh.tagged_faces[BOND[0]], 0].mean(axis=1) > 0.5)
    half = state.bond_resultant(BOND[0], position=position, face_indices=right)
    np.testing.assert_allclose(half.force, [0., 0., 0.75], atol=1e-14)
    np.testing.assert_allclose(half.moment, [0., -0.25, 0.], atol=1e-14)


def test_distinct_finite_laws_share_an_edge_but_keep_each_patch_force():
    original = layer_pair(1., 0.5, [0.25, 0.125], 4, 2, 1)
    faces = dict(original.tagged_faces)
    for tag in BOND:
        tris = faces.pop(tag)
        right = original.nodes[tris, 0].mean(axis=1) > 0.5
        faces[tag + "_left"] = tris[~right]
        faces[tag + "_right"] = np.roll(tris[right][::-1], 1, axis=1)
    mesh = Mesh3D(original.nodes, original.tets, tagged_faces=faces)
    lower_left, upper_left = (tag + "_left" for tag in BOND)
    lower_right, upper_right = (tag + "_right" for tag in BOND)
    left, right = (lower_left, upper_left), (upper_right, lower_right)

    def jump(points):
        return 2e-5 * np.column_stack((1 + points[:, 1], points[:, 0], 2 * points[:, 0] - 0.25))

    state = prescribed_jump(mesh, np.unique(original.tets[original.regions == 1]), jump,
                            interface_normal_stiffness={left: 3e6, right: 1e7},
                            interface_tangential_stiffness={left: 9e5, right: 4e5})
    position = np.array([0.5, 0.25, 0.25])
    net = np.zeros(3)
    for tag, kn, kt in ((lower_left, 3e6, 9e5), (lower_right, 1e7, 4e5)):
        vertices = mesh.nodes[faces[tag]]
        # These triangles touch the common edge x=0.5.
        junction = np.flatnonzero((vertices[:, :, 0] == 0.5).any(axis=1))

        def traction(points):
            return jump(points.reshape(-1, 3)).reshape(points.shape) * [kt, kt, kn]

        for rows in (junction, None):
            patch = state.bond_resultant(tag, position=position, face_indices=rows)
            area, force, moment = triangle_quadrature(vertices if rows is None else vertices[rows], traction, position)
            assert patch.area == pytest.approx(area, rel=1e-14)
            np.testing.assert_allclose(patch.force, force, rtol=2e-13, atol=1e-13)
            np.testing.assert_allclose(patch.moment, moment, rtol=2e-13, atol=1e-13)
        net += patch.force
    lower = np.unique(original.tets[original.regions == 0])
    np.testing.assert_allclose(net, state.bond_force[lower].sum(axis=0), atol=1e-13)

    # Replace the left spring with an exact tie. The finite side still has its
    # own traction at the common edge. Exact-side nodal junction forces are ambiguous.
    mixed = solve_elasticity_3d(mesh, youngs_modulus=2e6, poisson_ratio=0.2,
                                prescribed_displacement=clamp(mesh.boundary["lower_z0"]),
                                traction={"upper_z1": (2., -3., 12.)}, bonded_interfaces=[left],
                                **stiffness(1e7, 4e5, right))
    near = np.flatnonzero((mesh.nodes[faces[lower_right], 0] == 0.5).any(axis=1))
    assert mixed.bond_resultant(lower_right, position=position, face_indices=near).normal_force > 0.
    with pytest.raises(ValueError, match="junction"):
        mixed.bond_resultant(lower_left, position=position)


def test_folded_finite_tag_solves_but_has_no_single_outward_normal():
    box = layer_pair(1., 0.5, [0.25, 0.125], 2, 2, 1)
    points = box.nodes.copy()
    points[:, 2] += 0.125 * points[:, 0] * points[:, 1]
    mesh = Mesh3D(points, box.tets, tagged_faces=box.tagged_faces)
    state = solve_elasticity_3d(mesh, youngs_modulus=2e6, poisson_ratio=0.2,
                                prescribed_displacement=clamp(mesh.boundary["lower_z0"]),
                                traction={"upper_z1": (0., 0., -10.)}, **stiffness(4e6, 2e6))
    assert state.bond_force[mesh.boundary[BOND[0]], 2].sum() < 0.
    for rows in (None, [0]):
        with pytest.raises(ValueError, match="planar"):
            state.bond_resultant(BOND[0], position=np.zeros(3), face_indices=rows)
