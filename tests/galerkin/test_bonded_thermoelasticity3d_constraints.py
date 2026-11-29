# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Support reactions, junction forces and geometry of exact displacement ties."""
from unittest.mock import patch

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin import _elasticity3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_thermal_contact3d import AREA, CONTACT, two_slabs


def solve(mesh, fixed, bonds, **loads):
    return solve_thermoelasticity_3d(
        mesh, temperature=np.full(mesh.num_nodes, 300.), stress_free_temperature=300.,
        linear_expansion_coefficient=0., youngs_modulus=2.e6, poisson_ratio=0.,
        prescribed_displacement=fixed, bonded_interfaces=bonds, **loads,
    )


def test_supported_bond_separates_external_reaction_from_internal_transfer():
    mesh = two_slabs(1)
    left_nodes = np.unique(mesh.tets[mesh.regions == 0])
    fixed = {(i, axis): 0. for i in left_nodes for axis in range(3)}
    load = np.array([8., 0., 0.])
    result = solve(mesh, fixed, [CONTACT], traction={"right_x1": load})
    left, right = (mesh.boundary[tag] for tag in CONTACT)
    np.testing.assert_allclose(result.bond_force[left].sum(axis=0), AREA * load, atol=1.e-12)
    np.testing.assert_allclose(result.bond_force[right].sum(axis=0), -AREA * load, atol=1.e-12)
    np.testing.assert_allclose(result.reaction_force[left], -result.bond_force[left], atol=1.e-12)
    np.testing.assert_allclose(result.reaction_force.sum(axis=0), -AREA * load, atol=1.e-12)
    np.testing.assert_allclose(result.residual_force, result.reaction_force + result.bond_force, atol=1.e-12)


@pytest.mark.parametrize("value", [0., 0.001])
def test_duplicate_prescribed_component_on_tie_is_ambiguous(value):
    mesh = two_slabs(1)
    left, right = (mesh.boundary[tag] for tag in CONTACT)
    node = left[0]
    partner, = right[np.all(mesh.nodes[right] == mesh.nodes[node], axis=1)]
    fixed = {(i, axis): 0. for i in mesh.boundary["left_x0"] for axis in range(3)}
    fixed[node, 0] = 0.
    fixed[partner, 0] = value
    with pytest.raises(ValueError):
        solve(mesh, fixed, [CONTACT])


@pytest.mark.parametrize("options", [{"gap": 0.01}, {"flip_diagonal": True}])
def test_bond_requires_coincident_matching_triangles(options):
    mesh = two_slabs(1, **options)
    fixed = {(i, axis): 0. for i in range(mesh.num_nodes) for axis in range(3)}
    with pytest.raises(ValueError, match="match|coincid"):
        solve(mesh, fixed, [CONTACT])


def test_bond_rejects_external_traction_on_the_same_face():
    mesh = two_slabs(1)
    fixed = {(i, axis): 0. for i in mesh.boundary["left_x0"] for axis in range(3)}
    with pytest.raises(ValueError):
        solve(mesh, fixed, [CONTACT], traction={CONTACT[1]: [1., 0., 0.]})


def test_four_body_junction_carries_the_affine_stress_field():
    cube = box_mesh(1., 1., 1., 1, 1, 1)
    blocks = [(0, 0), (1, 0), (0, 1), (1, 1)]
    nodes = np.vstack([cube.nodes + [x, y, 0] for x, y in blocks])
    tets = np.vstack([cube.tets + i * cube.num_nodes for i in range(4)])
    faces = {f"{i}_{tag}": tris + i * cube.num_nodes
             for i in range(4) for tag, tris in cube.tagged_faces.items()}
    mesh = Mesh3D(nodes, tets, tagged_faces=faces)
    bonds = [("0_x1", "1_x0"), ("2_x1", "3_x0"), ("0_y1", "2_y0"), ("1_y1", "3_y0")]
    ends = np.flatnonzero(nodes[:, 0] == 0.)
    _, unique = np.unique(nodes[ends], axis=0, return_index=True)
    fixed = {(i, axis): 0. for i in ends[unique] for axis in range(3)}
    load = [8., 0., 0.]
    result = solve(mesh, fixed, bonds, traction={"1_x1": load, "3_x1": load})
    np.testing.assert_allclose(result.displacement[:, 0], nodes[:, 0] * 8. / 2.e6, atol=1.e-16)
    np.testing.assert_allclose(result.displacement[:, 1:], 0., atol=1.e-16)
    # At x=1 four copies of each central-edge node carry distinct nodal loads.
    # The exact stress has only sigma_xx, so only x-normal triangles contribute.
    expected = np.zeros_like(nodes)
    for tag, sign in (("0_x1", 1), ("2_x1", 1), ("1_x0", -1), ("3_x0", -1)):
        np.add.at(expected[:, 0], faces[tag].ravel(), sign * 8. * 0.5 / 3.)
    cut = nodes[:, 0] == 1.
    np.testing.assert_allclose(result.bond_force[cut], expected[cut], atol=1.e-12)
    np.testing.assert_allclose(result.bond_force.sum(axis=0), 0., atol=1.e-12)


def test_small_bond_force_at_a_much_larger_external_support():
    mesh = two_slabs(1)
    left = np.unique(mesh.tets[mesh.regions == 0])
    translation = (0.001, -0.0002, 0.0004)
    fixed = {(node, axis): value for node in left for axis, value in enumerate(translation)}
    # The large side load is applied entirely at fixed nodes. The right end
    # traction alone sets the interface stress, including at those supports.
    result = solve(mesh, fixed, [CONTACT], traction={"left_z1": (1.e20, 0., 0.), "right_x1": (8., 0., 0.)})
    expected = np.zeros_like(mesh.nodes)
    for tag, sign in zip(CONTACT, (1., -1.)):
        faces = mesh.tagged_faces[tag]
        np.add.at(expected[:, 0], faces.ravel(), sign * 8. * (AREA / 2) / 3)
    assert np.max(np.abs(result.reaction_force[mesh.boundary[CONTACT[0]], 0])) > 1.e18
    np.testing.assert_allclose(result.bond_force, expected, rtol=0., atol=2.e-12)


def test_selected_temperature_snapshots_share_one_sparse_factorization():
    mesh = two_slabs(1)
    fixed = {(node, axis): 0. for node in mesh.boundary["left_x0"] for axis in range(3)}
    temperatures = np.array([300. + k * mesh.nodes[:, 0] for k in (0., 2., 1., 3.)])
    material = dict(youngs_modulus=2.e6, poisson_ratio=0.25, linear_expansion_coefficient=1.e-5,
                    stress_free_temperature=300., prescribed_displacement=fixed, bonded_interfaces=[CONTACT])
    with patch.object(_elasticity3d, "splu", wraps=_elasticity3d.splu) as factor:
        history = solve_thermoelasticity_history_3d(mesh, time=[0., 1., 2., 3.], temperature=temperatures,
                                                    sample_indices=[0, 2, 3], **material)
        assert factor.call_count == 1
    for index, step in zip(history.sample_indices, history.steps):
        static = solve_thermoelasticity_3d(mesh, temperature=temperatures[index], **material)
        np.testing.assert_array_equal(step.bond_force, static.bond_force)
        np.testing.assert_array_equal(step.displacement, static.displacement)
