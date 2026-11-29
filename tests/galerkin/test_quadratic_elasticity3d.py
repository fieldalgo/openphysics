# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Polynomial solutions and signed interface loads for straight-sided Tet10 solids."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


def _on_boundary(mesh, displacement):
    nodes = np.unique(np.concatenate(list(mesh.boundary.values())))
    return {(n, a): displacement[n, a] for n in nodes for a in range(3)}


def _skew_box():
    box = box_mesh(.7, .5, .4, 2, 1, 2)
    affine = np.array([[1., -.18, .23], [.32, .95, 0.], [.04, .14, 1.12]])
    return QuadraticMesh3D.from_mesh(Mesh3D(box.nodes @ affine.T, box.tets, tagged_faces=box.tagged_faces))


def test_quadratic_polynomial_reproduces_body_force_mean_stress_and_equilibrium():
    mesh = _skew_box()
    young, nu = 73e9, .24
    mu = young / (2 * (1 + nu))
    lam = 2 * mu * nu / (1 - 2 * nu)
    # Hessian of each displacement component in 1/m. The mixed terms excite all shear modes.
    h = 1.e-4 * np.array([[[2., -1., .6], [-1., .4, .8], [.6, .8, -.5]],
                          [[.5, .2, .1], [.2, -1., -.7], [.1, -.7, .3]],
                          [[-.2, .4, 1.1], [.4, .8, .3], [1.1, .3, .6]]])
    x = mesh.nodes
    expected_u = .5 * np.einsum("nij,pi,pj->pn", h, x, x)
    body = -mu * np.trace(h, axis1=1, axis2=2) - (lam + mu) * np.einsum("iik->k", h)
    result = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=nu,
                                 prescribed_displacement=_on_boundary(mesh, expected_u), body_force_density=body)
    centers = x[mesh.tets[:, :4]].mean(axis=1)
    grad = np.einsum("ijk,ek->eij", h, centers)
    strain = .5 * (grad + grad.transpose(0, 2, 1))
    sigma = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    for actual, expected in ((result.displacement, expected_u), (result.strain, strain), (result.stress, sigma)):
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-11 * np.max(abs(expected)))
    # Integrals of a constant over a P2 tetrahedron are -V/20 per vertex and V/5 per edge.
    volumes = abs(np.linalg.det(x[mesh.tets[:, 1:4]] - x[mesh.tets[:, :1]])) / 6
    weights = np.zeros(mesh.num_nodes)
    np.add.at(weights, mesh.tets, volumes[:, None] * np.r_[np.full(4, -.05), np.full(6, .2)])
    expected_force = weights[:, None] * body
    np.testing.assert_allclose(result.applied_force, expected_force, rtol=1e-13, atol=1e-10)
    external = result.applied_force + result.reaction_force
    force_scale = np.linalg.norm(expected_force, axis=1).sum()
    np.testing.assert_allclose(external.sum(axis=0), 0., atol=force_scale * 1e-11)
    np.testing.assert_allclose(np.cross(x, external).sum(axis=0), 0., atol=force_scale * np.ptp(x, axis=0).max() * 1e-11)


@pytest.mark.parametrize("full_temperature", [False, True])
def test_affine_temperature_has_stress_free_quadratic_expansion(full_temperature):
    mesh = _skew_box()
    x = mesh.nodes
    gradient, uniform, alpha = np.array([28., -41., 19.]), 23., 14.e-6
    rise = uniform + x @ gradient
    # sym grad(u) = alpha DeltaT I. Superpose a rigid translation and rotation.
    u = alpha * (rise[:, None] * x - .5 * (x * x).sum(axis=1)[:, None] * gradient)
    u += [2.e-5, -5.e-5, 1.e-5] + np.cross([1.5e-4, -.8e-4, .4e-4], x)
    temperature = 308. + (rise if full_temperature else rise[:mesh.linear_mesh.num_nodes])
    result = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=308.,
                                       linear_expansion_coefficient=alpha, youngs_modulus=90e9, poisson_ratio=.31,
                                       prescribed_displacement=_on_boundary(mesh, u))
    np.testing.assert_allclose(result.displacement, u, rtol=0., atol=np.max(abs(u)) * 1e-11)
    np.testing.assert_allclose(result.stress, 0., atol=90e9 * alpha * max(abs(rise)) * 1e-11)
    scale = 90e9 * alpha * max(abs(rise)) * np.ptp(x, axis=0).max()**2
    np.testing.assert_allclose(result.reaction_force, 0., atol=scale * 1e-11)


def test_perfect_interface_consistent_quadratic_nodal_forces_and_moments():
    lx, ly = .04, .02
    mesh = QuadraticMesh3D.from_mesh(layer_pair(lx, ly, [.012, .008], 2, 1, 1))
    load = np.array([0., 0., -8.75e4])
    state = solve_elasticity_3d(mesh, youngs_modulus={"lower": 65e9, "upper": 130e9}, poisson_ratio=0.,
                                prescribed_displacement={(n, a): 0. for n in mesh.boundary["lower_z0"] for a in range(3)},
                                traction={"upper_z1": load}, bonded_interfaces=[BOND])
    origin = np.array([-.007, .003, .002])
    center = np.array([lx / 2, ly / 2, .012])
    for tag, sign in zip(BOND, (1, -1)):
        faces = mesh.tagged_faces[tag]
        xyz = mesh.nodes[faces[:, :3]]
        area = .5 * np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1)
        expected = np.zeros_like(state.bond_force)
        # Each Tri6 corner has zero integrated shape function. Each edge midpoint gets A/3.
        np.add.at(expected, faces[:, 3:], sign * area[:, None, None] * load / 3)
        trace = mesh.boundary[tag]
        np.testing.assert_allclose(state.bond_force[trace], expected[trace], rtol=1e-11, atol=2e-10)
        resultant = state.bond_resultant(tag, position=origin)
        force = sign * lx * ly * load
        np.testing.assert_allclose(resultant.force, force, rtol=1e-11, atol=2e-10)
        np.testing.assert_allclose(resultant.moment, np.cross(center - origin, force), rtol=1e-11, atol=1e-11)
        assert resultant.normal_force == pytest.approx(lx * ly * load[2], rel=1e-11)


def test_rigid_rotation_and_translation_do_not_load_the_bond():
    mesh = QuadraticMesh3D.from_mesh(layer_pair(.04, .02, [.012, .008], 2, 1, 1))
    omega = np.array([.7e-4, -.2e-4, .4e-4])
    expected = np.cross(omega, mesh.nodes) + [1.3e-5, -.4e-5, .81e-5]
    clamp = {(n, a): expected[n, a] for n in mesh.boundary["lower_z0"] for a in range(3)}
    result = solve_elasticity_3d(mesh, youngs_modulus=75e9, poisson_ratio=.27, prescribed_displacement=clamp,
                                 bonded_interfaces=[BOND])
    scale = 75e9 * np.linalg.norm(omega)
    np.testing.assert_allclose(result.displacement, expected, atol=1e-11 * np.max(abs(expected)), rtol=0.)
    np.testing.assert_allclose(result.stress, 0., atol=1e-11 * scale)
    np.testing.assert_allclose(result.bond_force, 0., atol=1e-11 * scale * .04 * .02)
    np.testing.assert_allclose(result.reaction_force, 0., atol=1e-11 * scale * .04 * .02)
