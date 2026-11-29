# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Analytical geometry, virtual work and manufactured solutions for Tet10 elasticity."""

import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d


def unit_tet():
    corners = np.vstack((np.zeros(3), np.eye(3)))
    linear = Mesh3D(corners, [[0, 1, 2, 3]], tagged_faces={
        "oblique": [[1, 2, 3]], "sides": [[0, 3, 2], [0, 1, 3], [0, 2, 1]]})
    return QuadraticMesh3D.from_mesh(linear)


def fixed(nodes):
    return {(node, axis): 0. for node in nodes for axis in range(3)}


def test_edge_ids_are_topological_and_tag_winding_is_preserved():
    mesh = unit_tet()
    np.testing.assert_array_equal(mesh.edges, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
    np.testing.assert_array_equal(mesh.tets, [[0, 1, 2, 3, 4, 7, 5, 6, 8, 9]])
    np.testing.assert_array_equal(mesh.tagged_faces["oblique"], [[1, 2, 3, 7, 9, 8]])
    np.testing.assert_array_equal(mesh.boundary["oblique"], [1, 2, 3, 7, 8, 9])
    np.testing.assert_array_equal(mesh.nodes[4:], mesh.nodes[mesh.edges].mean(axis=1))
    # An exterior tag may supply the same corners in a different cyclic order.
    np.testing.assert_array_equal(mesh.lift_faces([[2, 3, 1]]), [[2, 3, 1, 9, 8, 7]])
    for arr in (mesh.edges, mesh.tets, mesh.nodes, *mesh.tagged_faces.values(), *mesh.boundary.values()):
        assert not arr.flags.writeable

    base = box_mesh(1, 1, 1, 1, 1, 1)
    # Identical coordinates across two distinct traces must retain distinct midpoint IDs.
    split = Mesh3D(np.vstack((base.nodes, base.nodes + [1, 0, 0])),
                   np.vstack((base.tets, base.tets + base.num_nodes)),
                   tagged_faces={f"{body}_{tag}": faces + body * base.num_nodes
                                 for body in range(2) for tag, faces in base.tagged_faces.items()})
    lifted = QuadraticMesh3D.from_mesh(split)
    a, b = lifted.boundary["0_x1"], lifted.boundary["1_x0"]
    assert lifted.num_nodes == 54 and len(a) == len(b) == 9
    assert not np.intersect1d(a, b).size
    assert sorted(map(tuple, lifted.nodes[a])) == sorted(map(tuple, lifted.nodes[b]))
    split.nodes[:] = 3
    np.testing.assert_array_equal(lifted.linear_mesh.nodes[:base.num_nodes], base.nodes)


def test_unrepresentable_quadratic_edge_midpoint_is_refused():
    points = np.vstack((np.zeros(3), np.eye(3))) + [2.**52, 0, 0]
    linear = Mesh3D(points, [[0, 1, 2, 3]])
    np.testing.assert_allclose(linear.volumes(), [1 / 6])
    with pytest.raises(ValueError, match="edge midpoint"):
        QuadraticMesh3D.from_mesh(linear)


def test_node_only_boundaries_exclude_interior_body_diagonal():
    box = box_mesh(1, 1, 1, 1, 1, 1)
    boundary = {"surface": np.arange(8), "end": [0]}
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(box.nodes, box.tets, boundary=boundary))
    assert mesh.num_nodes == 27 and len(mesh.boundary["surface"]) == 26
    (center,) = np.flatnonzero(np.all(mesh.nodes == .5, axis=1))
    assert center not in mesh.boundary["surface"]
    np.testing.assert_array_equal(mesh.boundary["end"], [0])
    with pytest.raises(ValueError, match="edge"):
        mesh.lift_faces([[1, 2, 4]])


def test_single_tetrahedron_consistent_body_and_triangle_loads():
    mesh = unit_tet()
    volume, area = 1 / 6, np.sqrt(3) / 2
    body = np.array([2., -1., 4.])
    traction = np.array([-3., 2., 1.])
    result = solve_elasticity_3d(mesh, youngs_modulus=10., poisson_ratio=.25,
                                 prescribed_displacement=fixed(range(mesh.num_nodes)),
                                 body_force_density=body, traction={"oblique": traction})
    expected = volume * np.r_[np.full(4, -1 / 20), np.full(6, 1 / 5)][:, None] * body
    expected[[7, 8, 9]] += area / 3 * traction
    np.testing.assert_allclose(result.applied_force, expected, rtol=2e-15)
    np.testing.assert_allclose(result.reaction_force, -expected, rtol=2e-15)
    np.testing.assert_allclose(np.cross(mesh.nodes, expected).sum(axis=0),
                               volume * np.cross([.25] * 3, body)
                               + area * np.cross([1 / 3] * 3, traction), atol=2e-15)


def test_quadratic_displacement_reproduces_body_force_and_end_traction():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(2., .8, .5, 3, 2, 2))
    young, curvature = 120., .02
    # u_x = curvature*x^2, nu=0. The only nonzero stress is 2*E*curvature*x.
    body = -2 * young * curvature
    result = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=0.,
                                 prescribed_displacement=fixed(mesh.boundary["x0"]),
                                 body_force_density=[body, 0, 0], traction={"x1": [-2 * body, 0, 0]})
    expected = np.zeros_like(mesh.nodes)
    expected[:, 0] = curvature * mesh.nodes[:, 0] ** 2
    np.testing.assert_allclose(result.displacement, expected, atol=2e-14)
    mean_x = mesh.nodes[mesh.tets[:, :4], 0].mean(axis=1)
    strain = np.zeros_like(result.strain)
    strain[:, 0, 0] = 2 * curvature * mean_x
    np.testing.assert_allclose(result.strain, strain, atol=1e-14)
    np.testing.assert_allclose(result.stress, young * strain, atol=1e-12)
    np.testing.assert_allclose(result.reaction_force, 0., atol=2e-13)


def test_quadratic_temperature_cubic_virtual_work_and_volume_average():
    mesh = unit_tet()
    # x is exactly lambda_1. The unit-volume means of x^2, x^2*lambda_1,
    # x^2*lambda_other are respectively 1/10, 1/20, 1/60.
    temperature = 300 + mesh.nodes[:, 0] ** 2
    young, poisson, alpha = 8., .25, .125
    result = solve_thermoelasticity_3d(
        mesh, prescribed_displacement=fixed(range(10)), youngs_modulus=young,
        poisson_ratio=poisson, linear_expansion_coefficient=alpha,
        stress_free_temperature=300., temperature=temperature)
    pressure = young * alpha / (1 - 2 * poisson)
    np.testing.assert_allclose(result.stress[0], -pressure * np.eye(3) / 10, atol=2e-15)
    # N_i=lambda_i*(2 lambda_i-1), N_ij=4 lambda_i*lambda_j. Integrate
    # the gradient of each basis against x^2 to get the negative support force.
    gradients = np.vstack((-np.ones(3), np.eye(3)))
    moment = np.array([1 / 60, 1 / 20, 1 / 60, 1 / 60])
    corner = (4 * moment - .1)[:, None] * gradients
    a, b = mesh.edges.T
    mid = 4 * (moment[a, None] * gradients[b] + moment[b, None] * gradients[a])
    np.testing.assert_allclose(result.reaction_force, -pressure / 6 * np.vstack((corner, mid)),
                               rtol=3e-14, atol=3e-16)


def harmonic_displacement(x):
    """The z-directed harmonic cubic is divergence-free and has zero Navier body force."""
    return x[..., 0] ** 3 - 3 * x[..., 0] * x[..., 1] ** 2


def cubic_solution_l2_error(m):
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1, 1, 1, m, m, m))
    surface = np.unique(np.concatenate(list(mesh.boundary.values())))
    prescribed = fixed(surface)
    prescribed.update({(i, 2): harmonic_displacement(mesh.nodes[i]) for i in surface})
    sol = solve_elasticity_3d(mesh, prescribed_displacement=prescribed,
                              youngs_modulus=12., poisson_ratio=.23)
    # Gauss integration on the unit cube mapped to the reference tetrahedron,
    # including its Jacobian (1-r)^2(1-s). Five points integrate the squared
    # cubic error exactly, including the mapped polynomial and Jacobian.
    q, w = np.polynomial.legendre.leggauss(5)
    q, w = (q + 1) / 2, w / 2
    r, s, t = np.meshgrid(q, q, q, indexing="ij")
    weights = (6 * np.einsum("i,j,k->ijk", w, w, w) * (1 - r)**2 * (1 - s)).ravel()
    r, s, t = r.ravel(), s.ravel(), t.ravel()
    bary = np.column_stack((r, (1 - r) * s, (1 - r) * (1 - s) * t,
                            (1 - r) * (1 - s) * (1 - t)))
    a, b = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]]).T
    basis = np.column_stack((bary * (2 * bary - 1), 4 * bary[:, a] * bary[:, b]))
    xyz = bary @ mesh.nodes[mesh.tets[:, :4]]
    error = basis @ sol.displacement[mesh.tets]
    error[..., 2] -= harmonic_displacement(xyz)
    return np.sqrt(np.einsum("t,q,tqi,tqi", mesh.linear_mesh.volumes(), weights, error, error))


def test_harmonic_cubic_converges_at_third_order_in_volume_l2():
    coarse, fine = cubic_solution_l2_error(2), cubic_solution_l2_error(4)
    assert coarse / fine > 2 ** 2.8, (coarse, fine)
