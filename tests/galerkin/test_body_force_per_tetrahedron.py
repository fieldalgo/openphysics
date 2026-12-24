# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body force given per tetrahedron (``body_force_density`` of shape (T, 3)) at element order 1, 2 and curved.

Hand-worked expectations: rows that all equal one vector give that vector's solve to the bit; a density that
differs between two halves of a unit cube, times g, loads the solid with ``g * sum(rho_e * V_e)``: the nodal
loads of a tetrahedron sum to ``rho_e g V_e`` at every order (1/4 per vertex at order 1; -1/20 per vertex and 1/5
per edge node at order 2; the exact shape-function integrals on curved elements, which sum to the curved
volume); the reactions balance it to rounding.
"""
import numpy as np
import pytest

from galerkin import CurvedMesh3D, QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d

E, NU = 2e11, 0.3
G = np.array([0.0, 0.0, -9.80665])


def meshes():
    linear = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    quad = QuadraticMesh3D.from_mesh(linear)
    middle = quad.nodes[linear.num_nodes:]
    curved = CurvedMesh3D(quad, middle + np.random.default_rng(3).uniform(-0.02, 0.02, middle.shape))
    return dict(order1=(linear, linear.volumes()), order2=(quad, linear.volumes()), curved=(curved, curved.volumes()))


def corners(mesh):
    return mesh.nodes[mesh.tets[:, :4]] if mesh.tets.shape[1] == 10 else mesh.nodes[mesh.tets]


def clamp(mesh):
    """Every node on x = 0 held in all three components (vertex and edge nodes alike)."""
    return {(int(n), k): 0.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-12) for k in range(3)}


@pytest.mark.parametrize("kind", ["order1", "order2", "curved"])
def test_equal_rows_give_the_constant_vectors_solve_to_the_bit(kind):
    mesh, _ = meshes()[kind]
    fixed = clamp(mesh)
    one = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                              body_force_density=7800.0 * G)
    rows = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                               body_force_density=np.tile(7800.0 * G, (len(mesh.tets), 1)))
    assert np.array_equal(one.applied_force, rows.applied_force)
    assert np.array_equal(one.displacement, rows.displacement)


@pytest.mark.parametrize("kind", ["order1", "order2", "curved"])
def test_two_densities_load_the_solid_with_its_weight(kind):
    mesh, volumes = meshes()[kind]
    rho = np.where(corners(mesh)[:, :, 0].mean(axis=1) < 0.5, 7800.0, 2700.0)
    solution = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp(mesh),
                                   body_force_density=rho[:, None] * G)
    weight = G * float(np.sum(rho * volumes))                 # by hand: g times the sum of rho_e V_e
    applied = np.asarray(solution.applied_force).sum(axis=0)
    assert np.abs(applied - weight).max() <= 1e-12 * np.abs(weight).max()
    balance = applied + np.asarray(solution.reaction_force).sum(axis=0)
    assert np.abs(balance).max() <= 1e-10 * np.abs(solution.applied_force).sum()


@pytest.mark.parametrize("kind", ["order1", "order2", "curved"])
def test_a_row_count_that_is_not_the_tetrahedra_is_refused(kind):
    mesh, _ = meshes()[kind]
    with pytest.raises(ValueError, match="one per tetrahedron"):
        solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp(mesh),
                            body_force_density=np.tile(G, (len(mesh.tets) - 1, 1)))


def _p2(lam):
    """The ten shape functions (Q, 10) and their barycentric derivatives (Q, 10, 4) in TET10 order."""
    from galerkin.quadratic_mesh3d import TET10_EDGES
    q = len(lam)
    shape, d = np.empty((q, 10)), np.zeros((q, 10, 4))
    for i in range(4):
        shape[:, i] = lam[:, i] * (2 * lam[:, i] - 1)
        d[:, i, i] = 4 * lam[:, i] - 1
    for k, (i, j) in enumerate(TET10_EDGES):
        shape[:, 4 + k] = 4 * lam[:, i] * lam[:, j]
        d[:, 4 + k, i], d[:, 4 + k, j] = 4 * lam[:, j], 4 * lam[:, i]
    return shape, d


def test_curved_nodal_loads_are_each_exact_against_a_much_higher_rule():
    """On truly curved elements (edge nodes moved by up to 0.08 of a unit cube's cells), each node's load
    rho g * integral of N_a |det J| (shape function degree 2 times a determinant of degree 3: degree 5) equals the same
    integral by a collapsed Gauss rule of 10 points per direction (exact to degree 17), node by node, not only in sum,
    and the solve's applied force is their assembly."""
    from galerkin._lagrange import collapsed_tet_rule
    linear = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    quad = QuadraticMesh3D.from_mesh(linear)
    middle = quad.nodes[linear.num_nodes:]
    mesh = CurvedMesh3D(quad, middle + np.random.default_rng(7).uniform(-0.08, 0.08, middle.shape))
    lam, weights = collapsed_tet_rule(10)
    shape, d = _p2(lam)
    dxi = d[:, :, 1:] - d[:, :, :1]                               # derivatives along lambda_1..3 (lambda_0 = 1 - sum)
    exact = np.empty((len(mesh.tets), 10))
    for t, tet in enumerate(mesh.tets):
        jac = np.einsum("na,qnk->qak", mesh.nodes[tet], dxi)
        exact[t] = np.einsum("q,qa,q->a", weights, shape, np.abs(np.linalg.det(jac))) / 6
    moments = mesh.shape_volumes()
    assert np.abs(moments - exact).max() <= 1e-14 * np.abs(exact).max()
    straight = np.repeat([-1 / 20, 1 / 5], [4, 6])                        # a straight element's shares of its volume
    assert np.abs(moments / moments.sum(axis=1, keepdims=True) - straight).max() > 1e-2   # truly curved
    rho = np.linspace(2700.0, 7800.0, len(mesh.tets))
    solution = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=clamp(mesh),
                                   body_force_density=rho[:, None] * G)
    assembled = np.zeros((mesh.num_nodes, 3))
    np.add.at(assembled, mesh.tets, (rho[:, None] * exact)[:, :, None] * G)
    assert np.abs(np.asarray(solution.applied_force) - assembled).max() <= 1e-12 * np.abs(assembled).max()
