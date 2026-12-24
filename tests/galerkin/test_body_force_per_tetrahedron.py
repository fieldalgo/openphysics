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
