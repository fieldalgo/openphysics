# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_piezoelectric_3d at element_order 2 with supports and electrodes given by the ids of ten-node dofs."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

C = np.diag([1.5e11]*3 + [3e10]*3)
C[:3, :3] += 7e10
MATERIAL = dict(elasticity_tensor=C, piezoelectric_stress_coefficient=np.array([[0, 0, 0, 0, 12., 0], [0, 0, 0, 12., 0, 0], [-5., -5., 15., 0, 0, 0]]),
                relative_permittivity=700.0)


def test_ids_of_every_dof_of_a_face_are_its_tag():
    mesh = box_mesh(2e-3, 1e-3, 1e-3, 3, 2, 2)
    space = QuadraticMesh3D(mesh)
    on = lambda tag: np.unique(space.lift_faces(np.asarray(mesh.tagged_faces[tag])))             # noqa: E731
    by_tag = solve_piezoelectric_3d(mesh, **MATERIAL, element_order=2, prescribed_displacement={"x0": (0, 0, 0)},
                                    electrodes={"low": ("z0", 0.0), "high": ("z1", 100.0)})
    by_id = solve_piezoelectric_3d(mesh, **MATERIAL, element_order=2, prescribed_displacement={int(n): (0, 0, 0) for n in on("x0")},
                                   electrodes={"low": (on("z0"), 0.0), "high": (on("z1"), 100.0)})
    assert np.array_equal(by_tag.displacement, by_id.displacement) and by_tag.charge == by_id.charge


def test_an_id_outside_the_space_is_refused():
    mesh = box_mesh(2e-3, 1e-3, 1e-3, 1, 1, 1)
    for order, count in ((1, mesh.num_nodes), (2, QuadraticMesh3D(mesh).num_nodes)):
        with pytest.raises(ValueError, match="outside the mesh"):
            solve_piezoelectric_3d(mesh, **MATERIAL, element_order=order, prescribed_displacement={count: (0, 0, 0)},
                                   electrodes={"low": ("z0", 0.0), "high": ("z1", 100.0)})
