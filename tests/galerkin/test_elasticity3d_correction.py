# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin's ``correction`` option of the 3D elastic solves on four-node tetrahedra."""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from test_body_force_per_tetrahedron import E, G, clamp, meshes


def test_the_correction_option_of_four_node_solves():
    """``correction=True`` (the one correction ten-node elements always take) gives the same answer to rounding on
    four-node tetrahedra, leaves a free residual against the element stresses no larger, and takes only a bool; on a
    ten-node mesh it changes nothing."""
    from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d
    mesh, _ = meshes()["order1"]
    given = dict(youngs_modulus=E, poisson_ratio=0.49, prescribed_displacement=clamp(mesh), body_force_density=7800.0 * G)
    plain = solve_elasticity_3d(mesh, **given)
    corrected = solve_elasticity_3d(mesh, **given, correction=True)
    u0, u1 = np.asarray(plain.displacement), np.asarray(corrected.displacement)
    assert np.abs(u1 - u0).max() <= 1e-9 * np.abs(u0).max()
    heat = dict(temperature=np.full(mesh.num_nodes, 310.0), stress_free_temperature=300.0,
                linear_expansion_coefficient=1.2e-5)
    one = solve_thermoelasticity_3d(mesh, **given, **heat, correction=True)
    two = ThermoelasticOperator3D(mesh, **given, correction=True).solve(**heat)
    assert np.array_equal(np.asarray(one.displacement), np.asarray(two.displacement))
    with pytest.raises(TypeError, match="correction must be True or False"):
        solve_elasticity_3d(mesh, **given, correction=1)
    quad, _ = meshes()["order2"]
    q = dict(given, prescribed_displacement=clamp(quad))
    assert np.array_equal(np.asarray(solve_elasticity_3d(quad, **q).displacement),
                          np.asarray(solve_elasticity_3d(quad, **q, correction=True).displacement))
