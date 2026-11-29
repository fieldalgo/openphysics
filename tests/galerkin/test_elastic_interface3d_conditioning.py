# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Force resolution for very soft and very stiff reversible interfaces."""
from unittest.mock import patch

import numpy as np
import pytest

from galerkin import _elasticity3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


def coefficients(kn, kt):
    return dict(interface_normal_stiffness={BOND: kn}, interface_tangential_stiffness={BOND: kt})


@pytest.mark.parametrize("stiffness", [1.e-100, 1.e100])
def test_anchored_series_spring_resolves_forces_below_displacement_precision(stiffness):
    mesh = layer_pair(1., 1., [0.5, 0.5], 2, 2, 2)
    origin, extension = 2.**18, 2.**-12
    fixed = {(n, axis): origin for n in mesh.boundary["lower_z0"] for axis in range(3)}
    fixed.update({(n, axis): origin + (extension if axis == 2 else 0.)
                  for n in mesh.boundary["upper_z1"] for axis in range(3)})
    # E and cross-sectional area are one. At the soft limit the bulk strain
    # falls below the precision of absolute displacement. At the stiff limit
    # the same happens to the interface opening.
    expected = extension / (1. + 1. / stiffness)
    with patch.object(_elasticity3d, "splu", wraps=_elasticity3d.splu) as factor:
        history = solve_thermoelasticity_history_3d(
            mesh, time=[0., 1., 2.], temperature=np.full((3, mesh.num_nodes), 300.),
            stress_free_temperature=300., linear_expansion_coefficient=0.,
            youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
            **coefficients(stiffness, stiffness))
        assert factor.call_count == 1
    for state in history.steps:
        np.testing.assert_allclose(state.stress[:, 2, 2], expected, rtol=1e-10, atol=0.)
        load = state.bond_resultant(BOND[0], position=[.5, .5, .5])
        np.testing.assert_allclose(load.normal_force, expected, rtol=1e-10, atol=0.)
        reaction = state.reaction_force[mesh.boundary["upper_z1"], 2].sum()
        np.testing.assert_allclose(reaction, expected, rtol=1e-10, atol=0.)


def test_loaded_body_on_unresolved_weak_spring_is_refused():
    mesh = layer_pair(1., 1., [.5, .5], 2, 2, 2)
    fixed = {(n, axis): 0. for n in mesh.boundary["lower_z0"] for axis in range(3)}
    # At unit applied stress the upper body would translate by 1e25 m with
    # only O(1) m of bulk deformation. The Cartesian bulk solve cannot resolve
    # its strain or equilibrium to the required accuracy.
    with pytest.raises(ValueError, match="unresolved|singular|equilibrium"):
        solve_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed,
                            traction={"upper_z1": [0., 0., 1.]}, **coefficients(1e-25, 1e-25))


def test_anisotropic_face_law_must_resolve_its_soft_direction():
    mesh = layer_pair(1., 1., [.5, .5], 1, 1, 1)
    fixed = {(n, axis): 0. for n in range(mesh.num_nodes) for axis in range(3)}
    for n in np.unique(mesh.tets[mesh.regions == 1]):
        fixed[n, 0] = 1.e-4
    options = dict(youngs_modulus=1., poisson_ratio=0., prescribed_displacement=fixed, **coefficients(1e24, 1.))
    aligned = solve_elasticity_3d(mesh, **options)
    load = aligned.bond_resultant(BOND[0], position=[0., 0., 0.])
    np.testing.assert_allclose(load.tangential_force, [1.e-4, 0., 0.], atol=1e-16)
    rotation = np.array([[2., 1., -2.], [-2., 2., -1.], [1., 2., 2.]]) / 3.
    tilted = Mesh3D(mesh.nodes @ rotation.T, mesh.tets.copy(), tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="stiffness contrast"):
        solve_elasticity_3d(tilted, **options)
