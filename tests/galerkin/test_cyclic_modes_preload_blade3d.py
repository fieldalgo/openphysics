# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Held-out case of the modes under a preload: seven sectors with an asymmetric blade that spin and are hotter at the hub, registered before
its only first run."""
import warnings

import cyclic_cases as C
import numpy as np
import pytest
from scipy.sparse.linalg import eigsh

from galerkin.cyclic_symmetry3d import CoriolisWarning, solve_cyclic_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import SpinningSolid

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0)
HOT = dict(stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5)


def bore(mesh):
    linear = getattr(mesh, "linear_mesh", mesh)
    on = np.abs(np.hypot(linear.nodes[:, 0], linear.nodes[:, 1]) - 0.3) < 1e-9
    nodes = np.flatnonzero(on)
    if linear is not mesh:
        nodes = np.concatenate([nodes, linear.num_nodes + np.flatnonzero(on[mesh.edges].all(axis=1))])
    return {(int(n), c): 0.0 for n in nodes for c in range(3)}


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "quadratic"])
def test_a_bladed_wheel_that_spins_and_is_hot(quadratic):
    wheel = C.blade_wheel()
    sector, whole = (QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)) if quadratic else (wheel.sector, wheel.whole)

    def load(mesh):
        return dict(temperature=700.0 - 300.0 * np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]), **HOT)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CoriolisWarning)
        found = solve_cyclic_modes_3d(sector, **wheel.geometry, **STEEL, prescribed_displacement=bore(sector), mode_count=4, angular_velocity=300.0, **load(sector))
    solid = SpinningSolid(whole, **STEEL, rotation_axis=(0, 0, 1), position=(0, 0, 0), prescribed_displacement=bore(whole), prestress_displacement=None,
                          traction=None, body_force_density=None, **load(whole))
    tangent = solid.stiffness + 300.0 ** 2 * (solid.stiffening - solid.softening)
    exact = np.sort(eigsh(tangent.tocsc(), k=14, M=solid.mass.tocsc(), sigma=0, tol=1e-13, return_eigenvectors=False))
    got = (2 * np.pi * np.sort(np.repeat(found.frequency, found.multiplicity, axis=0).ravel())[:14]) ** 2
    rest = np.sort(eigsh(solid.elastic.tocsc(), k=1, M=solid.mass.tocsc(), sigma=0, return_eigenvectors=False))[0]
    print("held out", quadratic, np.max(np.abs(got / exact - 1)), "effect on the lowest", exact[0] / rest - 1)
    assert np.max(np.abs(np.sqrt(got / exact) - 1)) <= 1e-9 and abs(exact[0] / rest - 1) > 1e-3
