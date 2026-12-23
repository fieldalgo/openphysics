# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""RM8 (registered 2026-12-23): ``mechanics.rotating_modes3d`` against scikit-fem on the saved mesh.

Two layers of different materials, held at the base, spin about an oblique axis off the body and carry an oblique
traction on the far end. scikit-fem 12.0.2 (BSD-3-Clause, a test-only tool) assembles its own static stress, K, K_sigma,
spin softening, Coriolis and mass matrices from SI values written here (tests/_support/skfem_rotating.py). Gate, fixed
before the first run: six frequencies within 1e-8 at both element orders.
"""
import numpy as np
import pytest

import test_mechanics_rotating_modes3d as M
from skfem_rotating import rotating_omega

SPEED, LENGTH = 4000.0, 0.01


@pytest.mark.parametrize("order", [1, 2])
def test_rm8_six_modes_against_scikit_fem(order):
    data = M.two_materials(order, length=10)
    entry = data["physics"]["rotor"]
    del entry["prestress_supports"], entry["mode_shape_speed"]
    entry["angular_velocity"] = M.speeds(SPEED)
    result = M.solved(data)
    arrays = result.arrays()
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    assert np.array_equal(arrays["node_coordinates"][:len(nodes)], nodes)
    upper = nodes[tets, 2].mean(axis=1) > LENGTH / 2

    def reference(speed=SPEED, traction=(20e6, -10e6, 50e6)):
        return rotating_omega(
            nodes, tets, order=order, young=np.where(upper, 100e9, 200e9), poisson=np.where(upper, 0.35, 0.3),
            density=np.where(upper, 8500.0, 7850.0), held=lambda x: np.isclose(x[2], 0.0, atol=1e-10),
            axis=(1, 2, 2), point=(0.003, -0.004, -0.02), speed=speed, count=6,
            traction=(lambda x: np.isclose(x[2], LENGTH, atol=1e-10), traction))
    want = reference()
    ours = 2 * np.pi * arrays["frequency"][0] + 1j * arrays["growth_rate"][0]
    error = np.abs(ours / want - 1).max()
    print(f"RM8 order {order}: {error:.2e}")
    assert error <= 1e-8
    if order == 1:                                          # the traction matters far above the gate
        assert np.abs(reference(traction=(0.0, 0.0, 0.0)) / want - 1).max() > 1e-4
