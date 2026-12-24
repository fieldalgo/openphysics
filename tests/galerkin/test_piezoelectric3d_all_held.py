# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One layer of linear tetrahedra between two held electrodes: refused by its cause, solved on ten-node tetrahedra or two layers."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_3d, solve_piezoelectric_harmonic_3d

C = np.diag([6e10]*3 + [2.6e10, 2.6e10, 3e10])
C[:3, :3] += 7.8e10
PLATE = dict(elasticity_tensor=C, piezoelectric_stress_coefficient=np.array(
    [[0, 0, 0, 0, 12.7, 0], [0, 0, 0, 12.7, 0, 0], [-5.2, -5.2, 15.1, 0, 0, 0]]), relative_permittivity=700.0,
    prescribed_displacement={"z0": (0, 0, 0), "z1": (0, 0, 0)}, electrodes={"low": ("z0", 0.0), "high": ("z1", 100.0)})


def test_a_layer_with_every_node_held():
    one = box_mesh(3e-3, 2e-3, 1e-3, 3, 2, 1)
    for solve, more in ((solve_piezoelectric_3d, {}), (solve_piezoelectric_harmonic_3d, dict(frequency=[1e3], mass_density=7500.0))):
        with pytest.raises(ValueError, match="hold every node.*two or more layers.*element_order 2"):
            solve(one, **PLATE, **more)
    right = solve_piezoelectric_3d(one, **PLATE, element_order=2).charge["high"]
    assert solve_piezoelectric_3d(box_mesh(3e-3, 2e-3, 1e-3, 6, 4, 2), **PLATE).charge["high"] == pytest.approx(right, rel=0.02)
