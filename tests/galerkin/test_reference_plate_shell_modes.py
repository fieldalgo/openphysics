# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plate_shell_modes against stored scikit-fem 12.0.2 frequencies (registered rows M3 and M9).

The record was made before these solver values existed: a cantilever Mindlin plate with every term P2, and a cylinder
with wall/radius 0.1 as a 3D solid. Bounds: 3e-3 at n = 64 and 1.5e-2 at n = 32 (with OPENPHYSICS_PLATE_SHELL_FULL=1); the default run uses the coarser
meshes with the bounds times four per halving, not above 1.5e-2.
"""
from pathlib import Path

import numpy as np
import pytest

from plate_shell_cases import EIGHTH, eighth_cylinder, full
from reference_loader import load_reference
from galerkin.mesh import rectangle_mesh
from galerkin.plate_shell_modes import solve_plate_modes, solve_shell_modes

ONE = dict(youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0)


@pytest.fixture(scope="module")
def stored():
    path = Path(__file__).parent / "reference_values" / "scikit-fem" / "plate_shell_modes.json"
    return load_reference(path).arrays


@pytest.mark.parametrize("n, bound", [(32, 1.2e-2), *full((64, 3e-3))])
def test_m3_cantilever_plate(stored, n, bound):
    r = solve_plate_modes(rectangle_mesh(1, 1, n, n), thickness=0.05, supports={"left": "clamped"}, mode_count=5, **ONE)
    assert np.max(np.abs(2 * np.pi * r.frequency / stored["plate_angular_frequency_extrapolated"] - 1)) <= bound


@pytest.mark.parametrize("n", [16, *full(32)])
def test_m9_thick_cylinder_against_a_solid(stored, n):
    r = solve_shell_modes(eighth_cylinder(n, n, 2.0), thickness=0.1, held=EIGHTH, mode_count=3, **ONE)
    assert np.max(np.abs(2 * np.pi * r.frequency / stored["solid_angular_frequency_extrapolated"] - 1)) <= 1.5e-2
