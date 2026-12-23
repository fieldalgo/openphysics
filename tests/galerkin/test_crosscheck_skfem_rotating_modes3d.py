# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rotating_modes3d against scikit-fem's own assembly of the spinning solid (tests/_support/skfem_rotating.py).

A clamped block of two materials under an oblique end traction, turning about a skew axis that misses its centre.
Criterion, fixed before the first run: six frequencies within 1e-8 (relative), for both element orders, and the spin
moves the lowest one by more than 1 %.
"""
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import LargeStaticDeformationWarning, campbell_diagram_3d
from skfem_rotating import rotating_omega

YOUNG, POISSON, DENSITY, TRACTION = (120.0, 50.0), (0.24, 0.31), (3.0, 8.0), (4.0, 0.7, -0.4)
AXIS, POINT, SPEED = (0.3, 0.8, 0.5), (-0.1, 0.05, 0.02), 0.5


@pytest.mark.parametrize("order", [1, 2])
def test_six_modes_of_a_spinning_two_material_block(order):
    cells = (5, 3, 2) if order == 1 else (4, 2, 1)
    block = box_mesh(1.0, 0.4, 0.25, *cells)
    region = (block.nodes[block.tets, 0].mean(axis=1) > 0.5).astype(int)
    linear = Mesh3D(block.nodes, block.tets, regions=region, region_names=["base", "tip"], tagged_faces=block.tagged_faces)
    mesh = QuadraticMesh3D.from_mesh(linear) if order == 2 else linear
    named = lambda values: dict(zip(linear.region_names, values))
    clamp = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for c in range(3)}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", LargeStaticDeformationWarning)      # both sides use the small form
        ours = campbell_diagram_3d(
            mesh, youngs_modulus=named(YOUNG), poisson_ratio=named(POISSON), mass_density=named(DENSITY),
            prescribed_displacement=clamp, traction={"x1": TRACTION}, rotation_axis=AXIS, position=POINT,
            angular_velocity=[0.0, SPEED], mode_count=6)
    given = dict(order=order, young=np.array(YOUNG)[region], poisson=np.array(POISSON)[region],
                 density=np.array(DENSITY)[region], held=lambda x: np.isclose(x[0], 0.0), axis=AXIS, point=POINT,
                 traction=(lambda x: np.isclose(x[0], 1.0), TRACTION), count=6)
    for row, speed in enumerate((0.0, SPEED)):
        theirs = rotating_omega(linear.nodes, linear.tets, speed=speed, **given)
        assert np.max(np.abs(theirs.imag)) <= 1e-6 * abs(theirs[0])
        np.testing.assert_allclose(ours.frequency[row], theirs.real / (2 * np.pi), rtol=1e-8)
    assert abs(ours.frequency[1, 0] / ours.frequency[0, 0] - 1) > 0.01
