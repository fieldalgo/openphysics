# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""F3 (magnet over a mu = infinity plane): the order clause of pre-registered criterion 3, asserted as registered.

The two thickness shells (0.5 and 1 mm) agree to 2.0e-7 of the force at the finest mesh, inside the
1e-3 size clause (asserted in ``test_magnetostatics_force.py``), but their difference (1.5e-3, 4.8e-5,
8.5e-7, 4.7e-7, 2.0e-7) falls at orders 0.87 and 1.21 over the last two steps, against 1.5. Reading
it as the floor of the meshes' own noise is a post-hoc diagnosis. This test is expected to fail and
is kept out of the gate batch.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.magnetostatics import magnetic_force, solve_magnetostatics

from magnetostatics_meshes import refine
from test_magnetostatics_force import A_MAG, MM, _magnet_over_plane_base, check_shells, cylinder_A

pytestmark = pytest.mark.slow


def test_f3_shell_difference_order():
    h, remanence = 4*MM, 1.2
    reference = -np.pi*A_MAG**4*remanence**2/(8*mu_0*h**3)

    def exact(x, y):
        return (cylinder_A(x, y, (0.0, remanence), 1.0, (0.0, h)) + cylinder_A(x, y, (0.0, remanence), 1.0, (0.0, -h)))
    mesh, thin, thick = _magnet_over_plane_base(h), [], []
    for level in range(5):
        if level:
            mesh = refine(mesh, [((0.0, h), A_MAG)])
        result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                      permanent_magnet={"magnet": ((0.0, remanence), 1.0)},
                                      prescribed_magnetic_vector_potential={t: exact for t in ("left", "right", "top")})
        thin.append(magnetic_force(result, body="magnet", thickness=0.5*MM).force_per_depth[1])
        thick.append(magnetic_force(result, body="magnet", thickness=1.0*MM).force_per_depth[1])
    check_shells(thin, thick, reference)
