# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stopping test does not depend on the unit scale (post hoc amendment 2 of the non-Newtonian registration).

One dimensionless creeping lid cavity (Carreau n = 0.4, mu_inf = 0, lambda U / L = 10, 12 x 12) at three unit scalings
(L in m, mu_0 in Pa s, U in m/s). Before the fix the residual divided momentum (N/m) and continuity (m^2/s) by one
common maximum: at mu_0 = 1e-7 Pa s in a 1 m box the continuity scale hid the momentum residual and Newton stopped
one step early (8 -> 7 steps, u / U 1.0e-7 from the other scalings). Each part now has its own scale.
Required: the same iteration count, and u / U and p L / (mu_0 U) equal to 1e-9.
"""
import numpy as np
import pytest

import stokes_cases as cases
import galerkin.non_newtonian as nn

SCALINGS = [(1.0, 1.0, 1.0), (1.0, 1e-7, 1.0), (1e-3, 1e4, 1e-2)]


def _cavity(length, mu0, speed):
    mesh = cases.box_mesh(length, length, 12, 12)
    lid = lambda x, y: np.stack([np.where((x > 0) & (x < length), speed, 0.0), 0 * x], axis=-1)   # noqa: E731
    walls = {"top": lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0)}
    law = nn.Carreau(zero_shear_viscosity=mu0, infinite_shear_viscosity=0.0, time_constant=10 * length / speed,
                     flow_behavior_index=0.4)
    return nn.solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0, prescribed_velocity=walls)


@pytest.fixture(scope="module")
def reference():
    return _cavity(*SCALINGS[0])


@pytest.mark.parametrize("scaling", SCALINGS[1:], ids=["thin-fluid", "small-stiff"])
def test_the_stop_and_the_fields_do_not_depend_on_the_unit_scale(reference, scaling, record_property):
    length, mu0, speed = scaling
    result = _cavity(length, mu0, speed)
    du = float(np.max(np.abs(result.velocity / speed - reference.velocity)))
    dp = float(np.max(np.abs(result.pressure * length / (mu0 * speed) - reference.pressure))
               / np.max(np.abs(reference.pressure)))
    record_property("iterations", [reference.iteration_count, result.iteration_count])
    record_property("velocity_difference", du)
    record_property("pressure_difference", dp)
    print(scaling, reference.iteration_count, result.iteration_count, du, dp)
    assert result.iteration_count == reference.iteration_count
    assert du <= 1e-9 and dp <= 1e-9
