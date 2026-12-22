# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, steady 2D Navier-Stokes: the lid cavity (16 x 16, Re 100) at each
unit scaling takes the reference's iteration count, and u / U, p / (rho U^2) are within 1e-12 of it.

Before the change one common bound over momentum and continuity hid the momentum residual when mu / L was small:
at mu / L = 1e-6 the cavity stopped one step early, u 1.1e-6 and p 5.6e-6 from the reference; at (1e3, 1, 1e-7) it
stopped after one step, u 6.6e-2 off. The bound 1e-12 was set after a prototype was seen.
"""
import pytest

import flow_scaling_cases as fc


@pytest.fixture(scope="module")
def reference():
    return fc.steady2d(fc.REFERENCE)


@pytest.mark.parametrize("scaling", fc.SCALINGS[1:] + [fc.STEADY_2D_EXTRA], ids=str)
def test_s1_steady2d_does_not_depend_on_the_unit_scale(reference, scaling, record_property):
    result = fc.steady2d(scaling)
    du, dp = fc.differences(result, reference, scaling)
    record_property("iterations", [reference.iteration_count, result.iteration_count])
    record_property("differences", [du, dp])
    print(scaling, result.iteration_count, du, dp)
    assert result.iteration_count == reference.iteration_count
    assert du <= fc.DIRECT and dp <= fc.DIRECT
    assert fc.final_residual(result) <= 1e-10
