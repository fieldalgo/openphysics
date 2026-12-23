# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, steady 3D Navier-Stokes, direct: the lid cavity (6^3, Re 100) at each
unit scaling takes the reference's iteration count, and u / U, p / (rho U^2) are within 1e-12 of it (gmres:
test_flow_residual_scales_steady3d_gmres.py).

Before the change: at mu / L = 1e-6 both stopped one step early, u 3.5e-6 from the reference; at 1e-9 after three
steps, u 1.1e-2. The bound 1e-12 was set after a prototype was seen.
"""
import pytest

import flow_scaling_cases as fc

# Each test or its module reference takes more than 30 s alone (single thread): slow list.
pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def reference():
    return fc.steady3d(fc.REFERENCE, "direct")


@pytest.mark.parametrize("scaling", fc.SCALINGS[1:], ids=str)
def test_s1_steady3d_direct_does_not_depend_on_the_unit_scale(reference, scaling, record_property):
    result = fc.steady3d(scaling, "direct")
    du, dp = fc.differences(result, reference, scaling)
    record_property("iterations", [reference.iteration_count, result.iteration_count])
    record_property("differences", [du, dp])
    print(scaling, result.iteration_count, du, dp)
    assert result.iteration_count == reference.iteration_count
    assert du <= fc.DIRECT and dp <= fc.DIRECT
    assert fc.final_residual(result) <= 1e-10
