# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, transient Navier-Stokes 2D and 3D (direct): a lid start-up from rest
(2D 12 x 12, 3D 4^3; Re 100; three steps of 0.1 L / U) at each unit scaling takes the reference's Newton solves,
and u / U, p / (rho U^2) at every instant are within 1e-12 of it.

Before the change at mu / L = 1e-6: 2D p 2.3e-6, 3D p 5.4e-8; at 1e-9: 2D p 1.3e-4, 3D p 4.1e-3. The bound 1e-12
was set after a prototype was seen.
"""
import pytest

import flow_scaling_cases as fc


@pytest.fixture(scope="module")
def references():
    return {"2d": fc.transient2d(fc.REFERENCE), "3d": fc.transient3d(fc.REFERENCE)}


@pytest.mark.parametrize("dimension", ["2d", "3d"])
@pytest.mark.parametrize("scaling", fc.SCALINGS[1:], ids=str)
def test_s1_transient_does_not_depend_on_the_unit_scale(references, dimension, scaling, record_property):
    result = (fc.transient2d if dimension == "2d" else fc.transient3d)(scaling)
    reference = references[dimension]
    du, dp = fc.differences(result, reference, scaling)
    record_property("iterations", [reference.iteration_count, result.iteration_count])
    record_property("differences", [du, dp])
    print(dimension, scaling, result.iteration_count, du, dp)
    assert result.iteration_count == reference.iteration_count
    assert du <= fc.DIRECT and dp <= fc.DIRECT
    assert max(result.newton_residuals) <= 1e-10
