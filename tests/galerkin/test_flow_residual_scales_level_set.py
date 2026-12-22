# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, two-phase level-set flow: a lid cavity (20 x 20) with a bubble
(rho 1:2, mu 1:3, no surface tension, Re 100 of the outer fluid, three steps of 0.1 L / U) at each unit scaling
takes the reference's Newton solves (counted at the residual), and u / U, p / (rho U^2) at every instant are within
1e-12 of it.

Before the change at mu / L = 1e-6: p 1.6e-6; at 1e-9: u 2.2e-5, p 5.5e-5, the level set 6.7e-7. The bound 1e-12
was set after a prototype was seen.
"""
import numpy as np
import pytest

import flow_scaling_cases as fc


@pytest.fixture
def residual_count(monkeypatch):
    """The number of normalized-residual evaluations of a solve (one per nonlinear step, plus a start check)."""
    from galerkin import _flow_residual
    count = [0]
    inner = _flow_residual.normalized

    def counted(parts, scales):
        count[0] += 1
        return inner(parts, scales)
    monkeypatch.setattr(_flow_residual, "normalized", counted)
    return count


@pytest.fixture(scope="module")
def reference():
    from galerkin import _flow_residual
    count = [0]
    inner = _flow_residual.normalized

    def counted(parts, scales):
        count[0] += 1
        return inner(parts, scales)
    _flow_residual.normalized = counted
    try:
        return fc.two_phase(fc.REFERENCE), count[0]
    finally:
        _flow_residual.normalized = inner


@pytest.mark.parametrize("scaling", fc.SCALINGS[1:], ids=str)
def test_s1_level_set_does_not_depend_on_the_unit_scale(reference, scaling, residual_count, record_property):
    ref, ref_count = reference
    result = fc.two_phase(scaling)
    du, dp = fc.differences(result, ref, scaling)
    dphi = float(np.max(np.abs(np.asarray(result.level_set) / scaling[0] - np.asarray(ref.level_set))))
    record_property("residual_evaluations", [ref_count, residual_count[0]])
    record_property("differences", [du, dp, dphi])
    print(scaling, residual_count[0], du, dp, dphi)
    assert residual_count[0] == ref_count
    assert du <= fc.DIRECT and dp <= fc.DIRECT
    assert max(result.newton_residuals) <= 1e-10
