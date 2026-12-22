# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Shu's isentropic vortex: the order of the second-order scheme (gate V1 registered
2026-12-22, with amendment 1; docs/packages/galerkin/compressible_flow.md).

The suite runs n = 32 -> 64 on both meshes and one n = 128 case (structured, no limiter); the registered last pair
64 -> 128 on the perturbed mesh and the five-period run are study runs, not in the test suite (their numbers are on
the page)."""
import pytest

import compressible_cases as cc


def test_vortex_coarse_regression(record_property):
    # regression guard (not a registered gate): n = 16 -> 32 without a limiter, order 1.57 when written
    orders = cc.vortex_ladder("none", False, record_property, levels=(16, 32))
    assert orders[-1] >= 1.4


@pytest.mark.slow
def test_v1_order_without_limiter_structured(record_property):
    assert cc.vortex_ladder("none", False, record_property, levels=(32, 64, 128))[-1] >= 1.8


@pytest.mark.slow
def test_v1_order_without_limiter_perturbed_to_64(record_property):
    assert cc.vortex_ladder("none", True, record_property, levels=(32, 64))[-1] >= 1.8
