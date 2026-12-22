# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Shu's isentropic vortex: the order of the second-order scheme (gate V1 registered
2026-12-22, with amendment 1; docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc


def test_vortex_coarse_regression(record_property):
    # regression guard (not a registered gate): n = 16 -> 32 without a limiter, order 1.57 when written
    orders = cc.vortex_ladder("none", False, record_property, levels=(16, 32))
    assert orders[-1] >= 1.4


@pytest.mark.slow
@pytest.mark.parametrize("jitter", [False, True], ids=["structured", "perturbed"])
def test_v1_order_without_limiter(jitter, record_property):
    assert cc.vortex_ladder("none", jitter, record_property)[-1] >= 1.8


@pytest.mark.slow
def test_v1_five_periods_without_limiter_reported(record_property):
    # amendment 1, item 6: reported, not gated
    one, _, e1 = cc.vortex_run(64, "none")
    five, _, e5 = cc.vortex_run(64, "none", periods=5.0)
    record_property("l1_one_period", e1)
    record_property("l1_five_periods", e5)
    record_property("max_rho_five_periods", float(five.density[-1].max()))
    record_property("bounded", bool(np.all(np.isfinite(five.density[-1]))))
