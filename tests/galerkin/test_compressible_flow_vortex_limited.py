# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Shu's isentropic vortex with Venkatakrishnan's limiter (gate V1 registered
2026-12-22, with amendment 1; docs/packages/galerkin/compressible_flow.md)."""
import pytest

import compressible_cases as cc


@pytest.mark.slow
@pytest.mark.parametrize("jitter", [False, True], ids=["structured", "perturbed"])
def test_v1_order_with_venkatakrishnan(jitter, record_property):
    assert cc.vortex_ladder("venkatakrishnan", jitter, record_property)[-1] >= 1.5
