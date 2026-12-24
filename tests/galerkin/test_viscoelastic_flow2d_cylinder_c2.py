# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V9 (d) of the viscoelastic-flow registration: on C2, Wi 0.7 converges with K within 5e-3 of 117.3157. In a file of
its own, so that no cylinder file takes more than about 40 minutes; see test_viscoelastic_flow2d_cylinder.py."""
import pytest

from test_viscoelastic_flow2d_cylinder import K_REF, case


@pytest.mark.slow
def test_v9d_c2_reaches_wi_0_7(record_property):
    K = case("C2", 0.7)
    error = abs(K - K_REF[0.7]) / K_REF[0.7]
    record_property("K", K)
    print("V9 (d): K", K, "error", error)
    assert error <= 5e-3
