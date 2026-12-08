# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered 3D Stokes clause that is not met, asserted as written (kept out of the batch).

D1 duct, aspect 2 (b = 0.5): the registration gated the flow-rate relative error at n = 16 at <= 1e-4 (prediction
about 1e-5). Measured: -1.17e-4. The order gates of the same case pass (velocity L2 2.84, H1 1.81, pressure 2.44).
"""
import pytest

import test_stokes3d as cases


@pytest.mark.slow
def test_d1_aspect_two_flow_rate_at_n16():
    _, result = cases.solve_duct(16, 0.5)
    assert abs(result.volumetric_flow_rate["x1"]/cases.duct_flow_rate(0.5) - 1) <= 1e-4
