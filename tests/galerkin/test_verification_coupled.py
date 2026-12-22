# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, coupled problems.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_hot_spot as hot_spot


def test_hot_spot_short_ladder():
    """NAFEMS T1 as quoted: sigma_yy = 50.0 MPa just outside the hot disc; 5 % on the short ladder."""
    values = [hot_spot.solve(n)["sigma_yy at D"] for n in hot_spot.CI_LADDER]
    print("hot spot:", values)
    assert abs(values[-1] - 50.0) <= 0.05*50.0
    assert abs(values[2] - values[1]) < abs(values[1] - values[0])
