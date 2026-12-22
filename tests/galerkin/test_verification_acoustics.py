# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, acoustics.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_baffled_cavity as baffled_cavity


def test_baffled_cavity():
    """The six measured frequencies as quoted: 4 %, and a last change of at most 0.5 %."""
    ladder = [baffled_cavity.solve(size) for size in baffled_cavity.CI_LADDER]
    print("baffled cavity:", ladder)
    for name, (measured, _) in baffled_cavity.REFERENCE.items():
        assert abs(ladder[-1][name] - measured) <= 0.04*measured
        assert abs(ladder[-1][name] - ladder[-2][name]) <= 0.005*ladder[-1][name]
