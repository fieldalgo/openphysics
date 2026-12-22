# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, heat: published conduction problems.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_radiating_bar as radiating_bar


def test_radiating_bar():
    """NAFEMS T2 as quoted: 927 K; the linear field makes every mesh exact."""
    root = radiating_bar.balance_root()
    for cells in radiating_bar.CI_LADDER:
        end = radiating_bar.solve(cells)["end temperature"]
        assert abs(end - 927.0) <= 0.5
        assert abs(end - root) <= 1e-6
