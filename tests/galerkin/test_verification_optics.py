# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, optics. See test_verification_structure.py for how these tests are made."""
import verification_cooke_triplet as cooke_triplet


def test_cooke_triplet_short_ladder():
    """Published focal length to 1e-6; ray matrices to 1e-7; axis crossings at 1 and 3 mm to 5e-4 of the focal length."""
    published = cooke_triplet.REFERENCE["focal length"][0]
    assert abs(cooke_triplet.matrices()[0]/published - 1) <= 1e-6
    values = cooke_triplet.solve(cooke_triplet.CI_LADDER[-1])
    print("Cooke triplet:", values)
    assert abs(values["focal length"]/published - 1) <= 1e-6
    assert abs(values["focal length"]/cooke_triplet.matrices()[0] - 1) <= 1e-7
    for height in cooke_triplet.HEIGHTS[2:]:
        assert abs(values[f"axis crossing, height {height:g} mm"] - cooke_triplet.sequential(height)) <= 5e-4*published
