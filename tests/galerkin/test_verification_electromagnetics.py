# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, electromagnetics.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_fichera_cavity as fichera_cavity
import verification_l_cavity_maxwell as l_cavity_maxwell


def test_l_cavity_maxwell_coarse():
    """The thick L on four elements per unit length: the first published eigenvalue within 6 %."""
    values = l_cavity_maxwell.solve(l_cavity_maxwell.CI_LADDER[-1])
    print("thick L:", values)
    assert abs(values["k^2 of mode 1"] - 9.63972) <= 0.06*9.63972


def test_fichera_cavity_coarse():
    """The Fichera corner on four elements per unit length: the first published eigenvalue within 10 %, and the two
    double ones stay double."""
    values = fichera_cavity.solve(fichera_cavity.CI_LADDER[-1])
    print("Fichera corner:", values)
    assert abs(values["k^2 of mode 1"] - 3.2199) <= 0.10*3.2199
    for a, b in ((2, 3), (5, 6)):
        assert abs(values[f"k^2 of mode {a}"] - values[f"k^2 of mode {b}"]) <= 1e-3*values[f"k^2 of mode {a}"]
