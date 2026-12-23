# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, acoustics.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_baffled_cavity as baffled_cavity
import verification_cube_added_mass as cube_added_mass
import verification_flanged_pipe as flanged_pipe
import verification_l_cavity_acoustics as l_cavity_acoustics


def test_baffled_cavity():
    """The six measured frequencies as quoted: 4 %, and a last change of at most 0.5 %."""
    ladder = [baffled_cavity.solve(size) for size in baffled_cavity.CI_LADDER]
    print("baffled cavity:", ladder)
    for name, (measured, _) in baffled_cavity.REFERENCE.items():
        assert abs(ladder[-1][name] - measured) <= 0.04*measured
        assert abs(ladder[-1][name] - ladder[-2][name]) <= 0.005*ladder[-1][name]


def test_l_cavity_acoustics_short_ladder():
    """The three published eigenvalues of the L: 5 % on the short ladder, and every error falls."""
    coarse, fine = (l_cavity_acoustics.solve(n) for n in l_cavity_acoustics.CI_LADDER)
    print("L cavity:", coarse, fine)
    for name, (exact, _) in l_cavity_acoustics.REFERENCE.items():
        assert abs(fine[name] - exact) <= 0.05*exact
        assert abs(fine[name] - exact) < abs(coarse[name] - exact)


def test_flanged_pipe_short_ladder():
    """The end correction 0.8216 a as quoted: 4 % on the short ladder, and the sound that leaves the pipe is (ka)^2/2."""
    coarse, fine = (flanged_pipe.solve(n) for n in flanged_pipe.CI_LADDER)
    print("flanged pipe:", coarse, fine)
    assert abs(fine["l/a"] - 0.8216) <= 0.04*0.8216
    assert abs(fine["l/a"] - 0.8216) < abs(coarse["l/a"] - 0.8216)
    assert abs(fine["resistance over (ka)^2/2"] - 1.0) <= 0.01


def test_cube_added_mass_short_ladder():
    """Added mass of a cube, 0.638416 of the displaced mass: 3 % with eight cells on an edge."""
    values = [cube_added_mass.solve(n)["added mass"] for n in cube_added_mass.CI_LADDER]
    print("cube added mass:", values)
    reference = cube_added_mass.REFERENCE["added mass"][0]
    assert abs(values[-1]/reference - 1) <= 0.03
    assert abs(values[-1] - reference) < 0.5*abs(values[0] - reference)
