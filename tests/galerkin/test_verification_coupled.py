# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, coupled problems.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_hot_spot as hot_spot
import verification_natural_convection as natural_convection
import verification_piezoelectric_cube as piezoelectric_cube
import verification_thermal_crack as thermal_crack


def test_hot_spot_short_ladder():
    """NAFEMS T1 as quoted: sigma_yy = 50.0 MPa just outside the hot disc; 5 % on the short ladder."""
    values = [hot_spot.solve(n)["sigma_yy at D"] for n in hot_spot.CI_LADDER]
    print("hot spot:", values)
    assert abs(values[-1] - 50.0) <= 0.05*50.0
    assert abs(values[2] - values[1]) < abs(values[1] - values[0])


def test_thermal_crack_short_ladder():
    """NAFEMS fracture test 1.2 as quoted: K_I/K0 = 1.000; 3 % on the short ladder."""
    values = [thermal_crack.solve(refinement) for refinement in thermal_crack.CI_LADDER]
    print("thermal crack:", values)
    assert abs(values[-1]["K_I/K0"] - 1.0) <= 0.03
    assert values[-1]["annulus change"] <= 0.005


def test_piezoelectric_cube_coarse():
    """The PZT-4 cube on two quadratic elements per half edge: within 6 % of the measured frequencies as quoted."""
    values = piezoelectric_cube.solve(piezoelectric_cube.CI_LADDER[-1])
    print("piezoelectric cube:", values)
    for name, measured in piezoelectric_cube.MEASURED.items():
        assert abs(values[name] - measured) <= 0.06*measured


def test_natural_convection_coarse():
    """De Vahl Davis at Ra = 1e3 and 1e4 on 16 x 16 cells: the Nusselt numbers within 4 %. The heat that enters at
    the hot wall leaves at the cold one."""
    values = natural_convection.solve(natural_convection.CI_LADDER[-1], natural_convection.CI_NUMBERS)
    print("natural convection:", values)
    for ra in natural_convection.CI_NUMBERS:
        name = f"Nu, Ra = {ra:g}"
        published = natural_convection.REFERENCE[name][0]
        assert abs(values[name] - published) <= 0.04*published
        assert abs(values[name] - values[f"Nu at the cold wall, Ra = {ra:g}"]) <= 0.005*published
