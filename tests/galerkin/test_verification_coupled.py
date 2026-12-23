# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, coupled problems.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import verification_hot_spot as hot_spot
import verification_natural_convection as natural_convection
import verification_peltier_pulse as peltier_pulse
import verification_piezoelectric_cube as piezoelectric_cube
import verification_thermal_crack as thermal_crack
import verification_thermoelectric_couple as thermoelectric_couple
import verification_thermoelectric_generator as thermoelectric_generator
import verification_thermoelectric_leg as thermoelectric_leg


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


def test_thermoelectric_couple_short_ladder():
    """Angrist's cooler and generator as quoted: 5 % and 1.5 %; the design equations themselves to 1e-4 with an ideal strap."""
    values = thermoelectric_couple.solve(thermoelectric_couple.CI_LADDER[-1])
    print("thermoelectric couples:", values)
    for name, (published, _) in thermoelectric_couple.REFERENCE.items():
        assert abs(values[name]/published - 1) <= (0.05 if name.startswith("cooler") else 0.015), name
    ideal = thermoelectric_couple.solve(thermoelectric_couple.CI_LADDER[-1], strap_conductivity=1e12)
    for name, value in thermoelectric_couple.formulas().items():
        assert abs(ideal[name]/value - 1) <= 1e-4, name


def test_thermoelectric_leg_short_ladder():
    """Leg between copper electrodes, 49.1 mV as quoted: 1 %."""
    values = [thermoelectric_leg.solve(n)["voltage"] for n in thermoelectric_leg.CI_LADDER]
    print("thermoelectric leg:", values)
    assert abs(values[-1]/49.1 - 1) <= 0.01


def test_thermoelectric_generator_short_ladder():
    """The generator with temperature-dependent properties against Ansys: heat, current and efficiency 1 %, power 1.5 %."""
    values = thermoelectric_generator.solve(thermoelectric_generator.CI_LADDER[-1])
    print("generator, properties of temperature:", values)
    for name, (reference, _) in thermoelectric_generator.REFERENCE.items():
        assert abs(values[name]/reference - 1) <= (0.015 if name == "power" else 0.01), name


def test_peltier_pulse_short_ladder():
    """Snyder's measured pulse as printed: steady within 2 K, lowest within 3 K and between 0.5 and 1.5 s, highest within 5 K."""
    values = peltier_pulse.solve(peltier_pulse.CI_LADDER[-1])
    print("Peltier pulse:", values)
    for name, bound in (("steady", 2.0), ("lowest", 3.0), ("highest", 5.0)):
        assert abs(values[name] - peltier_pulse.REFERENCE[name][0]) <= bound, name
    assert 0.5 <= values["time of the lowest"] <= 1.5
