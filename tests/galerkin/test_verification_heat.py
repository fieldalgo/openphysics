# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, heat: published conduction problems.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import numpy as np

import verification_cylinder_heating as cylinder_heating
import verification_heated_annulus as heated_annulus
import verification_moisture_plate as moisture_plate
import verification_radiating_bar as radiating_bar
import verification_transient_bar as transient_bar


def test_radiating_bar():
    """NAFEMS T2 as quoted: 927 K; the linear field makes every mesh exact."""
    root = radiating_bar.balance_root()
    for cells in radiating_bar.CI_LADDER:
        end = radiating_bar.solve(cells)["end temperature"]
        assert abs(end - 927.0) <= 0.5
        assert abs(end - root) <= 1e-6


def transient_bar_series(terms=4000):
    """The exact temperature: the straight profile between the ends plus a sine series, each coefficient the
    solution of one linear ordinary differential equation from rest."""
    diffusivity = transient_bar.CONDUCTIVITY/transient_bar.HEAT_CAPACITY
    length, x, t, omega = transient_bar.LENGTH, transient_bar.POINT, transient_bar.END_TIME, np.pi/40.0
    n = np.arange(1, terms + 1)
    decay = diffusivity*(n*np.pi/length)**2
    drive = 200.0*omega*(-1.0)**n/(n*np.pi)
    coefficient = drive*(decay*np.cos(omega*t) + omega*np.sin(omega*t) - decay*np.exp(-decay*t))/(decay**2 + omega**2)
    return 100.0*x/length*np.sin(omega*t) + float(np.sum(coefficient*np.sin(n*np.pi*x/length)))


def test_transient_bar():
    """NAFEMS T3 as quoted: 36.60 degC."""
    exact = transient_bar_series()
    assert round(exact, 2) == 36.60
    values = [transient_bar.solve(cells)["temperature"] for cells in transient_bar.CI_LADDER]
    errors = np.abs(np.array(values) - exact)
    print("transient bar:", values, "exact", exact)
    assert abs(values[-1] - 36.60) <= 0.2
    # A guard against changes, not the verdict: the registered order criterion named no method and is not decidable.
    assert np.log2(errors[-2]/errors[-1]) >= 1.7


def test_cylinder_heating_short_ladder():
    """NAFEMS axisymmetric transient as quoted: 186.5 degC; the registered bound of the short ladder is 4 K."""
    values = [cylinder_heating.solve(size)["temperature"] for size in cylinder_heating.CI_LADDER]
    print("cylinder:", values)
    assert abs(values[-1] - 186.5) <= 4.0
    assert abs(values[-1] - 186.5) < abs(values[0] - 186.5)


def test_heated_annulus():
    """NAFEMS axisymmetric steady conduction as quoted: 59.82 degC."""
    coarse, middle, fine = (heated_annulus.solve(size)["temperature"] for size in heated_annulus.CI_LADDER)
    print("annulus:", coarse, middle, fine)
    assert abs(fine - 59.82) <= 0.2
    assert abs(fine - middle) < abs(middle - coarse)


def test_moisture_plate_short_ladder():
    """Crank's plate as evaluated by the Ansys manual: concentration and share of the final uptake within 0.5 %, the errors falling."""
    values = [moisture_plate.solve(level) for level in moisture_plate.CI_LADDER]
    print("moisture in a plate:", values)
    for name, (published, _) in moisture_plate.REFERENCE.items():
        assert abs(values[-1][name]/published - 1) <= 0.005, name
        assert abs(values[-1][name] - published) < abs(values[0][name] - published), name
