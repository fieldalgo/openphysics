# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Verification collection, electromagnetics.

The problems, their published values and the criteria with every verdict are in
docs/packages/galerkin/verification_collection.md. The code is the example itself. These tests run its short
ladder (--quick) with the coarser bounds registered for the test suite.
"""
import numpy as np
import pytest

import verification_fichera_cavity as fichera_cavity
import verification_induction_motor as induction_motor
import verification_l_cavity_maxwell as l_cavity_maxwell
import verification_motor_circuit as motor_circuit
import verification_sphere_applied_field as sphere_applied_field
import verification_sphere_shell_eddy as sphere_shell_eddy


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


def test_sphere_shell_eddy_short_ladder():
    """The variant of TEAM problem 6 against the example's closed form: 5 % on the short ladder."""
    values = [sphere_shell_eddy.solve(n) for n in sphere_shell_eddy.CI_LADDER]
    print("sphere shell:", values)
    for name in ("loss", "current", "field at the centre"):
        reference = sphere_shell_eddy.REFERENCE[name][0]
        assert abs(values[-1][name] - reference) <= 0.05*reference
        assert abs(values[-1][name] - reference) < abs(values[0][name] - reference)


def test_sphere_shell_closed_form_limits():
    """With almost no hole the closed form is the solid sphere of refsol; with little conductivity the loss is that of the
    undisturbed field."""
    sphere_response = pytest.importorskip("refsol.eddy_current_3d").sphere_response
    for conductivity in (1e6, 1e7, 5e7):
        solid = sphere_response(radius=0.055, electrical_conductivity=conductivity, frequency=50.0, magnetic_flux_density=1.0)
        loss = sphere_shell_eddy.exact(wall=False, inner=5e-4, sigma=conductivity)[0]
        assert np.isclose(loss, solid.absorbed_power, rtol=1e-8)
    weak = sphere_shell_eddy.exact(wall=False, sigma=1e4)[0]
    undisturbed = 0.5*1e4*(sphere_shell_eddy.OMEGA/2)**2*8*np.pi/3*(0.055**5 - 0.050**5)/5
    assert np.isclose(weak, undisturbed, rtol=1e-6)


def test_induction_motor_coarse():
    """TEAM problem 30 at standstill on 96 circle nodes: the torque within 10 % of the published one, after start-up."""
    values = induction_motor.solve(induction_motor.CI_LADDER[-1], speeds=(0,))
    print("induction motor:", values)
    torque = values["torque, 0 rad/s"]
    assert abs(torque - 3.825857) <= 0.10*3.825857
    assert abs(torque - values["torque, 0 rad/s, one period earlier"]) <= 0.002*torque


def test_sphere_applied_field_short_ladder():
    """TEAM problem 6 as posed: 4 % of the open-space closed form with four cells through the shell."""
    values = [sphere_applied_field.solve(n) for n in sphere_applied_field.CI_LADDER]
    print("sphere in an applied field:", values)
    for name in ("loss", "current", "field at the centre"):
        reference = sphere_applied_field.REFERENCE[name][0]
        assert abs(values[-1][name]/reference - 1) <= 0.04, name
        assert abs(values[-1][name] - reference) < 0.5*abs(values[0][name] - reference), name


def test_motor_fed_by_voltage_short_ladder():
    """TEAM problem 30, Table I, with the voltage given: current 1 %, torque and rotor loss 2 % on the coarse mesh."""
    values = motor_circuit.solve(motor_circuit.CI_LADDER[-1])
    print("motor fed by voltage:", values)
    for name, (published, _) in motor_circuit.REFERENCE.items():
        assert abs(values[name]/published - 1) <= (0.01 if name.startswith("current") else 0.02), name
        assert abs(values[name + ", one period earlier"]/values[name] - 1) <= 0.005, name
