# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The circuit solvers say when the time step does not resolve the ringing of a capacitor with the windings.

Case S of circuit_eddy_cases.py (an air-core half solenoid) in series with R and 1 uF, and the rectifier G3 of the
rotating machine, whose bank rings at 0.69 ms.
"""
import re
import warnings

import numpy as np
import pytest

import circuit_eddy_cases as c
import circuit_machine_cases as q
from galerkin.circuit_eddy_current import Capacitor, CircuitStepWarning, FieldBranch, Resistor, VoltageSource

PERIOD = 2*np.pi/c.OMEGA0


def rlc(steps_per_period, damping=0.1, volts=1.0):
    """(result, largest current error over the largest current) over four periods."""
    time = np.arange(4*steps_per_period + 1)*PERIOD/steps_per_period
    result = c.solenoid(32, c.series_rlc(damping, volts), time)
    inductance = c.magnetostatic_inductance(32)
    exact, _ = c.rlc_exact(time, volts, c.resistance(damping), inductance, c.CAPACITANCE)
    fine, _ = c.rlc_exact(np.linspace(0, PERIOD, 1001), 1.0, c.resistance(damping), inductance, c.CAPACITANCE)
    return result, np.max(np.abs(result.current["w"] - exact))/np.max(fine)


def test_a_coarse_step_names_the_capacitor_the_period_and_the_step():
    text = r"capacitor 'c' rings .* at a period of 0\.00129 s, 12\.1 time steps, .* wrong by about (\d+) %"
    with pytest.warns(CircuitStepWarning, match=text) as caught:
        result, error = rlc(12)
    assert len(caught) == 1 and caught[0].filename == c.__file__
    assert "Steps of 2.6e-05 s or less leave about 2 %" in str(caught[0].message)       # 50 per period
    stated = float(re.search(text, str(caught[0].message)).group(1))/100
    assert stated == pytest.approx(error*1.0/_scale(result), abs=0.01)


def _scale(result):
    """The largest computed current over the exact one: the warning knows only the computed one."""
    inductance = c.magnetostatic_inductance(32)
    exact, _ = c.rlc_exact(np.linspace(0, PERIOD, 1001), 1.0, c.resistance(0.1), inductance, c.CAPACITANCE)
    return np.max(np.abs(result.current["w"]))/np.max(exact)


@pytest.mark.parametrize("volts, end, steps", [
    (lambda t: np.sin(np.pi*t/(200*PERIOD))**2, 200*PERIOD, 660),               # 3.3 steps per ringing period
    (lambda t: np.sin(np.pi*t/(50*PERIOD))**2, 50*PERIOD, 250)])
def test_a_ringing_that_nothing_excites_is_silent(volts, end, steps):
    def run(count):
        return c.solenoid(32, c.series_rlc(0.1, volts), np.linspace(0.0, end, count + 1)).current["w"]
    with warnings.catch_warnings():
        warnings.simplefilter("error", CircuitStepWarning)
        coarse = run(steps)
        fine = run(16*steps)[::16]
    assert np.max(np.abs(coarse - fine)) < 0.05*np.max(np.abs(fine))


def test_a_resolved_ringing_is_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", CircuitStepWarning)
        _result, error = rlc(50)
        rlc(12, damping=1.0)                                       # critically damped: no ringing, not judged
        rlc(12, volts=0.0)                                         # at rest: nothing is excited
    assert error < 0.03


def test_the_error_of_a_discharge_starts_from_the_charge_of_the_capacitor():
    """R-L-C from 1 V on the capacitor: silent with 804 steps per period, 34 % with 12."""
    def discharge(steps):
        return c.solenoid(32, c.series_rlc(0.1, 0.0, 1.0), np.arange(2*steps + 1)*PERIOD/steps)
    with warnings.catch_warnings():
        warnings.simplefilter("error", CircuitStepWarning)
        discharge(804)
    with pytest.warns(CircuitStepWarning, match="wrong by about 34 %"):
        discharge(12)


def test_a_parasitic_capacitor_is_silent():
    """0.1 uF across the winding rings at 2.5 kHz, 2 steps a period, and does not matter to a 50 Hz current."""
    time = np.linspace(0.0, 0.02, 101)
    elements = [VoltageSource("source", "a", "0", electric_potential=lambda t: np.sin(100*np.pi*t)),
                Resistor("r", "a", "b", resistance=1.0), FieldBranch("w", "b", "0")]
    with warnings.catch_warnings():
        warnings.simplefilter("error", CircuitStepWarning)
        bare = c.solenoid(32, elements, time)
        loaded = c.solenoid(32, elements + [Capacitor("stray", "b", "0", capacitance=1e-7)], time)
    assert np.max(np.abs(loaded.current["w"] - bare.current["w"])) < 5e-3*np.max(np.abs(bare.current["w"]))


def test_the_rectifier_of_a_turning_machine_warns_once_for_all_its_diode_states():
    time, angle = q.turning(96, 0.25)
    text = r"capacitor 'bank' rings .* a period of 0\.000687 s, 1\.6\d time steps, .* wrong by about 100 %"
    with pytest.warns(CircuitStepWarning, match=text) as caught:
        q.solve(q.sl3_meshes(96), q.common(q.SL3_MU, q.SL3_WINDINGS), q.circuit_elements(q.g3(), time), time, angle)
    assert len([x for x in caught if x.category is CircuitStepWarning]) == 1
