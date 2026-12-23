# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A three-phase induction motor fed by voltage through a circuit (TEAM workshop problem 30).

The motor of verification_induction_motor.py, but the terminal voltage is given and the current is an answer. Every phase is one turn, a winding of the
field model in a circuit with an ideal source. Published for a current of 2045.175 A rms at 60 Hz, per metre of length (K. Davey,
"Induction Motor Analyses", TEAM problem 30, Table I): 0.637157 V per turn at standstill and 0.845368 V at 200 rad/s, with
the torques and rotor losses of that example. The document does not call the voltage rms; the layered closed form shows that it is.

The voltage is the derivative of a flux that grows smoothly from zero over three periods: an ideal source would keep any constant flux for ever.

    python examples/galerkin/verification_motor_circuit.py [--quick | --smoke]
"""
import numpy as np

from galerkin.circuit_eddy_current import Circuit, FieldBranch, VoltageSource
from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
from verification_common import run
from verification_induction_motor import CONDUCTIVITY, LAG, OMEGA, PUBLISHED, SIDES, meshes

TITLE = "TEAM problem 30 fed by voltage through a circuit"
VOLTAGE, RATED = {0: 0.637157, 200: 0.845368}, 2045.175     # V rms per turn and metre, A rms
REFERENCE = {f"{name}, {speed} rad/s": (value, unit) for speed in VOLTAGE for name, value, unit in
             (("current", RATED, "A"), ("torque", PUBLISHED[speed][0], "N m"), ("rotor loss", PUBLISHED[speed][1], "W"))}
LADDER = (96, 192)                          # nodes on the circle between rotor and stator
CI_LADDER = LADDER[:1]
RISE = 3*2*np.pi/OMEGA                      # s


def source(voltage, lag):
    """d/dt of (envelope) sqrt(2) V/omega sin(omega t - lag), the envelope 3 s^2 - 2 s^3 with s = t/RISE."""
    peak = np.sqrt(2.0)*voltage

    def at(t):
        s = min(t/RISE, 1.0)
        return peak*((3*s*s - 2*s**3)*np.cos(OMEGA*t - lag) + 6*(s - s*s)/RISE/OMEGA*np.sin(OMEGA*t - lag))
    return at


def rms(time, series):
    """Rms value of the 60 Hz part, by least squares with a constant."""
    fit = np.column_stack([np.cos(OMEGA*time), np.sin(OMEGA*time), np.ones(len(time))])
    return float(np.hypot(*np.linalg.lstsq(fit, series, rcond=None)[0][:2])/np.sqrt(2.0))


def solve(n, speeds=(0, 200), periods=8):
    rotor, stator = meshes(n)
    step = 2*np.pi/n/200.0                  # one pitch per step at 200 rad/s, the same step at standstill
    period = 2*np.pi/OMEGA/step             # in steps
    time = step*np.arange(int(np.ceil(periods*period)) + 1)
    one, two = int(round(period)), int(round(2*period))
    values = {}
    for speed in speeds:
        circuit = Circuit([element for phase, lag in LAG.items() for element in
                           (VoltageSource(f"source {phase}", phase, '0', electric_potential=source(VOLTAGE[speed], lag)),
                            FieldBranch(phase, phase, '0'))])
        result = solve_circuit_rotating_machine(
            rotor, stator, time=time, rotor_angle=speed*time, length=1.0, integration_annulus_radii=(0.030, 0.032),
            relative_permeability={name: 30.0 if 'steel' in name else 1.0 for name in rotor.region_names + stator.region_names},
            windings={phase: {side: sign for side, (_, p, sign) in SIDES.items() if p == phase} for phase in LAG},
            circuit=circuit, electrical_conductivity=CONDUCTIVITY, prescribed_magnetic_vector_potential={'outer': 0.0})
        for tail, part in (("", slice(-one, None)), (", one period earlier", slice(-two, -one))):
            values[f"current, {speed} rad/s{tail}"] = float(np.mean([rms(time[part], result.current[phase][part]) for phase in LAG]))
            values[f"torque, {speed} rad/s{tail}"] = float(np.mean(result.torque[part]))
            values[f"rotor loss, {speed} rad/s{tail}"] = float(np.mean(result.joule_power[part]))
    return values


if __name__ == '__main__':
    run(globals())
