# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Torque and losses of a three-phase induction motor (TEAM workshop problem 30).

A steel rotor core (radius 20 mm) in an aluminium sleeve (30 mm) turns in a stator with six 45 degree coil sides between 32 and
52 mm and a steel ring up to 57 mm. The coils carry 310 A/cm^2 at 60 Hz. Published values per metre of length
(K. Davey, "Induction Motor Analyses", TEAM problem 30, Table I): at standstill a torque of 3.825857 N m, a rotor loss of 1455.644 W and
17.40541 W of it in the steel; at 200 rad/s 6.505013 N m, 1179.541 W and 16.98615 W.

The document does not say whether 310 A/cm^2 is a peak or an rms value. We read it as rms, because the closed form of the
layered motor then gives the published table; as a peak value it gives half of it.

The solver steps in time from rest, so the script waits for the start-up to die out and averages over the last period.

    python examples/galerkin/verification_induction_motor.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh
from galerkin.rotating_machine import solve_rotating_machine
from verification_common import run

TITLE = "TEAM problem 30: three-phase induction motor"
PUBLISHED = {0: (3.825857, 1455.644, 17.40541), 200: (6.505013, 1179.541, 16.98615)}
REFERENCE = {f"{name}, {speed} rad/s": (value, unit) for speed, row in PUBLISHED.items()
             for name, unit, value in zip(("torque", "rotor loss", "steel loss"), ("N m", "W", "W"), row)}
LADDER = (96, 192, 384)                     # nodes on the circle between rotor and stator
CI_LADDER = LADDER[:1]
OMEGA, CURRENT = 2*np.pi*60.0, 2045.175*np.sqrt(2.0)       # A, peak, of one coil side
CONDUCTIVITY = {'rotor steel': 1.6e6, 'aluminium': 3.72e7}
#: coil side: (its middle in degrees, phase, direction); the field turns counter-clockwise
SIDES = {'a': (0, 'A', 1), 'c-': (60, 'C', -1), 'b': (120, 'B', 1), 'a-': (180, 'A', -1), 'c': (240, 'C', 1), 'b-': (300, 'B', -1)}
#: rings of air outside the motor: (outer radius in m, cells across it over n/96); A = 0 on the last one. FIRST_AIR is our first model,
#: whose wall takes 2 % off the torque.
AIR = ((0.08, 3), (0.12, 3), (0.2, 3), (0.35, 3), (0.6, 3))
FIRST_AIR = ((0.12, 6),)
LAG = {'A': 0.0, 'B': 2*np.pi/3, 'C': 4*np.pi/3}


def meshes(n, air=AIR):
    k = n//96
    rotor = disk_mesh([0.020, 0.030, 0.031], [8*k, 4*k, k], n, ['rotor steel', 'aluminium', 'rotor air'], diagonals='alternating')
    stator = layered_annulus_mesh(0.031, [0.032, 0.052, 0.057] + [r for r, _ in air], [k, 8*k, 2*k] + [c*k for _, c in air], n,
                                  ['stator air', 'coils', 'stator steel'] + [f'air {i}' for i in range(len(air))],
                                  diagonals='alternating')
    centre = stator.nodes[stator.triangles].mean(axis=1)
    angle = np.degrees(np.arctan2(centre[:, 1], centre[:, 0])) % 360
    names, regions = list(stator.region_names), stator.regions.copy()
    for side, (middle, _, _) in SIDES.items():
        names.append(side)
        regions[(stator.regions == names.index('coils')) & (np.abs((angle - middle + 180) % 360 - 180) < 22.5)] = len(names) - 1
    names[names.index('coils')] = 'between coils'
    return rotor, Mesh(stator.nodes, stator.triangles, stator.boundary, stator.boundary_edges, regions=regions, region_names=names)


def steel_loss(rotor, potential, step):
    """W per metre at the time levels from the third on, from sigma (dA/dt)^2 with the solver's second-order difference."""
    rate = (1.5*potential[2:] - 2.0*potential[1:-1] + 0.5*potential[:-2])/step
    inside = rotor.regions == rotor.region_names.index('rotor steel')
    corner = rate[:, rotor.triangles[inside]]
    mean_square = ((corner**2).sum(axis=2) + corner.sum(axis=2)**2)/12.0
    return CONDUCTIVITY['rotor steel']*mean_square @ rotor.areas()[inside]


def solve(n, speeds=(0, 200), periods=6, air=AIR):
    rotor, stator = meshes(n, air)
    step = 2*np.pi/n/200.0                  # one pitch per step at 200 rad/s, the same step at standstill
    period = 2*np.pi/OMEGA/step             # in steps
    time = step*np.arange(int(np.ceil(periods*period)) + 1)
    values = {}
    for speed in speeds:
        result = solve_rotating_machine(
            rotor, stator, time=time, rotor_angle=speed*time, length=1.0, integration_annulus_radii=(0.030, 0.032),
            relative_permeability={name: 30.0 if 'steel' in name else 1.0 for name in rotor.region_names + stator.region_names},
            windings={phase: {side: sign for side, (_, p, sign) in SIDES.items() if p == phase} for phase in LAG},
            current={phase: (lambda t, lag=lag: CURRENT*np.cos(OMEGA*t - lag)) for phase, lag in LAG.items()},
            electrical_conductivity=CONDUCTIVITY, prescribed_magnetic_vector_potential={'outer': 0.0})
        window = int(round(period)) + 2
        steel = steel_loss(rotor, result.rotor_magnetic_vector_potential[-window:], step)
        one, two = int(round(period)), int(round(2*period))
        for name, series in (("torque", result.torque), ("rotor loss", result.joule_power)):
            values[f"{name}, {speed} rad/s"] = float(np.mean(series[-one:]))
            values[f"{name}, {speed} rad/s, one period earlier"] = float(np.mean(series[-two:-one]))
        values[f"steel loss, {speed} rad/s"] = float(np.mean(steel))
    return values


if __name__ == '__main__':
    run(globals())
