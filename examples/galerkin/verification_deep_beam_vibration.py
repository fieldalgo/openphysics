# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Free, harmonic and step-loaded vibration of a deep beam, solved as a solid (NAFEMS tests 5, 5H and 5T).

The beam is 10 m long with a 2 x 2 m section, simply supported; E = 200 GPa, nu = 0.3, density 8000 kg/m^3. A load of 1 MN/m
acts across it. Published values (NAFEMS R0016, 1993, as quoted by the Abaqus Benchmarks Guide 2016, 4.5.1 to 4.5.3):

- first bending frequency 42.650 Hz;
- harmonic load, 2 % damping: peak displacement 13.45 mm and bending stress 241.9 MPa;
- load applied suddenly: peak 1.043 mm after 0.0117 s, static 0.538 mm, peak bending stress 18.76 MPa.

Bending is antisymmetric about the neutral plane and symmetric about mid-width and mid-span, so an eighth of the beam is
solved. The load is spread over the volume. The damping is C = 5.36 M + 7.46e-5 K, as in the quoted tests.

    python examples/galerkin/verification_deep_beam_vibration.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.structural_transient3d import solve_structural_transient_3d
from verification_common import held_on, run

TITLE = "NAFEMS tests 5, 5H and 5T: vibration of a deep beam"
REFERENCE = {"frequency": (42.650, "Hz"), "harmonic peak": (13.45, "mm"), "harmonic stress": (241.9, "MPa"),
             "step peak": (1.043, "mm"), "time of the step peak": (0.0117, "s"), "static": (0.538, "mm"),
             "step stress": (18.76, "MPa")}
LADDER = (2, 4, 8)                          # elements per metre
CI_LADDER = LADDER[:2]
SPAN, HALF = 10.0, 1.0
STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=8000.0)
DAMPING = dict(mass_proportional_damping_coefficient=5.36, stiffness_proportional_damping_coefficient=7.46e-5)
LOAD = (0.0, 1e6/4.0, 0.0)                  # N/m^3: 1 MN/m over the 4 m^2 section


def model(n):
    """x along the beam from a support to mid-span, y from the neutral plane to the extreme fibre, z from mid-width."""
    mesh = box_mesh(SPAN/2, HALF, HALF, n*5, n, n)
    held = held_on(mesh, [(0, 0.0, (1, 2)), (0, SPAN/2, (0,)), (1, 0.0, (0, 2)), (2, 0.0, (2,))])
    middle = int(np.argmin(np.linalg.norm(mesh.nodes - (SPAN/2, 0.0, 0.0), axis=1)))
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    last = np.flatnonzero(centre[:, 0] > SPAN/2 - 1.0/n)
    fibre = np.linalg.pinv(np.column_stack([np.ones(len(last)), centre[last, 1]]))

    def bending_stress(stress):
        """sigma_xx at the extreme fibre: a line through the element stresses of the last column."""
        c0, c1 = fibre @ stress[last, 0, 0]
        return c0 + c1*HALF
    return mesh, held, middle, bending_stress


def frequency_of(mesh, held):
    return float(solve_structural_modes_3d(mesh, prescribed_displacement=held, mode_count=1, **STEEL).frequency[0])


def solve(n, only_frequency=False):
    mesh, held, middle, bending_stress = model(n)
    first = frequency_of(mesh, held)
    values = {"frequency": first}
    if only_frequency:
        return values
    sweep = np.concatenate([[0.0], first*np.linspace(0.985, 1.01, 11)])
    harmonic = solve_structural_harmonic_3d(mesh, prescribed_displacement=held, frequency=sweep, body_force_density=LOAD,
                                            **STEEL, **DAMPING)
    deflection = np.abs(harmonic.displacement[:, middle, 1])
    stress = np.array([abs(bending_stress(s)) for s in harmonic.stress])
    values["static"] = float(deflection[0]*1e3)
    for name, response, unit in (("harmonic peak", deflection, 1e3), ("harmonic stress", stress, 1e-6)):
        top = np.clip(1 + np.argmax(response[1:]), 2, len(sweep) - 2)
        a, b, _ = np.polyfit(sweep[top - 1:top + 2] - sweep[top], response[top - 1:top + 2], 2)
        values[name] = float((response[top] - b*b/(4*a))*unit)
    time = np.linspace(0.0, 0.015, 151)
    step = solve_structural_transient_3d(mesh, prescribed_displacement=held, time=time, body_force_density=LOAD,
                                         **STEEL, **DAMPING)
    history = step.displacement[:, middle, 1]
    values["step peak"], values["time of the step peak"] = float(history.max()*1e3), float(time[np.argmax(history)])
    values["step stress"] = float(max(abs(bending_stress(s)) for s in step.stress)/1e6)
    return values


if __name__ == '__main__':
    run(globals())
