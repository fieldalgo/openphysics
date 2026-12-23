# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Random vibration of a deep beam, solved as a solid (NAFEMS test 5R).

The beam of NAFEMS test 5, 10 m long with a 2 x 2 m section and simply supported (E = 200 GPa, nu = 0.3, 8000 kg/m^3, 2 % damping), carries a
uniform force of 1 MN/m whose spectral density is 1 per Hz. Published peak densities (NAFEMS R0016, 1993, as quoted by the Abaqus Benchmarks Guide
2016, 4.5.4): 180.90 mm^2/Hz at mid-span and 58516 (N/mm^2)^2/Hz at the extreme fibre, at 42.65 Hz.

``solve_random_vibration_3d`` shakes the supports. A base acceleration of 31.25 m/s^2 makes the same inertia force of 1 MN/m, and the displacement
relative to the supports is then the one asked for. The eighth of the beam is that of verification_deep_beam_vibration.py.

    python examples/galerkin/verification_random_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.random_vibration3d import solve_random_vibration_3d
from verification_common import run
from verification_deep_beam_vibration import HALF, SPAN, STEEL, model

TITLE = "NAFEMS test 5R: random vibration of a deep beam"
REFERENCE = {"peak displacement density": (180.90, "mm^2/Hz"), "peak stress density": (58516.0, "(N/mm^2)^2/Hz"),
             "frequency of the peak": (42.65, "Hz")}
LADDER = (2, 4, 8)                          # elements per metre
CI_LADDER = LADDER[:2]
ACCELERATION = 1e6/(STEEL["mass_density"]*(2*HALF)**2)      # m/s^2


def solve(n):
    mesh, held, middle, _ = model(n)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    last = np.flatnonzero(centre[:, 0] > SPAN/2 - 1.0/n)
    result = solve_random_vibration_3d(
        mesh, prescribed_displacement=held, excitation_direction=(0.0, 1.0, 0.0), frequency=(20.0, 100.0),
        base_acceleration_spectral_density=(ACCELERATION**2, ACCELERATION**2), mode_count=4, modal_damping_ratio=0.02,
        points_per_half_power_bandwidth=40, response_nodes=[middle], response_elements=last, **STEEL)
    displacement = result.displacement_spectral_density[:, 0, 1]
    peak = int(np.argmax(displacement))
    # one mode carries the peak: the roots of the densities follow a line through the elements of the last column
    amplitude = np.sqrt(result.stress_spectral_density[peak].reshape(len(last), -1)[:, 0])
    fibre = np.linalg.lstsq(np.column_stack([np.ones(len(last)), centre[last, 1]]), amplitude, rcond=None)[0] @ (1.0, HALF)
    return {"peak displacement density": float(displacement[peak]*1e6), "peak stress density": float(fibre**2/1e12),
            "frequency of the peak": float(result.frequency[peak])}


if __name__ == '__main__':
    run(globals())
