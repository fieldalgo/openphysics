# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Resonance and antiresonance of a piezoelectric cube (Boucher, Lagier and Maerfeld's PZT-4 cube).

A 20 mm cube of PZT-4, poled along z, has electrodes over its two z faces. With the electrodes shorted it vibrates at its
resonance frequencies, with one of them left open at its antiresonance frequencies. Published values of the first two
breathing modes (as quoted by the Abaqus Benchmarks Guide 2016, 1.8.1):

- measured by Boucher et al. (1981): 66.6 and 88.0 kHz shorted, 81.6 and 93.4 kHz open;
- computed there with 128 twenty-node bricks: 65.1, 88.2, 80.1 and 93.7 kHz.

A quarter is solved. A mode counts as breathing when it stays the same under the exchange of x and y and when u_z is odd
about the mid-plane.

    python examples/galerkin/verification_piezoelectric_cube.py [--quick | --smoke]
"""
import numpy as np
from scipy.constants import epsilon_0

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_modes_3d
from verification_common import run

TITLE = "PZT-4 cube: resonance and antiresonance"
MEASURED = {"shorted, mode 1": 66.6, "shorted, mode 2": 88.0, "open, mode 1": 81.6, "open, mode 2": 93.4}
COMPUTED = {"shorted, mode 1": 65.1, "shorted, mode 2": 88.2, "open, mode 1": 80.1, "open, mode 2": 93.7}
REFERENCE = {name: (value, "kHz") for name, value in MEASURED.items()}
LADDER = (2, 4, 6)                          # elements per half edge, quadratic
CI_LADDER = LADDER[:1]
HALF = 0.01
# constants in the order xx, yy, zz, yz, xz, xy
ELASTICITY = np.zeros((6, 6))
ELASTICITY[:3, :3] = [[132e9, 71e9, 73e9], [71e9, 132e9, 73e9], [73e9, 73e9, 115e9]]
ELASTICITY[3, 3] = ELASTICITY[4, 4] = 26e9
ELASTICITY[5, 5] = 30e9
COUPLING = np.zeros((3, 6))
COUPLING[2, :3] = -4.1, -4.1, 14.1
COUPLING[0, 4] = COUPLING[1, 3] = 10.5
PERMITTIVITY = np.diag([7.12e-9, 7.12e-9, 5.84e-9])/epsilon_0


def likeness(points, mode, image, sign):
    """Overlap of a mode with its image under a map of the cube, 1 for a symmetric and -1 for an antisymmetric mode."""
    key = lambda p: np.lexsort(np.round(p/HALF*1e6).astype(np.int64).T)
    ours, theirs = key(points), key(image(points))
    return float(np.sum(mode[ours]*sign(mode[theirs]))/np.sum(mode*mode))


def solve(n):
    box = box_mesh(HALF, HALF, 2*HALF, n, n, 2*n)
    mesh = Mesh3D(box.nodes - (0.0, 0.0, HALF), box.tets, tagged_faces=box.tagged_faces)
    rollers = {'x0': (0.0, None, None), 'y0': (None, 0.0, None)}       # the two symmetry planes
    values = {}
    for circuit, volts in (("shorted", 0.0), ("open", None)):
        modes = solve_piezoelectric_modes_3d(
            mesh, elasticity_tensor=ELASTICITY, piezoelectric_stress_coefficient=COUPLING,
            relative_permittivity=PERMITTIVITY, mass_density=7500.0, prescribed_displacement=rollers, mode_count=14,
            element_order=2, electrodes={'bottom': ('z0', 0.0), 'top': ('z1', volts)})
        breathing = []
        for frequency, mode in zip(modes.frequency, modes.mass_normalized_displacement):
            exchange = likeness(modes.dof_coordinates, mode, lambda p: p[:, [1, 0, 2]], lambda u: u[:, [1, 0, 2]])
            mirror = likeness(modes.dof_coordinates, mode, lambda p: p*(1, 1, -1), lambda u: u*(1, 1, -1))
            if frequency > 1e3 and exchange > 0.5 and mirror > 0.5:
                breathing.append(frequency/1e3)
        for i, frequency in enumerate(breathing[:2]):
            values[f"{circuit}, mode {i + 1}"] = float(frequency)
    return values


if __name__ == '__main__':
    run(globals())
