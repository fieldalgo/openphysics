# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acoustic modes of a rigid cavity with a half-height wall (the cavity of Petyt, Koopman and Pinnington).

The cavity is 236 mm long and 113 mm high. A rigid wall 10 mm thick stands at mid-length and reaches half the height. The
gas has density 1 kg/m^3 and bulk modulus 0.1183 MPa. Published frequencies of the first six modes: measured 570, 1470, 1534,
1555, 1840, 2120 Hz, calculated 577, 1450, 1550, 1610, 1860, 2160 Hz (Petyt et al., 1977, as quoted by the Abaqus Benchmarks
Guide 2016, 2.4.1). The table compares with the measured values.

The modes are two-dimensional; one layer of elements in the third direction carries them.

    python examples/galerkin/verification_baffled_cavity.py [--quick | --smoke]
"""
import numpy as np

from galerkin.acoustics3d import solve_acoustic_modes_3d
from verification_common import carved_box, run

TITLE = "Rigid cavity with a half-height wall: acoustic modes"
MEASURED = (570.0, 1470.0, 1534.0, 1555.0, 1840.0, 2120.0)
CALCULATED = (577.0, 1450.0, 1550.0, 1610.0, 1860.0, 2160.0)
REFERENCE = {f"mode {i + 1}": (f, "Hz") for i, f in enumerate(MEASURED)}
LADDER = (10e-3, 5e-3, 2.5e-3)              # nominal element size, m
CI_LADDER = LADDER
SIDE, WALL, HEIGHT = 0.113, 0.010, 0.113
DENSITY, BULK_MODULUS = 1.0, 0.1183e6


def solve(size):
    side = np.linspace(0.0, SIDE, int(np.ceil(SIDE/size)) + 1)
    wall = np.linspace(SIDE, SIDE + WALL, int(np.ceil(WALL/size)) + 1)
    x = np.concatenate([side, wall[1:], SIDE + WALL + side[1:]])
    y = np.linspace(0.0, HEIGHT, 2*int(np.ceil(HEIGHT/2/size)) + 1)
    mesh = carved_box(x, y, (0.0, size),
                      lambda c: ~((c[:, 0] > SIDE) & (c[:, 0] < SIDE + WALL) & (c[:, 1] < HEIGHT/2)))
    modes = solve_acoustic_modes_3d(mesh, mass_density=DENSITY, speed_of_sound=np.sqrt(BULK_MODULUS/DENSITY),
                                    mode_count=7)
    return {f"mode {i}": float(f) for i, f in enumerate(modes.frequency) if i > 0}        # mode 0 is the constant


if __name__ == '__main__':
    run(globals())
