# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""In-plane vibration of eight pin-ended arms that meet at a point (NAFEMS FV2).

Each arm is 5 m long with a 125 x 125 mm section; E = 200 GPa, nu = 0.3, density 8000 kg/m^3. Values published by NAFEMS (test
FV2, October 1990, as quoted by the Abaqus Benchmarks Guide 2016, 4.4.1): 11.336 Hz, seven modes at 17.709 Hz, 45.345 Hz and seven modes
at 57.390 Hz.

    python examples/galerkin/verification_double_cross.py [--quick | --smoke]
"""
import numpy as np

from galerkin.frame3d import Member, rectangle_section, solve_frame_modes_3d
from verification_common import run

TITLE = "NAFEMS FV2: vibration of a pin-ended double cross"
#: name: (published frequency in Hz, the modes of the group counted from 0)
GROUPS = {"mode 1": (11.336, slice(0, 1)), "modes 2-8": (17.709, slice(1, 8)), "mode 9": (45.345, slice(8, 9)),
          "modes 10-16": (57.390, slice(9, 16))}
REFERENCE = {f"{name}, {end}": (value, "Hz") for name, (value, _) in GROUPS.items() for end in ("lowest", "highest")}
LADDER = (2, 4, 8)                          # members in an arm
CI_LADDER = LADDER
ARM, SIDE, YOUNG, POISSON, DENSITY = 5.0, 0.125, 200e9, 0.3, 8000.0


def solve(n):
    nodes, members, held = [(0.0, 0.0, 0.0)], [], {}
    section = rectangle_section(width=SIDE, height=SIDE, poisson_ratio=POISSON)
    for angle in np.arange(8)*np.pi/4:
        last = 0
        for distance in ARM*np.arange(1, n + 1)/n:
            nodes.append((distance*np.cos(angle), distance*np.sin(angle), 0.0))
            members.append(Member(last, len(nodes) - 1, section=section, youngs_modulus=YOUNG,
                                  shear_modulus=YOUNG/(2*(1 + POISSON)), mass_density=DENSITY, orientation=(0.0, 0.0, 1.0)))
            last = len(nodes) - 1
        held[last] = ('ux', 'uy', 'uz', 'rx', 'ry')
    held = {i: held.get(i, ('uz', 'rx', 'ry')) for i in range(len(nodes))}             # in-plane motion only
    frequency = solve_frame_modes_3d(np.array(nodes), members, held=held, mode_count=16).frequency
    values = {}
    for name, (_, modes) in GROUPS.items():
        values[f"{name}, lowest"], values[f"{name}, highest"] = float(frequency[modes].min()), float(frequency[modes].max())
    return values


if __name__ == '__main__':
    run(globals())
