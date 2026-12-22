# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of a thick, simply supported plate, solved as a solid (NAFEMS test 21).

The plate is 10 x 10 x 1 m; E = 200 GPa, nu = 0.3, density 8000 kg/m^3. Published frequencies: 45.897, 109.41 (twice) and
167.89 Hz (NAFEMS R0016, "Selected Benchmarks for Forced Vibration", 1993, test 21, as quoted by the Abaqus Benchmarks
Guide 2016, 4.5.9). They are values of thick-plate theory, so a solid need not reproduce them exactly.

The text of that guide prints a thickness of 0.05 m; its input files use 1.0 m, and only 1 m fits the frequencies.

Bending is antisymmetric about the mid-surface, and each mode is symmetric or antisymmetric about the two planes through the
centre. One quarter of the upper half with those conditions gives each mode as the lowest one of a small model.

    python examples/galerkin/verification_thick_plate_modes.py [--quick | --smoke]
"""
from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d
from verification_common import held_on, run

TITLE = "NAFEMS test 21: frequencies of a thick simply supported plate"
REFERENCE = {"mode (1, 1)": (45.897, "Hz"), "mode (2, 1)": (109.41, "Hz"), "mode (2, 2)": (167.89, "Hz")}
LADDER = (2, 4, 8)                          # elements through the full thickness; cubes
CI_LADDER = LADDER[:2]
SIDE, THICKNESS = 10.0, 1.0


def solve(n):
    mesh = box_mesh(SIDE/2, SIDE/2, THICKNESS/2, 5*n, 5*n, n//2)
    # supported faces x = 0 and y = 0 hold the deflection and the displacement along the edge; z = 0 is the mid-surface
    support = [(0, 0.0, (1, 2)), (1, 0.0, (0, 2)), (2, 0.0, (0, 1))]
    even = lambda axis: (axis, SIDE/2, (axis,))
    odd = lambda axis: (axis, SIDE/2, tuple({0, 1, 2} - {axis}))
    values = {}
    for name, planes in (("mode (1, 1)", [even(0), even(1)]), ("mode (2, 1)", [odd(0), even(1)]),
                         ("mode (2, 2)", [odd(0), odd(1)])):
        modes = solve_structural_modes_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=8000.0,
                                          prescribed_displacement=held_on(mesh, support + planes), mode_count=1)
        values[name] = float(modes.frequency[0])
    return values


if __name__ == '__main__':
    run(globals())
