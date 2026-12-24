# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Free vibration of two thin plates and a thick one (NAFEMS FV15, FV16 and FV22).

All plates have sides of 10 m, E = 200 GPa, nu = 0.3 and a density of 8000 kg/m^3: a clamped rhombus of 45 degrees, 0.05 m thick (FV15) and 1 m thick
(FV22), and a square clamped on one side, 0.05 m thick (FV16). Published by NAFEMS (October 1990), as quoted by the Abaqus Benchmarks
Guide 2016, 4.4.4 to 4.4.6.

    python examples/galerkin/verification_plate_modes.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh, ShellMesh, rectangle_mesh
from galerkin.plate_shell_modes import solve_plate_modes, solve_shell_modes
from verification_common import run

TITLE = "NAFEMS FV15, FV16 and FV22: vibration of plates"
#: test: (angle in degrees, thickness in m, published Hz)
TESTS = {"FV15": (45.0, 0.05, (7.938, 12.835, 17.941, 19.133, 24.009, 27.922)), "FV16": (90.0, 0.05, (0.421, 1.029, 2.582, 3.306, 3.753, 6.555)),
         "FV22": (45.0, 1.0, (133.95, 201.41, 265.81, 282.74, 334.45))}
REFERENCE = {f"{test}, mode {k}": (value, "Hz") for test, (_, _, row) in TESTS.items() for k, value in enumerate(row, 1)}
LADDER = (8, 16, 32)                        # cells on a side
CI_LADDER = LADDER[:2]
SIDE = 10.0


def solve(n, short_diagonal=True):
    """``short_diagonal=False`` is the mesh of our first model: it cuts the rhombus into triangles along its long diagonal."""
    values = {}
    for test, (angle, thickness, row) in TESTS.items():
        square = rectangle_mesh(SIDE, SIDE, n, n)
        x, y = square.nodes.T
        triangles = square.triangles
        if short_diagonal:                  # the mirror image of the square mesh, which a shear turns into short triangles
            x, triangles = SIDE - x, triangles[:, [0, 2, 1]]
        nodes = np.column_stack([x + y*np.cos(np.radians(angle)), y*np.sin(np.radians(angle))])
        mesh = Mesh(nodes, triangles, square.boundary, {tag: np.asarray(edges)[:, ::-1] if short_diagonal else edges
                                                        for tag, edges in square.boundary_edges.items()})
        left = next(tag for tag, edges in mesh.boundary_edges.items() if np.all(np.abs(x[np.asarray(edges)]) < 1e-9))
        clamped = [left] if test == "FV16" else list(mesh.boundary_edges)
        steel = dict(youngs_modulus=200e9, poisson_ratio=0.3, thickness=thickness, mass_density=8000.0, mode_count=len(row))
        found = solve_plate_modes(mesh, supports={tag: 'clamped' for tag in clamped}, **steel).frequency
        values |= {f"{test}, mode {k}": float(f) for k, f in enumerate(found, 1)}
        if test == "FV16":
            shell = ShellMesh(np.column_stack([nodes, np.zeros(len(nodes))]), mesh.triangles, mesh.boundary_edges)
            found = solve_shell_modes(shell, held={left: 'clamped'}, **steel).frequency
            values |= {f"{test} as a shell, mode {k}": float(f) for k, f in enumerate(found, 1)}
    return values


if __name__ == '__main__':
    run(globals())
