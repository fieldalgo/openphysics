# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bending of a beam twisted by 90 degrees, as a shell (MacNeal and Harder).

The beam is 12 in long and 1.1 in wide and twists by 90 degrees from the clamped root to the tip. E = 29e6 psi, nu = 0.22.
A load of 1 lb acts at the centre of the tip, either along the tip's width (in plane) or across it (out of plane). Published
tip displacements along the load: 5.424e-3 and 1.754e-3 in for a thickness of 0.32 in, 1.390 and 0.3431 in for 0.05 in
(R. H. MacNeal and R. L. Harder, 1985, and J. C. Simo et al., 1989, as quoted by the Abaqus Benchmarks Guide 2016, 2.3.7).

    python examples/galerkin/verification_twisted_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_shell
from verification_common import run

TITLE = "MacNeal-Harder twisted beam"
INCH, POUND = 0.0254, 4.4482216152605
REFERENCE = {"in plane, h = 0.32 in": (5.424e-3, "in"), "out of plane, h = 0.32 in": (1.754e-3, "in"),
             "in plane, h = 0.05 in": (1.390, "in"), "out of plane, h = 0.05 in": (0.3431, "in")}
LADDER = (2, 4, 8, 16)                      # elements across the width; six times as many along the beam
CI_LADDER = LADDER[:2]
LENGTH, WIDTH = 12*INCH, 1.1*INCH


def twisted(parameters):
    along, across = parameters.T
    angle = np.pi/2*along/LENGTH
    return np.column_stack([along, across*np.cos(angle), across*np.sin(angle)])


def solve(n, thicknesses=(0.32, 0.05)):
    mesh = parametric_shell_mesh(twisted, u_range=(0.0, LENGTH), v_range=(-WIDTH/2, WIDTH/2), nx=6*n, ny=n)
    tip = int(np.argmin(np.linalg.norm(mesh.nodes - (LENGTH, 0.0, 0.0), axis=1)))
    values = {}
    for h in thicknesses:
        for name, axis in (("in plane", 2), ("out of plane", 1)):          # the tip's width points along z
            force = np.zeros(3)
            force[axis] = POUND
            result = solve_shell(mesh, youngs_modulus=29e6*POUND/INCH**2, poisson_ratio=0.22, thickness=h*INCH,
                                 force={tip: tuple(force)}, held={'left': 'clamped'})
            values[f"{name}, h = {h:.2f} in"] = float(result.displacement[tip, axis]/INCH)
    return values


if __name__ == '__main__':
    run(globals())
