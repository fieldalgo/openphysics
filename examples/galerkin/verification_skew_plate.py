# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bending of a skew plate under pressure (NAFEMS test LE6).

A rhombus with 1 m sides and angles of 30 and 150 degrees is 0.01 m thick and carries 0.7 kPa. Its edges are held in
deflection only. E = 210 GPa, nu = 0.3. Published target: largest principal stress 0.802 MPa on the lower surface at the
centre (NAFEMS, TNSB Rev. 3, 1990, test LE6, as quoted by the Abaqus Benchmarks Guide 2016, 4.2.6).

The text of that guide prints 7.0 kPa; its input files and the target itself belong to 0.7 kPa.

The moments grow without bound at the two 150 degree corners, and with the edges held in deflection only the answer depends on
the thickness there. `edge_graded` makes the meshes that show it; the ladder of the test uses equal cells.

    python examples/galerkin/verification_skew_plate.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from verification_common import run

TITLE = "NAFEMS LE6: skew plate under pressure"
REFERENCE = {"principal stress": (0.802, "MPa")}
LADDER = (16, 32, 64, 128)                  # elements along each side
CI_LADDER = LADDER[:2]
THICKNESS, ANGLE, PRESSURE = 0.01, np.radians(30.0), 0.7e3


def edge_graded(largest, growth, smallest=THICKNESS/20):
    """Mesh lines from 0 to 1: cells grow from ``smallest`` at both ends to ``largest``, which fills the middle."""
    cells = [smallest]
    while cells[-1]*growth < largest and sum(cells) < 0.4:
        cells.append(cells[-1]*growth)
    count = int(np.ceil((0.5 - sum(cells))/largest))
    half = np.append(0.0, np.cumsum(cells + [(0.5 - sum(cells))/count]*count))
    half[-1] = 0.5                          # the centre is a node
    return np.append(half, 1.0 - half[-2::-1])


def rhombus(lines):
    """Cells between the given mesh lines along both sides, each split along its short diagonal."""
    n = len(lines) - 1
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij'))
    nodes = np.column_stack([lines[i] + lines[j]*np.cos(ANGLE), lines[j]*np.sin(ANGLE)])
    a, b = (v.ravel() for v in np.meshgrid(np.arange(n), np.arange(n), indexing='ij'))
    node = lambda p, q: p*(n + 1) + q
    triangles = np.vstack([np.column_stack([node(a, b), node(a + 1, b), node(a, b + 1)]),
                           np.column_stack([node(a + 1, b), node(a + 1, b + 1), node(a, b + 1)])])
    k = np.arange(n)
    edges = {'bottom': np.column_stack([node(k, 0), node(k + 1, 0)]), 'top': np.column_stack([node(k, n), node(k + 1, n)]),
             'left': np.column_stack([node(0, k), node(0, k + 1)]), 'right': np.column_stack([node(n, k), node(n, k + 1)])}
    return Mesh(nodes, triangles, {name: np.unique(e) for name, e in edges.items()}, edges)


def solve(n, support='simply_supported_soft', thickness=THICKNESS, lines=None):
    """Another thickness carries the pressure that leaves the thin-plate stress as it is."""
    lines = np.arange(n + 1)/n if lines is None else lines
    n = len(lines) - 1
    mesh = rhombus(lines)
    result = solve_mindlin_plate(mesh, youngs_modulus=210e9, poisson_ratio=0.3, thickness=thickness,
                                 gauge_pressure=PRESSURE*(thickness/THICKNESS)**2,
                                 supports={side: support for side in ('bottom', 'top', 'left', 'right')})
    centre = (n//2)*(n + 1) + n//2
    xx, yy, xy = result.moment_per_width[(mesh.triangles == centre).any(axis=1)].mean(axis=0)
    stress = 6.0/thickness**2*np.array([[xx, xy], [xy, yy]])
    return {"principal stress": float(np.abs(np.linalg.eigvalsh(stress)).max()/1e6)}


if __name__ == '__main__':
    run(globals())
