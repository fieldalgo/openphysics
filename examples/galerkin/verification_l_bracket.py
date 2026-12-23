# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lateral buckling of an L-shaped bracket.

An aluminium strip, 30 mm wide and 0.6 mm thick, is bent into an L with legs of 240 mm on its centre line (E = 71240 MPa, nu = 0.3). One
end is clamped; a force in the bracket's plane pulls at the middle of the other end, and the bracket buckles sideways. Published
bifurcation loads: 1.155 N (Argyris et al., 1979) and 1.137 N (Simo et al., 1990), as quoted by the Abaqus Benchmarks Guide 2016, 1.2.5.

    python examples/galerkin/verification_l_bracket.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import ShellMesh
from galerkin.plate_shell_buckling import solve_shell_buckling
from verification_common import run

TITLE = "Lateral buckling of an L-bracket"
REFERENCE = {"buckling load": (1.155, "N")}
LADDER = (2, 4, 8)                          # cells across a leg
CI_LADDER = LADDER[:2]
OUTER, WIDTH, THICK = 0.255, 0.030, 0.0006


def bracket(n):
    """Squares of side WIDTH/n, two triangles each; one leg along x from the clamped end x = 0, the other down to the tip y = 0."""
    size, count = WIDTH/n, int(round(OUTER/WIDTH*n*2))//2
    inner = count - n
    i, j = (v.ravel() for v in np.meshgrid(np.arange(count), np.arange(count), indexing='ij'))
    cells = np.column_stack([i, j])[(i >= inner) | (j >= inner)]
    corners = np.stack([cells + d for d in ((0, 0), (1, 0), (1, 1), (0, 1))], axis=1)
    # alternate the diagonals so that the mesh has no preferred direction
    flip = cells.sum(axis=1) % 2 == 1
    corners[flip] = np.roll(corners[flip], 1, axis=1)
    points, ids = np.unique(corners.reshape(-1, 2), axis=0, return_inverse=True)
    quads = ids.reshape(-1, 4)
    triangles = np.vstack([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    wall = np.flatnonzero(points[:, 0] == 0)
    wall = wall[np.argsort(points[wall, 1])]
    return ShellMesh(np.column_stack([points*size, np.zeros(len(points))]), triangles, {'wall': np.column_stack([wall[:-1], wall[1:]])})


def solve(n):
    mesh = bracket(n)
    tip = int(np.argmin(np.linalg.norm(mesh.nodes - (OUTER - WIDTH/2, 0.0, 0.0), axis=1)))
    result = solve_shell_buckling(mesh, youngs_modulus=71240e6, poisson_ratio=0.3, thickness=THICK, force={tip: (1.0, 0.0, 0.0)},
                                  held={'wall': 'clamped'}, mode_count=1)
    return {"buckling load": float(result.load_factor[0])}


if __name__ == '__main__':
    run(globals())
