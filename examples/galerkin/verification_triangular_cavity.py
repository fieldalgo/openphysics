# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lid-driven flow in a triangular cavity (Erturk and Gokcol).

The cavity is the equilateral triangle with corners (-sqrt 3, 1), (sqrt 3, 1) and (0, -2). Its top side moves with speed 1;
Re = 1/nu is 100 or 500. Published values: the stream function at the centre of the main eddy and its place, on a
512 x 512 grid (E. Erturk and O. Gokcol, Eur. Phys. J. Appl. Phys. 38, 97-105, 2007, arXiv:physics/0502149, Table 1).

    python examples/galerkin/verification_triangular_cavity.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh
from galerkin.navier_stokes import solve_navier_stokes
from verification_common import run
from verification_skewed_cavity import lowest, stream_function

TITLE = "Triangular lid-driven cavity: strength and place of the main eddy"
PUBLISHED = {100: (-0.2482, 0.3315, 0.3555), 500: (-0.2774, 0.1319, 0.2207)}
REFERENCE = {f"{name}, Re = {re}": (value, "") for re, row in PUBLISHED.items() for name, value in zip(("psi", "x", "y"), row)}
LADDER = (32, 64, 128)                      # elements along each side
CI_LADDER = (16, 32)
SMOKE_LEVEL = 8
CORNERS = np.array([(0.0, -2.0), (np.sqrt(3.0), 1.0), (-np.sqrt(3.0), 1.0)])


def cavity_mesh(n):
    """The triangle in n^2 equal triangles. In each corner the last two are re-split so that none has all three
    vertices on the walls."""
    index = -np.ones((n + 1, n + 1), dtype=int)
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij'))
    i, j = i[i + j <= n], j[i + j <= n]
    index[i, j] = np.arange(len(i))
    nodes = CORNERS[0] + np.outer(i/n, CORNERS[1] - CORNERS[0]) + np.outer(j/n, CORNERS[2] - CORNERS[0])
    up = i + j < n
    down = i + j < n - 1
    a, b = i[up], j[up]
    c, d = i[down], j[down]
    triangles = np.vstack([np.column_stack([index[a, b], index[a + 1, b], index[a, b + 1]]),
                           np.column_stack([index[c + 1, d], index[c + 1, d + 1], index[c, d + 1]])])
    nodes[i + j == n, 1] = 1.0              # exactly level: the solver refuses a lid whose rounding lets fluid through
    k = np.arange(n)
    edges = {'lid': np.column_stack([index[n - k, k], index[n - k - 1, k + 1]]),
             'walls': np.vstack([np.column_stack([index[k, 0], index[k + 1, 0]]), np.column_stack([index[0, k], index[0, k + 1]])])}
    wall = np.zeros(len(nodes), dtype=bool)
    wall[np.concatenate([e.ravel() for e in edges.values()])] = True
    for t in np.flatnonzero(wall[triangles].all(axis=1)):
        corner = [v for v in triangles[t] if v in (index[0, 0], index[n, 0], index[0, n])][0]
        p, q = (v for v in triangles[t] if v != corner)
        other = next(s for s in np.flatnonzero((triangles == p).any(axis=1) & (triangles == q).any(axis=1)) if s != t)
        r = next(v for v in triangles[other] if v not in (p, q))
        triangles[t], triangles[other] = (corner, p, r), (corner, r, q)
    return Mesh(nodes, triangles, {name: np.unique(e) for name, e in edges.items()}, edges)


def solve(n, numbers=None):
    numbers = numbers or ((100, 500) if n >= 32 else (100,))       # 16 elements are too few for Re = 500
    mesh = cavity_mesh(n)

    def lid(x, y):
        still = np.isclose(np.abs(x), np.sqrt(3.0), atol=1e-12)
        return np.stack([np.where(still, 0.0, 1.0), np.zeros_like(x)], axis=-1)

    values, start = {}, None
    for reynolds in (re for re in (25, 50, 100, 250, 500) if re <= max(numbers)):
        flow = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0/reynolds, initial_velocity=start,
                                   prescribed_velocity={'lid': lid, 'walls': (0.0, 0.0)})
        start = flow.velocity
        if reynolds in numbers:
            for name, value in zip(("psi", "x", "y"), lowest(mesh, stream_function(mesh, flow), 2*np.sqrt(3.0)/n)):
                values[f"{name}, Re = {reynolds}"] = value
    return values


if __name__ == '__main__':
    run(globals())
