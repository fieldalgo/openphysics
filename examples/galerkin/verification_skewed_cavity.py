# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Lid-driven flow in a skewed cavity (Erturk and Dursun).

The cavity is a rhombus with unit sides whose side walls lean at 30 or 45 degrees. The top wall moves along itself with speed 1;
Re = 1/nu is 100 or 1000. Published values: the smallest stream function and its place, from 513 x 513 finite-difference
points (E. Erturk and B. Dursun, ZAMM 87, 377-392, 2007, arXiv:physics/0505121, Table 2).

The solver returns the velocity. The stream function follows from the flow across every element edge, which is
integrated exactly and matched in the least-squares sense with psi = 0 on the walls.

    python examples/galerkin/verification_skewed_cavity.py [--quick | --smoke]
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from galerkin.mesh import Mesh
from galerkin.navier_stokes import solve_navier_stokes
from verification_common import run

TITLE = "Skewed lid-driven cavity: strength and place of the main vortex"
#: (angle in degrees, Reynolds number): (smallest psi, x, y)
PUBLISHED = {(30, 100): (-5.3139e-2, 1.1680, 0.3789), (30, 1000): (-3.8544e-2, 1.4562, 0.4111),
             (45, 100): (-7.0232e-2, 1.1119, 0.5455), (45, 1000): (-5.3423e-2, 1.3148, 0.5745)}
REFERENCE = {f"{name}, {angle} deg, Re = {re}": (value, "") for (angle, re), row in PUBLISHED.items()
             for name, value in zip(("psi", "x", "y"), row)}
LADDER = (32, 64, 128)                      # elements along each wall
CI_LADDER = (16, 32)
SMOKE_LEVEL = 8
CI_CASES = {45: (100,)}


def cavity_mesh(n, angle):
    """The rhombus in n x n cells split along their short diagonals, except in the two corner cells where that
    would make a triangle with all three vertices on the walls."""
    angle = np.radians(angle)
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing='ij'))
    nodes = np.column_stack([i + j*np.cos(angle), j*np.sin(angle)])/n
    a, b = (v.ravel() for v in np.meshgrid(np.arange(n), np.arange(n), indexing='ij'))
    p, q, r, s = a*(n + 1) + b, (a + 1)*(n + 1) + b, (a + 1)*(n + 1) + b + 1, a*(n + 1) + b + 1
    corner = (a + b == 0) | (a + b == 2*n - 2)
    triangles = np.vstack([np.where(corner[:, None], np.column_stack([p, q, r]), np.column_stack([p, q, s])),
                           np.where(corner[:, None], np.column_stack([p, r, s]), np.column_stack([q, r, s]))])
    k = np.arange(n)
    edges = {'lid': np.column_stack([k*(n + 1) + n, (k + 1)*(n + 1) + n]),
             'walls': np.vstack([np.column_stack([k*(n + 1), (k + 1)*(n + 1)]), np.column_stack([k, k + 1]),
                                 np.column_stack([n*(n + 1) + k, n*(n + 1) + k + 1])])}
    return Mesh(nodes, triangles, {name: np.unique(e) for name, e in edges.items()}, edges)


def stream_function(mesh, flow):
    """psi at the vertices: u = d psi/dy, v = -d psi/dx, psi = 0 on the boundary."""
    a, b = flow.edges.T
    n, count = mesh.num_nodes, len(a)
    mean = (flow.velocity[a] + 4.0*flow.velocity[n:n + count] + flow.velocity[b])/6.0
    step = mesh.nodes[b] - mesh.nodes[a]
    difference = mean[:, 0]*step[:, 1] - mean[:, 1]*step[:, 0]
    row = np.arange(count)
    gradient = sp.csr_matrix((np.r_[-np.ones(count), np.ones(count)], (np.r_[row, row], np.r_[a, b])), shape=(count, n))
    free = np.setdiff1d(np.arange(n), np.concatenate(list(mesh.boundary.values())))
    psi = np.zeros(n)
    inner = gradient[:, free]
    psi[free] = spla.spsolve((inner.T @ inner).tocsc(), inner.T @ difference)
    return psi


def lowest(mesh, psi, size):
    """(psi, x, y) at the bottom of the parabola through the vertices around the lowest one."""
    centre = mesh.nodes[np.argmin(psi)]
    near = np.linalg.norm(mesh.nodes - centre, axis=1) < 2.5*size
    x, y = (mesh.nodes[near] - centre).T/size
    c = np.linalg.lstsq(np.column_stack([np.ones(len(x)), x, y, x*x/2, x*y, y*y/2]), psi[near], rcond=None)[0]
    move = np.linalg.solve([[c[3], c[4]], [c[4], c[5]]], -c[1:3])
    return float(c[0] + c[1:3] @ move/2), *map(float, centre + size*move)


def solve(n, cases=None):
    values = {}
    numbers = (100, 1000) if n >= 32 else (100,)         # fewer elements are too coarse for Re = 1000
    for angle, numbers in (cases or {30: numbers, 45: numbers}).items():
        mesh = cavity_mesh(n, angle)
        ends = mesh.nodes[[n, n*(n + 1) + n], 0]

        def lid(x, y):
            still = np.isclose(x, ends[0], atol=1e-12) | np.isclose(x, ends[1], atol=1e-12)
            return np.stack([np.where(still, 0.0, 1.0), np.zeros_like(x)], axis=-1)

        start = None
        for reynolds in ((100,) if numbers == (100,) else (100, 400, 1000)):
            flow = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0/reynolds, initial_velocity=start,
                                       prescribed_velocity={'lid': lid, 'walls': (0.0, 0.0)})
            start = flow.velocity
            if reynolds in numbers:
                for name, value in zip(("psi", "x", "y"), lowest(mesh, stream_function(mesh, flow), 1.0/n)):
                    values[f"{name}, {angle} deg, Re = {reynolds}"] = value
    return values


if __name__ == '__main__':
    run(globals())
