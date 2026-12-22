# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The spheres-in-a-flow case of particle_drag.json: mesh, flow and particles, NumPy only.

Shared by generate_particle_drag.py, which runs VTK, and the test that compares galerkin with its record."""
import itertools

import numpy as np

CELLS, DIAMETER, PARTICLE, VISCOSITY, FLUID = 5, 4e-4, 2.5e4, 1e-3, 1000.0
GRAVITY, END = (0.0, 0.0, -0.5), 2.0


def mesh():
    """[-1, 1]^3: cubes cut into six tetrahedra along the axis orders, interior vertices moved by sines."""
    n = CELLS
    line = np.linspace(-1.0, 1.0, n + 1)
    nodes = np.array(list(itertools.product(line, line, line)))
    inner = np.all(np.abs(nodes) < 1 - 1e-9, axis=1)
    p = nodes[inner]
    nodes[inner] += 0.08 * np.column_stack([np.sin(9 * p[:, 1] + 1), np.sin(8 * p[:, 2] + 2), np.sin(7 * p[:, 0] + 3)])
    tets = []
    for cube in itertools.product(range(n), repeat=3):
        for order in itertools.permutations(range(3)):
            at, row = list(cube), []
            for axis in (None, *order):
                if axis is not None:
                    at[axis] += 1
                row.append((at[0] * (n + 1) + at[1]) * (n + 1) + at[2])
            tets.append(row)
    return nodes, np.array(tets)


def flow(p):
    return 0.3 * np.column_stack([-p[:, 1] + 0.3 * np.sin(2 * p[:, 2]), p[:, 0], 0.5 * np.cos(2 * p[:, 0])])


def particles():
    k = np.arange(12)
    x = np.column_stack([0.5 * np.cos(0.5 * k), 0.5 * np.sin(0.5 * k), 0.1 + 0.03 * k])
    return x, 0.2 * np.column_stack([np.cos(k), np.sin(k), np.zeros(12)])
