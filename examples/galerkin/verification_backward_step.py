# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flow over a backward-facing step at Re = 800 (Gartling's benchmark).

The channel is 1 high and 30 long. The flow enters through the upper half of the left end with u = 24 y (0.5 - y), mean
speed 1; the lower half of that end is the step. Re = 1/nu = 800 with the channel height and the mean speed. Published lengths:
the lower eddy ends at x1 = 6.10, and the upper eddy lies between x2 = 4.85 and x3 = 10.48 (D. K. Gartling, 1990,
as quoted in arXiv:2511.18820, Table 3).

The ends of the eddies are where the wall shear changes sign.

    python examples/galerkin/verification_backward_step.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh
from galerkin.navier_stokes import solve_navier_stokes
from verification_common import run

TITLE = "Backward-facing step at Re = 800: lengths of the eddies"
REFERENCE = {"x1": (6.10, ""), "x2": (4.85, ""), "x3": (10.48, "")}
LADDER = (10, 20, 40)                       # elements over the channel height
CI_LADDER = LADDER[:1]
SMOKE_LEVEL = 6
LENGTH, EDDIES = 30.0, 12.0


def channel_mesh(n):
    """n rows; columns 1.5/n wide up to x = 12, then growing by a tenth from one to the next (n = 10) or less."""
    width, growth = 1.5/n, 1.0 + 1.0/n
    x = list(np.linspace(0.0, EDDIES, round(EDDIES/width) + 1))
    count = int(np.ceil(np.log(1 + (LENGTH - EDDIES)*(growth - 1)/width)/np.log(growth)))
    tail = np.cumsum(growth**np.arange(1, count + 1))
    x = np.concatenate([x, EDDIES + (LENGTH - EDDIES)*tail/tail[-1]])
    y = np.linspace(-0.5, 0.5, n + 1)
    m = len(x) - 1
    nodes = np.stack(np.meshgrid(x, y, indexing='ij'), axis=-1).reshape(-1, 2)
    a, b = (v.ravel() for v in np.meshgrid(np.arange(m), np.arange(n), indexing='ij'))
    p, q, r, s = a*(n + 1) + b, (a + 1)*(n + 1) + b, (a + 1)*(n + 1) + b + 1, a*(n + 1) + b + 1
    rising = (b < n/2)[:, None]             # no triangle with three vertices on the walls in the left corners
    triangles = np.vstack([np.where(rising, np.column_stack([p, q, r]), np.column_stack([p, q, s])),
                           np.where(rising, np.column_stack([p, r, s]), np.column_stack([q, r, s]))])
    j, k = np.arange(n), np.arange(m)
    left = np.column_stack([j, j + 1])
    edges = {'inlet': left[n//2:], 'step': left[:n//2],
             'lower': np.column_stack([k*(n + 1), (k + 1)*(n + 1)]),
             'upper': np.column_stack([k*(n + 1) + n, (k + 1)*(n + 1) + n]), 'outlet': m*(n + 1) + left}
    return Mesh(nodes, triangles, {name: np.unique(e) for name, e in edges.items()}, edges), x


def crossings(x, value):
    i = np.flatnonzero(value[:-1]*value[1:] < 0)
    return x[i] + (x[i + 1] - x[i])*value[i]/(value[i] - value[i + 1])


def solve(n):
    mesh, x = channel_mesh(n)

    def inflow(px, py):
        return np.stack([24.0*py*(0.5 - py), np.zeros_like(py)], axis=-1)

    flow = None
    for reynolds in (100, 200, 400, 600, 800):
        flow = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0/reynolds,
                                   initial_velocity=None if flow is None else flow.velocity,
                                   prescribed_velocity={'inlet': inflow, 'step': (0.0, 0.0), 'lower': (0.0, 0.0),
                                                        'upper': (0.0, 0.0)})
    # du/dn at a wall vertex from the quadratic along the vertical element edge there: (4 u_middle - u_end)/h
    middle = {(int(a), int(b)): mesh.num_nodes + e for e, (a, b) in enumerate(np.sort(flow.edges, axis=1))}
    u = flow.velocity[:, 0]
    first = np.arange(len(x))*(n + 1)
    lower = np.array([4*u[middle[(v, v + 1)]] - u[v + 1] for v in first])
    upper = np.array([4*u[middle[(v + n - 1, v + n)]] - u[v + n - 1] for v in first])
    behind = x > 1.0                        # leaves out the small eddy in the corner of the step
    x1 = crossings(x[behind], lower[behind])
    x2, x3 = crossings(x[behind], upper[behind])
    return {"x1": float(x1[-1]), "x2": float(x2), "x3": float(x3)}


if __name__ == '__main__':
    run(globals())
