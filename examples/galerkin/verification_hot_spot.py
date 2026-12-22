# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thermal stress around a hot spot in a thin plate (NAFEMS test T1).

A disc of radius 1 mm at the centre of a 20 x 20 mm plate wants to expand by 1e-3; the plate around it
does not. A quarter is solved in plane stress. Published target: sigma_yy = 50.0 MPa at D = (1 mm, 0), just outside
the disc (NAFEMS, TNSB Rev. 3, 1990, test T1, as quoted by the Abaqus Benchmarks Guide 2016, 4.3.1).

The stress is constant on each triangle and jumps across the edge of the disc, so the value at D is a linear fit
of the stresses of the triangles just outside it.

    python examples/galerkin/verification_hot_spot.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
from verification_common import run

TITLE = "NAFEMS T1: membrane with a hot spot"
REFERENCE = {"sigma_yy at D": (50.0, "MPa")}
LADDER = (8, 16, 32, 64)                    # elements along the quarter arc
CI_LADDER = LADDER[:3]
DISC, HALF, STRAIN = 1e-3, 10e-3, 1e-3


def quarter_mesh(n):
    """n elements along the arc (n even), n/2 rings inside the disc, and rings outside whose shape changes from the
    circle to the square while their size grows with the radius."""
    angle = np.linspace(0.0, np.pi/2, n + 1)
    circle = np.column_stack([np.cos(angle), np.sin(angle)])
    circle[0], circle[-1] = (1.0, 0.0), (0.0, 1.0)
    square = circle/np.abs(circle).max(axis=1)[:, None]
    inside, outside = n//2, int(np.ceil(np.log(HALF/DISC)/np.log(1.0 + np.pi/2/n)))
    rings = [DISC*k/inside*circle for k in range(1, inside + 1)]
    for r in np.geomspace(DISC, HALF, outside + 1)[1:]:
        blend = (r - DISC)/(HALF - DISC)
        rings.append(r*((1 - blend)*circle + blend*square))
    nodes = np.vstack([[(0.0, 0.0)], *rings])
    node = lambda ring, k: 1 + ring*(n + 1) + k
    k = np.arange(n)
    triangles = [np.column_stack([np.zeros(n, int), node(0, k), node(0, k + 1)])]
    regions = [np.zeros(n, int)]
    for ring in range(len(rings) - 1):
        a, b, c, d = node(ring, k), node(ring + 1, k), node(ring + 1, k + 1), node(ring, k + 1)
        triangles += [np.column_stack([a, b, c]), np.column_stack([a, c, d])]
        regions += [np.full(2*n, int(ring >= inside - 1))]
    edge = 1e-9*HALF
    boundary = {'x axis': np.flatnonzero(nodes[:, 1] < edge), 'y axis': np.flatnonzero(nodes[:, 0] < edge)}
    return Mesh(nodes, np.vstack(triangles), boundary, regions=np.concatenate(regions), region_names=['disc', 'plate'])


def solve(n):
    mesh = quarter_mesh(n)
    held = {(int(i), 1): 0.0 for i in mesh.boundary['x axis']} | {(int(i), 0): 0.0 for i in mesh.boundary['y axis']}
    result = solve_thermoelasticity(
        mesh, freeze_temperature(mesh, temperature=np.full(mesh.num_nodes, 301.0)), stress_free_temperature=300.0,
        linear_expansion_coefficient={'disc': STRAIN, 'plate': 0.0}, youngs_modulus=100e9, poisson_ratio=0.3,
        plane='stress', prescribed_displacement=held)
    centre = mesh.nodes[mesh.triangles].mean(axis=1) - (DISC, 0.0)
    near = (mesh.regions == 1) & (np.hypot(*centre.T) < 4.0*DISC*np.pi/2/n)
    fit = np.linalg.lstsq(np.column_stack([np.ones(near.sum()), centre[near]/DISC]), result.stress[near, 1], rcond=None)[0]
    return {"sigma_yy at D": float(fit[0]/1e6)}


if __name__ == '__main__':
    run(globals())
