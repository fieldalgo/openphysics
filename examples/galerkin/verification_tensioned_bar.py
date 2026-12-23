# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A round bar whose frequencies rise when it is pulled.

A steel bar, 127 mm long with a radius of 2.54 mm (E = 186.2 GPa, density 8015.19 kg/m^3), is simply supported at both ends and vibrates in bending, free of
load and under a tension of 4448 N. Published: Timoshenko (1937), as quoted by the Abaqus Benchmarks Guide 2016, 1.4.2. These values are those of
a slender beam; shear and rotary inertia lower the third mode of the real bar by about 1.8 %.

The end faces are held across the axis and may turn. Half of the bar's section is solved, bending in its plane of symmetry.

    python examples/galerkin/verification_tensioned_bar.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from verification_common import extruded, run

TITLE = "Round bar under tension"
PUBLISHED = {"free of load": (596.1, 2384.3, 5364.7), "tension 4448 N": (883.0, 2717.1, 5709.6)}
REFERENCE = {f"{case}, mode {k}": (value, "Hz") for case, row in PUBLISHED.items() for k, value in enumerate(row, 1)}
LADDER = (8, 16, 24)                        # chords of the full circle
CI_LADDER = LADDER[:1]
LENGTH, RADIUS, TENSION = 0.127, 2.54e-3, 4448.0
STEEL = dict(youngs_modulus=27e6*6894.757, poisson_ratio=0.3, mass_density=8015.19)     # 27e6 lb/in^2


def half_disk(n):
    """The half y >= 0 of a disk of the section's area: n/2 chords and n/8 rings; nodes (y, z) and triangles."""
    radius = RADIUS*np.sqrt(2*np.pi/n/np.sin(2*np.pi/n))       # the polygon has the area of the circle
    rings, angle = max(1, n//8), np.linspace(-np.pi/2, np.pi/2, n//2 + 1)
    rim = np.column_stack([np.cos(angle), np.sin(angle)])
    rim[[0, -1], 0] = 0.0
    nodes = np.vstack([[(0.0, 0.0)]] + [radius*(k/rings)*rim for k in range(1, rings + 1)])
    at, j = lambda k: 1 + (k - 1)*len(angle), np.arange(n//2)
    triangles = [np.column_stack([np.zeros(n//2, int), at(1) + j, at(1) + j + 1])]
    for k in range(1, rings):
        a, b = at(k) + j, at(k + 1) + j
        triangles += [np.column_stack([a, b, b + 1]), np.column_stack([a, b + 1, a + 1])]
    return nodes, np.vstack(triangles)


def solve(n):
    section, triangles = half_disk(n)
    nodes, tets, _ = extruded(section, triangles, np.linspace(0.0, LENGTH, 3*n + 1))
    nodes = nodes[:, [2, 0, 1]]                                  # the bar along x, its section in y and z
    solid = Mesh3D(nodes, tets)
    faces = solid.outward_boundary_faces()
    x = nodes[faces][:, :, 0]
    ends = {'left': np.all(x < 1e-9, axis=1), 'right': np.all(x > LENGTH - 1e-9, axis=1)}
    tags = {name: faces[mask] for name, mask in ends.items()} | {'side': faces[~(ends['left'] | ends['right'])]}
    solid = Mesh3D(nodes, tets, tagged_faces=tags)
    area = sum(np.linalg.norm(np.cross(b - a, c - a))/2 for a, b, c in nodes[tags['right']])
    mesh = QuadraticMesh3D.from_mesh(solid)
    p = mesh.nodes
    held = {(int(i), axis): 0.0 for i in np.flatnonzero((p[:, 0] < 1e-9) | (p[:, 0] > LENGTH - 1e-9)) for axis in (1, 2)}
    held |= {(int(i), 1): 0.0 for i in np.flatnonzero(p[:, 1] < 1e-12)}                       # the plane of symmetry
    held[int(np.argmin(np.linalg.norm(p, axis=1))), 0] = 0.0                                   # one point along the axis
    pull = {'left': (-TENSION/2/area, 0.0, 0.0), 'right': (TENSION/2/area, 0.0, 0.0)}          # half the force on half the bar
    values = {}
    for case, load in zip(PUBLISHED, (None, pull)):
        found = solve_prestressed_modes_3d(mesh, prescribed_displacement=held, traction=load, mode_count=3, **STEEL).frequency
        values |= {f"{case}, mode {k}": float(f) for k, f in enumerate(found, 1)}
    return values


if __name__ == '__main__':
    run(globals())
