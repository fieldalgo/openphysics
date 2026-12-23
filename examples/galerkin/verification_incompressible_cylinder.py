# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A thick cylinder of nearly incompressible material with hexahedra (MacNeal and Harder).

Radii 3 and 9, plane strain, E = 1000, unit pressure inside; the units are consistent and arbitrary. Elements that lock become far too stiff as
Poisson's ratio nears 0.5. Published radial displacement of the inner surface (R. H. MacNeal and R. L. Harder, Finite Elements in
Analysis and Design 1, 1985, 3-20): 5.0399e-3, 5.0602e-3 and 5.0623e-3 for nu = 0.49, 0.499 and 0.4999.

    python examples/galerkin/verification_incompressible_cylinder.py [--quick | --smoke]
"""
import numpy as np

from galerkin.hexahedra import QuadraticHexMesh3D, extrude_quads, solve_elasticity_hex_3d
from verification_common import run

TITLE = "MacNeal-Harder thick cylinder near incompressibility"
PUBLISHED = {0.49: 5.0399e-3, 0.499: 5.0602e-3, 0.4999: 5.0623e-3}
REFERENCE = {f"nu {nu}, {nodes}-node": (value, "") for nodes in (27, 8) for nu, value in PUBLISHED.items()}
LADDER = (5, 10, 20)                        # cells through the wall, and around the quarter
CI_LADDER = LADDER[:2]
INNER, OUTER = 3.0, 9.0


def quarter(n):
    radius, angle = np.geomspace(INNER, OUTER, n + 1), np.linspace(0.0, np.pi/2, n + 1)
    a, r = np.meshgrid(angle, radius, indexing='ij')
    nodes = np.column_stack([(r*np.cos(a)).ravel(), (r*np.sin(a)).ravel()])
    nodes[np.abs(nodes) < 1e-12] = 0.0
    ids = np.arange(len(nodes)).reshape(n + 1, n + 1)
    quads = np.column_stack([v.ravel() for v in (ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1])])
    pairs = lambda line: np.column_stack([line[:-1], line[1:]])
    sides = {'y=0': pairs(ids[0]), 'x=0': pairs(ids[-1]), 'inner': pairs(ids[:, 0]), 'outer': pairs(ids[:, -1])}
    return extrude_quads(nodes, quads, np.array([0.0, 6.0/n]), sides=sides)


def solve(n):
    values = {}
    for kind in (27, 8):
        mesh = quarter(n)
        if kind == 27:
            mesh = QuadraticHexMesh3D.from_mesh(mesh)
        held = {(int(i), 2): 0.0 for i in range(len(mesh.nodes))}                      # plane strain
        held |= {(int(i), 1): 0.0 for i in mesh.boundary['y=0']} | {(int(i), 0): 0.0 for i in mesh.boundary['x=0']}
        inner = mesh.boundary['inner']
        # nodes in the middle of a straight edge lie a little inside the circle; the corners are on it
        inner = inner[np.isclose(np.hypot(*mesh.nodes[inner, :2].T), INNER)]
        for nu in PUBLISHED:
            result = solve_elasticity_hex_3d(mesh, youngs_modulus=1000.0, poisson_ratio=nu, prescribed_displacement=held,
                                             traction={'inner': lambda points, normals: -normals})
            values[f"nu {nu}, {kind}-node"] = float(np.mean(np.sum(result.displacement[inner, :2]*mesh.nodes[inner, :2], axis=1))/INNER)
    return values


if __name__ == '__main__':
    run(globals())
