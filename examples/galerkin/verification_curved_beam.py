# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bending of a curved beam with 27-node and 8-node hexahedra (MacNeal and Harder).

A quarter circle of radii 4.12 and 4.32 and thickness 0.1 is clamped at one end and carries a unit force at the other, in its plane
(radial) or across it. E = 1e7, nu = 0.25; the units are consistent and arbitrary. Published tip displacements in the direction
of the force (R. H. MacNeal and R. L. Harder, Finite Elements in Analysis and Design 1, 1985, 3-20): 0.08734 and 0.5022.

    python examples/galerkin/verification_curved_beam.py [--quick | --smoke]
"""
import numpy as np

from galerkin.hexahedra import QuadraticHexMesh3D, extrude_quads, solve_elasticity_hex_3d
from verification_common import run

TITLE = "MacNeal-Harder curved beam with hexahedra"
PUBLISHED = {"in-plane": 0.08734, "out-of-plane": 0.5022}
REFERENCE = {f"{load}, {nodes}-node": (value, "") for nodes in (27, 8) for load, value in PUBLISHED.items()}
LADDER = (6, 12, 24, 48)                    # cells along the arc
CI_LADDER = LADDER[:2]
INNER, OUTER, THICK = 4.12, 4.32, 0.1


def beam(n, across):
    """n cells along the arc, ``across`` in each direction of the section; the clamped end lies on the x axis."""
    radius, angle = np.linspace(INNER, OUTER, across + 1), np.linspace(0.0, np.pi/2, n + 1)
    a, r = np.meshgrid(angle, radius, indexing='ij')
    nodes = np.column_stack([(r*np.cos(a)).ravel(), (r*np.sin(a)).ravel()])
    ids = np.arange(len(nodes)).reshape(n + 1, across + 1)
    quads = np.column_stack([v.ravel() for v in (ids[:-1, :-1], ids[:-1, 1:], ids[1:, 1:], ids[1:, :-1])])
    pairs = lambda line: np.column_stack([line[:-1], line[1:]])
    sides = {'root': pairs(ids[0]), 'tip': pairs(ids[-1]), 'free': np.vstack([pairs(ids[:, 0]), pairs(ids[:, -1])])}
    return extrude_quads(nodes, quads, np.linspace(0.0, THICK, across + 1), sides=sides)


def solve(n, kinds=(27, 8)):
    values = {}
    for kind in kinds:
        mesh = beam(n, max(1, n//6) if kind == 8 else 1 if n < 24 else 2)
        if kind == 27:
            mesh = QuadraticHexMesh3D.from_mesh(mesh)
        held = {(int(i), c): 0.0 for i in mesh.boundary['root'] for c in range(3)}
        for load, axis in (("in-plane", 1), ("out-of-plane", 2)):
            # the radial direction at the tip is y; the unit force is spread evenly over the end face
            pressure = np.zeros(3)
            pressure[axis] = 1.0/((OUTER - INNER)*THICK)
            result = solve_elasticity_hex_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.25, prescribed_displacement=held,
                                             traction={'tip': pressure})
            values[f"{load}, {kind}-node"] = float(result.displacement[mesh.boundary['tip'], axis].mean())
    return values


if __name__ == '__main__':
    run(globals())
