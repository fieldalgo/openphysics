# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Eddy currents in a hollow sphere in a uniform alternating field (TEAM workshop problem 6 as posed).

A sphere shell between 50 and 55 mm with 5e8 S/m stands in a uniform field of 1 T peak at 50 Hz. The field is an input of the
solver (``applied_magnetic_flux_density``); the flux wall that carries it is at 0.5 m. The document gives the problem, not its results. The
reference is the closed form in open space of verification_sphere_shell_eddy.py, whose mesh is used too.

    python examples/galerkin/verification_sphere_applied_field.py [--quick | --smoke]
"""
import numpy as np

import verification_sphere_shell_eddy as variant
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.mesh import Mesh
from verification_common import run

TITLE = "TEAM problem 6 as posed: hollow sphere in a uniform field"
REFERENCE_KIND = "closed form"
LADDER = (2, 4, 8)                          # elements through the shell
CI_LADDER = LADDER[:2]


def named(loss, current, field):
    return {"loss": float(loss), "current": float(abs(current)), "phase of the current": float(np.degrees(np.angle(current))),
            "field at the centre": float(abs(field)), "phase of the field": float(np.degrees(np.angle(field)))}


REFERENCE = {name: (value, unit) for (name, value), unit in
             zip(named(*variant.exact(wall=False)[:3]).items(), ("W", "A", "deg", "T", "deg"))}


def without_sheet(n):
    """The mesh of the variant without its current layer: it ends on a circle at 0.5 m."""
    mesh = variant.upper_half(n)
    inside = np.hypot(*mesh.nodes[mesh.triangles].mean(axis=1).T) < variant.SHEET
    used, triangles = np.unique(mesh.triangles[inside], return_inverse=True)
    nodes = mesh.nodes[used]
    circle = np.flatnonzero(np.abs(np.hypot(*nodes.T) - variant.SHEET) < 1e-9)
    circle = circle[np.argsort(np.arctan2(nodes[circle, 0], nodes[circle, 1]))]
    wall = np.column_stack([circle[:-1], circle[1:]])
    return Mesh(nodes, triangles.reshape(-1, 3), {'wall': circle}, {'wall': wall}, regions=np.minimum(mesh.regions[inside], 1),
                region_names=['air', 'shell'])


def solve(n):
    mesh = without_sheet(n)
    result = solve_axisymmetric_eddy_current(
        mesh, frequency=variant.OMEGA/(2*np.pi), electrical_conductivity={'air': 0.0, 'shell': variant.CONDUCTIVITY}, coils={}, current={},
        prescribed_magnetic_vector_potential={'wall': 0.0}, applied_magnetic_flux_density=(0.0, variant.FIELD))
    current = 2*np.sum((result.current_density*mesh.areas())[mesh.regions == 1])          # both halves
    middle = np.hypot(*mesh.nodes[mesh.triangles].mean(axis=1).T) < 0.2*variant.INNER
    return named(2*result.joule_power, current, np.mean(result.magnetic_flux_density[middle, 1]))


if __name__ == '__main__':
    run(globals())
