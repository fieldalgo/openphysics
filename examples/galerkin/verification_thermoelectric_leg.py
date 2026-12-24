# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Voltage of a thermoelectric leg that cools itself.

A leg of bismuth telluride, 1 x 1 x 6 mm with 0.1 mm of copper on each end, stands on a face at 0 C and carries 0.7 A down from its insulated top. The Peltier
effect cools the top, so the voltage is the sum of the resistance and of the Seebeck effect of the leg's own temperature difference. Published: about 49.1 mV
(COMSOL Application Gallery, Thermoelectric Leg, version 5.6, after M. Jaegle, COMSOL Conference 2008).

    python examples/galerkin/verification_thermoelectric_leg.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d
from verification_common import run

TITLE = "Thermoelectric leg between copper electrodes"
REFERENCE = {"voltage": (49.1, "mV")}
LADDER = (8, 16, 32)                        # cells along the leg
CI_LADDER = LADDER[:2]
SIDE, HEIGHT, COPPER, ZERO = 1e-3, 6e-3, 1e-4, 273.15


def solve(n):
    levels = np.concatenate([[0.0], np.linspace(COPPER, HEIGHT - COPPER, n + 1), [HEIGHT]])
    box = box_mesh(SIDE, SIDE, 1.0, max(1, n//8), max(1, n//8), n + 2)
    nodes = box.nodes.copy()
    nodes[:, 2] = levels[np.rint(nodes[:, 2]*(n + 2)).astype(int)]
    middle = nodes[box.tets].mean(axis=1)[:, 2]
    mesh = Mesh3D(nodes, box.tets, regions=((middle > COPPER) & (middle < HEIGHT - COPPER)).astype(int), region_names=['copper', 'leg'],
                  tagged_faces=box.tagged_faces)
    result = solve_steady_thermoelectric_3d(
        mesh, electrical_conductivity={'copper': 5.998e7, 'leg': 1.1e5}, thermal_conductivity={'copper': 400.0, 'leg': 1.6},
        seebeck_coefficient={'copper': 6.5e-6, 'leg': 2e-4}, prescribed_temperature={int(i): ZERO for i in np.unique(mesh.tagged_faces['z0'])},
        initial_temperature=ZERO, prescribed_electric_potential={'z0': 0.0}, inward_current={'z1': 0.7})
    top = np.unique(mesh.tagged_faces['z1'])
    return {"voltage": float(result.terminal_electric_potential['z1']*1e3), "top temperature": float(result.temperature[top].mean() - ZERO)}


if __name__ == '__main__':
    run(globals())
