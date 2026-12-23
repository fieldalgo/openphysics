# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One thermoelectric leg between copper plates: cooling rate, voltage and efficiency against the current.

The properties are round illustrative numbers, not a material's data. Run from the repository root:
python examples/galerkin/thermoelectric_cooler_3d.py
"""
import numpy as np

from galerkin import Mesh3D, box_mesh
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d

PLATE, LEG, SIDE = 0.2e-3, 1.6e-3, 0.4e-3       # m
COLD, HOT = 280.0, 300.0                        # K
SIGMA, K, SEEBECK = 1e5, 1.5, 2e-4              # the leg: S/m, W/(m K), V/K


def cooler_mesh(cells=12):
    """Copper, leg and copper along x; the cold face is ``cold`` and the hot one ``hot``."""
    x = np.concatenate([[0.0], np.linspace(PLATE, PLATE + LEG, cells + 1), [2*PLATE + LEG]])
    grid = box_mesh(1.0, SIDE, SIDE, len(x) - 1, 3, 3)
    nodes = grid.nodes.copy()
    nodes[:, 0] = x[np.rint(nodes[:, 0]*(len(x) - 1)).astype(int)]
    middle = nodes[grid.tets].mean(axis=1)[:, 0]
    faces = dict(grid.tagged_faces)
    faces["cold"], faces["hot"] = faces.pop("x0"), faces.pop("x1")
    return Mesh3D(nodes, grid.tets, regions=((middle > PLATE) & (middle < PLATE + LEG)).astype(int),
                  region_names=["copper", "leg"], tagged_faces=faces)


def solve_cooler(mesh, current):
    """The steady state with ``current`` (A) entering at the cold side."""
    temperature = {int(i): value for tag, value in (("cold", COLD), ("hot", HOT))
                   for i in np.unique(mesh.tagged_faces[tag])}
    return solve_steady_thermoelectric_3d(
        mesh, electrical_conductivity={"copper": 6e7, "leg": SIGMA}, thermal_conductivity={"copper": 375.0, "leg": K},
        seebeck_coefficient={"copper": 0.0, "leg": SEEBECK}, prescribed_temperature=temperature,
        initial_temperature=HOT, prescribed_electric_potential={"hot": 0.0}, inward_current={"cold": current})


def main():
    mesh = cooler_mesh()
    print("current (A)  cooling (mW)  voltage (mV)  power (mW)     COP")
    for current in (0.1, 0.2, 0.3, 0.4, 0.5):
        result = solve_cooler(mesh, current)
        cooling, power = result.reaction_heat_rate_on("cold"), result.inward_electric_power
        print(f"{current:11.1f}  {1e3*cooling:12.4f}  {1e3*result.terminal_electric_potential['cold']:12.4f}"
              f"  {1e3*power:10.4f}  {cooling/power:6.3f}")


if __name__ == "__main__":
    main()
