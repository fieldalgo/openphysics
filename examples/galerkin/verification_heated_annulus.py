# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady conduction in an annulus heated over part of its bore (NAFEMS axisymmetric steady test).

The annulus spans r = 0.02 to 0.1 m and z = 0 to 0.14 m. A flux of 5e5 W/m^2 enters the bore between
z = 0.04 and 0.1 m; the rest of the bore is insulated and the other faces are at 0 degC. Published target:
59.82 degC at r = z = 0.04 m (Cameron, Casey and Simpson, NAFEMS Benchmark Tests for Thermal Analysis, 1986, as
quoted by the COMSOL 6.2 model document "Steady-State 2D Axisymmetric Heat Transfer with Conduction").

    python examples/galerkin/verification_heated_annulus.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thermal import solve_steady_heat
from verification_common import run

TITLE = "NAFEMS axisymmetric steady conduction with a heated band"
REFERENCE = {"temperature": (59.82, "degC")}
LADDER = (0.004, 0.002, 0.001)              # m; every size puts mesh lines at z = 0.04 and 0.1
CI_LADDER = LADDER
BORE, KELVIN = 0.02, 273.15


def solve(size):
    box = rectangle_mesh(0.08, 0.14, round(0.08/size), round(0.14/size))
    mesh = Mesh(box.nodes + (BORE, 0.0), box.triangles, box.boundary, box.boundary_edges)     # (r, z)
    cold = np.unique(np.concatenate([mesh.boundary[tag] for tag in ('right', 'bottom', 'top')]))

    def flux(position, outward_normal):
        return np.where((position[:, 1] > 0.04) & (position[:, 1] < 0.1), 5e5, 0.0)

    result = solve_steady_heat(mesh, thermal_conductivity=52.0, inward_heat_flux={'left': flux},
                               prescribed_temperature={int(i): KELVIN for i in cold},
                               coordinate_system='axisymmetric')
    at = np.flatnonzero(np.isclose(mesh.nodes, (0.04, 0.04)).all(axis=1))
    return {"temperature": float(result.temperature[at[0]] - KELVIN)}


if __name__ == '__main__':
    run(globals())
