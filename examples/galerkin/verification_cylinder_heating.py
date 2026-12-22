# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steel cylinder whose surface jumps to 1000 degC (NAFEMS axisymmetric transient test).

The cylinder has radius 0.3 m and height 0.4 m and starts at 0 degC. Published target: 186.5 degC at
r = 0.1 m, z = 0.3 m after 190 s (A. D. Cameron, J. A. Casey and G. B. Simpson, NAFEMS Benchmark Tests for
Thermal Analysis, 1986, as quoted by the COMSOL 6.4 model document "Axisymmetric Transient Heat Transfer").

    python examples/galerkin/verification_cylinder_heating.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import solve_transient_heat
from verification_common import run

TITLE = "NAFEMS axisymmetric transient: step of the surface temperature"
REFERENCE = {"temperature": (186.5, "degC")}
LADDER = (0.02, 0.01, 0.005)                # m; dt = 4 s, 1 s, 0.25 s
CI_LADDER = LADDER[:2]
RADIUS, HEIGHT, KELVIN = 0.3, 0.4, 273.15


def solve(size, coordinate_system='axisymmetric'):
    mesh = rectangle_mesh(RADIUS, HEIGHT, round(RADIUS/size), round(HEIGHT/size))      # (r, z)
    surface = np.unique(np.concatenate([mesh.boundary[tag] for tag in ('right', 'bottom', 'top')]))
    steps = round(190.0/(4.0*(size/0.02)**2))
    initial = np.full(mesh.num_nodes, KELVIN)
    initial[surface] += 1000.0              # the step has happened: the solver wants one value per node at t = 0
    result = solve_transient_heat(mesh, thermal_conductivity=52.0, volumetric_heat_capacity=7850.0*460.0,
                                  time=np.linspace(0.0, 190.0, steps + 1),
                                  initial_temperature=initial,
                                  prescribed_temperature={int(i): KELVIN + 1000.0 for i in surface},
                                  coordinate_system=coordinate_system)
    at = np.flatnonzero(np.isclose(mesh.nodes, (0.1, 0.3)).all(axis=1))
    return {"temperature": float(result.temperature[-1, at[0]] - KELVIN)}


if __name__ == '__main__':
    run(globals())
