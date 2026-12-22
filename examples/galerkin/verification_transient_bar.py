# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient conduction in a bar with an oscillating end temperature (NAFEMS test T3).

A 0.1 m bar starts at 0 degC. One end stays at 0 degC, the other follows 100 sin(pi t / 40) degC.
Published target: 36.60 degC at 0.08 m from the cold end after 32 s (NAFEMS, TNSB Rev. 3, 1990, test
T3, as quoted by the Abaqus Benchmarks Guide 2016, 4.3.3). The time step falls with the square of the
mesh size, because the time integration is first order and the mesh is second order.

    python examples/galerkin/verification_transient_bar.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import solve_transient_heat
from verification_common import run

TITLE = "NAFEMS T3: transient conduction"
REFERENCE = {"temperature": (36.60, "degC")}
LADDER = (20, 40, 80)                       # cells along the bar; dt = 0.4 s, 0.1 s, 0.025 s
CI_LADDER = LADDER
LENGTH, CONDUCTIVITY, HEAT_CAPACITY = 0.1, 35.0, 440.5*7200.0
END_TIME, POINT, KELVIN = 32.0, 0.08, 273.15


def solve(cells):
    mesh = rectangle_mesh(LENGTH, LENGTH/cells, cells, 1)
    steps = round(END_TIME/(0.4*(20/cells)**2))
    held = {int(i): KELVIN for i in mesh.boundary['left']}
    held |= {int(i): lambda t: KELVIN + 100.0*np.sin(np.pi*t/40.0) for i in mesh.boundary['right']}
    result = solve_transient_heat(mesh, thermal_conductivity=CONDUCTIVITY, volumetric_heat_capacity=HEAT_CAPACITY,
                                  time=np.linspace(0.0, END_TIME, steps + 1),
                                  initial_temperature=np.full(mesh.num_nodes, KELVIN), prescribed_temperature=held)
    at = np.isclose(mesh.nodes[:, 0], POINT)
    return {"temperature": float(result.temperature[-1, at].mean() - KELVIN)}


if __name__ == '__main__':
    run(globals())
