# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Heat conduction along a bar that radiates from its end (NAFEMS test T2).

A 0.1 m bar is held at 1000 K at one end; the other end radiates to 300 K with emissivity 0.98.
The long sides are insulated, so the temperature is linear and one number decides the case: the end
temperature. Published target: 927 K (NAFEMS, "The Standard NAFEMS Benchmarks", TNSB Rev. 3, 1990,
test T2, as quoted by the Abaqus Benchmarks Guide 2016, 4.3.2).

    python examples/galerkin/verification_radiating_bar.py [--quick | --smoke]
"""
from scipy.constants import Stefan_Boltzmann
from scipy.optimize import brentq

from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat
from verification_common import run

TITLE = "NAFEMS T2: conduction with radiation"
REFERENCE = {"end temperature": (927.0, "K")}
LADDER = (5, 10, 20)
CI_LADDER = LADDER
LENGTH, CONDUCTIVITY, HOT, AMBIENT, EMISSIVITY = 0.1, 55.6, 1000.0, 300.0, 0.98


def balance_root():
    """The end temperature at which conduction through the bar equals the radiated flux."""
    return brentq(lambda t: CONDUCTIVITY*(HOT - t)/LENGTH - EMISSIVITY*Stefan_Boltzmann*(t**4 - AMBIENT**4),
                  AMBIENT, HOT, xtol=1e-10, rtol=1e-14)


def solve(cells):
    mesh = rectangle_mesh(LENGTH, 0.01, cells, 2)
    result = solve_steady_heat(mesh, thermal_conductivity=CONDUCTIVITY,
                               prescribed_temperature={int(i): HOT for i in mesh.boundary['left']},
                               radiation={'right': (EMISSIVITY, AMBIENT)})
    end = result.temperature[mesh.boundary['right']]
    return {"end temperature": float(end.mean()), "spread over the end": float(end.max() - end.min())}


if __name__ == '__main__':
    run(globals())
    print(f"root of the end's heat balance: {balance_root():.6f} K")
