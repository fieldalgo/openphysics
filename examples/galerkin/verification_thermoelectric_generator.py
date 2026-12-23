# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A thermoelectric generator whose properties change with temperature.

The two legs of verification_thermoelectric_couple.py (1 cm long, the n leg 1 cm and the p leg 1.24 cm wide, 1 cm deep) work between 327 and 27 C into a load of
3.92 milliohm. Resistivity, conductivity and Seebeck coefficient are tabulated from 25 to 350 C (S. W. Angrist, Direct Energy Conversion, 1976, appendix C) and
linear in between. The reference values are another program's solution, not a measurement: Ansys Coupled-Field Guide 2026 R1, table 2.9.

    python examples/galerkin/verification_thermoelectric_generator.py [--quick | --smoke]
"""
import numpy as np

from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermoelectric3d import SeebeckModel, solve_steady_thermoelectric_3d
from verification_common import run
from verification_thermoelectric_couple import GENERATOR, LOAD, STRAP, couple

TITLE = "Thermoelectric generator with temperature-dependent properties"
REFERENCE_KIND = "Ansys"
REFERENCE = {"heat input": (11.07, "W"), "current": (16.37, "A"), "power": (1.05, "W"), "efficiency": (9.49, "%")}
LADDER = (4, 8, 16)                         # cells along a leg
CI_LADDER = LADDER[:2]
ZERO = 273.0                                # the offset of the reference
KELVIN = ZERO + 25.0*np.arange(1, 15)
#: Seebeck coefficient in uV/K, resistivity in uOhm m, thermal conductivity in W/(m K) at KELVIN
TABLE = {"n": ((-160, -168, -174, -180, -184, -187, -189, -190, -189, -186.5, -183, -177, -169, -160),
               (10.3, 10.6, 11, 11.5, 12, 12.8, 13.7, 14.9, 15.9, 16.7, 17.4, 17.8, 18, 17.8),
               (1.183, 1.22, 1.245, 1.265, 1.265, 1.25, 1.22, 1.19, 1.16, 1.14, 1.115, 1.09, 1.06, 1.03)),
         "p": ((200, 202, 208, 214, 220, 223, 218, 200, 180, 156, 140, 120, 101, 90),
               (10, 10.8, 11.8, 13.5, 15.1, 17, 18.5, 19.8, 20.7, 21.43, 21.5, 21, 20.5, 20),
               (1.08, 1.135, 1.2, 1.25, 1.257, 1.22, 1.116, 1.135, 1.13, 1.09, 1.12, 1.25, 1.5, 2.025))}
RANGE = (KELVIN[0], KELVIN[-1])


def solve(n):
    mesh = couple(GENERATOR, n, STRAP)
    at = lambda tag, kelvin: {int(i): kelvin for i in np.unique(mesh.tagged_faces[tag])}
    line = lambda values: lambda kelvin: np.interp(kelvin, KELVIN, values)
    seebeck, resistivity, conductivity = ({leg: line(rows[k]) for leg, rows in TABLE.items()} for k in range(3))
    # the hot side is one equipotential at 327 C: a strap of a very good conductor
    result = solve_steady_thermoelectric_3d(
        mesh, electrical_conductivity={leg: ConductivityModel(lambda t, f=f: 1e6/f(t), RANGE) for leg, f in resistivity.items()} | {"copper": 1e12},
        thermal_conductivity={leg: ThermalConductivityModel(f, RANGE) for leg, f in conductivity.items()} | {"copper": 1e6},
        seebeck_coefficient={leg: SeebeckModel(lambda t, f=f: 1e-6*f(t), RANGE) for leg, f in seebeck.items()} | {"copper": 0.0},
        prescribed_temperature=at('top', ZERO + 327) | at('foot n', ZERO + 27) | at('foot p', ZERO + 27), initial_temperature=ZERO + 27,
        prescribed_electric_potential={'foot p': 0.0}, external_resistor={('foot n', 'foot p'): LOAD})
    heat, power = float(result.reaction_heat_rate_on('top')), float(result.resistor_power)
    return {"heat input": heat, "current": float(np.sqrt(power/LOAD)), "power": power, "efficiency": 100*power/heat}


if __name__ == '__main__':
    run(globals())
