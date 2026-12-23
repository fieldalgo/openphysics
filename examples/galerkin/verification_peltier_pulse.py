# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A Peltier couple cooled below its steady limit by a current pulse.

Two bismuth telluride legs of 1 x 1 x 5.8 mm, soldered to a copper foil of 35 um, hold the foil cold with 0.675 A while their feet stay at -14 C. For 4 s the
current is 2.5 times larger: Peltier cooling acts at once and Joule heat arrives later, so the foil first gets colder and then warmer. Measured by
G. J. Snyder et al., J. Appl. Phys. 92, 1564 (2002), as printed in the listing of the Ansys Coupled-Field Guide 2026 R1, 2.2.5: -63 C before the pulse, -72 C at the
lowest, one second after its start, and -41 C at the highest. The guide adjusted the Seebeck coefficient to the steady value.

    python examples/galerkin/verification_peltier_pulse.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d
from galerkin.transient_thermoelectric3d import solve_transient_thermoelectric_3d
from verification_common import carved_box, run

TITLE = "Supercooling of a Peltier couple by a current pulse"
REFERENCE_KIND = "measured"
REFERENCE = {"steady": (-63.0, "C"), "lowest": (-72.0, "C"), "time of the lowest": (1.0, "s"), "highest": (-41.0, "C")}
LADDER = ((8, 0.1), (16, 0.05), (32, 0.025))    # cells along a leg, time step in s
CI_LADDER = LADDER[:2]
MM, ZERO, FEET = 1e-3, 273.0, 273.0 - 14.0
CURRENT, PULSE, DURATION, AFTER = 0.675, 2.5, 4.0, 6.0
#: resistivity (Ohm m), thermal conductivity (W/(m K)), Seebeck coefficient (V/K), heat capacity (J/(m^3 K))
MATERIAL = {"n": (0.9e-5, 1.6, -181e-6, 154.4*7740), "p": (0.9e-5, 1.6, 181e-6, 154.4*7740), "copper": (1.7e-8, 350.0, 6.5e-6, 385.0*8920)}


def couple(n):
    """The n leg at x < 0, the p leg at x > 0, 1.4 mm apart, under a foil of 3.5 x 2.5 x 0.035 mm."""
    across = max(1, n//8)
    leg = np.linspace(0.7, 1.7, across + 1)
    x = np.concatenate([[-1.75], -leg[::-1], leg, [1.75]])
    y = np.concatenate([[-1.25], np.linspace(-0.5, 0.5, across + 1), [1.25]])
    z = np.concatenate([np.linspace(0.0, 5.8, n + 1), [5.835]])
    mesh = carved_box(x*MM, y*MM, z*MM, lambda p: (p[:, 2] > 5.8*MM) | ((np.abs(p[:, 1]) < 0.5*MM) & (np.abs(np.abs(p[:, 0]) - 1.2*MM) < 0.5*MM)))
    middle = mesh.nodes[mesh.tets].mean(axis=1)
    regions = np.where(middle[:, 2] > 5.8*MM, 2, np.where(middle[:, 0] < 0, 0, 1))
    faces = mesh.outward_boundary_faces()
    corner = mesh.nodes[faces]
    foot, left = np.all(corner[:, :, 2] < 1e-9, axis=1), corner[:, :, 0].mean(axis=1) < 0
    tags = {'foot n': foot & left, 'foot p': foot & ~left, 'side': ~foot}
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=list(MATERIAL), tagged_faces={name: faces[mask] for name, mask in tags.items()})


def solve(level):
    n, step = level
    mesh = couple(n)
    feet = {int(i): FEET for tag in ('foot n', 'foot p') for i in np.unique(mesh.tagged_faces[tag])}
    column = lambda k: {name: row[k] for name, row in MATERIAL.items()}
    body = dict(electrical_conductivity={name: 1/row[0] for name, row in MATERIAL.items()}, thermal_conductivity=column(1), seebeck_coefficient=column(2),
                prescribed_temperature=feet, prescribed_electric_potential={'foot p': 0.0})
    steady = solve_steady_thermoelectric_3d(mesh, initial_temperature=FEET, inward_current={'foot n': CURRENT}, **body)
    time = np.linspace(0.0, DURATION + AFTER, int(round((DURATION + AFTER)/step)) + 1)
    start = steady.temperature.copy()
    start[list(feet)] = FEET
    pulse = solve_transient_thermoelectric_3d(mesh, volumetric_heat_capacity=column(3), time=time, initial_temperature=start,
                                              inward_current={'foot n': lambda t: CURRENT*(PULSE if t < DURATION else 1.0)}, **body)
    cold = pulse.temperature[:, mesh.nodes[:, 2] > 5.83*MM].mean(axis=1) - ZERO
    lowest = int(np.argmin(cold))
    return {"steady": float(cold[0]), "lowest": float(cold[lowest]), "time of the lowest": float(time[lowest]), "highest": float(cold.max())}


if __name__ == '__main__':
    run(globals())
