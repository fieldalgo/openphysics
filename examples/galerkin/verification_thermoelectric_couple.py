# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A thermoelectric cooler and a thermoelectric generator with two legs each.

The cooler holds its cold side at 0 C against 54 C with 28.7 A through two legs of 1 cm^3, joined by a copper strap. The generator works between 327 and 27 C into a
load of 3.92 milliohm. Published design values: S. W. Angrist, Direct Energy Conversion (3rd edition, 1976), as quoted by the Ansys Coupled-Field
Guide (2024 R2), 2.2.3 and 2.2.4. ``formulas`` evaluates the design equations that the guide prints; for the cooler they do not give the quoted numbers exactly.

    python examples/galerkin/verification_thermoelectric_couple.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d
from verification_common import carved_box, run

TITLE = "Thermoelectric cooler and generator"
REFERENCE = {"cooler: cooling rate": (0.74, "W"), "cooler: power": (2.35, "W"), "cooler: coefficient of performance": (0.32, ""),
             "generator: heat input": (13.04, "W"), "generator: current": (19.2, "A"), "generator: power": (1.44, "W"),
             "generator: efficiency": (10.95, "%")}
LADDER = (2, 4, 8)                          # cells along a leg
CI_LADDER = LADDER[:2]
CM, ZERO = 0.01, 273.15
#: (resistivity in Ohm m, thermal conductivity in W/(m K), Seebeck coefficient in V/K, width in m) of the n and the p leg
COOLER = {"n": (1.05e-5, 1.3, -165e-6, CM), "p": (0.98e-5, 1.2, 210e-6, CM)}
GENERATOR = {"n": (1.35e-5, 1.4, -195e-6, CM), "p": (1.75e-5, 1.2, 230e-6, 1.24*CM)}
STRAP, GAP, CURRENT, LOAD = 0.1*CM, CM, 28.7, 3.92e-3


def constants(legs):
    """Combined Seebeck coefficient, resistance and thermal conductance."""
    return (sum(abs(s) for _, _, s, _ in legs.values()), sum(r*CM/(w*CM) for r, _, _, w in legs.values()),
            sum(k*w*CM/CM for _, k, _, w in legs.values()))


def formulas():
    alpha, resistance, conductance = constants(COOLER)
    cooling = alpha*ZERO*CURRENT - 0.5*CURRENT**2*resistance - conductance*54
    power = alpha*CURRENT*54 + CURRENT**2*resistance
    alpha, resistance, conductance = constants(GENERATOR)
    current = alpha*300/(resistance + LOAD)
    heat, out = alpha*(ZERO + 327)*current - 0.5*current**2*resistance + conductance*300, current**2*LOAD
    return dict(zip(REFERENCE, (cooling, power, cooling/power, heat, current, out, 100*out/heat)))


def couple(legs, n, strap):
    """The n leg from x = 0, the p leg after a gap, both with their feet at z = 0; ``strap`` joins their tops, its thickness in m."""
    first, second = legs["n"][3], legs["p"][3]
    x = np.concatenate([np.linspace(0, first, n + 1), first + GAP*np.arange(1, n + 1)/n, first + GAP + second*np.arange(1, n + 1)/n])
    z = np.concatenate([CM*np.arange(n + 1)/n, [CM + strap] if strap else []])
    mesh = carved_box(x, np.linspace(0, CM, n + 1), z, lambda p: (p[:, 2] > CM) | (p[:, 0] < first) | (p[:, 0] > first + GAP))
    middle = mesh.nodes[mesh.tets].mean(axis=1)
    regions = np.where(middle[:, 2] > CM, 2, np.where(middle[:, 0] < first, 0, 1))
    faces = mesh.outward_boundary_faces()
    corner = mesh.nodes[faces]
    foot, top = np.all(corner[:, :, 2] < 1e-9, axis=1), np.all(corner[:, :, 2] > z[-1] - 1e-9, axis=1)
    left = corner[:, :, 0].mean(axis=1) < first
    tags = {'foot n': foot & left, 'foot p': foot & ~left, 'top': top, 'side': ~(foot | top)}
    names = ['n', 'p', 'copper'][:3 if strap else 2]
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=names, tagged_faces={name: faces[mask] for name, mask in tags.items()})


def solve(n, strap_conductivity=1/1.7e-8):
    """``strap_conductivity`` is that of the cooler's strap in S/m; a very large value gives the design equations' ideal strap."""
    values = {}
    mesh = couple(COOLER, n, STRAP)
    at = lambda mesh, tag, kelvin: {int(i): kelvin for i in np.unique(mesh.tagged_faces[tag])}
    table = lambda legs, k, copper: {name: leg[k] for name, leg in legs.items()} | copper
    result = solve_steady_thermoelectric_3d(
        mesh, electrical_conductivity={"n": 1/COOLER["n"][0], "p": 1/COOLER["p"][0], "copper": strap_conductivity},
        thermal_conductivity=table(COOLER, 1, {"copper": 400.0*max(1.0, strap_conductivity*1.7e-8)}), seebeck_coefficient=table(COOLER, 2, {"copper": 0.0}),
        prescribed_temperature=at(mesh, 'top', ZERO) | at(mesh, 'foot n', ZERO + 54) | at(mesh, 'foot p', ZERO + 54), initial_temperature=ZERO,
        prescribed_electric_potential={'foot p': 0.0}, inward_current={'foot n': CURRENT})       # from n to p cools the strap
    cooling, power = result.reaction_heat_rate_on('top'), result.inward_electric_power
    values |= {"cooler: cooling rate": cooling, "cooler: power": power, "cooler: coefficient of performance": cooling/power}

    mesh = couple(GENERATOR, n, STRAP)
    # the hot side is one equipotential at 327 C: a strap of a very good conductor
    result = solve_steady_thermoelectric_3d(
        mesh, electrical_conductivity={"n": 1/GENERATOR["n"][0], "p": 1/GENERATOR["p"][0], "copper": 1e12},
        thermal_conductivity=table(GENERATOR, 1, {"copper": 1e6}), seebeck_coefficient=table(GENERATOR, 2, {"copper": 0.0}),
        prescribed_temperature=at(mesh, 'top', ZERO + 327) | at(mesh, 'foot n', ZERO + 27) | at(mesh, 'foot p', ZERO + 27),
        initial_temperature=ZERO + 27, prescribed_electric_potential={'foot p': 0.0}, external_resistor={('foot n', 'foot p'): LOAD})
    heat, out = result.reaction_heat_rate_on('top'), result.resistor_power
    values |= {"generator: heat input": heat, "generator: current": np.sqrt(out/LOAD), "generator: power": out,
               "generator: efficiency": 100*out/heat}
    return {name: float(value) for name, value in values.items()}


if __name__ == '__main__':
    run(globals())
    print("design equations:", {name: float(f"{value:.4g}") for name, value in formulas().items()})
