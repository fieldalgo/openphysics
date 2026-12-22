# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stress intensity factor of a crack opened by a temperature field (NAFEMS fracture test 1.2).

A plate 200 mm wide and 500 mm high has a 20 mm crack at its centre and the temperature 0.01 x^2 (x in mm from the
crack's centre), hot at the edges and cold at the crack. E = 207 GPa, nu = 0.3, alpha = 1.35e-5 1/K, plane stress.
Published target: K_I/K0 = 1.000 with K0 = E alpha T0/c^2 (b^2/3 - a^2/2) sqrt(pi a), T0 = 100, c = 100 mm (NAFEMS R0020,
as quoted by the Abaqus Benchmarks Guide 2016, 4.7.2).

    python examples/galerkin/verification_thermal_crack.py [--quick | --smoke]
"""
import numpy as np

from galerkin.fracture import crack_tip_integrals
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
from verification_common import run
from verification_plate_cracks import cracked_plate

TITLE = "NAFEMS 2D fracture test 1.2: crack with a thermal load"
REFERENCE = {"K_I/K0": (1.0, "")}
LADDER = (20, 40, 80)                       # crack half-length over the element size at the tip
CI_LADDER = LADDER[:2]
HALF_CRACK, HALF_WIDTH, HALF_HEIGHT = 0.01, 0.1, 0.25
STEEL, EXPANSION, HOTTEST, BASE = dict(youngs_modulus=207e9, poisson_ratio=0.3), 1.35e-5, 100.0, 300.0


def solve(refinement):
    a, b, h = HALF_CRACK, HALF_WIDTH, HALF_HEIGHT
    tips = [np.array((-a, 0.0)), np.array((a, 0.0))]
    mesh = cracked_plate(2*b, 2*h, *tips, tips, a/refinement, bulk=16*refinement//20)
    corner = [int(np.argmin(np.linalg.norm(mesh.nodes - (x, -h), axis=1))) for x in (-b, b)]
    temperature = freeze_temperature(mesh, temperature=BASE + HOTTEST*(mesh.nodes[:, 0]/b)**2)
    result = solve_thermoelasticity(
        mesh, temperature, stress_free_temperature=BASE, linear_expansion_coefficient=EXPANSION, plane='stress', **STEEL,
        prescribed_displacement={(corner[0], 0): 0.0, (corner[0], 1): 0.0, (corner[1], 1): 0.0})
    tip = mesh.nodes[np.argmin(np.linalg.norm(mesh.nodes - tips[1], axis=1))]
    k = crack_tip_integrals(result, mesh, position=tip, crack_direction=(1.0, 0.0), plane='stress', **STEEL,
                            integration_annulus_radii=[(0.15*a, 0.4*a), (0.25*a, 0.6*a)])
    k0 = STEEL['youngs_modulus']*EXPANSION*HOTTEST/b**2*(b**2/3 - a**2/2)*np.sqrt(np.pi*a)
    narrow, wide = k.opening_stress_intensity_factor/k0
    return {"K_I/K0": float(wide), "annulus change": float(abs(wide - narrow))}


if __name__ == '__main__':
    run(globals())
