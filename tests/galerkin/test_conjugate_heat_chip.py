# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: a heated chip in a water channel, the flow from galerkin.navier_stokes (V6, and V3
on it; registered 2026-12-15 before any run).

Channel 0.04 x 0.01 m, chip 0.008 x 0.002 m on the bottom wall at x = 0.012 (Q = 1e8 W/m^3, k = 150), water
(rho 1000, mu 1e-3, k 0.6, rho_c 4.18e6), parabolic inflow at Re = 50 and 300 K, insulated walls, do-nothing
outlet; the flow on region_submesh(mesh, ["fluid"]); meshes h = 1, 0.5, 0.25 mm; P1 and P2 with SUPG.

Asserted (met): V3a; V3b (P1: the divergence term <= 1e-10 of the enthalpy throughput, and outlet minus inlet
enthalpy = Q A_chip + inlet reaction to 1e-10 of Q A_chip); V3c (P2: divergence term <= 1e-3 of the throughput
on the finest mesh and shrinking); successive differences of the chip temperature rise and the outlet bulk
temperature shrink by >= 2 (P1) and >= 3 (P2). Measured: chip rise P1 160.8, 199.0, 209.1 K (ratio 3.8),
P2 207.5, 211.3, 211.9 K (6.1); outlet bulk rise P2 8.061, 7.735, 7.667 K (4.8).
Registered, not met (in docs/packages/galerkin/conjugate_heat.md, not asserted): P1 and P2 chip temperature rise
on the finest mesh within 1% — measured 1.31%.
"""
import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin import _electrostatics_p2 as p2
from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
from galerkin.navier_stokes import solve_navier_stokes

C = cases.CHIP
CHIP_HEAT = C["Q"] * (C["x1"] - C["x0"]) * C["height"]
RATIO = {1: 2.0, 2: 3.0}


@pytest.fixture(scope="module")
def solutions():
    out = {}
    for level in (0, 1, 2):
        mesh = cases.chip_mesh(level)
        flow = solve_navier_stokes(region_submesh(mesh, ["fluid"]), mass_density=C["rho"], dynamic_viscosity=C["mu"],
                                   prescribed_velocity={"left": cases.chip_inflow, "bottom": (0.0, 0.0),
                                                        "top": (0.0, 0.0), "interface": (0.0, 0.0)})
        for order in (1, 2):
            out[level, order] = mesh, solve_conjugate_heat(
                mesh, thermal_conductivity={"fluid": C["k"], "chip": C["k_chip"]},
                volumetric_heat_capacity={"fluid": C["rho_c"], "chip": 0.0}, prescribed_velocity=flow,
                prescribed_temperature={"left": C["T_in"]}, heat_source_density={"fluid": 0.0, "chip": C["Q"]},
                element_order=order)
    return out


def observables(mesh, result):
    cells = mesh.triangles if result.element_order == 1 else p2.space(mesh).cells
    chip = float(result.temperature[np.unique(cells[mesh.regions == 1])].max()) - C["T_in"]
    volume_flow = cases.chip_mean_speed() * C["H"]
    bulk = result.outward_enthalpy_flow_per_depth["right"] / (C["rho_c"] * volume_flow) - C["T_in"]
    return chip, bulk


def throughput(result):
    flows = result.outward_enthalpy_flow_per_depth
    return abs(flows["right"]) + abs(flows["left"])


@pytest.mark.parametrize("order", [1, 2])
def test_v3_energy_balance(solutions, order):
    divergence = []
    for level in (0, 1, 2):
        _mesh, result = solutions[level, order]
        (first, first_scale), (second, second_scale) = cases.balance_terms(result)
        assert abs(first) <= 1e-10 * first_scale and abs(second) <= 1e-10 * second_scale            # V3a
        divergence.append(abs(result.velocity_divergence_heat_rate_per_depth) / throughput(result))
        if order == 1:                                                                               # V3b
            assert divergence[-1] <= 1e-10
            flows = result.outward_enthalpy_flow_per_depth
            statement = flows["right"] + flows["left"] - CHIP_HEAT - np.sum(result.reaction_heat_rate_per_depth)
            assert abs(statement) <= 1e-10 * CHIP_HEAT
    if order == 2:                                                                                   # V3c
        assert divergence[-1] <= 1e-3 and divergence[0] > divergence[1] > divergence[2], divergence


@pytest.mark.parametrize("order", [1, 2])
def test_v6_mesh_convergence(solutions, order):
    values = np.array([observables(*solutions[level, order]) for level in (0, 1, 2)])     # (level, [chip, bulk])
    first, second = np.abs(values[1] - values[0]), np.abs(values[2] - values[1])
    for name, a, b in zip(("chip", "bulk"), first, second):
        assert a >= RATIO[order] * b, (name, values[:, 0 if name == "chip" else 1])
