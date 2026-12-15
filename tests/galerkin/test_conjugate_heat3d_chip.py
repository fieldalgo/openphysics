# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d: a heated chip in a water duct, the flow from galerkin.navier_stokes3d (V6 and V3 on
it; registered 2026-12-15 before any run).

Duct 8 x 2 x 2 mm, chip 2 x 0.5 mm over the full width on the floor at x = 3 mm (Q = 1e9 W/m^3, k = 150); water,
Re = 20 from the fully developed inflow at 300 K, no-slip walls and chip, do-nothing outlet; the flow on
region_submesh_3d(mesh, ["fluid"]) with rule R; box cells (16, 4, 4) x 2^l.

Asserted on l = 0 (and on l = 1 with OPENPHYSICS_CONJUGATE3D_FULL=1, its flow solve takes about 200 s): V3a, and
for P1 V3b (divergence term <= 1e-10 of the throughput; outlet minus inlet enthalpy = chip heat + inlet reaction
to 1e-10). Registered, not met (in docs/packages/galerkin/conjugate_heat3d.md): the mesh-convergence criteria and
V3c need l = 2, whose flow has 423,328 unknowns, above the 300,000 direct-solve limit of solve_navier_stokes_3d
(mesh refused). Measured: chip rise P1 84.8, 125.9 K and P2 136.8, 149.5 K on l = 0, 1; P2 divergence term
1.65e-3 and 6.0e-4 of the throughput.
"""
import os

import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.navier_stokes3d import solve_navier_stokes_3d

C = cases.CHIP
CHIP_HEAT = C["Q"] * (C["x1"] - C["x0"]) * C["height"] * C["W"]
LEVELS = (0, 1) if os.environ.get("OPENPHYSICS_CONJUGATE3D_FULL") == "1" else (0,)


@pytest.mark.parametrize("level", LEVELS)
def test_v3_energy_balance_on_the_chip_duct(level):
    mesh, fluid, _split = cases.chip_meshes(level)
    flow = solve_navier_stokes_3d(fluid, mass_density=C["rho"], dynamic_viscosity=C["mu"],
                                  prescribed_velocity={"inlet": cases.chip_inflow, "walls": (0.0, 0.0, 0.0),
                                                       "interface": (0.0, 0.0, 0.0)})
    for order in (1, 2):
        result = solve_conjugate_heat_3d(
            mesh, thermal_conductivity={"chip": C["k_chip"], "fluid": C["k"]},
            volumetric_heat_capacity={"chip": 0.0, "fluid": C["rho_c"]}, prescribed_velocity=flow,
            prescribed_temperature={"inlet": C["T_in"]}, heat_source_density={"chip": C["Q"], "fluid": 0.0},
            element_order=order)
        assert cases.balance_ok(result)                                                  # V3a
        if order == 1:                                                                    # V3b
            flows = result.outward_enthalpy_flow
            throughput = abs(flows["outlet"]) + abs(flows["inlet"])
            assert abs(result.velocity_divergence_heat_rate) <= 1e-10 * throughput
            statement = flows["outlet"] + flows["inlet"] - CHIP_HEAT - np.sum(result.reaction_heat_rate)
            assert abs(statement) <= 1e-10 * CHIP_HEAT
