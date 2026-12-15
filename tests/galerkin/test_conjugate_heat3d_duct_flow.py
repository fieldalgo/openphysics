# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d on a galerkin.navier_stokes3d velocity: the square duct with uniform wall flux (V2f)
and the P1 energy statement on it (V3b); registered 2026-12-15 before any run.

The duct of V2d on box_mesh cells (16, 8, 8) with rule R (registered: every tetrahedron whose four vertices lie on
the inlet or a no-slip wall is split into four at its centroid, because solve_stokes_3d refuses such tetrahedra);
the flow at Re = 10 from the fully developed series inflow with no-slip walls and a do-nothing outlet. Criterion:
P2 Nusselt number within 1.5% of 3.091 (measured -0.23%); P1 divergence term <= 1e-10 of the enthalpy
throughput (measured 1.6e-16). P1's Nusselt number (+1.25%) is reported, not judged.
"""
import pytest

import conjugate_heat3d_cases as cases
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.navier_stokes3d import solve_navier_stokes_3d

D = cases.DUCT


@pytest.fixture(scope="module")
def duct_flow():
    mesh = cases.split_held(cases.duct_mesh(16, 8), ["inlet", "walls"])
    rho = 1000.0
    flow = solve_navier_stokes_3d(mesh, mass_density=rho, dynamic_viscosity=rho * cases.duct_mean_speed() * D["a"] / 10,
                                  prescribed_velocity={"inlet": cases.duct_velocity, "walls": (0.0, 0.0, 0.0)})
    return mesh, flow


@pytest.mark.parametrize("order", [1, 2])
def test_v2f_navier_stokes_duct(duct_flow, order):
    mesh, flow = duct_flow
    result = solve_conjugate_heat_3d(
        mesh, thermal_conductivity=D["k"], volumetric_heat_capacity=D["rho_c"], prescribed_velocity=flow,
        prescribed_temperature={"inlet": D["T0"]},
        inward_heat_flux={"walls": D["q"], "outlet": D["k"] * cases.duct_gradient()}, element_order=order)
    assert cases.balance_ok(result)                                                       # V3a
    throughput = sum(abs(v) for v in result.outward_enthalpy_flow.values())
    if order == 1:
        assert abs(result.velocity_divergence_heat_rate) <= 1e-10 * throughput            # V3b
    else:
        nusselt = cases.duct_nusselt(mesh, result, 3e-3)
        assert abs(nusselt / cases.NUSSELT_H2 - 1) <= 1.5e-2, nusselt
