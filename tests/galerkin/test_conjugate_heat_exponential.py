# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: 1D advection–diffusion between two temperatures (V2c, registered 2026-12-15 before
any run).

Rectangle 1 x 0.25 m, u = (U, 0), k = rho_c = 1, T(0) = 0, T(1) = 1, top and bottom insulated; exact
T = (exp(Pe (x - 1)) - exp(-Pe)) / (1 - exp(-Pe)), Pe = U.

Asserted: V2c-1 (nodal orders at Pe = 10) and V2c-3 (the unstabilized form oscillates at cell Pe 12.5).
Registered, not met (2026-12-15, in docs/packages/galerkin/conjugate_heat.md, not asserted): V2c-2, P1 SUPG
nodally exact (<= 1e-9) and within [0, 1] at Pe 1 to 200 on nx = 4, 8, 20 — measured errors 3.1e-5 to 0.23 and
undershoot to -0.18: on rectangle_mesh the rows of the insulated top and bottom edges are one-sided, the field
becomes y-dependent there and the 1D argument for exactness does not hold. V2c-4 (P2 SUPG) is measured only.
"""
import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import rectangle_mesh


def solve(peclet, nx, order, stabilization):
    mesh = rectangle_mesh(1.0, 0.25, nx, max(nx // 4, 1))
    result = solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                  prescribed_velocity=(float(peclet), 0.0),
                                  prescribed_temperature={"left": 0.0, "right": 1.0},
                                  element_order=order, stabilization=stabilization)
    x = cases.dof_coordinates(mesh, order)[:, 0]
    exact = (np.exp(peclet * (x - 1)) - np.exp(-peclet)) / (1 - np.exp(-peclet))
    return result, float(np.max(np.abs(result.temperature - exact)))


@pytest.mark.parametrize("order,stabilization,bound", [(1, "none", 1.9), (1, "supg", 1.9), (2, "none", 2.9)])
def test_v2c1_nodal_order_at_peclet_10(order, stabilization, bound):
    errors = [solve(10.0, nx, order, stabilization)[1] for nx in (8, 16, 32, 64)]
    rate = np.log2(errors[-2] / errors[-1])
    assert rate >= bound, (rate, errors)


def test_v2c3_the_galerkin_form_oscillates_above_cell_peclet_1():
    result, _error = solve(200.0, 8, 1, "none")
    assert result.temperature.min() < -1e-2
    assert np.max(result.peclet_number) == pytest.approx(12.5)
