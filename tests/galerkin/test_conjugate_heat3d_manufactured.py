# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d: manufactured solutions (V1, registered 2026-12-15 before any run).

Unit cube, k = rho_c = 1, the divergence-free velocity U (sin(pi x) cos(pi y), -cos(pi x) sin(pi y) +
sin(pi y) cos(pi z), -cos(pi y) sin(pi z)), T* = 1 + sin(2 pi x) sin(pi y) sin(pi z) + x y z with its source, T*
at every boundary dof; box_mesh n = 4, 8, 16 (P1) and 2, 4, 8 (P2). Orders of the last pair against the
registered bounds in ORDERS. Measured (2026-12-15): all met; e.g. U = 50 SUPG P1 L2/H1 2.03/0.98, P2 3.02/1.87.
"""
import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.mesh3d import box_mesh

MESHES = {1: (4, 8, 16), 2: (2, 4, 8)}
ORDERS = {
    (0.0, "none"): {1: (1.85, 0.9), 2: (2.8, 1.8)},
    (0.0, "supg"): {1: (1.85, 0.9), 2: (2.8, 1.8)},
    (1.0, "none"): {1: (1.85, 0.9), 2: (2.8, 1.8)},
    (1.0, "supg"): {1: (1.85, 0.9), 2: (2.8, 1.8)},
    (50.0, "supg"): {1: (1.5, 0.85), 2: (2.5, 1.7)},
    (50.0, "none"): {1: (1.7, 0.85), 2: (2.7, 1.7)},
}


def solve(U, n, order, stabilization):
    velocity, T, _grad, Q = cases.manufactured(U)
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    points = cases.dof_coordinates(mesh, order)
    prescribed = {int(d): float(T(points[d])) for d in cases.boundary_dofs(points, (0, 0, 0), (1, 1, 1))}
    return mesh, solve_conjugate_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                         prescribed_velocity=velocity, prescribed_temperature=prescribed,
                                         heat_source_density=Q, element_order=order, stabilization=stabilization)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("U,stabilization", list(ORDERS))
def test_v1_manufactured_orders(U, stabilization, order):
    _velocity, T, grad, _Q = cases.manufactured(U)
    errors = []
    for n in MESHES[order]:
        mesh, result = solve(U, n, order, stabilization)
        errors.append(cases.field_errors(mesh, result, T, grad))
        assert cases.balance_ok(result)                                                    # V3a
    errors = np.array(errors)
    l2, h1 = np.log2(errors[-2] / errors[-1])
    bound_l2, bound_h1 = ORDERS[U, stabilization][order]
    assert l2 >= bound_l2, (l2, errors[:, 0])
    assert h1 >= bound_h1, (h1, errors[:, 1])


@pytest.mark.parametrize("order", [1, 2])
def test_v1e_supg_without_flow_is_the_galerkin_form(order):
    _mesh, plain = solve(0.0, 4, order, "none")
    _mesh, stabilized = solve(0.0, 4, order, "supg")
    assert np.array_equal(plain.temperature, stabilized.temperature)
