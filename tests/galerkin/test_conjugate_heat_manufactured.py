# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: manufactured solutions (V1, registered 2026-12-15 before any run).

Unit square, k = rho_c = 1, the divergence-free velocity U (sin(pi x) cos(pi y), -cos(pi x) sin(pi y)),
T* = 1 + sin(2 pi x) sin(pi y) + x y with its source, T* prescribed at every boundary dof, rectangle_mesh n = 8,
16, 32, 64. The order is log2 of the error ratio of the last two meshes; registered lower bounds in ORDERS.
Measured (2026-12-15): every case meets its bounds; e.g. U = 100 P1 supg L2 1.94, H1 1.00; P2 supg 3.00, 2.00.
"""
import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import rectangle_mesh

MESHES = (8, 16, 32, 64)
# (U, stabilization): {order: (L2 bound, H1 bound)}
ORDERS = {
    (0.0, "none"): {1: (1.9, 0.95), 2: (2.9, 1.9)},
    (0.0, "supg"): {1: (1.9, 0.95), 2: (2.9, 1.9)},
    (1.0, "none"): {1: (1.9, 0.95), 2: (2.9, 1.9)},
    (1.0, "supg"): {1: (1.9, 0.95), 2: (2.9, 1.9)},
    (100.0, "supg"): {1: (1.5, 0.9), 2: (2.5, 1.8)},
    (100.0, "none"): {1: (1.8, 0.9), 2: (2.8, 1.8)},
}


def solve(U, n, order, stabilization):
    velocity, T, _tx, _ty, Q = cases.manufactured(U)
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    points = cases.dof_coordinates(mesh, order)
    prescribed = {int(d): float(T(*points[d])) for d in cases.boundary_dofs(points)}
    return mesh, solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                      prescribed_velocity=velocity,
                                      prescribed_temperature=prescribed, heat_source_density=Q, element_order=order,
                                      stabilization=stabilization)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("U,stabilization", list(ORDERS))
def test_v1_manufactured_orders(U, stabilization, order):
    _velocity, T, Tx, Ty, _Q = cases.manufactured(U)
    errors = []
    for n in MESHES:
        mesh, result = solve(U, n, order, stabilization)
        errors.append(cases.field_errors(mesh, result, T, Tx, Ty))
        (first, first_scale), (second, second_scale) = cases.balance_terms(result)
        assert abs(first) <= 1e-10 * first_scale and abs(second) <= 1e-10 * second_scale      # V3a
    errors = np.array(errors)
    l2, h1 = np.log2(errors[-2] / errors[-1])
    bound_l2, bound_h1 = ORDERS[U, stabilization][order]
    assert l2 >= bound_l2, (l2, errors[:, 0])
    assert h1 >= bound_h1, (h1, errors[:, 1])


@pytest.mark.parametrize("order", [1, 2])
def test_v1e_supg_without_flow_is_the_galerkin_form(order):
    _mesh, plain = solve(0.0, 16, order, "none")
    _mesh, stabilized = solve(0.0, 16, order, "supg")
    assert np.array_equal(plain.temperature, stabilized.temperature)
