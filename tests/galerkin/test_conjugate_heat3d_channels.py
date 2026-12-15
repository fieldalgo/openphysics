# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d: channel flows with analytical references (V2a, V2b, V2c, V2d, V2e; registered
2026-12-15 before any run). The Navier–Stokes duct (V2f) is in test_conjugate_heat3d_duct_flow.py.

V2a/V2b: the uniform-flux parallel-plate slab (exact quartic, Nu = 140/17), without and with 0.5 mm solid walls
(k 200), on box_mesh cells (4n, n, 1), n = 4, 8, 16. V2c: the Graetz developing region (isothermal walls, uniform
inlet, Pe_Dh = 1000), the reference series computed here by Chebyshev collocation (NumPy only). V2d: the square
duct with uniform wall flux, fully developed Nu_H2 = 3.091 (Shah & London). V2e: the same duct with 0.25 mm walls
of k_s / k = 1e4, Nu between H2 and H1 = 3.608 and within 3% of H1.

Asserted: the registered criteria that were met. Registered, not met (2026-12-15; numbers in
docs/packages/galerkin/conjugate_heat3d.md; not asserted): V2a and V2b nodal orders (P1 about 1.0 to 1.1, P2 2.3 to
2.8 for 1.85 / 2.8: the registered meshes keep one 1 mm cell in depth while x and y refine, and the stretched Kuhn
tetrahedra lose the order; post hoc, refining the depth with y gives 1.98 / 2.85), V2a's Nusselt numbers (P1
3.1e-3 for 2e-3, P2 1.5e-4 for 2e-5), V2b's P1 interface order (1.72 for 1.85), and V2e (Nu 3.736, +3.6% from
H1: the registered 4 mm duct is not thermally developed with the conducting walls; Nu falls along it, 5.31, 4.03,
3.74 at 1, 2, 3 mm; post hoc, an 8 mm duct gives +0.05% at 7 mm).
"""
import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d

P = cases.PLATES
GRADIENT = P["q"] / (P["rho_c"] * P["U_m"] * P["b"])


def slab(n, order, stabilization, conjugate):
    mesh = cases.plate_mesh(n, conjugate)
    points = cases.dof_coordinates(mesh, order)
    inlet = np.flatnonzero(np.abs(points[:, 0]) < 1e-15)
    prescribed = {int(d): float(cases.plate_temperature(points[d:d + 1], conjugate)[0]) for d in inlet}
    flux = {"bottom": P["q"], "top": P["q"], "outlet": P["k"] * GRADIENT}
    if conjugate:
        flux["outlet_solid"] = P["k_s"] * GRADIENT
        materials = dict(thermal_conductivity={"solid": P["k_s"], "fluid": P["k"]},
                         volumetric_heat_capacity={"solid": 0.0, "fluid": P["rho_c"]})
    else:
        materials = dict(thermal_conductivity=P["k"], volumetric_heat_capacity=P["rho_c"])
    result = solve_conjugate_heat_3d(mesh, prescribed_velocity=cases.plate_velocity, prescribed_temperature=prescribed,
                                     inward_heat_flux=flux, element_order=order, stabilization=stabilization,
                                     **materials)
    return mesh, points, result


@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v2b_conjugate_slab_p2_interface_order_and_nusselt_number(stabilization):
    interface = []
    for n in (4, 8, 16):
        mesh, points, result = slab(n, 2, stabilization, True)
        error = np.abs(result.temperature - cases.plate_temperature(points, True))
        interface.append(error[np.abs(np.abs(points[:, 1]) - P["b"]) < 1e-15].max())
        assert cases.balance_ok(result)                                                  # V3a
    rate = np.log2(interface[-2] / interface[-1])
    assert rate >= 2.8, (rate, interface)
    bulk = cases.plane_average(mesh, result, P["L"] / 2, weight=lambda p: cases.plate_velocity(p)[:, 0])
    wall = np.flatnonzero((np.abs(points[:, 0] - P["L"] / 2) < 1e-15) & (np.abs(points[:, 1] - P["b"]) < 1e-15))
    nusselt = 4 * P["b"] / P["k"] * P["q"] / (result.temperature[wall].mean() - bulk)
    assert abs(nusselt / cases.NUSSELT_UNIFORM_FLUX - 1) <= 2e-5, nusselt


def test_the_graetz_reference_is_converged_and_has_the_fully_developed_limit():
    x_star = np.array([0.01, 0.02, 0.05])
    coarse, limit = cases.graetz_bulk(x_star, 64)
    fine, _ = cases.graetz_bulk(x_star, 128)
    assert np.max(np.abs(coarse - fine)) <= 1e-8
    assert abs(limit - 7.5407) <= 1e-4


def graetz(nx, ny, order):
    g = cases.GRAETZ
    mesh = cases.graetz_mesh(nx, ny)
    points = cases.dof_coordinates(mesh, order)
    on_wall = np.abs(np.abs(points[:, 1]) - g["b"]) < 1e-12 * g["b"]
    prescribed = {int(d): 0.0 for d in np.flatnonzero(on_wall)}
    prescribed.update({int(d): 1.0 for d in np.flatnonzero((np.abs(points[:, 0]) < 1e-15) & ~on_wall)})
    result = solve_conjugate_heat_3d(mesh, thermal_conductivity=g["k"], volumetric_heat_capacity=g["rho_c"],
                                     prescribed_velocity=cases.graetz_velocity, prescribed_temperature=prescribed,
                                     element_order=order, stabilization="none")
    assert cases.balance_ok(result)
    x_star = np.array([0.01, 0.02, 0.05])
    theta = np.array([cases.plane_average(mesh, result, x * 4 * g["b"] * g["peclet"],
                                          weight=lambda p: cases.graetz_velocity(p)[:, 0]) for x in x_star])
    reference, _ = cases.graetz_bulk(x_star, 128)
    return np.abs(np.log(theta) / np.log(reference) - 1)


@pytest.mark.parametrize("order,fine,coarse", [(1, (240, 16), (120, 8)), (2, (120, 8), (60, 4))])
def test_v2c_graetz_mean_nusselt_number(order, fine, coarse):
    error = graetz(*fine, order)
    assert np.all(error <= 1e-2), error
    assert np.all(error < graetz(*coarse, order))


D = cases.DUCT


@pytest.mark.parametrize("order,cells", [(1, (32, 16)), (2, (16, 8))])
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v2d_square_duct_uniform_flux_nusselt_number(order, cells, stabilization):
    mesh = cases.duct_mesh(*cells)
    result = solve_conjugate_heat_3d(
        mesh, thermal_conductivity=D["k"], volumetric_heat_capacity=D["rho_c"], prescribed_velocity=cases.duct_velocity,
        prescribed_temperature={"inlet": D["T0"]},
        inward_heat_flux={"walls": D["q"], "outlet": D["k"] * cases.duct_gradient()}, element_order=order,
        stabilization=stabilization)
    assert cases.balance_ok(result)
    nusselt = cases.duct_nusselt(mesh, result, 3e-3)
    assert abs(nusselt / cases.NUSSELT_H2 - 1) <= 1.5e-2, nusselt
