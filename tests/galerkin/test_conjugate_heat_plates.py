# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: fully developed parallel-plate flow with uniform wall flux (V2a, V2b; registered
2026-12-15 before any run).

Water-like fluid between plates 2 mm apart (k 0.6, rho_c 4.18e6, mean speed 0.01 m/s, parabolic profile),
wall flux 1e4 W/m^2 into the fluid; the exact solution is T = 300 + C x + quartic(y) with C = q/(rho_c U_m b),
Nu = 140/17. V2b adds 0.5 mm solid walls (k 200) with the flux on their outer faces; the solid field is linear.
Inlet: the exact temperature; outlet: the exact conductive flux. Meshes ny = 8, 16, 32 (nx = 4 ny).

Asserted here: the registered criteria that were met. Registered, not met (2026-12-15, recorded in
docs/packages/galerkin/conjugate_heat.md and not asserted): the P1 SUPG nodal order (V2a 1.22, V2b 1.22 for the
bound 1.9; SUPG on P1 drops -k lap T from its residual, which the exact quartic does not satisfy), and V2b's
equality of the temperatures with the Navier–Stokes velocity (do-nothing outlet) and with the exact profile
(1.3e-2 of the span for the bound 1e-8: the do-nothing condition of the symmetric-gradient form does not admit
Poiseuille flow at the outlet). The equality with the outlet traction of Poiseuille flow instead is a post hoc
check (added after the results).
"""
from functools import lru_cache

import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
from galerkin.navier_stokes import solve_navier_stokes

P = cases.PLATES
GRADIENT = P["q"] / (P["rho_c"] * P["U_m"] * P["b"])
LEVELS = (8, 16, 32)
NODAL_ORDER = {1: 1.9, 2: 2.9}
NUSSELT_TOLERANCE = {1: 1e-3, 2: 1e-5}


def _prescribed_inlet(mesh, order, conjugate):
    points = cases.dof_coordinates(mesh, order)
    left = np.flatnonzero(np.abs(points[:, 0]) < 1e-15)
    return {int(d): float(cases.plate_temperature(*points[d], conjugate=conjugate)) for d in left}


@lru_cache(maxsize=None)
def plates(ny, order, stabilization):
    mesh = cases.plate_mesh(ny)
    result = solve_conjugate_heat(
        mesh, thermal_conductivity=P["k"], volumetric_heat_capacity=P["rho_c"],
        prescribed_velocity=cases.plate_velocity,
        prescribed_temperature=_prescribed_inlet(mesh, order, False),
        inward_heat_flux={"bottom": P["q"], "top": P["q"], "right": P["k"] * GRADIENT}, element_order=order,
        stabilization=stabilization)
    return mesh, result


def poiseuille_traction(x, y):
    """sigma n on the outlet (n = +x) of the exact flow at zero pressure: (0, mu du/dy)."""
    return np.stack([0 * y, 1e-3 * (-3 * P["U_m"] * y / P["b"]**2)], axis=-1)


@lru_cache(maxsize=None)
def conjugate(ny, order, stabilization, route="exact"):
    mesh = cases.conjugate_plate_mesh(ny)
    if route == "exact":
        flow = cases.plate_velocity
    else:
        traction = {"right_fluid": poiseuille_traction} if route == "poiseuille-outlet" else None
        flow = solve_navier_stokes(region_submesh(mesh, ["fluid"]), mass_density=1000.0, dynamic_viscosity=1e-3,
                                   prescribed_velocity={"left_fluid": cases.plate_velocity, "interface": (0.0, 0.0)},
                                   traction=traction)
    result = solve_conjugate_heat(
        mesh, thermal_conductivity={"solid": P["k_s"], "fluid": P["k"]},
        volumetric_heat_capacity={"solid": 0.0, "fluid": P["rho_c"]}, prescribed_velocity=flow,
        prescribed_temperature=_prescribed_inlet(mesh, order, True),
        inward_heat_flux={"bottom": P["q"], "top": P["q"], "right_fluid": P["k"] * GRADIENT,
                          "right_solid": P["k_s"] * GRADIENT}, element_order=order, stabilization=stabilization)
    return mesh, result


def _errors(mesh, result, conjugate_walls):
    points = cases.dof_coordinates(mesh, result.element_order)
    error = np.abs(result.temperature - cases.plate_temperature(points[:, 0], points[:, 1], conjugate=conjugate_walls))
    interface = np.abs(np.abs(points[:, 1]) - P["b"]) < 1e-15
    return float(error.max()), float(error[interface].max())


def _assert_balance(result):
    (first, first_scale), (second, second_scale) = cases.balance_terms(result)
    assert abs(first) <= 1e-10 * first_scale and abs(second) <= 1e-10 * second_scale     # V3a


@pytest.mark.parametrize("order,stabilization", [(1, "none"), (2, "none"), (2, "supg")])
def test_v2a_uniform_flux_nodal_order(order, stabilization):
    errors = []
    for ny in LEVELS:
        mesh, result = plates(ny, order, stabilization)
        errors.append(_errors(mesh, result, False)[0])
        _assert_balance(result)
    rate = np.log2(errors[-2] / errors[-1])
    assert rate >= NODAL_ORDER[order], (rate, errors)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v2a_nusselt_number_is_140_over_17(order, stabilization):
    mesh, result = plates(LEVELS[-1], order, stabilization)
    nusselt = cases.nusselt(mesh, result, P["L"] / 2, P["b"])
    assert abs(nusselt / cases.NUSSELT_UNIFORM_FLUX - 1) <= NUSSELT_TOLERANCE[order], nusselt


@pytest.mark.parametrize("order,stabilization", [(1, "none"), (2, "none"), (2, "supg")])
def test_v2b_conjugate_walls_nodal_and_interface_order(order, stabilization):
    errors = []
    for ny in LEVELS:
        mesh, result = conjugate(ny, order, stabilization)
        errors.append(_errors(mesh, result, True))
        _assert_balance(result)
    errors = np.array(errors)
    rates = np.log2(errors[-2] / errors[-1])
    assert np.all(rates >= NODAL_ORDER[order]), (rates, errors)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v2b_conjugate_walls_nusselt_number(order, stabilization):
    mesh, result = conjugate(LEVELS[-1], order, stabilization)
    nusselt = cases.nusselt(mesh, result, P["L"] / 2, P["b"])
    assert abs(nusselt / cases.NUSSELT_UNIFORM_FLUX - 1) <= NUSSELT_TOLERANCE[order], nusselt


@pytest.mark.parametrize("order", [1, 2])
def test_v2b_navier_stokes_route_conserves_energy(order):
    _mesh, result = conjugate(16, order, "supg", route="do-nothing")
    _assert_balance(result)
    if order == 1:                                                                              # V3b
        throughput = abs(result.exterior_enthalpy_outflow_per_depth) + sum(
            abs(v) for v in result.outward_enthalpy_flow_per_depth.values())
        assert abs(result.velocity_divergence_heat_rate_per_depth) <= 1e-10 * throughput


@pytest.mark.parametrize("order", [1, 2])
def test_post_hoc_navier_stokes_with_the_poiseuille_outlet_traction_gives_the_exact_profile_s_temperature(order):
    # Post hoc (added after the registered results): the outlet traction of the exact flow removes the
    # do-nothing outlet's deviation, so the NS route reproduces the exact profile's temperatures.
    _mesh, exact = conjugate(16, order, "supg")
    _mesh, ns = conjugate(16, order, "supg", route="poiseuille-outlet")
    assert np.max(np.abs(ns.temperature - exact.temperature)) <= 1e-8 * np.ptp(exact.temperature)
