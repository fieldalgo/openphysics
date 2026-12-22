# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat: experiments on the causes of the criteria not met (registered 2026-12-22 before the
judged runs; docs/packages/galerkin/conjugate_heat.md, "Causes of the criteria not met").

A1 (cause of the P1 SUPG order, V2a/V2b): on the V2a plates, with exact Dirichlet data on the whole boundary, P1
SUPG solves a harmonic and a non-harmonic manufactured solution. Registered rule: confirmed if the last nodal
order is >= 1.9 (harmonic) and <= 1.5 (non-harmonic). Result: 2.08 and 2.08, not decided; the large harmonic
part c x^3 / b^3 dominates both errors. Post hoc (after the result): the V2a error sits on the outlet column, and
with the exact outlet temperature in place of the outlet flux P1 SUPG is nodally exact.

B1 (re-registered with the result known: the post hoc outlet traction of the earlier record): V2b with
galerkin.navier_stokes and the outlet traction of Poiseuille flow; temperatures equal to those with the exact
profile to 1e-8 of the span, P1 and P2.

C1 (cause of V2c-2): V2c-2 reproduced on its own meshes; on nx = 4, 8, 20 with ny = 4, exact Dirichlet data on
the top and bottom make P1 SUPG nodally exact and bounded at every Péclet number, insulated edges do not.

D1 (V6 with level 3, h = 0.125 mm, added; slow): P1 and P2 chip temperature rise within 1% on level 3, and the
ratios over levels 1, 2, 3 (>= 2 P1, >= 3 P2). Registered, not met (in the docs, not asserted): the P2 chip rise
ratio, 2.76 for 3, and the P1 bulk ratio, 0.52 for 2 (differences at rounding). Cause rule (P1 converging from
below): P1 < P2 on every level and the level-3 gap at most half the level-2 gap.
"""
import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
from galerkin.mesh import rectangle_mesh
from galerkin.navier_stokes import solve_navier_stokes
from test_conjugate_heat_chip import observables

P = cases.PLATES
B, K, RHO_C, L = P["b"], P["k"], P["rho_c"], P["L"]
GRADIENT = P["q"] / (RHO_C * P["U_m"] * B)
SWING = 10.0                                                     # c in K


# -- A1 -------------------------------------------------------------------------------------------

def manufactured(harmonic):
    """(T, grad T, lap T) of T_h = 300 + c (x^3 - 3 x y^2) / b^3, plus c (y / b)^4 when not harmonic."""
    extra = 0.0 if harmonic else 1.0

    def T(x, y):
        return 300 + SWING * (x**3 - 3 * x * y**2) / B**3 + extra * SWING * (y / B)**4

    def grad(x, y):
        return np.stack([3 * SWING * (x**2 - y**2) / B**3,
                         -6 * SWING * x * y / B**3 + extra * 4 * SWING * y**3 / B**4], axis=-1)

    def lap(x, y):
        return extra * 12 * SWING * y**2 / B**4

    return T, grad, lap


def source(harmonic):
    """Q = rho_c u . grad T - k lap T at (n, 2) points."""
    _T, grad, lap = manufactured(harmonic)

    def Q(points):
        x, y = points[:, 0], points[:, 1]
        return RHO_C * np.sum(cases.plate_velocity(x, y) * grad(x, y), axis=-1) - K * lap(x, y)

    return Q


def all_dirichlet(ny, harmonic):
    T, _grad, _lap = manufactured(harmonic)
    mesh = cases.plate_mesh(ny)
    nodes = mesh.nodes
    boundary = cases.boundary_dofs(nodes, (0.0, -B), (L, B))
    result = solve_conjugate_heat(
        mesh, thermal_conductivity=K, volumetric_heat_capacity=RHO_C, prescribed_velocity=cases.plate_velocity,
        prescribed_temperature={int(d): float(T(*nodes[d])) for d in boundary}, heat_source_density=source(harmonic),
        element_order=1, stabilization="supg")
    return float(np.max(np.abs(result.temperature - T(nodes[:, 0], nodes[:, 1]))))


@pytest.mark.parametrize("harmonic", [True, False])
def test_a1_the_manufactured_source_is_the_residual_of_the_exact_temperature(harmonic):
    # Central differences of T (step 1 um) against the source, on points over the plate.
    T, _grad, _lap = manufactured(harmonic)
    x, y = np.meshgrid(np.linspace(0.1 * L, 0.9 * L, 9), np.linspace(-0.9 * B, 0.9 * B, 9))
    points = np.column_stack([x.ravel(), y.ravel()])
    px, py = points[:, 0], points[:, 1]
    d = 1e-6
    gx = (T(px + d, py) - T(px - d, py)) / (2 * d)
    gy = (T(px, py + d) - T(px, py - d)) / (2 * d)
    lap = (T(px + d, py) + T(px - d, py) + T(px, py + d) + T(px, py - d) - 4 * T(px, py)) / d**2
    advection = RHO_C * np.sum(cases.plate_velocity(px, py) * np.column_stack([gx, gy]), axis=-1)
    expected = advection - K * lap
    scale = 1e-7 * np.max(np.abs(advection)) + 1e-3 * np.max(np.abs(K * lap))
    assert np.max(np.abs(source(harmonic)(points) - expected)) <= scale


def test_a1_p1_supg_order_with_exact_dirichlet_data():
    errors = {harmonic: [all_dirichlet(ny, harmonic) for ny in (8, 16, 32)] for harmonic in (True, False)}
    order = {harmonic: np.log2(e[1] / e[2]) for harmonic, e in errors.items()}
    assert order[True] >= 1.9, errors                                                 # the rule's harmonic clause
    # The rule's non-harmonic clause (<= 1.5) was not met (2.08): not asserted. Measured: the quartic part adds
    # nothing to the error, which is the harmonic case's to 1e-9.
    assert np.allclose(errors[False], errors[True], rtol=1e-9, atol=0.0), errors


def test_post_hoc_v2a_p1_supg_is_nodally_exact_with_the_exact_outlet_temperature():
    # Post hoc (after A1): V2a with the exact temperature on the inlet and the outlet, flux on the walls.
    mesh = cases.plate_mesh(16)
    nodes = mesh.nodes
    ends = np.flatnonzero((np.abs(nodes[:, 0]) < 1e-15) | (np.abs(nodes[:, 0] - L) < 1e-15))
    result = solve_conjugate_heat(
        mesh, thermal_conductivity=K, volumetric_heat_capacity=RHO_C, prescribed_velocity=cases.plate_velocity,
        prescribed_temperature={int(d): float(cases.plate_temperature(*nodes[d])) for d in ends},
        inward_heat_flux={"bottom": P["q"], "top": P["q"]}, element_order=1, stabilization="supg")
    exact = cases.plate_temperature(nodes[:, 0], nodes[:, 1])
    assert np.max(np.abs(result.temperature - exact)) <= 1e-12 * np.ptp(exact)


# -- B1 -------------------------------------------------------------------------------------------

def outlet_traction(x, y):
    """sigma n on the outlet (n = +x) of the exact Poiseuille flow, the pressure zero there: (0, mu dU/dy)."""
    return np.stack([0 * y, 1e-3 * (-3 * P["U_m"] * y / B**2)], axis=-1)


def v2b(order, flow):
    mesh = cases.conjugate_plate_mesh(16)
    points = cases.dof_coordinates(mesh, order)
    inlet = np.flatnonzero(np.abs(points[:, 0]) < 1e-15)
    return solve_conjugate_heat(
        mesh, thermal_conductivity={"solid": P["k_s"], "fluid": K},
        volumetric_heat_capacity={"solid": 0.0, "fluid": RHO_C}, prescribed_velocity=flow,
        prescribed_temperature={int(d): float(cases.plate_temperature(*points[d], conjugate=True)) for d in inlet},
        inward_heat_flux={"bottom": P["q"], "top": P["q"], "right_fluid": K * GRADIENT,
                          "right_solid": P["k_s"] * GRADIENT}, element_order=order)


@pytest.mark.parametrize("order", [1, 2])
def test_b1_navier_stokes_with_the_poiseuille_outlet_traction_equals_the_exact_profile(order):
    mesh = cases.conjugate_plate_mesh(16)
    flow = solve_navier_stokes(region_submesh(mesh, ["fluid"]), mass_density=1000.0, dynamic_viscosity=1e-3,
                               prescribed_velocity={"left_fluid": cases.plate_velocity, "interface": (0.0, 0.0)},
                               traction={"right_fluid": outlet_traction})
    exact = v2b(order, cases.plate_velocity)
    assert np.max(np.abs(v2b(order, flow).temperature - exact.temperature)) <= 1e-8 * np.ptp(exact.temperature)


# -- C1 -------------------------------------------------------------------------------------------

PECLET = (1.0, 10.0, 100.0, 200.0)
COLUMNS = (4, 8, 20)


def exponential(peclet, x):
    return (np.exp(peclet * (x - 1)) - np.exp(-peclet)) / (1 - np.exp(-peclet))


def v2c(peclet, nx, ny, edges):
    """(largest nodal error, min T, max T) of P1 SUPG on rectangle_mesh(1, 0.25, nx, ny)."""
    mesh = rectangle_mesh(1.0, 0.25, nx, ny)
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    prescribed = {"left": 0.0, "right": 1.0}
    if edges == "dirichlet":
        on = np.flatnonzero((np.abs(y) < 1e-12) | (np.abs(y - 0.25) < 1e-12))
        prescribed.update({int(d): float(exponential(peclet, x[d])) for d in on})
    result = solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                  prescribed_velocity=(peclet, 0.0), prescribed_temperature=prescribed,
                                  element_order=1, stabilization="supg")
    T = result.temperature
    return float(np.max(np.abs(T - exponential(peclet, x)))), float(T.min()), float(T.max())


def meets_v2c2(error, low, high):
    return error <= 1e-9 and low >= -1e-10 and high <= 1 + 1e-10


@pytest.mark.parametrize("nx", COLUMNS)
def test_c1_dirichlet_edges_make_p1_supg_nodally_exact_and_insulated_edges_do_not(nx):
    for peclet in PECLET:
        dirichlet = v2c(peclet, nx, 4, "dirichlet")
        insulated = v2c(peclet, nx, 4, "insulated")
        assert meets_v2c2(*dirichlet), (peclet, dirichlet)
        assert not meets_v2c2(*insulated), (peclet, insulated)


def test_c1_reproduces_the_v2c2_record_on_its_own_meshes():
    runs = [v2c(peclet, nx, max(nx // 4, 1), "insulated") for peclet in PECLET for nx in COLUMNS]
    errors = [run[0] for run in runs]
    assert min(errors) == pytest.approx(3.1e-5, rel=0.02) and max(errors) == pytest.approx(0.23, rel=0.02)
    assert min(run[1] for run in runs) == pytest.approx(-0.18, rel=0.02)


# -- D1 -------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_d1_the_2d_chip_with_level_3():
    C = cases.CHIP
    values = {}
    for level in (0, 1, 2, 3):
        mesh = cases.chip_mesh(level)
        flow = solve_navier_stokes(region_submesh(mesh, ["fluid"]), mass_density=C["rho"], dynamic_viscosity=C["mu"],
                                   prescribed_velocity={"left": cases.chip_inflow, "bottom": (0.0, 0.0),
                                                        "top": (0.0, 0.0), "interface": (0.0, 0.0)})
        for order in (1, 2):
            values[level, order] = observables(mesh, solve_conjugate_heat(
                mesh, thermal_conductivity={"fluid": C["k"], "chip": C["k_chip"]},
                volumetric_heat_capacity={"fluid": C["rho_c"], "chip": 0.0}, prescribed_velocity=flow,
                prescribed_temperature={"left": C["T_in"]}, heat_source_density={"fluid": 0.0, "chip": C["Q"]},
                element_order=order))
    chip = {order: np.array([values[level, order][0] for level in (0, 1, 2, 3)]) for order in (1, 2)}
    bulk = {order: np.array([values[level, order][1] for level in (0, 1, 2, 3)]) for order in (1, 2)}
    gap = np.abs(chip[1] - chip[2]) / chip[2]
    assert gap[3] <= 1e-2, gap                                                              # the 1% criterion
    chip1 = np.abs(np.diff(chip[1][1:]))                                    # levels 1-2 and 2-3
    bulk2 = np.abs(np.diff(bulk[2][1:]))
    assert chip1[0] >= 2 * chip1[1], chip[1]
    assert bulk2[0] >= 3 * bulk2[1], bulk[2]
    # Not asserted (registered, not met): the P2 chip ratio over levels 1-3 (2.76 for 3) and the P1 bulk ratio
    # (0.52 for 2; its differences, 2.3e-12 and 4.5e-12 K, are rounding). Measured: P1 bulk equal on levels 1-3.
    assert np.ptp(bulk[1][1:]) <= 1e-11 * bulk[1][1], bulk[1]
    # Cause rule:
    assert np.all(chip[1] < chip[2]) and gap[3] <= gap[2] / 2, (chip, gap)
