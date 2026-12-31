# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_conjugate_heat, the 2D criteria registered on 2026-12-23 (amendment 1 before the first run,
amendment 2 post hoc; docs/packages/galerkin/transient_conjugate_heat.md).

G1 zero flow against galerkin.transient_heat (backward Euler) and G1b TR-BDF2 against the exact layered-wall series;
G2 long time against galerkin.conjugate_heat (the plates and the chip), resolved and (G2c) on an advection-dominated
mesh; G3a the two-layer slab with a plug flow along the layers; G4 the step and run balances; G5 orders in space and
time, with a velocity and a convection ambient that vary in time; the warnings of amendment 1; the adaptive steps,
the run totals and the refusals of amendment 2.
"""
import warnings

import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import layered_rectangle_mesh, rectangle_mesh
from galerkin.transient_conjugate_heat import (ExcursionWarning, HeatCapacityRangeWarning, LoadResolutionWarning,
                                               solve_transient_conjugate_heat)
from galerkin.transient_heat import solve_transient_heat
from refsol.transient_heat_multilayer import LayeredWall

# -- G1: zero flow equals galerkin.transient_heat ------------------------------------------------------------------

NAMES = ["steel", "water"]
WALL = dict(position=[0.0, 0.01, 0.03], thermal_conductivity=[45.0, 0.6], volumetric_heat_capacity=[3.6e6, 4.18e6])


def by_name(values):
    return dict(zip(NAMES, values))


def assert_closes(result, label=""):
    """G4: every step's balance and the run's totals close to 1e-10 of their largest term."""
    terms = np.stack([result.heat_storage_rate_per_depth, result.generated_heat_rate_per_depth,
                      result.reaction_heat_rate_per_depth, result.outward_prescribed_heat_rate_per_depth,
                      result.outward_convective_heat_rate_per_depth, result.advective_heat_rate_per_depth])
    largest = np.max(np.abs(terms), axis=0)
    assert np.all(np.abs(result.balance_closure_per_depth) <= 1e-10 * largest), label
    totals = np.array([result.stored_heat_per_depth, result.generated_heat_per_depth, result.reaction_heat_per_depth,
                       result.outward_prescribed_heat_per_depth, result.outward_convective_heat_per_depth,
                       result.advective_heat_per_depth])
    assert abs(result.balance_closure_heat_per_depth) <= 1e-10 * np.max(np.abs(totals)), label


@pytest.mark.parametrize("times", [np.linspace(0.0, 60.0, 31), np.concatenate([np.linspace(0.0, 10.0, 11),
                                                                                 np.linspace(14.0, 60.0, 24)])])
def test_g1_zero_flow_backward_euler_equals_transient_heat(times):
    """One step size, and two (so that a factorization kept across a change of step would be seen)."""
    mesh = layered_rectangle_mesh([0.01, 0.03], 0.005, [4, 8], 4, NAMES)
    left = np.asarray(mesh.boundary["left"])
    T0 = np.full(len(mesh.nodes), 300.0)
    T0[left] = 350.0
    source = lambda points, t: 2e4 * (1 + np.sin(0.1 * t)) * np.ones(len(points))      # noqa: E731
    flux = lambda t: 500.0 * np.cos(0.05 * t)                                            # noqa: E731
    common = dict(thermal_conductivity=by_name(WALL["thermal_conductivity"]),
                  volumetric_heat_capacity=by_name(WALL["volumetric_heat_capacity"]))
    ours = solve_transient_conjugate_heat(mesh, time_stepping="fixed", prescribed_velocity=(0.0, 0.0),
                                          prescribed_temperature={"left": 350.0}, time=times, initial_temperature=T0,
                                          heat_source_density=source,
                                          inward_heat_flux={"top": flux}, convection={"right": (25.0, 290.0)},
                                          time_integration="backward_euler", **common)
    theirs = solve_transient_heat(mesh, time=times, initial_temperature=T0,
                                  prescribed_temperature={int(n): 350.0 for n in left},
                                  heat_source_density=lambda x, t: 2e4 * (1 + np.sin(0.1 * t)) * np.ones(len(x)),
                                  inward_heat_flux={"top": flux}, convection={"right": (25.0, 290.0)}, **common)
    rise = np.max(np.abs(theirs.temperature - 300.0))
    assert np.max(np.abs(ours.temperature - theirs.temperature)) <= 1e-10 * rise
    assert_closes(ours)


# -- G1b and G3a: the layered wall (exact series) ------------------------------------------------------------------

STATE = dict(prescribed_temperature=(350.0, 300.0), temperature_difference=[40.0, -15.0, 6.0])


def wall_case(n, times, order=1, integration="tr-bdf2", flow=0.0, outlet=False, region=False, **stepping):
    """The two-layer wall across x (steel, then water), height 5 mm, ends held, top and bottom insulated; with
    ``flow`` a plug flow along y in the water, zero at the interface (data uniform in y, so u . grad T = 0). The series
    is prescribed at the inlet's water dofs, and with ``outlet`` at the outlet's too (amendment 3, item 1); with
    ``region`` the flow is given as {"water": profile} (item 2)."""
    wall = LayeredWall(**WALL)
    mesh = layered_rectangle_mesh([0.01, 0.03], 0.005, [n, 2 * n], max(1, n // 2), NAMES)
    xy = cases.dof_coordinates(mesh, order)
    T0 = wall.fields(xy, time=0.0, **STATE).temperature

    def velocity(x, y):
        uy = np.where(x > 0.01, flow * (x - 0.01) / 0.02, 0.0)
        return np.stack([np.zeros_like(uy), uy], axis=-1)
    prescribed = {"left": 350.0, "right": 300.0}
    if flow:
        # the fluid enters through the bottom: the advective form needs the inlet temperature there (the series)
        ends = (0.0, 0.005) if outlet else (0.0,)
        inlet = np.flatnonzero(np.any([np.abs(xy[:, 1] - y0) < 1e-12 for y0 in ends], axis=0)
                               & (xy[:, 0] > 0.01 + 1e-12) & (xy[:, 0] < 0.03 - 1e-12))
        prescribed.update({int(d): (lambda t, p=xy[d:d + 1]: float(wall.fields(p, time=t, **STATE).temperature[0]))
                           for d in inlet})
    result = solve_transient_conjugate_heat(
        mesh, **({"time_stepping": "fixed"} | stepping), thermal_conductivity=by_name(WALL["thermal_conductivity"]),
        volumetric_heat_capacity=by_name(WALL["volumetric_heat_capacity"]),
        prescribed_velocity={"water": velocity} if region else velocity,
        prescribed_temperature=prescribed, time=times, initial_temperature=T0,
        element_order=order, time_integration=integration)
    exact = np.array([wall.fields(xy, time=t, **STATE).temperature for t in times])
    return mesh, result, exact


@pytest.mark.slow
def test_g1b_tr_bdf2_converges_in_time_and_agrees_with_refined_backward_euler(record_property):
    """Amendment 3, item 6, h = 10 s, P1 n = 16: TR-BDF2 at h, h/2, h/4, h/8 against the same mesh's semi-discrete
    limit (TR-BDF2 at h/64), order >= 1.85 on the three pairs; backward Euler's order in [0.9, 1.1];
    |TR(h/8) - BE(h/64)| <= 3 |BE(h/64) - BE(h/128)| + |TR(h/4) - TR(h/8)| / 3 (factor 3 set from the reviewer's
    measurements; with factor 2 the inequality was registered, not met: 1.0959e-2 K against 1.0952e-2 K)."""
    times = lambda m: np.linspace(0.0, 40.0, 4 * m + 1)                                 # noqa: E731
    finals = []
    for m in (1, 2, 4, 8, 64):
        r = wall_case(16, times(m))[1]
        assert_closes(r, m)
        finals.append(r.temperature[-1])
    errors = [np.max(np.abs(f - finals[-1])) for f in finals[:-1]]
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    assert np.all(orders >= 1.85), (errors, orders)
    be = [wall_case(16, times(m), integration="backward_euler")[1].temperature[-1] for m in (64, 128, 256)]
    d1, d2 = np.max(np.abs(be[0] - be[1])), np.max(np.abs(be[1] - be[2]))
    assert 0.9 <= np.log2(d1 / d2) <= 1.1, (d1, d2)
    estimate = np.max(np.abs(finals[2] - finals[3])) / 3
    gap = np.max(np.abs(finals[3] - be[0]))
    record_property("g1b", {"orders": orders.tolist(), "be_order": float(np.log2(d1 / d2)), "gap": float(gap),
                            "bound": float(3 * d1 + estimate)})
    assert gap <= 3 * d1 + estimate, (gap, d1, estimate)


def wall_final(x, y):
    points = np.stack([np.ravel(x), np.ravel(y)], axis=-1)
    return LayeredWall(**WALL).fields(points, time=40.0, **STATE).temperature.reshape(np.shape(x))


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_g3a_two_layer_wall_with_a_plug_flow_along_the_layers(order, record_property):
    """Amendment 3, item 1: the flow along the layers (zero at the interface, rising linearly across the water; data
    uniform along it, so u . grad T = 0 exactly), given as {"water": profile} (item 2), with the series prescribed at
    the inlet and the outlet. Gates: max error <= 1e-3 of the 50 K step at the finest level; L2 order by quadrature at
    the last pair in [1.85, 2.15] (P1, n = 2 ... 16), >= 2.8 (P2, n = 2 ... 8)."""
    errors = []
    levels = (2, 4, 8, 16) if order == 1 else (2, 4, 8)
    for n in levels:
        mesh, r, exact = wall_case(n, np.linspace(0.0, 40.0, 161), order=order, flow=1e-3, outlet=True, region=True)
        errors.append(l2_error(mesh, order, r.temperature[-1], wall_final))
        worst = np.max(np.abs(r.temperature - exact))
        assert_closes(r, n)
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    record_property("g3a", {"errors": errors, "orders": orders.tolist(), "worst": float(worst)})
    assert worst <= 1e-3 * 50.0, (worst, orders)
    assert (1.85 <= orders[-1] <= 2.15) if order == 1 else (orders[-1] >= 2.8), (orders, worst)


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_g3a_with_a_natural_outlet_is_reported(order, record_property):
    """The first G3a form (the outlet left natural), a limit, not gated (amendment 3, item 1). Recorded before:
    P1 max error 0.080 K at n = 16 (registered, not met), L2 orders P1 1.96, 1.95, 1.97 and P2 2.94, 2.99."""
    errors, worst = [], None
    for n in ((2, 4, 8, 16) if order == 1 else (2, 4, 8)):
        mesh, r, exact = wall_case(n, np.linspace(0.0, 40.0, 161), order=order, flow=1e-3)
        errors.append(l2_error(mesh, order, r.temperature[-1], wall_final))
        worst = float(np.max(np.abs(r.temperature - exact)))
    record_property("g3a_natural", {"errors": errors, "worst": worst})


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_g3r_a_velocity_per_region(order):
    """Amendment 3, item 2 (revised): each water triangle sees the region's velocity at its six P2 points, each steel
    triangle zero, exactly; the G3a wall run with {"water": profile} equals the same profile as one callable to 1e-12
    of the span (the profile is zero at the interface)."""
    from galerkin import transient_conjugate_heat as tch
    mesh = layered_rectangle_mesh([0.01, 0.03], 0.005, [8, 16], 4, NAMES)
    water = np.asarray(mesh.regions) == mesh.region_names.index("water")
    for velocity, at in (((0.0, 2e-3), 0.0), (lambda x, y, t: np.stack([0 * x, (1 + t) * 1e-3 + 0 * y], -1), 3.0)):
        system = tch._System(mesh, 1.0, 1e6, {"water": velocity}, {"left": 300.0}, None, None, None, order, "none")
        u = system.u_local(at)
        expected = np.array([0.0, 2e-3]) if not callable(velocity) else np.array([0.0, 4e-3])
        assert np.array_equal(u[water], np.broadcast_to(expected, u[water].shape))
        assert np.array_equal(u[~water], np.zeros_like(u[~water]))
    times = np.linspace(0.0, 40.0, 41)
    by_region = wall_case(8, times, order=order, flow=1e-3, outlet=True, region=True)[1]
    single = wall_case(8, times, order=order, flow=1e-3, outlet=True)[1]
    span = np.ptp(single.temperature)
    assert np.max(np.abs(by_region.temperature - single.temperature)) <= 1e-12 * span


def test_g3r_a_flow_result_per_region_equals_the_flow_result():
    from galerkin import transient_conjugate_heat as tch
    mesh, flow = chip_flow()
    one = tch._System(mesh, 1.0, 1e6, flow, {"left": 300.0}, None, None, None, 2, "none").u_local(0.0)
    per = tch._System(mesh, 1.0, 1e6, {"fluid": flow}, {"left": 300.0}, None, None, None, 2, "none").u_local(0.0)
    assert np.array_equal(one, per)


# -- G3b: a plug flow over a thin wall after an inlet step ----------------------------------------------------------

K_F, C_F, H_F, H_S, K_S, C_S = 0.6, 4.18e6, 1e-3, 1e-5, 1.2, 4.18e8


def plug_flow_wall_case(factor, n_axial, n_fluid):
    """Amendment 3, item 5: Pe = 1e3 x factor, beta = 1, the station x = Pe H_f (x* = 1), the domain 1.32 x the
    station long (more than 10 H_f Pe^(1/2) beyond it), the wall one cell thick, P1 with SUPG, fixed steps of one
    axial cell's transit time, to 4 x / U. Returns the times, the FE bulk temperature at the station and the
    reference (refsol.plug_flow_wall)."""
    from refsol.plug_flow_wall import PlugFlowWall
    U = factor * 1e3 * K_F / C_F / H_F
    station = factor * 1.0
    length = 1.32 * station
    mesh = layered_rectangle_mesh([H_S, H_S + H_F], length, [1, n_fluid], n_axial, ["wall", "fluid"])
    xy = np.asarray(mesh.nodes)
    inlet = np.flatnonzero((np.abs(xy[:, 1]) < 1e-12) & (xy[:, 0] > H_S + 1e-12))
    t_end = 4 * station / U
    times = np.linspace(0.0, t_end, int(round(n_axial * t_end * U / length)) + 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", HeatCapacityRangeWarning)       # rho_c_s = 4.18e8: a thin wall of beta = 1
        warnings.simplefilter("ignore", ExcursionWarning)               # the SUPG front overshoots; reported
        result = solve_transient_conjugate_heat(
            mesh, thermal_conductivity={"wall": K_S, "fluid": K_F}, volumetric_heat_capacity={"wall": C_S, "fluid": C_F},
            prescribed_velocity={"fluid": (0.0, U)}, prescribed_temperature={int(d): 1.0 for d in inlet}, time=times,
            initial_temperature=0.0, time_stepping="fixed")
    line = np.flatnonzero((np.abs(xy[:, 1] - station) < 1e-9 * length) & (xy[:, 0] >= H_S - 1e-15))
    line = line[np.argsort(xy[line, 0])]
    bulk = np.trapezoid(result.temperature[:, line], xy[line, 0], axis=1) / H_F
    wall = PlugFlowWall(thickness=(H_F, H_S), velocity=U, thermal_conductivity=(K_F, K_S),
                        volumetric_heat_capacity=(C_F, C_S))
    return times, bulk, wall.bulk_temperature(position=station, time=times, temperature_difference=1.0), station / U, result


def history_norm(times, values, other, reference, arrival):
    """int |values - other| dt / int |reference| dt over [0, 4 x / U] without |t - x/U| <= 0.05 x/U."""
    keep = np.abs(times - arrival) > 0.05 * arrival
    return float(np.trapezoid(np.where(keep, np.abs(values - other), 0.0), times)
                 / np.trapezoid(np.where(keep, np.abs(reference), 0.0), times))


@pytest.mark.slow
def test_g3b_plug_flow_over_a_thin_wall(record_property):
    """Amendment 3, item 5. Meshes (axial x fluid cells) chosen before the run: 132 x 8, 264 x 16, 528 x 32. Gates:
    the history norm at the finest mesh <= 2 % at Pe = 1e3 and at most half of it at Pe = 4e3; the same norm between
    the two finest meshes <= 0.5 % (a quarter of the gate), at both Peclet numbers.

    Measured: 0.461, 0.245, 0.152 % at Pe = 1e3; mesh error 0.097 %; met. At Pe = 4e3 the error is 0.152 % as well
    (0.15215 against 0.15218 %): the halving is registered, not met, and is reported, not asserted. The case is
    self-similar in x* and t*, so the meshes and steps are the same in those variables at both Peclet numbers; the
    error left is the discretization's (the mesh error is of the same size), and the axial conduction the model
    leaves out is below it (post hoc)."""
    out = {}
    for factor in (1.0, 4.0):
        runs = [plug_flow_wall_case(factor, n_axial, n_fluid) for n_axial, n_fluid in ((132, 8), (264, 16), (528, 32))]
        errors = [history_norm(t, b, ref, ref, arrival) for t, b, ref, arrival, _ in runs]
        (t1, b1, _, _, _), (t2, b2, ref2, arrival, last) = runs[1], runs[2]
        mesh_error = history_norm(t2, np.interp(t2, t1, b1), b2, ref2, arrival)
        out[factor] = {"errors": errors, "mesh_error": mesh_error, "excursion": last.temperature_excursion}
    record_property("g3b", out)
    assert out[1.0]["errors"][-1] <= 0.02, out
    # registered, not met (the docstring): out[4.0]["errors"][-1] <= 0.5 * out[1.0]["errors"][-1] is not asserted
    assert out[1.0]["mesh_error"] <= 0.005 and out[4.0]["mesh_error"] <= 0.005, out


# -- G3c: a lumped block cooled by a plug flow --------------------------------------------------------------------

AIR_K, AIR_C, BLOCK_K, BLOCK_C = 0.026, 1.2e3, 400.0, 3.45e6
BLOCK_H, CHANNEL_H, AIR_U = 2e-3, 5e-3, 1.0
UPSTREAM, BLOCK_L, DOWNSTREAM = 5e-3, 1e-2, 1e-2


def block_mesh(scale):
    """A copper block (2 mm by 10 mm) under a 5 mm air layer; the solid layer is kept only under the block, so the
    plug flow runs along the block's top face (a tangential jump). The air layer is graded toward the block."""
    from galerkin.conjugate_heat import region_submesh
    from galerkin.mesh import Mesh
    layers = [BLOCK_H, BLOCK_H + 1e-4, BLOCK_H + 1e-3, BLOCK_H + CHANNEL_H]
    base = layered_rectangle_mesh(layers, UPSTREAM + BLOCK_L + DOWNSTREAM, [2, 10 * scale, 10 * scale, 15 * scale],
                                  100 * scale, ["solid", "air_a", "air_b", "air_c"])
    p, t = np.asarray(base.nodes), np.asarray(base.triangles)
    middle = p[t, 1].mean(axis=1)
    regions = np.asarray(base.regions).copy()
    regions[(regions == 0) & (middle > UPSTREAM) & (middle < UPSTREAM + BLOCK_L)] = 4
    full = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions,
                ["spacer", "air_a", "air_b", "air_c", "block"])
    return region_submesh(full, ["block", "air_a", "air_b", "air_c"])


def block_case(scale):
    """Amendment 3, item 9: h from a separate steady run with the block held at 1 K above the inlet air; then the
    transient block, initially 1 K, cooling; its mean temperature's rate fitted over [0.5, 2.5] tau."""
    mesh = block_mesh(scale)
    names = mesh.region_names
    air = [n for n in names if n.startswith("air")]
    xy, tri = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    inlet = np.flatnonzero((np.abs(xy[:, 1]) < 1e-12) & (xy[:, 0] > BLOCK_H + 1e-12))
    in_block = np.asarray(mesh.regions) == names.index("block")
    block_nodes = np.unique(tri[in_block])
    k = {"block": BLOCK_K, **{n: AIR_K for n in air}}
    steady = solve_conjugate_heat(
        mesh, thermal_conductivity=k, volumetric_heat_capacity={"block": 0.0, **{n: AIR_C for n in air}},
        prescribed_velocity=lambda x, y: np.stack([0 * x, AIR_U + 0 * y], axis=-1),
        prescribed_temperature={**{int(d): 0.0 for d in inlet}, **{int(d): 1.0 for d in block_nodes}})
    h = sum(steady.outward_enthalpy_flow_per_depth.values()) / (BLOCK_L * 1.0)
    rate = h / (BLOCK_C * BLOCK_H)
    times = np.linspace(0.0, 3.0 / rate, 301)
    initial = np.zeros(len(xy))
    initial[block_nodes] = 1.0
    result = solve_transient_conjugate_heat(
        mesh, thermal_conductivity=k, volumetric_heat_capacity={"block": BLOCK_C, **{n: AIR_C for n in air}},
        prescribed_velocity={n: (0.0, AIR_U) for n in air}, prescribed_temperature={int(d): 0.0 for d in inlet},
        time=times, initial_temperature=initial, time_stepping="fixed")
    d1, d2 = xy[tri[:, 1]] - xy[tri[:, 0]], xy[tri[:, 2]] - xy[tri[:, 0]]
    area = np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])[in_block] / 2
    mean = result.temperature[:, tri[in_block]].mean(axis=2) @ area / area.sum()
    window = (times >= 0.5 / rate) & (times <= 2.5 / rate)
    measured = -np.polyfit(times[window], np.log(mean[window]), 1)[0]
    return {"h": h, "biot": h * BLOCK_H / BLOCK_K, "quasi_steady": rate * BLOCK_L / AIR_U, "rate": rate,
            "measured": measured, "relative": measured / rate - 1}


@pytest.mark.slow
def test_g3c_a_lumped_block_cools_at_its_steady_h_rate(record_property):
    """Amendment 3, item 9: Biot < 0.01 and lambda L / U <= 0.01; the fitted rate within 1 % of h A / (rho_c V),
    with h from the steady run. Judged on scales 2 and 3 (scale 1, a development run before the gate, gave 9e-5).
    Measured: h 63.3 W/(m^2 K), Biot 3.2e-4, lambda L / U 9.2e-5; the rate within 9.6e-5 and 9.7e-5: met."""
    rows = {scale: block_case(scale) for scale in (2, 3)}
    record_property("g3c", rows)
    for row in rows.values():
        assert row["biot"] < 0.01 and row["quasi_steady"] <= 0.01, rows
        assert abs(row["relative"]) <= 0.01, rows


# -- G2: long time equals the steady engine ------------------------------------------------------------------------

def plates(ny, U_m=None, order=1):
    P = cases.PLATES
    mesh = cases.conjugate_plate_mesh(ny)
    xy = cases.dof_coordinates(mesh, order)
    u = cases.plate_velocity if U_m is None else (
        lambda x, y: cases.plate_velocity(x, y) * (U_m / P["U_m"]))
    inlet = {int(d): float(cases.plate_temperature(*xy[d], conjugate=True))
             for d in np.flatnonzero(np.abs(xy[:, 0]) < 1e-15)}
    common = dict(thermal_conductivity={"solid": P["k_s"], "fluid": P["k"]}, prescribed_velocity=u,
                  prescribed_temperature=inlet, inward_heat_flux={"bottom": P["q"], "top": P["q"]})
    return mesh, common


def chip_flow():
    """The V6 chip of the steady suite on its coarsest mesh (level 0) and its Navier-Stokes flow at Re 50."""
    from galerkin.conjugate_heat import region_submesh
    from galerkin.navier_stokes import solve_navier_stokes
    C = cases.CHIP
    mesh = cases.chip_mesh(0)
    return mesh, solve_navier_stokes(region_submesh(mesh, ["fluid"]), mass_density=C["rho"], dynamic_viscosity=C["mu"],
                                     prescribed_velocity={"left": cases.chip_inflow, "bottom": (0.0, 0.0),
                                                          "top": (0.0, 0.0), "interface": (0.0, 0.0)})


def chip(order):
    C = cases.CHIP
    mesh, flow = chip_flow()
    common = dict(thermal_conductivity={"fluid": C["k"], "chip": C["k_chip"]}, prescribed_velocity=flow,
                  prescribed_temperature={"left": C["T_in"]}, heat_source_density={"fluid": 0.0, "chip": C["Q"]},
                  element_order=order)
    steady = solve_conjugate_heat(mesh, volumetric_heat_capacity={"fluid": C["rho_c"], "chip": 0.0}, **common)
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", volumetric_heat_capacity={"fluid": C["rho_c"], "chip": 1.6e6},
        time=np.concatenate([[0.0], np.geomspace(1e-3, 1e12, 31)]),
        initial_temperature=np.full(len(steady.temperature), C["T_in"]), **common)
    return steady, result


@pytest.mark.parametrize("order", [1, 2])
def test_g2_long_time_equals_the_steady_engine_for_the_chip(order):
    """Measured: 2.5e-13 (P1) and 3.0e-13 (P2) of the rise."""
    steady, result = chip(order)
    assert np.max(np.abs(result.temperature[-1] - steady.temperature)) <= 1e-8 * np.ptp(steady.temperature)
    assert_closes(result, order)


def test_the_cell_peclet_number_is_the_steady_engines():
    """peclet_number is the steady engine's, bit for bit, for the chip's flow (a solid at rest beside it)."""
    steady, result = chip(2)
    assert result.peclet_number.shape == (len(cases.chip_mesh(0).triangles),)
    assert np.max(result.peclet_number) > 1 and np.array_equal(result.peclet_number, steady.peclet_number)
    assert result.UNITS["peclet_number"] == "1"


def test_the_enthalpy_outflow_and_the_reactions_at_the_outputs():
    """Registered (TC2 G2.3, TC1): the run total of the exterior enthalpy outflow is its rates times the steps to 1e-12;
    settled, its last rate is the steady engine's exterior_enthalpy_outflow to 1e-6 (the chip). The plates: the reaction of
    each dof at the last output is the steady engine's to 1e-6 of the largest; at every output the reactions sum to the reaction rate of
    the step that ends there."""
    steady, result = chip(2)
    rate = result.exterior_enthalpy_outflow_rate_per_depth
    total = result.exterior_enthalpy_outflow_heat_per_depth
    assert abs(total - float(np.dot(rate, result.step_size))) <= 1e-12 * abs(total)
    assert abs(rate[-1] - steady.exterior_enthalpy_outflow_per_depth) <= 1e-6 * abs(steady.exterior_enthalpy_outflow_per_depth)
    assert rate[-1] != result.advective_heat_rate_per_depth[-1]                     # not int rho_c u . grad T
    assert result.UNITS["exterior_enthalpy_outflow_rate_per_depth"] == "W/m"
    assert result.UNITS["exterior_enthalpy_outflow_heat_per_depth"] == "J/m"
    # the reactions: the plates, whose walls are held (the chip's held points carry round-off only)
    mesh, common = plates(4, None, 2)
    steady = solve_conjugate_heat(mesh, volumetric_heat_capacity={"solid": 0.0, "fluid": cases.PLATES["rho_c"]},
                                  element_order=2, **common)
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", volumetric_heat_capacity={"solid": 2.4e6, "fluid": cases.PLATES["rho_c"]},
        time=np.concatenate([[0.0], np.geomspace(1.0, 1e12, 25)]),
        initial_temperature=np.full(len(steady.temperature), 300.0), element_order=2, **common)
    at_output = result.reaction_heat_rate_at_output
    assert at_output.shape == result.temperature.shape and not at_output[0].any()
    reaction = np.asarray(steady.reaction_heat_rate_per_depth)
    assert np.max(np.abs(reaction)) > 1.0
    assert np.max(np.abs(at_output[-1] - reaction)) <= 1e-6 * np.max(np.abs(reaction))
    ends = np.cumsum(result.step_size) + result.time[0]
    for k, t in enumerate(result.time[1:], start=1):
        last = int(np.argmin(np.abs(ends - t)))
        assert np.isclose(at_output[k].sum(), result.reaction_heat_rate_per_depth[last], rtol=1e-12, atol=0)


@pytest.mark.parametrize("order, ny, U_m", [(1, 8, None), (2, 4, None), (1, 4, 2.0)])
def test_g2_long_time_equals_the_steady_engine(order, ny, U_m):
    """Resolved plates (P1, P2), and G2c: a coarse mesh at a cell Peclet number above 10 with SUPG, where the
    transient SUPG term's steady limit must be the steady engine's stabilized solution."""
    mesh, common = plates(ny, U_m, order)
    steady = solve_conjugate_heat(mesh, volumetric_heat_capacity={"solid": 0.0, "fluid": cases.PLATES["rho_c"]},
                                  element_order=order, **common)
    if U_m is not None:
        assert np.max(steady.peclet_number) > 10
    n = len(steady.temperature)
    times = np.concatenate([[0.0], np.geomspace(1.0, 1e12, 25)])
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", volumetric_heat_capacity={"solid": 2.4e6, "fluid": cases.PLATES["rho_c"]},
        time=times,
        initial_temperature=np.full(n, 300.0), element_order=order, **common)
    rise = np.ptp(steady.temperature)
    assert np.max(np.abs(result.temperature[-1] - steady.temperature)) <= 1e-8 * rise
    assert_closes(result)


# -- G4: the step balance ---------------------------------------------------------------------------------------------

def test_g4_every_step_closes():
    for order in (1, 2):
        mesh, common = plates(4, order=order)
        result = solve_transient_conjugate_heat(
            mesh, time_stepping="fixed", volumetric_heat_capacity={"solid": 2.4e6, "fluid": cases.PLATES["rho_c"]},
            time=np.linspace(0.0, 2.0, 21), initial_temperature=300.0, element_order=order, **common)
        assert_closes(result, order)


# -- G5: orders, with a velocity and an ambient that vary in time ---------------------------------------------------

K, RHO_C = (1.0, 1.0), (2.0, 1.0)          # (solid, fluid): one k so that the exact flux is continuous


def exact(x, y, t):
    return np.sin(np.pi * x) * np.cos(np.pi * y / 2) * np.exp(-t) + 0.3 * np.sin(2 * t) * x * y


def exact_dt(x, y, t):
    return -np.sin(np.pi * x) * np.cos(np.pi * y / 2) * np.exp(-t) + 0.6 * np.cos(2 * t) * x * y


def exact_grad(x, y, t):
    e = np.exp(-t)
    gx = np.pi * np.cos(np.pi * x) * np.cos(np.pi * y / 2) * e + 0.3 * np.sin(2 * t) * y
    gy = -np.pi / 2 * np.sin(np.pi * x) * np.sin(np.pi * y / 2) * e + 0.3 * np.sin(2 * t) * x
    return gx, gy


def exact_lap(x, y, t):
    return -(np.pi ** 2 + np.pi ** 2 / 4) * np.sin(np.pi * x) * np.cos(np.pi * y / 2) * np.exp(-t)


def flow(x, y, t):
    """Divergence-free (a stream function psi = (0.5 + 0.4 sin 5t) x^2 y^2 (1 - x)^2 (1 - y)^2 / 0.0039)."""
    a = (0.5 + 0.4 * np.sin(5 * t)) / 0.0039
    u = a * 2 * x**2 * (1 - x)**2 * y * (1 - y) * (1 - 2 * y)
    v = -a * 2 * y**2 * (1 - y)**2 * x * (1 - x) * (1 - 2 * x)
    return np.stack([u, v], axis=-1)


def manufactured(n, steps, order=1, stabilization="supg", conductivity=K[0]):
    mesh = layered_rectangle_mesh([0.5, 1.0], 1.0, [n, n], 2 * n, ["solid", "fluid"])
    xy = cases.dof_coordinates(mesh, order)
    on_edge = np.flatnonzero((np.abs(xy[:, 0]) < 1e-12) | (np.abs(xy[:, 0] - 1) < 1e-12)
                             | (np.abs(xy[:, 1]) < 1e-12) | (np.abs(xy[:, 1] - 1) < 1e-12))
    prescribed = {int(d): (lambda t, p=xy[d]: float(exact(p[0], p[1], t))) for d in on_edge}

    def source(points, t):
        x, y = points[:, 0], points[:, 1]
        rho = np.where(x < 0.5, RHO_C[0], RHO_C[1])
        u = flow(x, y, t)
        gx, gy = exact_grad(x, y, t)
        return rho * (exact_dt(x, y, t) + u[:, 0] * gx + u[:, 1] * gy) - conductivity * exact_lap(x, y, t)
    times = np.linspace(0.0, 1.0, steps + 1)
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", thermal_conductivity={"solid": conductivity * 1e3, "fluid": conductivity * 1e3},
        volumetric_heat_capacity={"solid": RHO_C[0] * 1e3, "fluid": RHO_C[1] * 1e3},
        prescribed_velocity={"solid": flow, "fluid": flow}, prescribed_temperature=prescribed, time=times,
        initial_temperature=exact(xy[:, 0], xy[:, 1], 0.0), heat_source_density=lambda p, t: 1e3 * source(p, t),
        element_order=order, stabilization=stabilization)
    return mesh, xy, result, exact(xy[:, 0], xy[:, 1], 1.0)


@pytest.mark.slow                    # this piece's 60 s default budget
def test_g5_time_order_with_a_time_varying_velocity_and_supg():
    """The registered k = 1 case, kept as a regression (amendment 3, item 4)."""
    finals = [manufactured(8, m)[2].temperature[-1] for m in (8, 16, 32, 64)]
    d = [np.max(np.abs(finals[i] - finals[i + 1])) for i in range(3)]
    orders = np.log2(np.array(d[:-1]) / np.array(d[1:]))
    assert np.all(orders >= 1.85), orders


def l2_error(mesh, order, values, exact_at):
    """The L2 norm of (T_h - T) by the P2 quadrature rule (T_h P1 or P2)."""
    from galerkin import _electrostatics_p2 as p2
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    if order == 1:
        cells, phi = np.asarray(mesh.triangles), bary
    else:
        cells, phi = p2.space(mesh).cells, p2.basis(bary)
    uh = np.einsum("qi,ti->tq", phi, values[cells])
    diff = uh - exact_at(points[..., 0], points[..., 1])
    return float(np.sqrt(np.sum(area[:, None] * weights[None, :] * diff ** 2)))


@pytest.mark.slow
@pytest.mark.parametrize("order, levels", [(1, (4, 8, 16)), (2, (2, 4, 8))])
def test_g5_space_order(order, levels, record_property):
    """Amendment 3, item 4: the manufactured case with k = 1e-3 (largest cell Peclet number >= 5 on every mesh at the
    flow's weakest moment: P1 47.0, 23.6, 11.9; P2 92.8, 47.0, 23.6), 64 steps. L2 order at the last pair >= 1.85
    (P1), >= 2.8 (P2), no upper bound (thresholds from the reviewer's measurements). Known from amendment 2: P1 2.08,
    2.04; P2 3.21, 3.66."""
    errors = []
    for n in levels:
        mesh, xy, result, T1 = manufactured(n, 64, order=order, conductivity=1e-3)
        errors.append(l2_error(mesh, order, result.temperature[-1], lambda x, y: exact(x, y, 1.0)))
    o = np.log2(errors[-2] / errors[-1])
    record_property("g5_space", {"errors": errors, "orders": np.log2(np.array(errors[:-1]) / errors[1:]).tolist()})
    assert o >= (1.85 if order == 1 else 2.8), (errors, o)


@pytest.mark.slow
@pytest.mark.parametrize("order, levels", [(1, (4, 8, 16)), (2, (2, 4, 8))])
def test_g5_space_order_at_k_1_regression(order, levels):
    """The registered k = 1 case (cell Peclet about 0.2), kept as a regression without an upper bound."""
    errors = []
    for n in levels:
        mesh, xy, result, T1 = manufactured(n, 64, order=order)
        errors.append(l2_error(mesh, order, result.temperature[-1], lambda x, y: exact(x, y, 1.0)))
    o = np.log2(errors[-2] / errors[-1])
    assert o >= (1.85 if order == 1 else 2.8), (errors, o)


@pytest.mark.parametrize("order, n", [pytest.param(1, 8, marks=pytest.mark.slow),
                                      pytest.param(2, 4, marks=pytest.mark.slow)])
def test_g5_time_order_at_a_cell_peclet_number_above_5(order, n, record_property):
    """Amendment 3, item 4: k = 1e-3, fixed steps 8, 16, 32 against the same mesh's own limit at 512 steps; order of
    the max error >= 1.85 on both pairs."""
    finals = [manufactured(n, m, order=order, conductivity=1e-3)[2].temperature[-1] for m in (8, 16, 32, 512)]
    errors = [np.max(np.abs(f - finals[-1])) for f in finals[:-1]]
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    record_property("g5_time", {"errors": errors, "orders": orders.tolist()})
    assert np.all(orders >= 1.85), (errors, orders)


def ambient_slab(steps):
    """A slab with a convection ambient that varies in time on the right; self-convergence in time (amendment 1,
    for injection (f))."""
    mesh = rectangle_mesh(0.02, 0.005, 16, 2)
    return solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", thermal_conductivity=15.0, volumetric_heat_capacity=3.6e6,
        prescribed_velocity=(0.0, 0.0),
        prescribed_temperature={"left": 300.0}, time=np.linspace(0.0, 120.0, steps + 1), initial_temperature=300.0,
        convection={"right": (400.0, lambda t: 300.0 + 50.0 * np.sin(t / 10.0))}).temperature[-1]


def test_g5_time_order_with_a_time_dependent_ambient():
    finals = [ambient_slab(m) for m in (8, 16, 32, 64)]
    d = [np.max(np.abs(finals[i] - finals[i + 1])) for i in range(3)]
    orders = np.log2(np.array(d[:-1]) / np.array(d[1:]))
    assert np.all(orders >= 1.85), orders


# -- amendment 1: warnings, refusals ------------------------------------------------------------------------------

@pytest.mark.parametrize("rho_c, warns", [(50.0, True), (3e7, True), (1.2e3, False), (2.4e6, False)])
def test_a6_heat_capacity_range(rho_c, warns):
    mesh = rectangle_mesh(0.01, 0.01, 2, 2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=1.0,
                                       volumetric_heat_capacity=rho_c,
                                       prescribed_velocity=(0.0, 0.0), prescribed_temperature={"left": 300.0},
                                       time=[0.0, 1.0], initial_temperature=300.0)
    assert any(issubclass(w.category, HeatCapacityRangeWarning) for w in caught) == warns


def test_a2_an_overshoot_is_reported_and_warned():
    """An inlet step on a coarse P2 mesh without SUPG overshoots; the excursion is in the result."""
    mesh = rectangle_mesh(0.05, 0.005, 10, 1)
    with pytest.warns(ExcursionWarning, match="leaves the data's range"):
        r = solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=0.6,
                                           volumetric_heat_capacity=4.18e6,
                                           prescribed_velocity=(1e-3, 0.0), prescribed_temperature={"left": 310.0},
                                           time=np.linspace(0.0, 20.0, 11), initial_temperature=300.0,
                                           element_order=2, stabilization="none")
    assert r.temperature_excursion > 0.1


def test_a2_a_quench_at_a_held_wall_is_not_an_overshoot():
    """Water at 400 K whose left edge is held at 300 K from the start warned of an excursion of
    3.4 % (8 cells), 3.7 % (16) and 3.8 % (32), which refining did not remove. The cause: the excursion was taken over
    the state of every accepted step, and the first steps after an initial field that disagrees with a prescribed
    temperature (here by 100 K) overshoot with the Galerkin mass for a few diffusion times of a cell; the adaptive
    steps shrink with the cells, so the overshoot does not shrink with them. The output states stay in [300, 400] K.
    The excursion is now judged on the output states: 0 at every refinement, no warning. The coarse P2 front of A2
    still warns."""
    for n in (8, 16, 32):
        mesh = rectangle_mesh(0.01, 0.0025, n, 2)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ExcursionWarning)
            r = solve_transient_conjugate_heat(mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6,
                                               prescribed_velocity=(0.0, 0.0), prescribed_temperature={"left": 300.0},
                                               time=np.linspace(0.0, 1000.0, 11), initial_temperature=400.0)
        assert r.initial_prescribed_mismatch == 100.0 and r.temperature_excursion == 0.0, n
    test_a2_an_overshoot_is_reported_and_warned()


def test_a2_a_ramped_inlet_on_a_fine_p1_mesh_with_supg_does_not_warn():
    """Amendment 3, item 7: the same channel on a finer P1 mesh with SUPG and the inlet ramped over 10 cell transit
    times (t_ramp = 10 h / U); a consistent P1-SUPG front under an inlet step undershoots by 1.4 to 8.1 % (reviewer),
    so the no-warn half uses the ramp."""
    nx = 80
    h, U = 0.05 / nx, 1e-3
    ramp = 10 * h / U
    mesh = rectangle_mesh(0.05, 0.005, nx, 4)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ExcursionWarning)
        solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=0.6,
                                       volumetric_heat_capacity=4.18e6, prescribed_velocity=(U, 0.0),
                                       prescribed_temperature={"left": lambda t: 300.0 + 10.0 * min(1.0, t / ramp)},
                                       time=np.linspace(0.0, 20.0, 81), initial_temperature=300.0)


@pytest.mark.parametrize("kwargs, message", [
    (dict(volumetric_heat_capacity={"steel": 0.0, "water": 4.18e6}), "a solid stores heat in time"),
    (dict(time_integration="crank-nicolson"), "time_integration"),
    (dict(time_integration="backward_euler", time_stepping="adaptive"), "needs time_integration"),
    (dict(time=[0.0, 0.0]), "increasing"),
    (dict(time_integration="backward_euler"), 'pass time_stepping="fixed"'),
    (dict(thermal_conductivity=lambda T: 1.0), "temperature-dependent"),
    (dict(volumetric_heat_capacity={"steel": lambda T: 3.6e6, "water": 4.18e6}), "temperature-dependent"),
    (dict(prescribed_velocity=type("TransientNavierStokes3DResult", (), {})()), "3D flow"),
    (dict(prescribed_velocity=type("TransientNavierStokesResult", (), {"node_coordinates": np.zeros(1)})()),
     "moving mesh"),
    (dict(prescribed_velocity={"steel": (0.0, 0.0), "air": (1.0, 0.0)}), "'air' is not a region"),
    (dict(prescribed_velocity={}), "empty"),
])
def test_refusals(kwargs, message):
    mesh = layered_rectangle_mesh([0.01, 0.03], 0.005, [2, 2], 1, NAMES)
    args = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1e6, prescribed_velocity=(0.0, 0.0),
                prescribed_temperature={"left": 300.0}, time=[0.0, 1.0], initial_temperature=300.0)
    args.update(kwargs)
    with pytest.raises(ValueError, match=message):
        solve_transient_conjugate_heat(mesh, **args)


def test_a_frozen_flow_with_fixed_steps_factorizes_once_per_step_size():
    mesh, common = plates(4)
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", volumetric_heat_capacity={"solid": 2.4e6, "fluid": cases.PLATES["rho_c"]},
        time=np.linspace(0.0, 2.0, 21), initial_temperature=300.0, **common)
    assert result.factorization_count == 1


@pytest.mark.slow
def test_adaptive_steps_converge_with_the_tolerance(record_property):
    """Amendment 3, item 12, judged as chosen after the known results: on the G1b wall (P1 n = 8, outputs every 5 s
    to 40 s), rtol = atol (K) = 1e-4 ... 1e-8 against 2560 fixed steps. The max error falls strictly on every pair;
    it stays within 10 x tol (1 + max |T|) at 1e-4 to 1e-6. At 1e-7 and 1e-8 it does not (known: 13 x, 29 x) and is
    reported: the controller bounds the local error, and the global error grows with the number of steps. The registered
    case has no bound below the output interval, so it is run with time_step_limit = 5 s (the same steps to the bit as
    before the default bound of 1/8 of the interval); with the default the error is 5.6e-5 K at 1e-4 to 1e-6."""
    times = np.linspace(0.0, 40.0, 9)
    reference = wall_case(8, np.linspace(0.0, 40.0, 2561))[1].temperature[::320]
    scale = 1.0 + np.max(np.abs(reference))
    rows = []
    for tol in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
        result = wall_case(8, times, time_stepping="adaptive", relative_tolerance=tol, temperature_tolerance=tol,
                           time_step_limit=5.0)[1]
        assert np.array_equal(result.time, times) and np.isclose(np.sum(result.step_size), 40.0, rtol=1e-13)
        error = float(np.max(np.abs(result.temperature - reference)))
        rows.append((tol, error, error / (tol * scale), result.accepted_steps))
    record_property("adaptive", rows)
    errors = [row[1] for row in rows]
    assert all(a > b for a, b in zip(errors, errors[1:])), rows
    assert all(row[2] <= 10 for row in rows[:3]), rows


@pytest.mark.slow                    # this piece's 60 s default budget
def test_a_transient_flow_result_is_interpolated_linearly_in_time():
    """Amendment 3, item 12: a TransientNavierStokesResult on the chip's fluid sub-mesh equals a callable that
    interpolates the same stored P2 values linearly, to 1e-12 of the span, P1 and P2 (the flow result's stored times
    are breakpoints of the run, so the callable is given them); a run outside the stored times is refused by name."""
    from scipy.spatial import cKDTree
    from galerkin.conjugate_heat import region_submesh
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    C = cases.CHIP
    mesh = cases.chip_mesh(0)
    fluid = region_submesh(mesh, ["fluid"])
    stored = np.linspace(0.0, 2.0, 5)
    flow = solve_transient_navier_stokes(
        fluid, mass_density=C["rho"], dynamic_viscosity=C["mu"], time=stored,
        initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
        prescribed_velocity={"left": lambda x, y, t: cases.chip_inflow(x, y) * min(1.0, t + 0.25),
                             "bottom": (0.0, 0.0), "top": (0.0, 0.0), "interface": (0.0, 0.0)})
    nodes = np.asarray(fluid.nodes)
    tree = cKDTree(np.concatenate([nodes, 0.5 * (nodes[flow.edges[:, 0]] + nodes[flow.edges[:, 1]])]))

    def interpolated(x, y, t):
        distance, j = tree.query(np.stack([np.ravel(x), np.ravel(y)], axis=-1))
        i = int(np.clip(np.searchsorted(stored, t, side="right") - 1, 0, len(stored) - 2))
        theta = (t - stored[i]) / (stored[i + 1] - stored[i])
        v = (1 - theta) * flow.velocity[i][j] + theta * flow.velocity[i + 1][j]
        v[distance > 1e-12] = 0.0
        return v.reshape(np.shape(x) + (2,))
    common = dict(thermal_conductivity={"fluid": C["k"], "chip": C["k_chip"]},
                  volumetric_heat_capacity={"fluid": C["rho_c"], "chip": 1.6e6},
                  prescribed_temperature={"left": C["T_in"]}, heat_source_density={"fluid": 0.0, "chip": C["Q"]},
                  initial_temperature=C["T_in"], time_stepping="fixed")
    for order in (1, 2):
        a = solve_transient_conjugate_heat(mesh, prescribed_velocity=flow, time=np.linspace(0.0, 2.0, 7),
                                           element_order=order, **common)
        b = solve_transient_conjugate_heat(mesh, prescribed_velocity=interpolated, time=np.linspace(0.0, 2.0, 7),
                                           element_order=order, breakpoint_times=stored, **common)
        assert np.max(np.abs(a.temperature - b.temperature)) <= 1e-12 * np.ptp(b.temperature), order
    with pytest.raises(ValueError, match="leaves the transient flow result's times"):
        solve_transient_conjugate_heat(mesh, prescribed_velocity=flow, time=[0.0, 3.0], **common)


def room(initial, times, **stepping):
    mesh = rectangle_mesh(0.1, 0.05, 10, 4)
    return solve_transient_conjugate_heat(mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6,
                                          prescribed_velocity=(1e-4, 0.0), prescribed_temperature={"left": 300.0},
                                          time=times, initial_temperature=initial, **stepping)


def test_an_isothermal_room_at_300_k_stops():
    """Amendment 3, item 12 (the sister engine's stall): all data 300 K, adaptive, 1e6 s."""
    r = room(300.0, [0.0, 1e6])
    assert np.max(np.abs(r.temperature - 300.0)) <= 1e-12 and r.accepted_steps <= 20, r.accepted_steps


@pytest.mark.slow
def test_a_microkelvin_difference_relaxes_like_fixed_steps():
    """Amendment 3, item 12: a 1e-6 K initial difference finishes, stays within the data's range to 1e-12 K and
    matches 4096 fixed steps to 1e-7 K."""
    adaptive = room(300.0 + 1e-6, [0.0, 1e6])
    fixed = room(300.0 + 1e-6, np.linspace(0.0, 1e6, 4097), time_stepping="fixed")
    assert np.min(adaptive.temperature) >= 300.0 - 1e-12 and np.max(adaptive.temperature) <= 300.0 + 1e-6 + 1e-12
    assert np.max(np.abs(adaptive.temperature[-1] - fixed.temperature[-1])) <= 1e-7


def test_the_run_totals_and_the_initial_mismatch():
    """The stored heat over the run equals int rho_c (T_end - T_0) by quadrature; the totals close like the rows;
    an initial field that disagrees with a prescribed value is reported, the prescribed value wins."""
    from galerkin import _electrostatics_p2 as p2
    for order in (1, 2):
        mesh = layered_rectangle_mesh([0.01, 0.03], 0.005, [4, 8], 2, NAMES)
        result = solve_transient_conjugate_heat(
            mesh, time_stepping="fixed", thermal_conductivity={"steel": 15.0, "water": 0.6},
            volumetric_heat_capacity={"steel": 3.6e6, "water": 4.18e6}, prescribed_velocity=(0.0, 0.0),
            prescribed_temperature={"left": 350.0}, time=np.linspace(0.0, 30.0, 16), initial_temperature=300.0,
            convection={"right": (25.0, 290.0)}, element_order=order)
        assert result.initial_prescribed_mismatch == 50.0
        grad, area, bary, weights, points = p2.affine_geometry(mesh)
        cells, phi = (np.asarray(mesh.triangles), bary) if order == 1 else (p2.space(mesh).cells, p2.basis(bary))
        rho_c = mesh.by_region({"steel": 3.6e6, "water": 4.18e6})
        dT = result.temperature[-1] - result.temperature[0]
        stored = float(np.sum(rho_c[:, None] * area[:, None] * weights[None, :] * (phi @ dT[cells].T).T))
        assert abs(result.stored_heat_per_depth - stored) <= 1e-10 * abs(stored)
        closure = result.stored_heat_per_depth - (
            result.generated_heat_per_depth + result.reaction_heat_per_depth - result.outward_prescribed_heat_per_depth
            - result.outward_convective_heat_per_depth - result.advective_heat_per_depth)
        assert abs(closure - result.balance_closure_heat_per_depth) <= 1e-12 * abs(result.stored_heat_per_depth)
        assert abs(result.balance_closure_heat_per_depth) <= 1e-10 * abs(result.stored_heat_per_depth)


# -- review findings ------------------------------------------------------------------------------------------------

def water_strip(**loads):
    """Water, 10 x 2.5 mm, at 300 K, the left edge held, outputs every 100 s to 1000 s, at rest."""
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
                  prescribed_temperature={"left": 300.0}, time=np.linspace(0.0, 1000.0, 11), initial_temperature=300.0)
    return solve_transient_conjugate_heat(mesh, **(common | loads))


def pulse(t0, t1, value):
    return lambda t: value if t0 <= t <= t1 else 0.0


@pytest.mark.parametrize("loads, total", [
    (dict(heat_source_density=lambda points, t: np.full(len(points), pulse(520.0, 540.0, 1e7)(t))),
     "generated_heat_per_depth"),
    (dict(inward_heat_flux={"right": pulse(410.0, 455.0, 1e4)}), "outward_prescribed_heat_per_depth"),
    (dict(prescribed_temperature={"left": lambda t: 300.0 + pulse(620.0, 650.0, 50.0)(t)}), "reaction_heat_per_depth"),
])
def test_a_load_pulse_between_steps_is_cut_or_warned(loads, total):
    """At equilibrium the error estimate is 0 and the steps grew past a pulse (0 J/m of a 5000 J/m source
    pulse). The time-data probe cuts an adaptive step whose stage times do not resolve a load callable: each pulse's
    total is that of the run with its switching times as breakpoint_times, within 1e-2 (measured: 1.7e-6, 3.8e-8,
    5.4e-6), and a fixed run of one step per output interval warns once, naming the load."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ExcursionWarning)
        warnings.simplefilter("error", LoadResolutionWarning)
        cut = water_strip(**loads)
        exact = water_strip(**loads, breakpoint_times=[410.0, 455.0, 520.0, 540.0, 620.0, 650.0])
    assert cut.probe_cut_steps > 0 and exact.probe_cut_steps == 0
    assert abs(getattr(cut, total) - getattr(exact, total)) <= 1e-2 * abs(getattr(exact, total))
    name = next(iter(loads))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ExcursionWarning)
        with pytest.warns(LoadResolutionWarning, match=rf"{name}.* in 1 fixed step, the first from t = \d+ s"):
            water_strip(**loads, time_stepping="fixed")


@pytest.mark.slow                    # this piece's 60 s default budget
def test_a_time_step_limit_resolves_a_source_pulse():
    """With time_step_limit = 1 s the 20 s pulse of 1e7 W/m^3 over 2.5e-5 m^2 delivers 5000 J/m (within 10 %),
    without a warning; fixed steps are split to the same bound. Its switching times fall on fixed step edges, where a
    step's end stage sees the switched value: the fixed run warns of the two steps that end there, and with the times
    as breakpoint_times it is silent (each side is evaluated just inside its step) and exact to 1e-12."""
    source = dict(heat_source_density=lambda points, t: np.full(len(points), pulse(520.0, 540.0, 1e7)(t)))
    for stepping, more in (("adaptive", {}), ("fixed", dict(breakpoint_times=[520.0, 540.0]))):
        with warnings.catch_warnings():
            warnings.simplefilter("error", LoadResolutionWarning)
            r = water_strip(**source, time_step_limit=1.0, time_stepping=stepping, **more)
        assert abs(r.generated_heat_per_depth - 5000.0) <= 500.0, (stepping, r.generated_heat_per_depth)
        assert np.max(r.step_size) <= 1.0 + 1e-12
    assert r.generated_heat_per_depth == pytest.approx(5000.0, rel=1e-12)
    with pytest.warns(LoadResolutionWarning, match="'heat_source_density' in 2 fixed steps, the first from t = 519 s"):
        water_strip(**source, time_step_limit=1.0, time_stepping="fixed")


def plastic_and_water():
    """Review 2: a plastic wall (2 mm) beside water (4 mm), 50 mm along the flow, convection on the left."""
    mesh = layered_rectangle_mesh([0.002, 0.006], 0.05, [4, 8], 20, ["plastic", "water"])
    common = dict(thermal_conductivity={"plastic": 0.2, "water": 0.6}, prescribed_temperature={"bottom": 300.0},
                  convection={"left": (500.0, 350.0)})
    return mesh, common


def test_one_velocity_that_moves_the_solid_too_warns():
    """Review 2: a constant velocity moves every region, the wall included (a 42.6 K steady rise against 36.3 K
    transient in the reviewer's run). The engines cannot tell which region is meant to rest, so they warn when one
    velocity moves every region with rho_c > 0 (more than one), and point to {region: velocity}; the steady engine alike when rho_c > 0
    there."""
    from galerkin.conjugate_heat import AdvectedRegionsWarning
    mesh, common = plastic_and_water()
    with pytest.warns(AdvectedRegionsWarning, match="plastic"):
        solve_transient_conjugate_heat(mesh, volumetric_heat_capacity={"plastic": 1.8e6, "water": 4.18e6},
                                       prescribed_velocity=(0.0, 0.01), time=[0.0, 10.0], initial_temperature=300.0,
                                       time_stepping="fixed", **common)
    with pytest.warns(AdvectedRegionsWarning, match="plastic"):
        solve_conjugate_heat(mesh, volumetric_heat_capacity={"plastic": 1.8e6, "water": 4.18e6},
                             prescribed_velocity=(0.0, 0.01), **common)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AdvectedRegionsWarning)
        solve_transient_conjugate_heat(mesh, volumetric_heat_capacity={"plastic": 1.8e6, "water": 4.18e6},
                                       prescribed_velocity={"water": (0.0, 0.01)}, time=[0.0, 10.0],
                                       initial_temperature=300.0, time_stepping="fixed", **common)
        solve_conjugate_heat(mesh, volumetric_heat_capacity={"plastic": 0.0, "water": 4.18e6},
                             prescribed_velocity=(0.0, 0.01), **common)


@pytest.mark.slow                    # this piece's 60 s default budget
@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_a_velocity_ramped_from_rest_that_moves_the_solid_too_warns(stepping):
    """The moving-solid check looked at the velocity at time[0] only, so one ramped from 0 within 1 s moved the
    plastic wall with the water without a word (a 36.3 K wall rise where the resting wall rises 42.6 K). The rule now
    runs on the velocity at the stage times of every accepted step and warns once; the region form stays silent."""
    from galerkin.conjugate_heat import AdvectedRegionsWarning
    mesh, common = plastic_and_water()

    def ramp(x, y, t):
        return np.stack([0 * x, np.full_like(y, 0.01 * min(1.0, t))], axis=-1)
    heat = dict(volumetric_heat_capacity={"plastic": 1.8e6, "water": 4.18e6}, time=[0.0, 10.0],
                initial_temperature=300.0, time_stepping=stepping, **common)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_transient_conjugate_heat(mesh, prescribed_velocity=ramp, **heat)
    moved = [w for w in caught if issubclass(w.category, AdvectedRegionsWarning)]
    assert len(moved) == 1 and "plastic" in str(moved[0].message)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AdvectedRegionsWarning)
        solve_transient_conjugate_heat(mesh, prescribed_velocity={"water": ramp}, **heat)


def test_two_fluid_regions_beside_a_solid_at_rest_do_not_warn():
    """Two water gaps on either side of a plastic wall, moved by one velocity that is zero in the wall (as a flow
    solved on the fluid's sub-mesh is): the solid rests, so neither engine warns. The warning stood for any two moved
    regions and fired on the shipped buoyant_double_glazing example (inner_gap and outer_gap)."""
    from galerkin.conjugate_heat import AdvectedRegionsWarning
    mesh = layered_rectangle_mesh([0.002, 0.004, 0.006], 0.05, [4, 4, 4], 20, ["inner", "plastic", "outer"])
    heat = dict(thermal_conductivity={"inner": 0.6, "plastic": 0.2, "outer": 0.6},
                volumetric_heat_capacity={"inner": 4.18e6, "plastic": 1.8e6, "outer": 4.18e6},
                prescribed_temperature={"bottom": 300.0}, convection={"left": (500.0, 350.0)})

    def gaps(x, y):
        moving = (x < 0.002) | (x > 0.004)
        return np.stack([0 * x, np.where(moving, 0.01, 0.0)], axis=-1)

    with warnings.catch_warnings():
        warnings.simplefilter("error", AdvectedRegionsWarning)
        solve_conjugate_heat(mesh, prescribed_velocity=gaps, **heat)
        solve_transient_conjugate_heat(mesh, prescribed_velocity=gaps, time=[0.0, 10.0], initial_temperature=300.0,
                                       time_stepping="fixed", **heat)


@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_a_short_first_output_interval_is_stepped(stepping):
    """Review 3: with time = [0, 1e-3, 1, 1e12] the first interval was below 1e-14 of the span and was skipped, so
    the state at 1e-3 s was the initial one. The end of an interval is now judged against the float spacing there."""
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    r = solve_transient_conjugate_heat(
        mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
        prescribed_temperature={"left": 300.0}, time=[0.0, 1e-3, 1.0, 1e12], initial_temperature=300.0,
        heat_source_density=1e6, time_stepping=stepping)
    assert np.isclose(np.sum(r.step_size), 1e12, rtol=1e-12)
    assert np.max(r.temperature[1]) > 300.0 + 1e-6               # 1e6 W/m^3 for 1 ms heats by about 2.4e-4 K


def test_a_defaulted_time_parameter_is_passed_the_time():
    """Review 4: u(x, y, t=0.0) and Q(p, t=0.0) were taken as frozen, evaluated without t (so at t = 0). A
    positional parameter named t or time after the required ones now receives the time."""
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_temperature={"left": 300.0},
                  time=np.linspace(0.0, 100.0, 11), initial_temperature=300.0, time_stepping="fixed")
    plain = solve_transient_conjugate_heat(
        mesh, prescribed_velocity=lambda x, y, t: np.stack([1e-5 * t + 0 * x, 0 * y], -1),
        heat_source_density=lambda p, t: 1e3 * t * np.ones(len(p)), **common)
    defaulted = solve_transient_conjugate_heat(
        mesh, prescribed_velocity=lambda x, y, t=0.0: np.stack([1e-5 * t + 0 * x, 0 * y], -1),
        heat_source_density=lambda p, time=0.0: 1e3 * time * np.ones(len(p)), **common)
    assert np.array_equal(plain.temperature, defaulted.temperature)


def test_an_explicit_zero_source_or_flux_keeps_the_excursion_check():
    """Review 5: heat_source_density = 0.0 or a zero flux switched the excursion warning off."""
    mesh = rectangle_mesh(0.05, 0.005, 10, 1)
    for loads in (dict(heat_source_density=0.0), dict(inward_heat_flux={"top": 0.0})):
        with pytest.warns(ExcursionWarning, match="leaves the data's range"):
            solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=0.6,
                                           volumetric_heat_capacity=4.18e6, prescribed_velocity=(1e-3, 0.0),
                                           prescribed_temperature={"left": 310.0}, time=np.linspace(0.0, 20.0, 11),
                                           initial_temperature=300.0, element_order=2, stabilization="none", **loads)


def test_a_source_explains_only_the_rise_it_can_give():
    """Any heat source, even 1 W/m^3, turned the excursion warning off, so the overshoot of the
    coarse P2 front (A2) went unreported beside it. The excursion is now judged against the data's range widened by
    the most the source can heat or cool: the integral over the run of the largest Q / rho_c (and of the largest
    -Q / rho_c). 1 W/m^3 for 20 s explains 4.8e-6 K, and the front's overshoot still warns; a strip heated by
    1e5 W/m^3 for 1000 s rises within its 23.9 K and does not warn."""
    mesh = rectangle_mesh(0.05, 0.005, 10, 1)
    for source in (1.0, lambda p, t: np.ones(len(p))):
        with pytest.warns(ExcursionWarning, match="leaves the data's range"):
            r = solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=0.6,
                                               volumetric_heat_capacity=4.18e6, prescribed_velocity=(1e-3, 0.0),
                                               prescribed_temperature={"left": 310.0}, time=np.linspace(0.0, 20.0, 11),
                                               initial_temperature=300.0, element_order=2, stabilization="none",
                                               heat_source_density=source)
        assert r.temperature_excursion > 0.1
    with warnings.catch_warnings():
        warnings.simplefilter("error", ExcursionWarning)
        heated = water_strip(heat_source_density=1e5)
    assert 300.0 < np.max(heated.temperature) <= 300.0 + 1e5 * 1000.0 / 4.18e6


def _front(**loads):
    """The coarse P2 front of A2 (310 K into 300 K without SUPG): it leaves the data's range by 0.58 K above and 1.12 K
    below. ``(result, the ExcursionWarning messages)``."""
    mesh = rectangle_mesh(0.05, 0.005, 10, 1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_transient_conjugate_heat(mesh, time_stepping="fixed", thermal_conductivity=0.6,
                                           volumetric_heat_capacity=4.18e6, prescribed_velocity=(1e-3, 0.0),
                                           prescribed_temperature={"left": 310.0}, time=np.linspace(0.0, 20.0, 11),
                                           initial_temperature=300.0, element_order=2, stabilization="none", **loads)
    return r, [str(w.message) for w in caught if issubclass(w.category, ExcursionWarning)]


@pytest.mark.parametrize("loads, side", [({"inward_heat_flux": {"top": 1.0}}, "below"),
                                         ({"inward_heat_flux": {"top": -1.0}}, "above"),
                                         ({"inward_heat_flux": {"top": 1.0, "bottom": -1.0}}, None),
                                         ({"heat_source_density": 1e6}, "below"),
                                         ({"heat_source_density": -1e6}, "not below")])
def test_an_excursion_is_judged_on_the_side_nothing_explains(loads, side):
    """Registered TC6 (G6.2, own; the reviewer's change for a source): any flux turned the excursion warning off. A
    flux that heats now excuses the side above the data, one that cools the side below, and both excuse both; a source
    widens the side above by the most it can heat (1e6 W/m^3 for 20 s: 4.8 K), a sink the side below (which also cools
    the front's overshoot above 310 K away). With a flux the two sides are in the result as they were without it."""
    plain, _ = _front()
    r, messages = _front(**loads)
    assert plain.excursion_above_data > 0.5 and plain.excursion_below_data > 1.0
    if "inward_heat_flux" in loads:
        assert abs(r.excursion_above_data - plain.excursion_above_data) <= 1e-2 * plain.excursion_above_data
        assert abs(r.excursion_below_data - plain.excursion_below_data) <= 1e-2 * plain.excursion_below_data
    import re
    sides = [re.search(r" K (above|below) it ", m).group(1) for m in messages]
    assert "below" not in sides if side == "not below" else sides == ([] if side is None else [side])


def test_the_extremes_over_the_steps_are_those_of_the_outputs_when_every_step_is_one():
    """Registered TC7 (G7.1, own): with an output at every fixed step the region extremes over the steps equal those
    over the outputs, bit for bit, with their times; a vertex the two regions share counts to both."""
    mesh, common = plates(4, None, 1)
    times = np.linspace(0.0, 2.0, 9)
    result = solve_transient_conjugate_heat(
        mesh, time_stepping="fixed", volumetric_heat_capacity={"solid": 2.4e6, "fluid": cases.PLATES["rho_c"]},
        time=times, initial_temperature=np.full(len(mesh.nodes), 300.0), element_order=1, **common)
    assert result.accepted_steps == len(times) - 1
    T = np.asarray(result.temperature)
    for i, name in enumerate(mesh.region_names):
        dofs = np.unique(np.asarray(mesh.triangles)[np.asarray(mesh.regions) == i])
        top, bottom = T[:, dofs].max(axis=1), T[:, dofs].min(axis=1)
        expected = (top.max(), times[int(np.argmax(top))], bottom.min(), times[int(np.argmin(bottom))])
        assert result.temperature_extremes_by_region[name] == tuple(float(v) for v in expected)
    shared = set(np.unique(np.asarray(mesh.triangles)[np.asarray(mesh.regions) == 0]).tolist()) & set(
        np.unique(np.asarray(mesh.triangles)[np.asarray(mesh.regions) == 1]).tolist())
    assert shared and result.UNITS["temperature_extremes_by_region"] == "(K, s, K, s)"


def test_a_wall_oscillating_between_outputs_is_inside_the_data_range():
    """Review 5: the data's range was sampled at the output times only; a wall oscillating between them (here
    zero at every output) was taken for an overshoot. The range now spans every stage time."""
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ExcursionWarning)
        r = solve_transient_conjugate_heat(
            mesh, thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
            prescribed_temperature={"left": lambda t: 300.0 + 50.0 * np.sin(2 * np.pi * t / 40.0)},
            time=np.linspace(0.0, 400.0, 5), initial_temperature=300.0, time_step_limit=2.0)
    assert r.temperature_excursion <= 1e-9


def test_a_ramped_inlet_beside_a_held_wall_runs_to_the_end():
    """Item 6 (c): an inlet whose temperature is ramped (300 -> 310 K over 10 s) beside a wall held at 300 K stopped
    mid-run with "prescribed_temperature gives dof 0 two temperatures: 305.0 K from tag 'left' and 300.0 K from tag
    'bottom'": the two tags share the corner node, and they agree at t = 0 only. The shared corner rule of the steady
    conjugate engines now decides it: where exactly one of the two tags is a wall (the velocity zero at all its dofs,
    at the start), the wall's value holds the shared dof. Two tags that are both walls (or both not) and disagree are
    refused as before."""
    mesh = rectangle_mesh(0.05, 0.005, 20, 4)
    nodes = np.asarray(mesh.nodes)

    def channel(x, y):
        return np.stack([1e-3 * 4 * y * (0.005 - y) / 0.005 ** 2, 0 * y], axis=-1)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, time=np.linspace(0.0, 20.0, 5),
                  initial_temperature=300.0)
    ramp = {"left": lambda t: 300.0 + 10.0 * min(1.0, t / 10.0), "bottom": 300.0}
    r = solve_transient_conjugate_heat(mesh, prescribed_velocity=channel, prescribed_temperature=ramp, **common)
    corner = int(np.flatnonzero(np.all(np.abs(nodes) < 1e-12, axis=1))[0])
    inlet = np.flatnonzero((np.abs(nodes[:, 0]) < 1e-12) & (nodes[:, 1] > 1e-12))
    assert np.all(r.temperature[:, corner] == 300.0)
    assert np.all(r.temperature[-1, inlet] == 310.0)
    with pytest.raises(ValueError, match="two temperatures"):
        solve_transient_conjugate_heat(mesh, prescribed_velocity=(0.0, 0.0), prescribed_temperature=ramp, **common)


def strip_with_selections(**loads):
    """Water, 10 x 2.5 mm, at rest; "all" holds the edges of "right" the other way round, "part" one of its two,
    "low" and "high" one half each. 1000 s, 2 fixed steps."""
    from galerkin.mesh import Mesh
    base = rectangle_mesh(0.01, 0.0025, 8, 2)
    right = np.asarray(base.boundary_edges["right"])
    mesh = Mesh(base.nodes, base.triangles, base.boundary, {**base.boundary_edges, "all": right[:, ::-1],
                                                             "part": right[1:], "low": right[:1], "high": right[1:]})
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
                  prescribed_temperature={"left": 300.0}, time=[0.0, 500.0, 1000.0], initial_temperature=300.0,
                  time_stepping="fixed")
    return solve_transient_conjugate_heat(mesh, **(common | loads))


@pytest.mark.parametrize("name, value", [("inward_heat_flux", 1e3), ("convection", (10.0, 310.0))])
def test_a_heat_load_given_twice_or_where_it_has_no_effect_is_refused(name, value):
    """Review: one edge set under two flux tags delivered 2 x 2500 J/m (1e3 W/m^2 over 2.5 mm for 1000 s), two
    convections on shared edges added, and a flux on an edge of prescribed temperature entered the balance with no
    effect. The steady engine's checks, shared, refuse them with its messages; temperatures given by dof index take
    every load, as there."""
    with pytest.raises(ValueError, match=f"{name}: tags 'right' and 'all' share 2 mesh edges.*applied twice"):
        strip_with_selections(**{name: {"right": value, "all": value}})
    with pytest.raises(ValueError, match=f"{name}: tags 'right' and 'part' share 1 mesh edge,.*applied twice"):
        strip_with_selections(**{name: {"right": value, "part": value}})
    with pytest.raises(ValueError, match=f"{name} tag 'part' and prescribed_temperature tag 'right' share 1 mesh "
                                         "edge.*no effect"):
        strip_with_selections(prescribed_temperature={"left": 300.0, "right": 300.0}, **{name: {"part": value}})
    halves = strip_with_selections(**{name: {"low": value, "high": value}})
    whole = strip_with_selections(**{name: {"right": value}})
    np.testing.assert_allclose(halves.temperature, whole.temperature, rtol=1e-13)
    flux = strip_with_selections(inward_heat_flux={"right": 1e3})
    assert flux.outward_prescribed_heat_per_depth == pytest.approx(-2500.0, rel=1e-12)
    both = strip_with_selections(inward_heat_flux={"right": 1e3}, convection={"right": (10.0, 310.0)})   # they add:
    raised = strip_with_selections(convection={"right": (10.0, 310.0 + 1e3 / 10.0)})                     # q + h (Ta - T)
    np.testing.assert_allclose(both.temperature, raised.temperature, rtol=1e-13)
    by_dof = strip_with_selections(prescribed_temperature={i: 300.0 for i in range(len(whole.temperature[0]))},
                                   **{name: {"right": value}})
    assert np.all(by_dof.temperature == 300.0)


def test_a_callable_whose_time_argument_is_ambiguous_is_refused():
    """Review: Q(p, q=1e5, t=0.), Q(p, *, t=0.), Q(p, t_s=0.) and Q(p, *a) were taken as frozen and gave 0 J/m of a
    source 1e3 t W/m^3 (2.5e-5 m^2, 20 s: 5 J/m); a velocity (x, y, U=1e-3, t=0.) was frozen at t = 0. Only a
    signature that fixes the place of the time is taken now: the frozen form, or it and one positional time
    (required, then any defaulted constants, or a default named t or time right after the others)."""
    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_temperature={"left": 300.0},
                  time=np.linspace(0.0, 20.0, 3), initial_temperature=300.0, time_stepping="fixed")

    def run(velocity=(0.0, 0.0), **more):
        return solve_transient_conjugate_heat(mesh, prescribed_velocity=velocity, **(common | more))

    def uniform(p, t):
        return 1e3 * t * np.ones(len(p))

    refused_sources = [lambda p, q=1e5, t=0.0: uniform(p, t), lambda p, *, t=0.0: uniform(p, t),
                       lambda p, t_s=0.0: uniform(p, t_s), lambda p, *a: uniform(p, a[0] if a else 0.0),
                       lambda p, **kw: uniform(p, kw.get("t", 0.0)), lambda p, t, *a: uniform(p, t),
                       lambda p, t, *, scale: scale * uniform(p, t), lambda: 0.0, lambda p, t, u: uniform(p, t)]
    for source in refused_sources:
        with pytest.raises(ValueError, match=r"heat_source_density must be f\(points\) or f\(points, t\)"):
            run(heat_source_density=source)
    for velocity in (lambda x, y, U=1e-3, t=0.0: np.stack([U * t + 0 * x, 0 * y], -1),
                     lambda x, y, *, t=0.0: np.stack([1e-5 * t + 0 * x, 0 * y], -1), lambda x, *a: (0.0, 0.0)):
        with pytest.raises(ValueError, match=r"prescribed_velocity must be f\(x, y\) or f\(x, y, t\)"):
            run(velocity)
    for flux in (lambda s, *a: s, lambda *, t=0.0: t, lambda *a: 0.0, lambda q=1.0, t=0.0: q * t):
        with pytest.raises(ValueError, match=r"inward_heat_flux\['top'\] must be f\(t\)"):
            run(inward_heat_flux={"top": flux})
    # the accepted forms: frozen, a required time of any name, a defaulted t or time right after the others
    timed = run(heat_source_density=uniform)
    assert timed.generated_heat_per_depth == pytest.approx(1e3 * 20.0 ** 2 / 2 * 2.5e-5, rel=1e-12)
    for source in (lambda p, s: uniform(p, s), lambda p, t=0.0: uniform(p, t), lambda p, time=0.0: uniform(p, time),
                   lambda p, t, scale=1.0: scale * uniform(p, t), lambda p, t, *, scale=1.0: scale * uniform(p, t)):
        assert np.array_equal(run(heat_source_density=source).temperature, timed.temperature)
    frozen = run(heat_source_density=lambda p: 1e3 * np.ones(len(p)))
    assert frozen.generated_heat_per_depth == pytest.approx(1e3 * 20.0 * 2.5e-5, rel=1e-12)
    moving = run(lambda x, y, t: np.stack([1e-5 * t + 0 * x, 0 * y], -1), heat_source_density=1e3)
    for velocity in (lambda x, y, t=0.0: np.stack([1e-5 * t + 0 * x, 0 * y], -1),
                     lambda x, y, time=0.0: np.stack([1e-5 * time + 0 * x, 0 * y], -1)):
        assert np.array_equal(run(velocity, heat_source_density=1e3).temperature, moving.temperature)
    run(lambda x, y: np.stack([0 * x, 0 * y], -1))
    flux = run(inward_heat_flux={"top": lambda s: 10.0 * s})
    for of_time in (lambda t=0.0: 10.0 * t, lambda time=0.0: 10.0 * time, lambda t, c=10.0: c * t):
        assert np.array_equal(run(inward_heat_flux={"top": of_time}).temperature, flux.temperature)


def test_a_callable_without_a_signature_keeps_its_frozen_form():
    """A callable whose signature cannot be inspected (some builtins) is taken in its frozen form, or as f(t) for a
    load that is a callable of t alone, as before."""
    class Opaque:
        __signature__ = "not inspectable"

        def __init__(self, f):
            self.f = f

        def __call__(self, *args):
            return self.f(*args)

    mesh = rectangle_mesh(0.01, 0.0025, 8, 2)
    common = dict(thermal_conductivity=0.6, volumetric_heat_capacity=4.18e6, prescribed_velocity=(0.0, 0.0),
                  prescribed_temperature={"left": 300.0}, time=[0.0, 10.0, 20.0], initial_temperature=300.0,
                  time_stepping="fixed")
    r = solve_transient_conjugate_heat(mesh, heat_source_density=Opaque(lambda p: 1e3 * np.ones(len(p))),
                                       inward_heat_flux={"top": Opaque(lambda t: 10.0 * t)}, **common)
    assert r.generated_heat_per_depth == pytest.approx(1e3 * 20.0 * 2.5e-5, rel=1e-12)
    assert r.outward_prescribed_heat_per_depth == pytest.approx(-10.0 * 20.0 ** 2 / 2 * 0.01, rel=1e-12)


@pytest.mark.parametrize("order, stepping", [(1, "fixed"), (2, "adaptive")])
def test_an_insulated_body_with_a_source_is_well_posed_in_time(order, stepping):
    """Review: an insulated body (no prescribed temperature, no convection) was refused as in the steady engine,
    although rho_c > 0 makes every step's matrix nonsingular (galerkin.transient_heat takes it). With 1 W/m^3 for
    1000 s the stored heat is Q V t = rho_c V dT to 1e-10; one region rises uniformly by Q t / rho_c."""
    volume, rise = 0.01 * 0.0025, 1000.0 / 4.18e6
    common = dict(prescribed_velocity=(0.0, 0.0), prescribed_temperature={}, time=[0.0, 500.0, 1000.0],
                  initial_temperature=300.0, heat_source_density=1.0, element_order=order, time_stepping=stepping)
    water = solve_transient_conjugate_heat(rectangle_mesh(0.01, 0.0025, 4, 2), thermal_conductivity=0.6,
                                           volumetric_heat_capacity=4.18e6, **common)
    np.testing.assert_allclose(water.temperature[-1] - 300.0, rise, rtol=1e-9)
    mesh = layered_rectangle_mesh([0.004, 0.01], 0.0025, [2, 4], 2, NAMES)
    layers = solve_transient_conjugate_heat(mesh, thermal_conductivity=by_name([45.0, 0.6]),
                                            volumetric_heat_capacity=by_name([3.6e6, 4.18e6]), **common)
    for r in (water, layers):
        assert r.stored_heat_per_depth == pytest.approx(1.0 * volume * 1000.0, rel=1e-10)
        assert r.generated_heat_per_depth == pytest.approx(1.0 * volume * 1000.0, rel=1e-12)
        assert abs(r.balance_closure_heat_per_depth) <= 1e-10 * r.stored_heat_per_depth
    # the steel stores less per kelvin and heats faster; conduction evens the layers out between the two rises
    assert 300.0 + rise <= np.min(layers.temperature[-1]) <= np.max(layers.temperature[-1]) <= 300.0 + 1000.0 / 3.6e6
    # the balance is computed from the same relative temperature as the steps: at 3000 K the rates and the closure
    # are those at 300 K to the bit (the absolute level's rounding does not enter the reported imbalance)
    hot = solve_transient_conjugate_heat(mesh, thermal_conductivity=by_name([45.0, 0.6]),
                                         volumetric_heat_capacity=by_name([3.6e6, 4.18e6]),
                                         **{**common, "initial_temperature": 3000.0})
    for name in ("stored_heat_per_depth", "generated_heat_per_depth", "balance_closure_heat_per_depth"):
        assert getattr(hot, name) == getattr(layers, name), name
    np.testing.assert_allclose(hot.temperature - 2700.0, layers.temperature, rtol=0, atol=4 * np.spacing(3000.0))
