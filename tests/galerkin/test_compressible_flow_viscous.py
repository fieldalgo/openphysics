# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow with viscosity and heat conduction (stage 2: gates N0-N3 and N7-N11 registered
2026-12-22, with amendment 1; docs/packages/galerkin/compressible_flow.md).

The suite runs the cheaper levels; the registered finest levels (N1 at n = 64) are study runs on the page.
"""
import numpy as np
import pytest

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh


@pytest.mark.parametrize("jitter", [0.0, 0.2], ids=["right_angle", "perturbed"])
@pytest.mark.parametrize("aspect", [1, 10, 100])
def test_n0_wall_shear_and_heat_flux_on_stretched_triangles(aspect, jitter, record_property):
    errors = [cc.wall_flux_errors(aspect, ny, jitter) for ny in (8, 16, 32)]
    shear, heat = np.array(errors).T
    orders = {"shear": np.log2(shear[:-1] / shear[1:]).tolist(), "heat": np.log2(heat[:-1] / heat[1:]).tolist()}
    record_property("shear", shear.tolist())
    record_property("heat", heat.tolist())
    record_property("orders", orders)
    bound = 2e-2 if aspect <= 10 else 1e-1           # aspect ratio 100: reported against 10 %
    assert shear[1] <= bound and heat[1] <= bound
    if aspect <= 10:
        assert min(orders["shear"] + orders["heat"]) >= 0.9


def _l2(result, mesh, exact, k=-1):
    area = cc.cell_areas(mesh)
    return float(np.sqrt(np.sum(area * (result.velocity[k][:, 0] - exact) ** 2) / np.sum(area)))


@pytest.mark.slow
@pytest.mark.parametrize("jitter", [False, True], ids=["structured", "perturbed"])
def test_n1_decaying_shear_wave(jitter, record_property):
    errors, rates = [], []
    for n in (16, 32):
        result, mesh, exact, fitted, rate = cc.shear_wave(n, jitter=jitter)
        errors.append(_l2(result, mesh, exact) / 1e-3)
        rates.append(fitted / rate - 1)
        record_property(f"n{n}", {"l2_u_over_eps": errors[-1], "rate_error": rates[-1], "steps": result.step_count})
    order = float(np.log2(errors[0] / errors[1]))
    record_property("order", order)
    assert order >= 1.8


def _couette_errors(ny, lower):
    result, speed, temp, u_wall, mu, k = cc.couette(ny, lower=lower, end_time=5.0)
    y = result.cell_centroids[:, 1]
    rise = temp(0.5) - 1.0 if lower == "isothermal" else temp(0.0) - 1.0
    eu = float(np.abs(result.velocity[-1][:, 0] - speed(y)).max() / u_wall)
    et = float(np.abs(result.temperature[-1] - temp(y)).max() / rise)
    top = result.wall_edge_midpoints[:, 1] > 0.5
    heat_top = result.inward_heat_flux[-1][top]
    heat_bottom = result.inward_heat_flux[-1][~top]
    return result, eu, et, heat_top, heat_bottom, u_wall, mu, k, rise


@pytest.mark.slow
def test_n2_couette_with_viscous_heating(record_property):
    rows = [_couette_errors(ny, "isothermal") for ny in (8, 16, 32)]
    et = np.array([r[2] for r in rows])
    order = np.log2(et[:-1] / et[1:])
    result, eu, _et, heat_top, heat_bottom, u_wall, mu, _k, _rise = rows[-1]
    exact = mu * u_wall * u_wall / 2.0                 # each plate takes half the dissipation
    heat_error = max(np.abs(-heat_top / exact - 1).max(), np.abs(-heat_bottom / exact - 1).max())
    record_property("u_error", [r[1] for r in rows])
    record_property("t_error_over_rise", et.tolist())
    record_property("t_orders", order.tolist())
    record_property("heat_error", float(heat_error))
    assert rows[-1][1] <= 1e-3 and et[-1] <= 1e-3
    assert order.min() >= 1.8
    assert heat_error <= 1e-2


@pytest.mark.slow
def test_n3_adiabatic_lower_plate(record_property):
    result, _eu, et, heat_top, heat_bottom, u_wall, mu, _k, rise = _couette_errors(32, "adiabatic")
    y = result.cell_centroids[:, 1]
    near = np.argsort(y)[:8]                            # the lowest cells, extrapolated to the wall
    wall = float(np.mean(result.temperature[-1][near]))
    exact_wall = 1.0 + rise
    heat_error = float(np.abs(-heat_top / (mu * u_wall * u_wall) - 1).max())
    record_property("t_error_over_rise", et)
    record_property("wall_temperature_error_over_rise", abs(wall - exact_wall) / rise)
    record_property("heat_error_top", heat_error)
    assert et <= 5e-3
    assert np.all(heat_bottom == 0.0)
    assert heat_error <= 1e-2


@pytest.mark.slow
def test_plate_regression_guard(record_property):
    # regression guard on N5's coarsest mesh (M 2, adiabatic, dy 4e-3; not a registered gate: N4 and N5 are
    # registered, not met, and their ladders are study runs on the page)
    result, _mesh, free = cc.plate(2.0, 1e5, 4e-3, wall="adiabatic", law="sutherland", max_steps=10**6)
    x, cf_, _q = cc.plate_measures(result, free)
    reference = cc.similarity_plate(2.0, sutherland=cc.WHITE_AIR["sutherland_temperature"], edge_temperature=300.0,
                                    wall_temperature_ratio=None)
    error = float(np.abs(cf_ / reference[0] - 1).max())
    cells = (result.cell_centroids[:, 0] >= 0.2) & (result.cell_centroids[:, 0] <= 0.8) & \
        (result.cell_centroids[:, 1] < 4e-3)
    wall = float(np.abs(result.temperature[-1][cells] / free["T"] / reference[2] - 1).max())
    record_property("cf_error", error)
    record_property("wall_temperature_error", wall)
    # measured 8.8 % and 4.0 % with the correction along the centroid line, 16.5 % and 2.2 % with the correction along
    # the edge normal (after review; finer levels improved: M 2 at dy 2e-3 on the long plate 3.8 % -> 2.1 %)
    assert error <= 0.20 and wall <= 0.04


def _random_box(seed=5):
    rng = np.random.default_rng(seed)
    modes = [(1, 0), (0, 1), (1, 1), (2, 1)]
    c = rng.uniform(-1, 1, size=(4, len(modes)))

    def f(x, q, mean, amp):
        out = np.full(len(x), mean)
        for (a, b), w in zip(modes, c[q]):
            out += amp / len(modes) * w * np.sin(np.pi * a * x[:, 0]) * np.sin(np.pi * b * x[:, 1] + 0.3)
        return out
    return f


def test_n7_closed_box_conserves_with_viscosity(record_property):
    mesh = cc.perturbed(rectangle_mesh(1.0, 1.0, 12, 12), 1 / 12)
    f = _random_box()
    wall = cf.NoSlipWall()
    result = cf.solve_compressible_flow_2d(
        mesh, gas=cc.UNIT_GAS, initial_mass_density=lambda x: f(x, 0, 1.0, 0.3),
        initial_velocity=lambda x: np.column_stack([f(x, 1, 0.0, 0.4), f(x, 2, 0.0, 0.4)]),
        initial_pressure=lambda x: f(x, 3, 1.0, 0.3), boundary_conditions={t: wall for t in
                                                                         ("left", "right", "bottom", "top")},
        end_time=0.45, transport_model=cf.ConstantTransport(dynamic_viscosity=0.01, thermal_conductivity=0.05))
    area = cc.cell_areas(mesh)

    def totals(k):
        rho, u, p = result.density[k], result.velocity[k], result.pressure[k]
        energy = p / 0.4 + 0.5 * rho * (u ** 2).sum(axis=1)
        speed = np.linalg.norm(u, axis=1) + np.sqrt(1.4 * p / rho)
        return (np.array([np.sum(area * rho), *np.sum(area[:, None] * rho[:, None] * u, axis=0),
                          np.sum(area * energy)]),
                np.array([np.sum(area * rho), np.sum(area * rho * speed), np.sum(area * rho * speed),
                          np.sum(area * energy)]))
    v0, scale = totals(0)
    v1, _ = totals(-1)
    impulse = result.boundary_impulse_per_depth.sum(axis=0)
    mass_energy = (np.abs(v1 - v0) / scale)[[0, 3]]
    momentum = np.abs(v1[1:3] - v0[1:3] + impulse) / scale[1:3]
    record_property("steps", result.step_count)
    record_property("mass_energy", mass_energy.tolist())
    record_property("momentum_minus_impulse", momentum.tolist())
    assert result.step_count >= 200
    assert mass_energy.max() <= 1e-13
    assert momentum.max() <= 1e-12


def test_n8_uniform_state_with_viscosity(record_property):
    mesh = cc.perturbed(rectangle_mesh(1.0, 1.0, 10, 10), 0.1)
    x = cf.Periodic(tags=("left", "right"), translation=(1.0, 0.0))
    y = cf.Periodic(tags=("bottom", "top"), translation=(0.0, 1.0))
    transport = cf.SutherlandTransport(reference_dynamic_viscosity=0.02, reference_temperature=1.0,
                                       sutherland_temperature=0.4, prandtl_number=0.7)
    result = cf.solve_compressible_flow_2d(
        mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.3, -0.2), initial_pressure=1.0,
        boundary_conditions={"left": x, "right": x, "bottom": y, "top": y}, end_time=0.3, transport_model=transport)
    deviation = max(np.abs(result.density[-1] - 1).max(), np.abs(result.velocity[-1] - [0.3, -0.2]).max(),
                    np.abs(result.pressure[-1] - 1).max())
    record_property("steps", result.step_count)
    record_property("deviation", float(deviation))
    assert result.step_count >= 200
    assert deviation <= 1e-12


def test_n10_refusals():
    with pytest.raises(ValueError):
        cf.ConstantTransport(dynamic_viscosity=0.0, thermal_conductivity=1.0)
    with pytest.raises(ValueError):
        cf.ConstantTransport(dynamic_viscosity=1.0, thermal_conductivity=-1.0)
    for name in ("reference_dynamic_viscosity", "reference_temperature", "sutherland_temperature", "prandtl_number"):
        values = dict(cc.WHITE_AIR, prandtl_number=0.72)          # White's air values (compressible_cases)
        values[name] = 0.0
        with pytest.raises(ValueError):
            cf.SutherlandTransport(**values)
    with pytest.raises(ValueError):
        cf.NoSlipWall(prescribed_temperature=0.0)
    with pytest.raises(TypeError):
        cf.NoSlipWall(prescribed_temperature="300")
    with pytest.raises(TypeError):
        cf.ConstantTransport(dynamic_viscosity=True, thermal_conductivity=1.0)
    with pytest.raises(TypeError):
        cf.ConstantTransport(1.0, 1.0)
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    wall = cf.NoSlipWall()
    options = dict(gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.0, 0.0), initial_pressure=1.0,
                   boundary_conditions={t: wall for t in ("left", "right", "bottom", "top")}, end_time=0.01)
    with pytest.raises(ValueError, match="NoSlipWall needs"):
        cf.solve_compressible_flow_2d(mesh, **options)
    with pytest.raises(TypeError, match="transport_model"):
        cf.solve_compressible_flow_2d(mesh, transport_model=1.0, **options)


def test_n11_injections(monkeypatch, record_property):
    base = _couette_errors(8, "isothermal")
    errors = {}

    monkeypatch.setattr(cf, "_edge_gradient", lambda ax, ay, ql, qr, dist, dx, dy, nx, ny: (ax, ay))
    errors["a_no_normal_correction"] = _couette_errors(8, "isothermal")[2]
    monkeypatch.undo()

    real_flux = cf._viscous_flux

    def no_work(gx, gy, u, v, mu, k, n):
        f = real_flux(gx, gy, u, v, mu, k, n)
        work = real_flux(gx, gy, u, v, mu, 0.0 * k, n)[:, 3]
        f[:, 3] -= work
        return f
    monkeypatch.setattr(cf, "_viscous_flux", no_work)
    errors["b_no_viscous_work"] = _couette_errors(8, "adiabatic")[2]
    monkeypatch.undo()

    real = cf._coefficients
    monkeypatch.setattr(cf, "_coefficients",
                        lambda model, t, cp: (real(model, t, cp)[0], real(model, t, cp)[1] * 0.72 ** 2))
    errors["c_prandtl_inverted"] = _couette_errors(8, "isothermal")[2]
    monkeypatch.undo()

    monkeypatch.setattr(cf, "_no_slip_ghost", lambda rho, u, v, p, uw: np.column_stack([rho, u, v, p]))
    errors["d_ghost_not_mirrored"] = _couette_errors(8, "isothermal")[2]
    monkeypatch.undo()

    record_property("baseline", {"u": base[1], "t": base[2]})
    record_property("injected", errors)
    # each defect moves its measure well above the baseline (T error 8e-3 at ny = 8). (d) is no longer detected
    # by N2-N3 since the review's wall-flux fix (a no-slip wall edge passes only the pressure, so the ghost's
    # tangential velocity enters no flux): registered, not met, recorded on the page
    assert errors["a_no_normal_correction"] > 2 * base[2] or errors["a_no_normal_correction"] > 1e-2
    assert errors["b_no_viscous_work"] > 0.1
    assert errors["c_prandtl_inverted"] > 0.1




def _hlle_and_the_remedy_add_no_friction_at_a_no_slip_wall(record_property):
    # found in review: HLLE's flux at a no-slip wall carried a tangential momentum flux of its own; near a shock the
    # carbuncle remedy switched wall cells to HLLE. No-slip wall edges now use HLLC and pass only the wall pressure,
    # so the wall traction's tangential part is the viscous shear (with HLLE before: 6.9 times the shear). HLLE's
    # interior dissipation still changes a 5-cell layer (shear 51 % off HLLC's here, 91 % before), hence the warning
    with pytest.warns(RuntimeWarning, match="riemann_solver='hlle' with a transport_model"):
        hlle, _mesh, free = cc.plate(1.5, 1e4, 8e-3, wall="adiabatic", law="sutherland", riemann_solver="hlle",
                                     max_steps=10**6)
    hllc, _mesh, _free = cc.plate(1.5, 1e4, 8e-3, wall="adiabatic", law="sutherland", max_steps=10**6)
    x = hllc.wall_edge_midpoints[:, 0]
    sel = (x >= 0.2) & (x <= 0.8)
    shear_e, shear_c = hlle.wall_shear_stress[-1][sel], hllc.wall_shear_stress[-1][sel]
    difference = float(np.abs(shear_e / shear_c - 1).max())
    record_property("hlle_vs_hllc_shear", difference)
    for result, shear in ((hlle, shear_e), (hllc, shear_c)):
        tangential = float(np.abs(result.wall_traction[-1][sel, 0] - shear).max() / np.abs(shear).max())
        record_property("traction_minus_shear", tangential)
        assert tangential <= 1e-12


def test_a_wall_velocity_through_the_wall_is_refused():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    leak = cf.NoSlipWall(prescribed_velocity=(0.1, 0.1))
    wall = cf.NoSlipWall()
    with pytest.raises(ValueError, match="'top'.*normal to the wall"):
        cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.0, 0.0),
                                      initial_pressure=1.0, end_time=0.01,
                                      boundary_conditions={"left": wall, "right": wall, "bottom": wall, "top": leak},
                                      transport_model=cf.ConstantTransport(dynamic_viscosity=0.01,
                                                                           thermal_conductivity=0.01))


_AIR_TRANSPORT = dict(reference_dynamic_viscosity=1.716e-5, prandtl_number=0.72, reference_temperature=273.0,
                      sutherland_temperature=111.0)                          # White's air values (compressible_cases)


def _sutherland_mu(t):
    return 1.716e-5 * (t / 273.0) ** 1.5 * 384.0 / (t + 111.0)


def _rest_ripple_on_thin_cells_decays(record_property):
    # the review's case: air at rest at 300 K and 1000 Pa between walls at 300 K, H = 1 mm, slip walls at the
    # ends, 8 x 8 split cells of aspect ratio 20, a random 0.1 % temperature ripple, to 0.5 H^2/nu. With the
    # correction along the centroid line it grew to 604 K; it must decay
    gas = cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=287.05)
    h, t0, p = 1e-3, 300.0, 1000.0
    mesh = rectangle_mesh(20 * h, h, 8, 8)
    nu = _sutherland_mu(t0) * 287.05 * t0 / p
    ripple = np.random.default_rng(0).uniform(-1, 1, len(mesh.triangles))
    wall, slip = cf.NoSlipWall(prescribed_temperature=t0), cf.SlipWall()
    end = 0.5 * h * h / nu
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=p / 287.05 / (t0 * (1 + 1e-3 * ripple)), initial_velocity=(0.0, 0.0),
        initial_pressure=p, boundary_conditions=dict(left=slip, right=slip, bottom=wall, top=wall), end_time=end,
        output_times=np.linspace(0, 1, 5)[1:-1] * end, transport_model=cf.SutherlandTransport(**_AIR_TRANSPORT))
    deviation = np.abs(result.temperature - t0).max(axis=1)
    record_property("max_abs_t_minus_t0", deviation.tolist())
    assert np.all(np.diff(deviation) < 0)
    assert deviation[-1] <= 1e-2 * deviation[0]


def _couette_on_cells_of_aspect_ratio_1000(record_property):
    # the review's case: Couette flow with Sutherland's law between walls at 300 K and 450 K (the upper at 600 m/s),
    # ny = 8 cells of aspect ratio 1000, from linear profiles; 118 % off with the correction along the centroid line
    from scipy.integrate import quad
    from scipy.optimize import brentq
    gas = cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=287.05)
    r, pr, cp = 287.05, 0.72, 3.5 * 287.05
    h, u, t0, t1, p, ny = 1e-4, 600.0, 300.0, 450.0, 300.0, 8
    length = 3 * h / ny * 1000
    mesh = rectangle_mesh(length, h, 3, ny)
    a = (t1 - t0 + pr * u * u / 2 / cp) / u
    f = lambda s_: quad(lambda s: _sutherland_mu(t0 + a * s - pr * s * s / 2 / cp), 0, s_, epsabs=0, epsrel=1e-11)[0]
    nu = _sutherland_mu(t1) * r * t1 / p
    side = cf.Periodic(tags=("left", "right"), translation=(length, 0.0))
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=lambda x: p / r / (t0 + (t1 - t0) * x[:, 1] / h),
        initial_velocity=lambda x: np.outer(u * x[:, 1] / h, [1.0, 0.0]), initial_pressure=p,
        end_time=3.5 * h * h / nu / 3, courant_number=1.0, transport_model=cf.SutherlandTransport(**_AIR_TRANSPORT),
        boundary_conditions=dict(left=side, right=side, bottom=cf.NoSlipWall(prescribed_temperature=t0),
                                 top=cf.NoSlipWall(prescribed_velocity=(u, 0.0), prescribed_temperature=t1)))
    exact = np.array([brentq(lambda s: f(s) / f(u) - v, 0, u) for v in result.cell_centroids[:, 1] / h])
    error = float(np.abs(result.velocity[-1][:, 0] - exact).max() / u)
    record_property("max_u_error_over_u", error)
    assert error <= 1e-2                                     # 2.3e-3 measured when this test was added


def test_review_cases_no_slip_wall_flux_and_thin_cells(record_property):
    # the review's cases in one test (merged so that the slow list holds tests of 30 s or more): HLLE at a no-slip
    # wall, a heat ripple at rest on cells of aspect ratio 20, Couette flow on cells of aspect ratio 1000
    _hlle_and_the_remedy_add_no_friction_at_a_no_slip_wall(record_property)
    _rest_ripple_on_thin_cells_decays(record_property)
    _couette_on_cells_of_aspect_ratio_1000(record_property)
