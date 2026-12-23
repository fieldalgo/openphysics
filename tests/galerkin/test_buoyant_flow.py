# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow: the registered checks B1-B9 and the fault injections (registration of 2026-12-22 and
its amendment 1). B4 (scikit-fem) is in test_crosscheck_skfem_buoyant_flow.py. Cases are in buoyant_flow_cases.py.

References for B3 (the originals were not seen; values quoted from the secondary source "Spectral element
simulations of buoyancy-driven flow", arXiv physics/0305049, which lists both): Hortmann, Peric and Scheuerer
(1990), Int. J. Numer. Methods Fluids 11, 189-207, mean Nu 2.245, 4.522, 8.825 at Ra 1e4, 1e5, 1e6; de Vahl
Davis (1983), Int. J. Numer. Methods Fluids 3, 249-264, mean Nu 1.118 at Ra 1e3.
"""
import numpy as np
import pytest

import buoyant_flow_cases as cases
from galerkin import buoyant_flow as bf
from galerkin.buoyant_flow import BuoyantFlowConvergenceError

HORTMANN = {1e4: 2.245, 1e5: 4.522, 1e6: 8.825}
DE_VAHL_DAVIS = {1e3: 1.118}
LE_QUERE_1E6 = 8.8252


def relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), np.finfo(float).tiny))


# ------------------------------------------------------------------------------------------------- B1 manufactured

@pytest.mark.parametrize("layer", [None, 0.25])
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_b1_the_manufactured_solution_converges_at_the_element_orders(layer, stabilization):
    rows = [cases.manufactured(n, layer, stabilization)[0] for n in (8, 16, 32)]
    for key, least in (("u_L2", 2.8), ("T_L2", 2.8), ("p_L2", 1.8), ("u_H1", 1.8), ("T_H1", 1.8)):
        values = [r[key] for r in rows]
        order = cases.orders(values)[-1]
        print(f"B1 {layer} {stabilization} {key}: {', '.join(f'{v:.3e}' for v in values)}; order {order:.2f}")
        assert order >= least, (key, values)


# ------------------------------------------------------------------------------------------------- B2 slot

@pytest.mark.parametrize("solid", [False, True])
def test_b2_the_developed_slot_flow_is_the_cubic(solid):
    errors = []
    for n in (4, 8, 16):
        result, v_exact, walls = cases.slot(n, solid)
        error, sideways = cases.slot_error(result, v_exact)
        errors.append(error)
        print(f"B2 solid {solid} n {n}: mid-height |v - v_exact| / max|v| {error:.3e}, |u| {sideways:.1e}, "
              f"fluid walls {walls}")
    # the Galerkin solution of this one-dimensional problem is exact at the nodes, so the error is rounding and
    # its order says nothing: the threshold 1e-3 is met at every size
    assert errors[-1] <= 1e-3
    # post hoc, reported only: the L2 error over the fluid, which P2 cannot make exact for a cubic
    l2 = [cases.slot_l2(*cases.slot(n, solid)[:2]) for n in (4, 8, 16)]
    print(f"B2 solid {solid} post hoc L2: {', '.join(f'{v:.3e}' for v in l2)}; orders "
          f"{', '.join(f'{o:.2f}' for o in cases.orders(l2))}")


# ------------------------------------------------------------------------------------------------- B3 cavity

@pytest.mark.parametrize("ra", [1e3, 1e4])
def test_b3_the_side_heated_cavity_on_one_mesh(ra):
    _mesh, result = cases.cavity(32, ra)
    hot, cold = cases.nusselt(result)
    reference = HORTMANN.get(ra, DE_VAHL_DAVIS.get(ra))
    print(f"B3 Ra {ra:g} h 1/32: Nu {hot:.6f} (cold {cold:.6f}), reference {reference}, rel {abs(hot / reference - 1):.2e}")
    assert abs(hot / reference - 1) <= (1e-2 if ra == 1e3 else 2e-3)
    assert abs(hot - cold) <= max(result.relative_energy_balance, 1e-12) * hot + 1e-12


@pytest.mark.slow
@pytest.mark.parametrize("ra", [1e3, 1e4, 1e5])
def test_b3_the_side_heated_cavity_converges_to_the_references(ra):
    values = []
    for n in (32, 64, 128):
        _mesh, result = cases.cavity(n, ra)
        hot, cold = cases.nusselt(result)
        values.append(hot)
        print(f"B3 Ra {ra:g} h 1/{n}: Nu {hot:.6f} cold {cold:.6f} balance {result.relative_energy_balance:.2e}")
        assert abs(hot - cold) <= max(result.relative_energy_balance, 1e-12) * hot + 1e-12
        assert result.relative_energy_balance <= 1e-3
    reference = HORTMANN.get(ra, DE_VAHL_DAVIS.get(ra))
    assert abs(values[-1] / reference - 1) <= (1e-2 if ra == 1e3 else 2e-3)
    d1, d2 = abs(values[1] - values[0]), abs(values[2] - values[1])
    print(f"B3 Ra {ra:g}: differences {d1:.2e}, {d2:.2e}")
    assert d1 >= 2 * d2


@pytest.mark.slow
def test_b3_the_cavity_at_ra_1e6_on_the_finest_ladder_under_ten_minutes():
    # registered: 1/64, 1/128, 1/256 or the finest under 10 minutes; 1/64 took 277 s and 1/128 does not fit, so the
    # ladder is 1/16, 1/32, 1/64
    values = []
    for n in (16, 32, 64):
        _mesh, result = cases.cavity(n, 1e6)
        hot, cold = cases.nusselt(result)
        values.append(hot)
        print(f"B3 Ra 1e6 h 1/{n}: Nu {hot:.6f} cold {cold:.6f} balance {result.relative_energy_balance:.2e}; "
              f"Le Quere {LE_QUERE_1E6}: rel {abs(hot / LE_QUERE_1E6 - 1):.2e}")
        assert abs(hot - cold) <= max(result.relative_energy_balance, 1e-12) * hot + 1e-12
    assert abs(values[-1] / HORTMANN[1e6] - 1) <= 2e-3
    d1, d2 = abs(values[1] - values[0]), abs(values[2] - values[1])
    print(f"B3 Ra 1e6: differences {d1:.2e}, {d2:.2e}")
    assert d1 >= 2 * d2


# ------------------------------------------------------------------------------------------------- B5 energy

def test_b5_the_energy_balance_and_the_two_walls():
    _mesh, result = cases.cavity(32, 1e4)
    hot, cold = cases.nusselt(result)
    heat = result.heat
    sums = [np.sum(heat.generated_heat_rate_per_depth), np.sum(heat.reaction_heat_rate_per_depth),
            np.sum(heat.advective_heat_rate_per_depth)]
    identity = abs(sums[0] + sums[1] - sums[2]) / max(np.sum(np.abs(heat.reaction_heat_rate_per_depth)), 1e-300)
    advective = abs(np.sum(heat.advective_heat_rate_per_depth) - heat.exterior_enthalpy_outflow_per_depth
                    - heat.velocity_divergence_heat_rate_per_depth - heat.interior_jump_heat_rate_per_depth) \
        / max(np.sum(np.abs(heat.advective_heat_rate_per_depth)), 1e-300)
    print(f"B5: identities {identity:.1e}, {advective:.1e}; balance {result.relative_energy_balance:.1e}; Nu {hot}, "
          f"{cold}")
    assert identity <= 1e-10 and advective <= 1e-10
    assert abs(hot - cold) <= max(result.relative_energy_balance, 1e-12) * hot + 1e-12


# ------------------------------------------------------------------------------------------------- B6 scaling

@pytest.fixture(scope="module")
def cavity_1e4():
    return cases.cavity(16, 1e4)[1]


def _same(a, b, pressure_scale=1.0):
    return (relative(a.velocity, b.velocity), relative(a.temperature, b.temperature),
            relative(cases.mean_free_pressure(a), pressure_scale * cases.mean_free_pressure(b)))


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_b6a_density_and_viscosity_scaled_together(cavity_1e4, k):
    _mesh, scaled = cases.cavity(16, 1e4, mass_density=k, dynamic_viscosity=k * cases.PR)
    du, dT, dp = _same(scaled, cavity_1e4, pressure_scale=k)
    print(f"B6a k {k:g}: u {du:.1e} T {dT:.1e} p/k {dp:.1e}")
    assert max(du, dT, dp) <= 1e-9


@pytest.mark.parametrize("s", [1e-3, 1e3])
def test_b6b_conductivity_and_heat_capacity_scaled_together(cavity_1e4, s):
    _mesh, scaled = cases.cavity(16, 1e4, thermal_conductivity=s, volumetric_heat_capacity=s)
    du, dT, dp = _same(scaled, cavity_1e4)
    print(f"B6b s {s:g}: u {du:.1e} T {dT:.1e} p {dp:.1e}")
    assert max(du, dT, dp) <= 1e-9


@pytest.mark.parametrize("c", [1e-2, 10.0])
def test_b6c_expansion_and_gravity_traded(cavity_1e4, c):
    _mesh, scaled = cases.cavity(16, 1e4, volumetric_expansion_coefficient=c * cases.BETA,
                                 gravitational_acceleration=(0.0, -1e4 * cases.PR / cases.BETA / c))
    du, dT, dp = _same(scaled, cavity_1e4)
    print(f"B6c c {c:g}: u {du:.1e} T {dT:.1e} p {dp:.1e}")
    assert max(du, dT, dp) <= 1e-9


@pytest.mark.parametrize("shift", [-0.3, 0.3])
def test_b6d_moving_the_reference_temperature_changes_only_the_pressure(cavity_1e4, shift):
    _mesh, moved = cases.cavity(16, 1e4, reference_temperature=0.5 + shift)
    du, dT, dp = _same(moved, cavity_1e4)
    print(f"B6d shift {shift}: u {du:.1e} T {dT:.1e} p {dp:.1e}")
    assert max(du, dT) <= 1e-9
    assert dp > 1e-3                                            # the hydrostatic part changes


# ------------------------------------------------------------------------------------------------- B7 beta = 0

@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_b7_without_buoyancy_it_is_navier_stokes_then_conjugate_heat(stabilization):
    from galerkin.conjugate_heat import solve_conjugate_heat
    from galerkin.navier_stokes import solve_navier_stokes

    def push(x, y):
        return np.stack(np.broadcast_arrays(2e3 * np.sin(np.pi * y), 0.0 * x), axis=-1).astype(float)

    mesh, result = cases.cavity(16, 1e4, layer=0.25, solid={"solid": 4.0, "fluid": 0.0}, body_force_density=push,
                                volumetric_expansion_coefficient=0.0, stabilization=stabilization)
    walls = {t: (0.0, 0.0) for t in ("left", "right", "top", "interface")}
    flow = solve_navier_stokes(result.fluid_mesh, mass_density=1.0, dynamic_viscosity=cases.PR,
                               prescribed_velocity=walls, body_force_density=push)
    heat = solve_conjugate_heat(mesh, thermal_conductivity={"solid": 5.0, "fluid": 1.0},
                                volumetric_heat_capacity={"solid": 0.0, "fluid": 1.0}, prescribed_velocity=flow,
                                prescribed_temperature={"left": 1.0, "right": 0.0},
                                heat_source_density={"solid": 4.0, "fluid": 0.0}, element_order=2,
                                stabilization=stabilization)
    du = relative(result.velocity, flow.velocity)
    dp = relative(result.pressure, flow.pressure)
    dT = relative(result.temperature, heat.temperature)
    print(f"B7 {stabilization}: u {du:.1e} p {dp:.1e} T {dT:.1e}; |u| {np.abs(flow.velocity).max():.3g}")
    assert np.abs(flow.velocity).max() > 1.0
    # Registered threshold 1e-10: registered, not met (u 1.6e-9, p 2.6e-9). galerkin.navier_stokes stops at a
    # normalized residual just under 1e-10, which leaves its own solution 1.6e-9 from converged: restarted from its
    # result it moves by that much. The observed gap is pinned here so that a change shows; the verdict is in the docs.
    assert dT <= 1e-9 and max(du, dp) <= 5e-9
    # post hoc: against navier_stokes restarted from its own solution (one more Newton pass), and conjugate_heat
    # with that flow, the agreement is inside the registered 1e-10
    again = solve_navier_stokes(result.fluid_mesh, mass_density=1.0, dynamic_viscosity=cases.PR,
                                prescribed_velocity=walls, body_force_density=push, initial_velocity=flow.velocity)
    heat2 = solve_conjugate_heat(mesh, thermal_conductivity={"solid": 5.0, "fluid": 1.0},
                                 volumetric_heat_capacity={"solid": 0.0, "fluid": 1.0}, prescribed_velocity=again,
                                 prescribed_temperature={"left": 1.0, "right": 0.0},
                                 heat_source_density={"solid": 4.0, "fluid": 0.0}, element_order=2,
                                 stabilization=stabilization)
    du2, dp2 = relative(result.velocity, again.velocity), relative(result.pressure, again.pressure)
    dT2 = relative(result.temperature, heat2.temperature)
    print(f"B7 {stabilization} post hoc (restarted): u {du2:.1e} p {dp2:.1e} T {dT2:.1e}")
    assert max(du2, dp2, dT2) <= 1e-10


# ------------------------------------------------------------------------------------------------- B8 Newton

def test_b8a_newton_converges_quadratically_without_stabilization():
    _mesh, result = cases.cavity(32, 1e5)
    r = [x for x in result.newton_residuals if x > 0]
    last = r[-3:]
    order = np.log(last[2] / last[1]) / np.log(last[1] / last[0])
    print(f"B8a: residuals {', '.join(f'{x:.1e}' for x in result.newton_residuals)}; order {order:.2f}")
    assert order >= 1.8


def test_b8c_too_little_continuation_raises_and_names_where_it_stopped():
    with pytest.raises(BuoyantFlowConvergenceError) as error:
        cases.cavity(32, 1e6, continuation_steps=1, newton_iterations=4)
    e = error.value
    print(f"B8c: {e}")
    assert e.fraction == 0.0 and e.residual > bf.TOLERANCE
    assert "largest fraction of g reached is 0" in str(e) and "residual" in str(e)
    assert e.path and not e.path[-1][3]
    _mesh, result = cases.cavity(32, 1e6)                       # the defaults converge
    print(f"B8c defaults: continuation {result.continuation}")
    assert result.continuation_requested == bf.CONTINUATION_STEPS and result.continuation[-1][3]


@pytest.mark.slow
def test_b8b_reported_the_cavity_at_ra_1e9():
    try:
        _mesh, result = cases.cavity(64, 1e9)
        hot, _cold = cases.nusselt(result)
        print(f"B8b Ra 1e9: converged, Nu {hot:.4f}, path {result.continuation}, warnings {result.warnings}")
    except BuoyantFlowConvergenceError as e:
        print(f"B8b Ra 1e9: {e}")


def test_the_warnings():
    _mesh, quiet = cases.cavity(16, 1e4)
    assert quiet.warnings == ()
    _mesh, hot = cases.cavity(16, 1e4, volumetric_expansion_coefficient=1.0, gravitational_acceleration=(0.0, -1e4 * cases.PR))
    assert any(w.startswith("non-Boussinesq") for w in hot.warnings)
    print(f"warnings: {hot.warnings}")
    _mesh, stratified = cases.cavity(16, 2e8, hot="top")        # stable: nearly at rest, estimate above 1e8
    print(f"warnings: {stratified.warnings}, Rayleigh {dict(stratified.rayleigh_number)}")
    assert any(w.startswith("turbulence likely") for w in stratified.warnings)
    assert not any(w.startswith("turbulence") for w in quiet.warnings)


# ------------------------------------------------------------------------------------------------- B9 at rest

@pytest.mark.slow
@pytest.mark.parametrize("ra", [1e4, 1e6])
def test_b9_a_fluid_heated_from_above_stays_at_rest_up_to_the_pressure_error(ra):
    norms = []
    for n in (32, 64, 128):
        _mesh, result = cases.cavity(n, ra, hot="top")
        largest = float(np.abs(result.velocity).max())
        norms.append(cases.velocity_l2(result))
        print(f"B9 Ra {ra:g} h 1/{n}: max|u| {largest:.3e} (alpha/L), L2 {norms[-1]:.3e}")
    order = cases.orders(norms)[-1]
    print(f"B9 Ra {ra:g}: L2 order {order:.2f}")
    assert order >= 2.5


# ------------------------------------------------------------------------------------------------- injections

def test_injection_a_the_buoyancy_sign_is_caught_by_b2_and_b1_not_by_b3(monkeypatch):
    honest_nu = cases.nusselt(cases.cavity(16, 1e4)[1])[0]
    original = bf._Coupled.buoyancy

    def flipped(self, temperature, s):
        load, dload = original(self, temperature, s)
        return -load, -dload
    monkeypatch.setattr(bf._Coupled, "buoyancy", flipped)
    result, v_exact, _walls = cases.slot(8)
    b2, _ = cases.slot_error(result, v_exact)
    b1 = cases.manufactured(8)[0]["u_L2"]
    flipped_nu = cases.nusselt(cases.cavity(16, 1e4)[1])[0]
    print(f"injection (a): B2 {b2:.2e}, B1 u L2 {b1:.2e}, B3 Nu {flipped_nu:.6f} vs {honest_nu:.6f}")
    assert b2 > 1e-3 and b1 > 1e-2
    # recorded: B3 cannot see it (the flow mirrors; the structured mesh is not mirror-symmetric, so Nu moves by
    # about 1e-4, inside B3's tolerance)
    assert abs(flipped_nu / HORTMANN[1e4] - 1) <= 2e-3


def test_injection_b_the_buoyancy_derivative_left_out_is_caught_by_the_newton_order(monkeypatch):
    original = bf._Coupled.buoyancy

    def no_derivative(self, temperature, s):
        load, dload = original(self, temperature, s)
        return load, 0 * dload
    monkeypatch.setattr(bf._Coupled, "buoyancy", no_derivative)
    try:
        _mesh, result = cases.cavity(32, 1e5)
        r = [x for x in result.newton_residuals if x > 0][-3:]
        order = np.log(r[2] / r[1]) / np.log(r[1] / r[0])
        print(f"injection (b): order {order:.2f}, residuals {result.newton_residuals}")
        assert order < 1.8
    except BuoyantFlowConvergenceError as e:
        print(f"injection (b): {e}")


def test_injection_c_density_for_heat_capacity_is_caught_by_b6a(cavity_1e4, monkeypatch):
    original = bf._Coupled.heat_parts

    def wrong(self, u, temperature):
        saved = self.rho_c
        self.rho_c = saved * self.flow.rho.mean()
        try:
            return original(self, u, temperature)
        finally:
            self.rho_c = saved
    monkeypatch.setattr(bf._Coupled, "heat_parts", wrong)
    # since Newton starts from the conduction solution (review item 3), the injected run (rho_c 1e3 times too large)
    # no longer converges: no result is returned, which B6a counts as caught (as injection (b) does)
    try:
        _mesh, scaled = cases.cavity(16, 1e4, mass_density=1e3, dynamic_viscosity=1e3 * cases.PR)
    except BuoyantFlowConvergenceError as e:
        print(f"injection (c): no result: {str(e)[:120]}")
        return
    du, dT, _dp = _same(scaled, cavity_1e4, pressure_scale=1e3)
    print(f"injection (c): B6a u {du:.1e} T {dT:.1e}")
    assert max(du, dT) > 1e-9


def test_injection_d_the_reference_temperature_ignored_is_caught_by_b6d(monkeypatch):
    # T_ref reaches only the pressure where the flux is fixed (a closed cavity, a slot with both ends prescribed), so
    # velocity checks cannot see it; B6d asserts that moving T_ref changes the pressure
    monkeypatch.setattr(bf._Coupled, "buoyancy", _buoyancy_without_t_ref)
    _mesh, base = cases.cavity(16, 1e4)
    _mesh, moved = cases.cavity(16, 1e4, reference_temperature=0.8)
    _du, _dT, dp = _same(moved, base)
    print(f"injection (d): B6d pressure change {dp:.1e}")
    assert not dp > 1e-3


def _buoyancy_without_t_ref(self, temperature, s):
    saved = self.t_ref
    self.t_ref = 0.0
    try:
        return _ORIGINAL_BUOYANCY(self, temperature, s)
    finally:
        self.t_ref = saved


_ORIGINAL_BUOYANCY = bf._Coupled.buoyancy


def test_injection_e_a_free_slip_interface_is_caught_by_b1(monkeypatch):
    honest = cases.manufactured(8, 0.25)[0]["u_L2"]
    original = bf.NavierStokes.__init__

    def free_interface(self, mesh, density, viscosity, prescribed, traction, force, axisymmetric=False):
        prescribed = {k: v for k, v in prescribed.items() if k != bf.INTERFACE}
        return original(self, mesh, density, viscosity, prescribed, traction, force, axisymmetric)
    monkeypatch.setattr(bf.NavierStokes, "__init__", free_interface)
    injected = cases.manufactured(8, 0.25)[0]["u_L2"]
    print(f"injection (e): B1 u L2 {injected:.2e} against {honest:.2e}")
    assert injected > 3 * honest
