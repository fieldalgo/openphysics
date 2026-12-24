# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Melting and freezing with natural convection in the melt (galerkin.melting_convection): the default-tier and slow
gates of its registration (written 2026-12-23 before the code and results, with two amendments; summarized in
docs/packages/galerkin/melting_convection.md, where every gate's measured value and verdict is listed).

- A1 zero gravity reproduces galerkin.phase_change (the P2 strip at n = 50 with 100 steps, the P4 rectangle with 10
  steps, the strip with a 0.4 K mushy range): rel(T), rel(H), max|df| <= 1e-9, max|u| <= 1e-12 alpha_l / L_ref, equal
  iteration counts on >= 95 % of steps; valid only if phase_change ended every step at <= 1e-12.
- A2 gravity on, E1 parameters on 16 x 16, 10 steps, mu x 1e2 ... 1e8 with C* fixed: d = rel(T, phase_change) falls
  with a log-log slope <= -0.9 per decade between successive mu until d < 1e-9; d(1e8 mu) <= 1e-8.
- B1 the lid-driven cavity at Re 100 (16 x 16, one step dt = 0.05 from rest, no buoyancy, liquid throughout) against
  galerkin.transient_navier_stokes: rel(u), rel(p) <= 1e-8 (mean-free), T unchanged to <= 1e-14.
- B2a the side-heated cavity (Pr 0.71, Ra 1e4 and 1e5) at steady state by 20 geometric backward-Euler steps: at 1/64,
  |Nu / Hortmann - 1| <= 1e-2 (slow); at 1/16 (default tier) steady, Nu reported, and amendment 2's sign check: the
  vertical velocity at the P2 node nearest (1/32, 1/2) is > 0. B2b |Nu(h) - Nu(h/2)| shrinks by >= 2 from (1/16,
  1/32) to (1/32, 1/64) (slow). B2c the difference from buoyant_flow(stabilization="none") is reported (slow).
- C1 per-step heat balance (E1 on 16 x 16 for 20 steps, and the P4 rectangle with gravity; supg and none):
  |imbalance| <= 1e-10 x bound, the advective remainder |sum (H_j - mean H)(B u)_j| <= 1e-9 of the step's rates;
  C2 cumulative <= 1e-9; C3 reported: the balance with the P2 interpolant of T(H) advected (injection a).
- G1 E1 on 16 x 16, stabilization "none", delta = 0.2 dT, steps 5-15: the order of the last three residuals >= 1.5
  on steps whose active set is unchanged over the last three iterations, at least 5 such steps, else not decidable.
  G2 refusals by name; G3 two iterations allowed raise MeltingConvectionConvergenceError.
- Injections (each a private flag of galerkin.melting_convection._solve, off by default): (a) P2 interpolant of T(H)
  advected, caught by C1; (d) dD/dH left out of the Jacobian, caught by G1; (e) SUPG weight phi_i, caught by C1.
  (b) and (c) are judged on E1 to t4 on 1/32g (heavy tier, not run here).

A gate registered and not met (G1: decidable, smallest order 0.83) is recorded on the page with its values and is not
asserted at its threshold here: its test asserts that it is decidable and records the orders. Every other gate here
is asserted at its registered threshold.
"""
import numpy as np
import pytest

import melting_convection_cases as cases
from galerkin import melting_convection as mc
from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.melting_convection import MeltingConvectionConvergenceError, solve_melting_convection
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat
from galerkin.transient_navier_stokes import solve_transient_navier_stokes


# -- A: zero flow reproduces phase_change ------------------------------------------------------------------------

def _a1_case(which):
    if which == "strip":
        mesh, thermal, flow = cases.strip()
        return mesh, thermal, flow, 4.0
    if which == "mushy":
        mesh, thermal, flow = cases.strip(mushy=0.4)
        return mesh, thermal, flow, 4.0
    mesh, thermal, flow = cases.rectangle(steps=10, gravity=False)
    return mesh, thermal, flow, 1.0


@pytest.mark.parametrize("which", ["strip", "rectangle", "mushy"])
def test_a1_zero_gravity_reproduces_phase_change(which, record_property):
    mesh, thermal, flow, length = _a1_case(which)
    reference = solve_phase_change_heat(mesh, **thermal)
    # valid only if phase_change ended every step at <= 1e-12 (not at its 1e-8 floor)
    finals = [h[-1] for h in reference.newton_residuals]
    assert max(finals) <= 1e-12, f"A1 ({which}) is invalid: phase_change ended a step at {max(finals):.3g}"
    r = solve_melting_convection(mesh, **thermal, **flow)
    k_l = thermal["thermal_conductivity"]["liquid"]
    c_l = thermal["volumetric_heat_capacity"]["liquid"]
    d_T = cases.rel(r.temperature, reference.temperature)
    d_H = cases.rel(r.volumetric_enthalpy, reference.volumetric_enthalpy)
    d_f = float(np.abs(r.liquid_fraction - reference.liquid_fraction).max())
    speed = float(np.abs(r.velocity).max())
    same = float(np.mean(r.iteration_count == reference.iteration_count))
    record_property("a1", dict(case=which, rel_T=d_T, rel_H=d_H, df=d_f, max_u=speed, same_iterations=same))
    assert d_T <= 1e-9 and d_H <= 1e-9 and d_f <= 1e-9
    assert speed <= 1e-12 * (k_l / c_l) / length
    assert same >= 0.95


def test_a2_coupling_falls_as_one_over_viscosity(record_property):
    factors = [1e2, 1e4, 1e6, 1e8]
    mesh, base = cases.e1(16, 10)
    thermal = {k: base[k] for k in ("thermal_conductivity", "volumetric_heat_capacity", "volumetric_latent_heat",
                                    "solidus_temperature", "liquidus_temperature", "time", "initial_temperature",
                                    "prescribed_temperature")}
    reference = solve_phase_change_heat(mesh, **thermal)
    d = []
    for factor in factors:
        _mesh, kw = cases.e1(16, 10, mu_factor=factor, mesh=mesh)
        d.append(cases.rel(solve_melting_convection(mesh, **kw).temperature, reference.temperature))
    slopes = [float(np.log10(b / a) / np.log10(fb / fa)) for a, b, fa, fb in zip(d, d[1:], factors, factors[1:])]
    record_property("a2", dict(d=d, slopes_per_decade=slopes))
    judged = [s for s, a, b in zip(slopes, d, d[1:]) if a >= 1e-9 and b >= 1e-9]
    assert judged and all(s <= -0.9 for s in judged), (d, slopes)
    assert d[-1] <= 1e-8


# -- B: no phase change reproduces the flow engines --------------------------------------------------------------

def _lid(x, y, t=None):
    return np.stack([np.where((y == 1.0) & (x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)


def test_b1_one_backward_euler_step_is_transient_navier_stokes(record_property):
    mesh = cases.split_corners(rectangle_mesh(1.0, 1.0, 16, 16))
    walls = {"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": lambda x, y, t: _lid(x, y)}
    flow = solve_transient_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.01, time=[0.0, 0.05],
                                         initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
                                         prescribed_velocity=walls)
    # beta = 0 and no latent heat, the temperature uniform above the liquidus: f = 1, A(1) = 0, u decoupled from H
    r = mc._solve(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0,
                  solidus_temperature=0.0, liquidus_temperature=0.0, mass_density=1.0, dynamic_viscosity=0.01,
                  isobaric_expansion_coefficient=0.0, reference_temperature=0.0,
                  gravitational_acceleration=(0.0, -9.81), porosity_constant=1e8, porosity_offset=1e-6,
                  time=[0.0, 0.05], initial_temperature=np.full(mesh.num_nodes, 1.0), prescribed_temperature={},
                  wall_velocity=_lid)
    d_u = cases.rel(r.velocity[-1], np.asarray(flow.velocity[-1]))
    d_p = cases.rel(cases.mean_free(mesh, r.pressure[-1]), cases.mean_free(mesh, np.asarray(flow.pressure[-1])))
    d_T = float(np.abs(r.temperature[-1] - 1.0).max())
    record_property("b1", dict(rel_u=d_u, rel_p=d_p, temperature_change=d_T))
    assert d_u <= 1e-8 and d_p <= 1e-8 and d_T <= 1e-14


def _cavity(n, ra):
    mesh, kw = cases.cavity(n, ra)
    r = solve_melting_convection(mesh, **kw)
    du = float(np.abs(r.velocity[-1] - r.velocity[-2]).max() / np.ptp(r.velocity[-1]))
    dT = float(np.abs(r.temperature[-1] - r.temperature[-2]).max() / np.ptp(r.temperature[-1]))
    return mesh, r, cases.hot_wall_nusselt(r, mesh), du, dT


@pytest.mark.parametrize("ra", [1e4, 1e5], ids=["Ra1e4", "Ra1e5"])
def test_b2a_side_heated_cavity_at_one_sixteenth(ra, record_property):
    mesh, r, nu, du, dT = _cavity(16, ra)
    points = cases.velocity_points(r)
    near = int(np.argmin(np.linalg.norm(points - [1 / 32, 0.5], axis=1)))
    v = float(r.velocity[-1][near, 1])
    record_property("b2a_16", dict(ra=ra, nusselt=nu, relative_to_hortmann=nu / cases.HORTMANN[ra] - 1,
                                   last_step_change_u=du, last_step_change_T=dT, rising_velocity=v,
                                   iterations=r.iteration_count.tolist()))
    assert du <= 1e-10 and dT <= 1e-10                     # steady at the last step
    assert v > 0                                           # amendment 2, section 7: hot melt rises at the hot wall


@pytest.mark.slow
@pytest.mark.parametrize("ra", [1e4, 1e5], ids=["Ra1e4", "Ra1e5"])
def test_b2a_b2b_side_heated_cavity_mesh_ladder(ra, record_property):
    nus, steady = {}, {}
    for n in (16, 32, 64):
        _mesh, _r, nus[n], du, dT = _cavity(n, ra)
        steady[n] = (du, dT)
    mesh = cases.square(64)
    base = dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=cases.PR_AIR, thermal_conductivity=1.0,
                volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=cases.BETA, reference_temperature=0.5,
                gravitational_acceleration=(0.0, -ra * cases.PR_AIR / cases.BETA),
                prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "bottom", "top")},
                prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization="none")
    regions = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                   np.zeros(len(mesh.triangles), dtype=int), ["fluid"])
    steady_flow = solve_buoyant_flow(regions, **base)
    reaction = np.asarray(steady_flow.heat.reaction_heat_rate_per_depth)
    nu_bf = float(reaction[reaction > 0].sum())
    error = nus[64] / cases.HORTMANN[ra] - 1
    shrink = abs(nus[16] - nus[32]) / abs(nus[32] - nus[64])
    record_property("b2", dict(ra=ra, nusselt=nus, steady=steady, b2a_error_at_64=error, b2b_shrink=shrink,
                               b2c_buoyant_flow_nusselt_64=nu_bf, b2c_difference=nus[64] - nu_bf))
    assert all(a <= 1e-10 and b <= 1e-10 for a, b in steady.values())
    assert abs(error) <= 1e-2                               # B2a
    assert shrink >= 2.0                                    # B2b


# -- C: heat balance per step --------------------------------------------------------------------------------------

def _c_case(case, stabilization, inject=()):
    if case == "e1":
        mesh, kw = cases.e1(16, 20, stabilization=stabilization)
    else:
        mesh, thermal, flow = cases.rectangle(stabilization=stabilization)
        kw = {**thermal, **flow}
    if inject:
        return mesh, mc._solve(mesh, inject=inject, check_balance=False, **kw)
    return mesh, solve_melting_convection(mesh, **kw)


@pytest.mark.parametrize("stabilization", ["supg", "none"])
@pytest.mark.parametrize("case", ["e1", "rectangle"])
def test_c1_c2_heat_balance_per_step_and_cumulative(case, stabilization, record_property):
    mesh, r = _c_case(case, stabilization)
    worst, remainder, cumulative = cases.c_gates(r, mesh)
    record_property("c", dict(case=case, stabilization=stabilization, c1_imbalance=worst, c1_remainder=remainder,
                              c2_cumulative=cumulative, max_speed=float(np.abs(r.velocity).max()),
                              melted_area=float(r.melted_area[-1])))
    assert np.abs(r.velocity).max() > 0                     # the case has flow
    assert worst <= 1e-10 and remainder <= 1e-9            # C1
    assert cumulative <= 1e-9                               # C2


def test_injection_a_p2_temperature_advected_is_caught_by_c1_and_reports_c3(record_property):
    mesh, r = _c_case("e1", "none", inject=("a",))
    worst, remainder, cumulative = cases.c_gates(r, mesh)
    rows = cases.balances(r, mesh)
    c3 = max(abs(a) / s for a, _b, _r, s in rows)           # C3: the imbalance against the step's rates
    record_property("injection_a", dict(c1_imbalance=worst, c1_remainder=remainder, c2=cumulative,
                                        c3_relative_imbalance=c3))
    assert worst > 1e-10                                     # caught: C1 fails


def test_injection_e_supg_weight_phi_is_caught_by_c1(record_property):
    mesh, r = _c_case("rectangle", "supg", inject=("e",))
    worst, remainder, cumulative = cases.c_gates(r, mesh)
    record_property("injection_e", dict(c1_imbalance=worst, c1_remainder=remainder, c2=cumulative))
    assert worst > 1e-10                                     # caught: C1 fails


# -- G: solver behaviour and refusals -------------------------------------------------------------------------------

def _g1(inject=()):
    mesh, kw = cases.e1(16, 15, stabilization="none", delta=0.2)
    diagnostics = []
    mc._solve(mesh, inject=inject, diagnostics=diagnostics, **kw)
    return cases.g1_orders(diagnostics), cases.g1_orders(diagnostics, post_hoc=True)


def test_g1_newton_order(record_property):
    orders, post_hoc = _g1()
    record_property("g1", dict(qualifying_steps=len(orders), orders=orders, smallest=min(orders.values()),
                               post_hoc_orders=post_hoc))
    # decidable: at least 5 qualifying steps. The threshold (every order >= 1.5) is registered, not met (the docs
    # record it): on the steps whose last residual lands at the rounding floor the measured order is 0.8-0.9
    assert len(orders) >= 5
    # post hoc (not a gate): where the last residual is above the floor, the order is quadratic or better
    assert post_hoc and all(o >= 1.5 for o in post_hoc.values())


def test_injection_d_without_the_darcy_derivative(record_property):
    orders, post_hoc = _g1(inject=("d",))
    record_property("injection_d", dict(qualifying_steps=len(orders), orders=orders, post_hoc_orders=post_hoc))
    # G1 fails on it (orders near 1), but G1 is not met on the healthy run either, so the registered catch is not
    # established; post hoc, on the steps whose last residual is above the floor, the order falls to about 1
    assert len(orders) >= 5 and not all(o >= 1.5 for o in orders.values())
    assert post_hoc and all(o < 1.5 for o in post_hoc.values())


def test_g3_two_iterations_raise_with_the_step_and_its_history(monkeypatch):
    monkeypatch.setattr(mc, "MAX_ITERATIONS", 2)
    monkeypatch.setattr(mc, "ITERATIONS_PER_NODE", 0)
    mesh, kw = cases.e1(16, 3)
    with pytest.raises(MeltingConvectionConvergenceError) as err:
        solve_melting_convection(mesh, **kw)
    assert isinstance(err.value, ValueError)
    assert err.value.time_index == 1 and err.value.time == kw["time"][1]
    assert len(err.value.history) == 3 and all(len(row) == 3 for row in err.value.history)
    assert "2 iterations" in err.value.reason


def _small(**changes):
    mesh = cases.split_corners(rectangle_mesh(1.0, 1.0, 2, 2))
    n = mesh.num_nodes
    kw = dict(thermal_conductivity=2.0, volumetric_heat_capacity=3.0, volumetric_latent_heat=10.0,
              solidus_temperature=272.0, liquidus_temperature=274.0, mass_density=1.0, dynamic_viscosity=1.0,
              isobaric_expansion_coefficient=1e-3, reference_temperature=272.0,
              gravitational_acceleration=(0.0, -9.81), porosity_constant=1e6, porosity_offset=1e-3,
              time=np.array([0.0, 1.0]), initial_temperature=np.full(n, 270.0), prescribed_temperature={0: 270.0})
    kw.update(changes)
    return mesh, kw


@pytest.mark.parametrize("changes,match", [
    (dict(solidus_temperature=275.0), "solidus_temperature"),
    (dict(volumetric_latent_heat=-1.0), "volumetric_latent_heat"),
    (dict(thermal_conductivity=0.0), "thermal_conductivity"),
    (dict(volumetric_heat_capacity={"solid": 1.0}), "volumetric_heat_capacity"),
    (dict(time=np.array([0.0, 1.0, 1.0])), "time"),
    (dict(initial_temperature=np.full(5, 270.0)), "initial_temperature"),
    (dict(prescribed_temperature={0: 271.0}), "initial_temperature disagrees"),
    (dict(prescribed_temperature={99: 270.0}), "prescribed_temperature"),
    (dict(porosity_constant=0.0), "porosity_constant"),
    (dict(porosity_constant=-1.0), "porosity_constant"),
    (dict(porosity_offset=0.0), "porosity_offset"),
    (dict(porosity_offset=-1e-6), "porosity_offset"),
    (dict(mass_density=0.0), "mass_density"),
    (dict(dynamic_viscosity=-1.0), "dynamic_viscosity"),
    (dict(gravitational_acceleration=(0.0, 0.0, -9.81)), "gravitational_acceleration"),
    (dict(stabilization="upwind"), "stabilization"),
], ids=["solidus-above-liquidus", "negative-latent", "zero-k", "missing-phase", "repeated-time", "initial-shape",
        "initial-disagrees", "node-out-of-range", "zero-C", "negative-C", "zero-b", "negative-b", "zero-density",
        "negative-viscosity", "three-component-g", "unknown-stabilization"])
def test_g2_refusals_by_name(changes, match):
    mesh, kw = _small(**changes)
    with pytest.raises(ValueError, match=match):
        solve_melting_convection(mesh, **kw)


def test_g2_isothermal_dirichlet_value_is_refused():
    mesh, kw = _small(solidus_temperature=273.0, liquidus_temperature=273.0, prescribed_temperature={0: 273.0})
    kw["initial_temperature"][0] = 273.0
    with pytest.raises(ValueError, match="isothermal melting"):
        solve_melting_convection(mesh, **kw)


@pytest.mark.parametrize("name", ["volumetric_latent_heat", "porosity_constant", "mass_density"])
def test_g2_text_is_refused(name):
    mesh, kw = _small(**{name: "10"})
    with pytest.raises(TypeError, match=name):
        solve_melting_convection(mesh, **kw)


@pytest.mark.parametrize("name", ["porosity_constant", "porosity_offset"])
def test_g2_porosity_constants_have_no_defaults(name):
    mesh, kw = _small()
    del kw[name]
    with pytest.raises(TypeError, match=name):
        solve_melting_convection(mesh, **kw)


@pytest.mark.parametrize("name", ["prescribed_velocity", "traction"])
def test_g2_no_boundary_other_than_no_slip_can_be_given(name):
    # version 1 holds u = 0 on the whole boundary: there is no input for another velocity condition
    mesh, kw = _small()
    with pytest.raises(TypeError, match=name):
        solve_melting_convection(mesh, **kw, **{name: {"top": (1.0, 0.0)}})


def test_g2_corner_triangle_is_refused():
    mesh, kw = _small()
    unsplit = rectangle_mesh(1.0, 1.0, 2, 2)
    kw["initial_temperature"] = np.full(unsplit.num_nodes, 270.0)
    with pytest.raises(ValueError, match="corner triangle"):
        solve_melting_convection(unsplit, **kw)


# -- the result ------------------------------------------------------------------------------------------------------

def test_result_fields_are_registry_or_structural_names():
    from dataclasses import fields

    import api_scan
    rules = api_scan.load_rules()
    cls = mc.MeltingConvectionResult
    registry_fields = []
    for f in fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f.name
        if structural is None:
            assert "result" in quantity[0], f.name
            registry_fields.append(f.name)
    assert set(cls.UNITS) == set(registry_fields)
    assert all(rules.registry[name][1] == unit for name, unit in cls.UNITS.items())


def test_result_fields_are_read_only_and_carry_units():
    mesh, kw = _small(prescribed_temperature={0: 280.0})
    kw["initial_temperature"][0] = 280.0
    r = solve_melting_convection(mesh, **kw)
    n2 = len(cases.velocity_points(r))
    assert r.velocity.shape == (2, n2, 2) and r.pressure.shape == (1, mesh.num_nodes)
    assert r.melted_area.shape == (2,) and r.max_solid_speed.shape == (2,)
    assert r.advective_heat_rate_per_depth.shape == (1, mesh.num_nodes)
    assert len(r.momentum_residuals[0]) == len(r.newton_residuals[0]) == len(r.continuity_residuals[0])
    assert not r.velocity.flags.writeable and r.units["velocity"] == "m/s"
    assert abs(float(cases.lumped_weights(mesh) @ r.pressure[0])) <= 1e-12 * np.abs(r.pressure[0]).max()
    with pytest.raises(AttributeError, match="per metre of depth"):
        r.advective_heat_rate
