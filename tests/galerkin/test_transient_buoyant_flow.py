# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_buoyant_flow: the registered checks T1-T7 and the fault injections (registration of
2026-12-23 and its amendment 1). T8 (scikit-fem) is in test_crosscheck_skfem_transient_buoyant_flow.py; the 8:1
cavity (T9-T12) is the study driver transient_buoyant_study.py, outside CI. Cases are in
transient_buoyant_flow_cases.py and buoyant_flow_cases.py.

References for T1b (the originals were not seen; quoted from the secondary source "Spectral element simulations of
buoyancy-driven flow", arXiv physics/0305049, as in test_buoyant_flow.py): Hortmann, Peric and Scheuerer (1990),
Int. J. Numer. Methods Fluids 11, 189-207, mean Nu 2.245, 4.522, 8.825 at Ra 1e4, 1e5, 1e6; de Vahl Davis (1983),
Int. J. Numer. Methods Fluids 3, 249-264, mean Nu 1.118 at Ra 1e3.
"""
import numpy as np
import pytest

import buoyant_flow_cases as cases
import transient_buoyant_flow_cases as tc
from galerkin import _transient_flow
from galerkin import _buoyant_flow_common as common
from galerkin import transient_buoyant_flow as tbf
from galerkin.conjugate_heat import region_submesh
from galerkin.transient_buoyant_flow import TransientBuoyantFlowConvergenceError, solve_transient_buoyant_flow
from galerkin.transient_navier_stokes import solve_transient_navier_stokes

HORTMANN = {1e4: 2.245, 1e5: 4.522, 1e6: 8.825}
DE_VAHL_DAVIS = {1e3: 1.118}
T3A_END = 0.02


def _fields_against_steady(transient, steady):
    """Max |difference| / range of u, the mean-free p and T at the last level, and the relative difference of the two
    wall heat rates, against a steady result."""
    du = tc.relative(transient.velocity[-1], steady.velocity)
    dp = tc.relative(tc.mean_free(transient.fluid_mesh, transient.pressure[-1]), cases.mean_free_pressure(steady))
    dT = tc.relative(transient.temperature[-1], steady.temperature)
    hot, cold = cases.nusselt(steady)
    nu = max(abs(transient.reaction_heat_rate_per_depth["left"][-1] / hot - 1),
             abs(-transient.reaction_heat_rate_per_depth["right"][-1] / cold - 1))
    return du, dp, dT, nu


def _last_change(result):
    return max(tc.relative(result.velocity[-1], result.velocity[-2], float(np.ptp(result.velocity[-1]))),
               tc.relative(result.temperature[-1], result.temperature[-2], float(np.ptp(result.temperature[-1]))))


def _t4(result, label):
    a = float(np.max(result.relative_energy_balance))
    b = tc.heat_identity(result)
    print(f"T4 {label}: (a) per-step balance {a:.1e}, (b) summed {b:.1e}, free-row residual sum max "
          f"{float(np.max(np.abs(result.residual_heat_rate_per_depth))):.1e} W/m, advective-row sum last "
          f"{float(result.advective_heat_rate_per_depth[-1]):.2e} W/m")
    return a, b


# ------------------------------------------------------------------------------------------------- T1 to steady

@pytest.fixture(scope="module")
def t1a():
    mesh, result = tc.from_rest(16, 1e4, np.linspace(0.0, 5.0, 251), field_interval=1)
    return mesh, result


@pytest.mark.slow  # T1a's run is 23-28 s and the default total was 56-62 s against 60 s (T13): placement post hoc
def test_t1a_the_cavity_from_rest_reaches_the_steady_solution(t1a):
    mesh, result = t1a
    change = _last_change(result)
    _m, steady = cases.cavity(16, 1e4)
    du, dp, dT, nu = _fields_against_steady(result, steady)
    print(f"T1a Ra 1e4 16x16 dt 0.02: last change {change:.1e}; against steady u {du:.1e} p {dp:.1e} T {dT:.1e} "
          f"Nu {nu:.1e}; Newton solves {int(result.newton_solves.sum())} over 250 steps")
    assert change <= 1e-9
    assert max(du, dp, dT, nu) <= 1e-8


@pytest.mark.slow  # T1a's run is 23-28 s and the default total was 56-62 s against 60 s (T13): placement post hoc
def test_t4_the_heat_identities_on_t1a(t1a):
    _mesh, result = t1a
    a, b = _t4(result, "T1a")
    assert a <= 1e-10 and b <= 1e-10
    # (c) the kinetic energy against an independent 1/2 int rho |u|^2
    worst = max(abs(tc.kinetic_energy(result.fluid_mesh, result.velocity[i], 1.0)
                    - result.kinetic_energy_per_depth[result.field_steps[i]])
                for i in range(len(result.field_steps)))
    scale = float(np.max(result.kinetic_energy_per_depth))
    print(f"T4c T1a: kinetic energy {worst / scale:.1e} of its largest value")
    assert worst <= 1e-12 * scale


@pytest.mark.slow
@pytest.mark.parametrize("ra,n,dt,steps", [(1e3, 32, 0.02, 250), (1e5, 32, 0.02, 250), (1e6, 32, 0.005, 1000)])
def test_t1b_the_cavity_from_rest_at_other_rayleigh_numbers(ra, n, dt, steps):
    _mesh, result = tc.from_rest(n, ra, np.arange(steps + 1) * dt, field_interval=steps)
    change = _last_change(result)
    _m, steady = cases.cavity(n, ra)
    du, dp, dT, nu = _fields_against_steady(result, steady)
    hot = float(result.reaction_heat_rate_per_depth["left"][-1])
    reference = DE_VAHL_DAVIS.get(ra, HORTMANN.get(ra))
    print(f"T1b Ra {ra:g} {n}x{n}: last change {change:.1e}; against steady u {du:.1e} p {dp:.1e} T {dT:.1e} "
          f"Nu {nu:.1e}; hot-wall Nu {hot:.4f} against {reference} ({abs(hot / reference - 1):.1e})")
    assert change <= 1e-9
    assert max(du, dp, dT, nu) <= 1e-8
    assert abs(hot / reference - 1) <= (1e-2 if ra == 1e3 else 5e-3)


@pytest.mark.slow
def test_t1b_the_cavity_from_rest_with_supg():
    _mesh, result = tc.from_rest(32, 1e4, np.linspace(0.0, 5.0, 251), stabilization="supg", field_interval=250)
    change = _last_change(result)
    _m, steady = cases.cavity(32, 1e4, stabilization="supg")
    du, dp, dT, nu = _fields_against_steady(result, steady)
    print(f"T1b Ra 1e4 32x32 SUPG: last change {change:.1e}; against steady u {du:.1e} p {dp:.1e} T {dT:.1e} "
          f"Nu {nu:.1e}")
    assert change <= 1e-9
    assert max(du, dp, dT, nu) <= 1e-8


def _glazing_from_rest(**extra):
    mesh = cases.glazing_mesh()
    data = cases.glazing_data(1e4)
    x = tc.dof_points(mesh)[:, 0]
    start = np.where(np.isclose(x, 0.0), 1.0, np.where(np.isclose(x, cases.GLAZING_WIDTH), 0.0, 0.5))
    return mesh, solve_transient_buoyant_flow(mesh, time=np.linspace(0.0, 5.0, 251), initial_temperature=start,
                                              **data, **extra)


def _part_means(result):
    """max over steps and enclosed parts of |mean p| / range p of each part (from the stored fields)."""
    worst = 0.0
    fm = result.fluid_mesh
    for part in result.fluid_parts:
        nodes = part["nodes"]
        inside = np.all(np.isin(fm.triangles, nodes), axis=1)
        x = fm.nodes[fm.triangles[inside]]
        area = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                            - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
        w = np.bincount(fm.triangles[inside].ravel(), weights=np.repeat(area / 3, 3), minlength=len(fm.nodes))
        for level in range(1, len(result.field_steps)):
            p = np.asarray(result.pressure[level])
            worst = max(worst, abs(w @ p / w.sum()) / max(float(np.ptp(p[nodes])), np.finfo(float).tiny))
    return worst


@pytest.mark.slow
def test_t1c_double_glazing_from_rest_reaches_the_steady_parts_solution():
    mesh, result = _glazing_from_rest()
    change = _last_change(result)
    _m, steady = cases.glazing(1e4)
    du = tc.relative(result.velocity[-1], steady.velocity)
    dT = tc.relative(result.temperature[-1], steady.temperature)
    dp = tc.relative(result.pressure[-1], steady.pressure)          # each gap at zero mean in both
    means = _part_means(result)
    print(f"T1c glazing Ra 1e4: last change {change:.1e}; against steady u {du:.1e} p {dp:.1e} T {dT:.1e}; "
          f"largest gap pressure mean {means:.1e} of its range")
    assert change <= 1e-9 and max(du, dp, dT) <= 1e-8 and means <= 1e-12


# ------------------------------------------------------------------------------------------------- T2

@pytest.mark.slow  # 1.6 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_t2_the_steady_solution_stays():
    _m, steady = cases.cavity(16, 1e4)
    mesh = steady.mesh
    result = solve_transient_buoyant_flow(mesh, time=np.linspace(0.0, 0.1, 11), initial=steady,
                                          newton_tolerance=1e-13, **tc.cavity_data(1e4))
    du = max(tc.relative(v, steady.velocity) for v in result.velocity)
    dT = max(tc.relative(v, steady.temperature) for v in result.temperature)
    print(f"T2: u {du:.1e}, T {dT:.1e} over 10 steps of 0.01")
    assert max(du, dT) <= 1e-9


# ------------------------------------------------------------------------------------------------- T3a

def _t3a(steps, **extra):
    mesh = cases.square(16)
    time = np.linspace(0.0, T3A_END, steps + 1)
    return solve_transient_buoyant_flow(mesh, time=time, initial_temperature=lambda x, y: 1.0 - x,
                                        field_interval=steps, **{**tc.cavity_data(1e5), **extra})


def _self_refinement(results):
    fm, mesh = results[0].fluid_mesh, results[0].mesh
    diffs = []
    for a, b in zip(results[:-1], results[1:]):
        diffs.append((tc.l2(fm, a.velocity[-1] - b.velocity[-1]),
                      tc.l2(fm, tc.mean_free(fm, a.pressure[-1]) - tc.mean_free(fm, b.pressure[-1]), order=1),
                      tc.l2(mesh, a.temperature[-1] - b.temperature[-1])))
    diffs = np.array(diffs)
    return diffs, np.log2(diffs[:-1] / diffs[1:])


@pytest.mark.slow          # about 40 s: above the 30 s a default test may take (T13), so slow (placement post hoc)
def test_t3a_second_order_in_time_by_self_refinement():
    diffs, orders = _self_refinement([_t3a(m) for m in (16, 32, 64, 128)])
    for k, name in enumerate(("u", "p", "T")):
        print(f"T3a {name}: differences {', '.join(f'{d:.3e}' for d in diffs[:, k])}; orders "
              f"{', '.join(f'{o:.2f}' for o in orders[:, k])}")
    assert np.all(orders[-1] >= 1.8), orders


# ------------------------------------------------------------------------------------------------- T3b

@pytest.mark.parametrize("layer", [None, 0.25])
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_t3b_i_linear_in_time_is_exact_at_every_level(layer, stabilization):
    _mesh, result, f = tc.manufactured("linear", layer, stabilization, 0.1, 6)
    errors = np.array([tc.manufactured_errors(result, f, i) for i in range(len(result.field_steps))])
    print(f"T3b(i) layer {layer} {stabilization}: max over levels u {errors[:, 0].max():.1e} p "
          f"{errors[1:, 1].max():.1e} T {errors[:, 2].max():.1e}")
    assert errors[:, [0, 2]].max() <= 1e-9 and errors[1:, 1].max() <= 1e-9
    a, b = _t4(result, f"T3b(i) layer {layer} {stabilization}")
    assert a <= 1e-10 and b <= 1e-10


def _t3b_ii(layer, stabilization, sizes=(8, 16, 32, 64)):
    rows = []
    for m in sizes:
        _mesh, result, f = tc.manufactured("periodic", layer, stabilization, 1.0 / m, m, newton_tolerance=1e-10,
                                           field_interval=m)
        rows.append(tc.manufactured_l2(result, f))
    rows = np.array(rows)
    return rows, np.log2(rows[:-1] / rows[1:])


@pytest.mark.slow  # 7.1-7.5 s each here: the default tests took 97 s, the budget is about 45 s (post hoc)
@pytest.mark.parametrize("layer", [None, 0.25])
def test_t3b_ii_second_order_in_time(layer):
    for stabilization in ("none", "supg"):
        rows, orders = _t3b_ii(layer, stabilization)
        for k, name in enumerate(("u", "p", "T")):
            print(f"T3b(ii) layer {layer} {stabilization} {name}: L2 {', '.join(f'{e:.3e}' for e in rows[:, k])}; "
                  f"orders {', '.join(f'{o:.2f}' for o in orders[:, k])}")
        assert np.all(orders[-1] >= 1.8), orders


# ------------------------------------------------------------------------------------------------- T5

def _step_system(dt=T3A_END / 16):
    """T3a's system set up for its second step (BDF2) from the state after its first, and that state."""
    mesh = cases.square(16)
    run = solve_transient_buoyant_flow(mesh, time=np.array([0.0, dt, 2 * dt]), initial_temperature=lambda x, y: 1 - x,
                                       **tc.cavity_data(1e5))
    data = tc.cavity_data(1e5)
    system = tbf._TransientCoupled(mesh, "fluid", 1.0, tc.PR, tc.BETA, 1.0, 1.0, 0.5,
                                   np.array(data["gravitational_acceleration"]), data["prescribed_velocity"], None,
                                   data["prescribed_temperature"], None, None, None, "none", None, t0=0.0)
    levels = [system.from_fluid(np.asarray(run.velocity[i]), np.nan_to_num(np.asarray(run.pressure[i])))
              for i in range(3)]
    temps = [np.asarray(run.temperature[i]) for i in range(3)]
    u0, u1 = levels[0][0], levels[1][0]
    system.set_step(1.5 / dt, (2 * u1 - 0.5 * u0) / dt, (2 * temps[1] - 0.5 * temps[0]) / dt)
    return system, levels[2][0], levels[2][1], temps[2]


def test_t5_the_step_jacobian_against_central_differences():
    system, u, p, T = _step_system()
    rng = np.random.default_rng(5)
    _norm, vector, J = system.residual(u, p, 0.0, T, 1.0, jacobian=True)
    worst = 0.0
    for _ in range(3):
        direction = rng.standard_normal(J.shape[0])
        x = np.concatenate([u[system.free_u], p[system.free_p], T[system.free_t]])
        h = 1e-6 * max(float(np.max(np.abs(x))), 1.0) / float(np.max(np.abs(direction)))
        up = system.update(u, p, 0.0, T, h * direction)
        dn = system.update(u, p, 0.0, T, -h * direction)
        rp = system.residual(up[0], up[1], 0.0, up[3], 1.0)[1]
        rn = system.residual(dn[0], dn[1], 0.0, dn[3], 1.0)[1]
        fd, exact = (rp - rn) / (2 * h), J @ direction
        worst = max(worst, float(np.max(np.abs(fd - exact)) / np.max(np.abs(exact))))
    print(f"T5: step Jacobian against central differences {worst:.1e}")
    assert worst <= 1e-6


def _first_step_order():
    mesh = cases.square(16)
    result = solve_transient_buoyant_flow(mesh, time=np.array([0.0, 1e-3]), initial_temperature=lambda x, y: 1 - x,
                                          newton_tolerance=1e-14, **tc.cavity_data(1e5))
    r = [x for x in result.newton_residuals[0] if x > 1e-15]
    return np.log(r[-1] / r[-2]) / np.log(r[-2] / r[-3]), result.newton_residuals[0]


def test_t5_newton_converges_quadratically_in_the_first_step():
    order, history = _first_step_order()
    print(f"T5: first step Newton residuals {', '.join(f'{x:.2e}' for x in history)}; order {order:.2f}")
    assert order >= 1.8


# ------------------------------------------------------------------------------------------------- T6

def test_t6_without_buoyancy_the_flow_is_transient_navier_stokes():
    mesh = cases.square(8, 0.25)

    def force(x, y, t):
        return np.stack(np.broadcast_arrays(np.sin(np.pi * y) * (1 + t), np.cos(np.pi * x) * t * 2.0 + 0 * y),
                        axis=-1).astype(float)
    time = np.linspace(0.0, 0.5, 11)
    data = tc.cavity_data(1e4, layer=0.25)
    data.update(isobaric_expansion_coefficient=0.0, body_force_density=force, mass_density=2.0)
    result = solve_transient_buoyant_flow(mesh, time=time, initial_temperature=0.5, **data)
    fluid = region_submesh(mesh, ["fluid"], "interface")
    walls = {t: (0.0, 0.0) for t in ("left", "right", "top", "interface")}
    flow = solve_transient_navier_stokes(fluid, mass_density=2.0, dynamic_viscosity=tc.PR, time=time,
                                         initial_velocity=np.zeros((len(result.velocity[0]), 2)),
                                         prescribed_velocity=walls, body_force_density=force)
    du = max(tc.relative(result.velocity[i], flow.velocity[result.field_steps[i]]) for i in range(1, 11))
    dp = max(tc.relative(tc.mean_free(fluid, result.pressure[i]),
                         tc.mean_free(fluid, flow.pressure[result.field_steps[i] - 1])) for i in range(1, 11))
    print(f"T6: against transient Navier-Stokes u {du:.1e} p {dp:.1e}")
    assert max(du, dp) <= 1e-8


# ------------------------------------------------------------------------------------------------- T7

RESTART_PROBES = {"a": (0.3, 0.7), "b": (0.81, 0.2)}


@pytest.fixture(scope="module")
def unbroken():
    """T3a's case at dt = T/16: 20 steps in one run, and the first 10."""
    dt = T3A_END / 16
    mesh = cases.square(16)
    data = tc.cavity_data(1e5)
    whole = solve_transient_buoyant_flow(mesh, time=np.arange(21) * dt, initial_temperature=lambda x, y: 1 - x,
                                         probes=RESTART_PROBES, **data)
    first = solve_transient_buoyant_flow(mesh, time=np.arange(11) * dt, initial_temperature=lambda x, y: 1 - x,
                                         probes=RESTART_PROBES, **data)
    return mesh, whole, first


def _continued(mesh, first):
    dt = T3A_END / 16
    return solve_transient_buoyant_flow(mesh, time=np.arange(10, 21) * dt, initial=first, probes=RESTART_PROBES,
                                        **tc.cavity_data(1e5))


def _restart_difference(whole, second):
    worst = 0.0
    for name in ("velocity", "pressure", "temperature"):
        a, b = np.asarray(getattr(whole, name))[10:], np.asarray(getattr(second, name))
        worst = max(worst, tc.relative(b[1:], a[1:], float(np.max(np.abs(a[1:])))))
    for name in ("stored_heat_per_depth", "kinetic_energy_per_depth"):
        a, b = np.asarray(getattr(whole, name))[10:], np.asarray(getattr(second, name))
        worst = max(worst, tc.relative(b, a, float(np.max(np.abs(a)))))
    # heat rates relative to the wall heat rates (the net rates of this centro-symmetric case are rounding)
    scale = max(float(np.max(np.abs(v))) for v in whole.reaction_heat_rate_per_depth.values())
    for name in ("heat_storage_rate_per_depth", "prescribed_heat_rate_per_depth", "advective_heat_rate_per_depth"):
        a, b = np.asarray(getattr(whole, name))[10:], np.asarray(getattr(second, name))
        worst = max(worst, tc.relative(b, a, scale))
    for tag, series in whole.reaction_heat_rate_per_depth.items():
        worst = max(worst, tc.relative(second.reaction_heat_rate_per_depth[tag], np.asarray(series)[10:], scale))
    for name in ("probe_velocity", "probe_temperature"):
        for key in getattr(whole, name):
            a, b = np.asarray(getattr(whole, name)[key])[10:], np.asarray(getattr(second, name)[key])
            worst = max(worst, tc.relative(b, a, float(np.max(np.abs(a)))))
    return worst


@pytest.mark.slow  # with its fixture about 13 s; the default tests reached 56-61 s under load against T13's 60 s (placement post hoc)
def test_t7_a_restart_continues_bdf2(unbroken):
    mesh, whole, first = unbroken
    worst = _restart_difference(whole, _continued(mesh, first))
    print(f"T7: 10 + 10 steps against 20: {worst:.1e} relative")
    assert worst <= 1e-12


# ------------------------------------------------------------------------------------------------- refusals

def _small(**extra):
    mesh = cases.square(4)
    kwargs = dict(time=np.linspace(0.0, 0.02, 3), initial_temperature=0.5, **tc.cavity_data(1e4))
    kwargs.update(extra)
    return mesh, kwargs


def test_refusals():
    mesh, kwargs = _small()
    with pytest.raises(ValueError, match="uniformly spaced"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "time": np.array([0.0, 0.01, 0.03])})
    with pytest.raises(ValueError, match="initial_temperature must be"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_temperature": np.zeros(7)})
    with pytest.raises(ValueError, match="initial_velocity must be"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_velocity": np.zeros((3, 2))})
    with pytest.raises(ValueError, match="initial_temperature is required"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_temperature": None})
    _m, other = cases.cavity(8, 1e3)
    with pytest.raises(ValueError, match="same mesh"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_temperature": None, "initial": other})
    with pytest.raises(ValueError, match="either initial or"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial": other})
    walls = dict(kwargs["prescribed_velocity"])
    walls["top"] = lambda x, y: np.stack([x * 0 + 1.0, 0 * x], axis=-1)
    with pytest.raises(ValueError, match=r"prescribed_velocity\['top'\].*\(x, y, t\)"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "prescribed_velocity": walls})
    with pytest.raises(ValueError, match=r"body_force_density.*\(x, y, t\)"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "body_force_density": lambda x, y: np.zeros(x.shape + (2,))})
    with pytest.raises(ValueError, match=r"prescribed_temperature\['left'\].*\(x, y, t\)"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "prescribed_temperature": {"left": lambda x, y: 1 + 0 * x,
                                                                                    "right": 0.0}})
    with pytest.raises(ValueError, match=r"heat_source_density.*\(points, t\)"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "heat_source_density": lambda points: 0 * points[:, 0]})
    with pytest.raises(ValueError, match="field_interval"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "field_interval": 0})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "time": "1 s"})


def test_a_step_that_does_not_converge_names_the_step_and_time():
    mesh, kwargs = _small(newton_tolerance=1e-30)
    with pytest.raises(TransientBuoyantFlowConvergenceError, match=r"time step 1 \(t = 0.01 s\)") as caught:
        solve_transient_buoyant_flow(mesh, **kwargs)
    assert caught.value.time_index == 1 and caught.value.time == pytest.approx(0.01)
    assert len(caught.value.history) == tbf.NEWTON_STEPS + 1
    assert list(caught.value.partial.field_steps) == [0] and len(caught.value.partial.time) == 1


def test_a_net_flux_through_an_enclosed_part_is_refused_at_every_step():
    mesh, kwargs = _small()
    walls = dict(kwargs["prescribed_velocity"])
    # zero at t = 0 (the steady check passes), a net inflow through the bottom afterwards
    walls["bottom"] = lambda x, y, t: np.stack([0 * x, t * x * (1 - x)], axis=-1)
    with pytest.raises(ValueError, match="zero net flux"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "prescribed_velocity": walls})


def test_probes_and_point_evaluation_agree_with_the_fields():
    # two steps from rest, not T1a's 250 (T1a is slow: T13)
    mesh, result = tc.from_rest(16, 1e4, np.linspace(0.0, 0.04, 3), probes={"c": (0.31, 0.77)})
    points = np.array([[0.31, 0.77], [0.5, 0.5], [0.97, 0.02]])
    level = result.fields_at(points, -1)
    pts = tc.dof_points(mesh)
    pick = np.flatnonzero(np.all(np.isclose(pts, [0.5, 0.5]), axis=1))[0]
    assert abs(level["temperature"][1] - result.temperature[-1][pick]) <= 1e-14
    with pytest.raises(ValueError, match="outside the mesh"):
        result.fields_at(np.array([[1.5, 0.5]]))
    probed = result
    again = probed.fields_at(np.array([[0.31, 0.77]]), -1)
    assert abs(probed.probe_temperature["c"][-1] - again["temperature"][0]) <= 1e-14
    assert np.max(np.abs(probed.probe_velocity["c"][-1] - again["velocity"][0])) <= 1e-14
    assert abs(probed.probe_pressure["c"][-1] - again["pressure"][0]) <= 1e-14
    assert probed.probe_velocity["c"].shape == (3, 2) and probed.probe_pressure["c"].shape == (2,)


# ------------------------------------------------------------------------------------------------- injections

def test_injection_a_no_heat_storage_is_caught_by_t3b_and_t4a(monkeypatch):
    monkeypatch.setattr(tbf._TransientCoupled, "heat_time_term", lambda self, anchor: None)
    _mesh, result, f = tc.manufactured("linear", None, "none", 0.1, 6)
    error = max(tc.manufactured_errors(result, f, i)[2] for i in range(len(result.field_steps)))
    balance = float(np.max(result.relative_energy_balance))
    print(f"injection (a): T3b(i) T {error:.1e}, T4a {balance:.1e}")
    assert error > 1e-9 and balance > 1e-10


@pytest.mark.parametrize("factor", ["unweighted", "rho_c"])
def test_injection_b_the_wrong_velocity_mass_is_caught_by_t3b(monkeypatch, factor):
    original = _transient_flow.Transient.__init__

    def scaled(self, *args, **kwargs):
        original(self, *args, **kwargs)
        self.M = self.M * (1.0 / tc.T3B["rho"] if factor == "unweighted" else tc.T3B["rho_c"] / tc.T3B["rho"])
    monkeypatch.setattr(_transient_flow.Transient, "__init__", scaled)
    _mesh, result, f = tc.manufactured("linear", None, "none", 0.1, 6)
    error = max(tc.manufactured_errors(result, f, i)[0] for i in range(1, len(result.field_steps)))
    print(f"injection (b) {factor}: T3b(i) u {error:.1e}")
    assert error > 1e-9


def _always_backward_euler(levels_u, levels_t, dt):
    return _SCHEME(levels_u[-1:], levels_t[-1:], dt)


_SCHEME = tbf._scheme


@pytest.mark.slow  # 3.4 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_injection_c_backward_euler_in_every_step_is_caught_by_t3a_and_t3b(monkeypatch):
    monkeypatch.setattr(tbf, "_scheme", _always_backward_euler)
    rows, orders = _t3b_ii(None, "none", sizes=(32, 64))     # the judged pair
    print(f"injection (c): T3b(ii) orders of the last pair {', '.join(f'{o:.2f}' for o in orders[-1])}")
    assert np.all(orders[-1] < 1.8)


def test_injection_d_explicit_buoyancy_is_caught_by_t3b(monkeypatch):
    seen = {}
    scheme = tbf._scheme

    def recording(levels_u, levels_t, dt):
        seen["T"] = levels_t[-1]
        return scheme(levels_u, levels_t, dt)
    original = common.CoupledSystem.buoyancy

    def explicit(self, temperature, s):
        load, dload = original(self, seen.get("T", temperature), s)
        return load, 0 * dload
    monkeypatch.setattr(tbf, "_scheme", recording)
    monkeypatch.setattr(tbf._TransientCoupled, "buoyancy", explicit)
    _mesh, result, f = tc.manufactured("linear", None, "none", 0.1, 6)
    error = max(max(tc.manufactured_errors(result, f, i)) for i in range(1, len(result.field_steps)))
    print(f"injection (d): T3b(i) {error:.1e}")
    assert error > 1e-9


def test_injection_e_supg_without_the_time_derivative_is_caught_by_t3b(monkeypatch):
    original = common.CoupledSystem.heat_parts

    def without(self, u, temperature, time_term=None):
        A, rhs, D = original(self, u, temperature)
        if time_term is not None:
            c, h, anchor = time_term
            A, rhs = (A + c * self.mass_t).tocsr(), rhs + self.mass_t @ (h - c * anchor)
        self.last_heat = None
        return A, rhs, D
    monkeypatch.setattr(tbf._TransientCoupled, "heat_parts", without)
    _mesh, result, f = tc.manufactured("linear", None, "supg", 0.1, 6)
    error = max(tc.manufactured_errors(result, f, i)[2] for i in range(1, len(result.field_steps)))
    print(f"injection (e): T3b(i) SUPG T {error:.1e}")
    assert error > 1e-9


@pytest.mark.slow  # 1.6 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_injection_f_no_mass_in_the_temperature_jacobian_is_caught_by_t5(monkeypatch):
    import scipy.sparse as sp
    original = tbf._TransientCoupled.residual

    def wrong(self, u, pressure, multiplier, temperature, s, jacobian=False):
        out = original(self, u, pressure, multiplier, temperature, s, jacobian)
        if not jacobian or self.coefficient is None:
            return out
        ft = self.free_t
        n = out[2].shape[0] - len(ft)
        block = self.coefficient * self.mass_t.tocsr()[ft][:, ft]
        return out[0], out[1], (out[2] - sp.block_diag([sp.csr_matrix((n, n)), block], format="csc")).tocsc()
    monkeypatch.setattr(tbf._TransientCoupled, "residual", wrong)
    try:
        order, history = _first_step_order()
        print(f"injection (f): T5 order {order:.2f}, residuals {', '.join(f'{x:.1e}' for x in history)}")
        assert order < 1.8
    except TransientBuoyantFlowConvergenceError as e:
        print(f"injection (f): T5 no convergence: {e}")


def test_injection_g_boundary_values_at_the_old_level_are_caught_by_t3b(monkeypatch):
    original = tbf._Temperatures.at
    monkeypatch.setattr(tbf._Temperatures, "at", lambda self, t: original(self, t - 0.1))
    _mesh, result, f = tc.manufactured("linear", None, "none", 0.1, 6)
    error = max(tc.manufactured_errors(result, f, i)[2] for i in range(1, len(result.field_steps)))
    print(f"injection (g): T3b(i) T {error:.1e}")
    assert error > 1e-9


@pytest.mark.slow  # with its fixture about 13 s; the default tests reached 56-61 s under load against T13's 60 s (placement post hoc)
def test_injection_h_a_restart_from_one_level_is_caught_by_t7(monkeypatch, unbroken):
    original = tbf._initial_state

    def one_level(*args):
        levels_u, levels_t, pressure, pressure0 = original(*args)
        return levels_u[-1:], levels_t[-1:], pressure, pressure0
    monkeypatch.setattr(tbf, "_initial_state", one_level)
    mesh, whole, first = unbroken
    worst = _restart_difference(whole, _continued(mesh, first))
    print(f"injection (h): T7 {worst:.1e}")
    assert worst > 1e-12


def test_injection_i_the_solid_heat_capacity_ignored_is_caught_by_t3b(monkeypatch):
    original = tbf._TransientCoupled.__init__

    def fluid_only(self, *args, **kwargs):
        original(self, *args, **kwargs)
        rc = np.zeros_like(self.rho_c)
        rc[self.chosen] = self.rho_c[self.chosen]
        self.mass_t = self._matrix(np.einsum("t,tq,qi,qj->tij", rc, self.w, self.phi, self.phi))
    monkeypatch.setattr(tbf._TransientCoupled, "__init__", fluid_only)
    _mesh, result, f = tc.manufactured("linear", 0.25, "none", 0.1, 6)
    error = max(tc.manufactured_errors(result, f, i)[2] for i in range(1, len(result.field_steps)))
    print(f"injection (i): T3b(i) with the layer T {error:.1e}")
    assert error > 1e-9


def test_injection_j_reactions_without_the_mass_term_are_caught_by_t4a(monkeypatch):
    original = tbf._TransientCoupled.heat_rates

    def steady_reactions(self, u, temperature):
        out = list(original(self, u, temperature))
        anchor = self.anchor
        A_T, rhs, _d = common.CoupledSystem.heat_parts(self, u, temperature)
        out[3] = A_T @ (temperature - anchor) - (rhs - self.H @ np.full(self.n_t, anchor))
        return tuple(out)
    monkeypatch.setattr(tbf._TransientCoupled, "heat_rates", steady_reactions)
    # the cavity from rest stores no net heat (it is centro-symmetric), so the case that stores heat is T3b(i)
    _mesh, result, _f = tc.manufactured("linear", None, "none", 0.1, 6)
    balance = float(np.max(result.relative_energy_balance))
    print(f"injection (j): T4a on T3b(i) {balance:.1e}")
    assert balance > 1e-10


@pytest.mark.slow
def test_injection_k_one_pressure_gauge_for_both_gaps_is_caught_by_t1c(monkeypatch):
    def union(self, pressure):
        pressure = pressure.copy()
        weights = np.concatenate([part.flow.mean for part in self.parts])
        return pressure - (weights @ pressure) / weights.sum()
    monkeypatch.setattr(tbf._TransientCoupled, "zero_mean", union)
    _mesh, result = _glazing_from_rest()
    means = _part_means(result)
    print(f"injection (k): T1c largest gap pressure mean {means:.1e} of its range")
    assert means > 1e-12


# ------------------------------------------------------------------------------------------------- Kelvin levels

AIR = dict(fluid_regions="fluid", mass_density=1.2, dynamic_viscosity=1.8e-5, thermal_conductivity=0.026,
           volumetric_heat_capacity=1200.0, isobaric_expansion_coefficient=1 / 300, reference_temperature=300.0,
           gravitational_acceleration=(0.0, -9.81), prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS})
AIR_SIDE = 0.02
AIR_N = 4


def _air(steps, dt=1.0, n=AIR_N, **extra):
    """A 20 mm air square (SI), n x n (4 x 4 by default, for time; the failures quoted were measured on 8 x 8 and
    recur on 4 x 4 at the same or nearby steps), every wall no slip, stepped ``steps`` times by dt."""
    mesh = cases.square(n, width=AIR_SIDE, height=AIR_SIDE)
    return solve_transient_buoyant_flow(mesh, time=np.arange(steps + 1) * dt, **{**AIR, **extra})


def _bdf2_factor(rate, dt):
    """The per-step factor of a mode decaying at ``rate`` (1/s) under BDF2: the larger root of
    (3/2 + rate dt) z^2 - 2 z + 1/2 = 0 (real for rate dt < 1/2)."""
    a = 1.5 + rate * dt
    return (2.0 + np.sqrt(4.0 - 2.0 * a)) / (2.0 * a)


@pytest.mark.slow  # 1.8 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_kelvin_a_heating_from_every_wall_reaches_the_wall_temperature():
    # every wall 310 K from 300 K raised at step 14 (residual stuck at 1.57e-10): the heat rows were scaled by
    # |T - 310 K| while their rounding is eps 310 K. The slowest conduction mode decays at 2 alpha pi^2 / L^2 =
    # 1.07 /s; under BDF2 at dt 1 s its factor is complex of modulus (1/(2 (3/2 + 1.07)))^(1/2) = 0.44 per step, so
    # after 45 steps 10 K is 0.44^45 10 K = 9e-16 K: T is 310 K to rounding (measured 0) and the flow it drove is
    # at rounding (7.1e-17 m/s). The bounds 1e-12 K and 1e-15 m/s are post hoc.
    result = _air(45, initial_temperature=300.0, prescribed_temperature={t: 310.0 for t in cases.WALLS})
    deviation = float(np.max(np.abs(result.temperature[-1] - 310.0)))
    speed = float(np.max(np.abs(result.velocity[-1])))
    print(f"Kelvin (a): |T - 310| {deviation:.1e} K, max|u| {speed:.1e} m/s at 45 s")
    assert deviation <= 1e-12 and speed <= 1e-15


@pytest.mark.slow  # 2.4 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_kelvin_b_heating_from_one_wall_decays_at_the_conduction_rate():
    # the left wall at 310 K, the others insulated, from 300 K, raised at step 79 (dt 1 s; step 39 at dt 2 s). The slowest mode,
    # sin(pi x / 2L), decays at alpha (pi / 2L)^2 = 0.134 /s, by the factor _bdf2_factor per BDF2 step of 2 s; the
    # measured rate of max|T - 310 K| between 30 s and 110 s is within 0.16 % of it (the bound 2 % is post hoc), and
    # after 120 s T is 310 K to the decay (bound post hoc)
    alpha = AIR["thermal_conductivity"] / AIR["volumetric_heat_capacity"]
    rate, dt = alpha * (np.pi / (2 * AIR_SIDE)) ** 2, 2.0
    result = _air(60, dt, initial_temperature=300.0, prescribed_temperature={"left": 310.0})
    deviation = np.max(np.abs(np.asarray(result.temperature) - 310.0), axis=1)
    measured = np.log(deviation[55] / deviation[15]) / 40
    expected = np.log(_bdf2_factor(rate, dt))
    speed = float(np.max(np.abs(result.velocity[-1])))
    print(f"Kelvin (b): per-step log decay {measured:.5f} against BDF2 {expected:.5f}; |T - 310| {deviation[-1]:.1e} "
          f"K, max|u| {speed:.1e} m/s at 120 s")
    assert abs(measured / expected - 1) <= 0.02 and deviation[-1] <= 1e-6


@pytest.mark.parametrize("level, stabilization", [(310.0, "supg"), (293.15, "none")])
def test_kelvin_c_an_isothermal_start_stays_at_rest(level, stabilization):
    # uniformly 310 K (SUPG) gave the residual 1.0 at the first steps, and 293.15 K without stabilization too (on
    # 8 x 8; on 4 x 4 the 293.15 K case passed): after the one solve every step takes, the rows held rounding over
    # rounding. The bounds are post hoc
    result = _air(5, n=8, initial_temperature=level, prescribed_temperature={t: level for t in cases.WALLS},
                  stabilization=stabilization)
    speed = float(np.max(np.abs(result.velocity)))
    deviation = float(np.max(np.abs(result.temperature - level)))
    print(f"Kelvin (c) {level} K {stabilization}: max|u| {speed:.1e} m/s, |T - level| {deviation:.1e} K")
    assert speed <= 1e-15 and deviation <= 1e-12 * level
    assert list(result.newton_solves) == [1] * 5


def _quench_velocity(x, y):
    s = np.pi / AIR_SIDE
    return 1e-3 * np.stack([np.sin(s * x) ** 2 * np.sin(2 * s * y), -np.sin(2 * s * x) * np.sin(s * y) ** 2], axis=-1)


@pytest.mark.slow  # 2.3 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_kelvin_d_a_quench_without_buoyancy_decays_to_rounding():
    # beta = 0: a divergence-free 1 mm/s roll decays with nothing to drive it, while 10 K conducts across. Before the
    # floors, and with the heat floor alone, it stalled at step 67 (65 on 8 x 8, at 5e-31 m/s): the momentum and
    # continuity rows of a velocity at rounding were measured against their own rounding. The velocity floor is the
    # run's velocity scale U (here the initial 1e-3 m/s). BDF2 at dt 1 s damps it with complex factors (the decay
    # is not monotone). The bounds are post hoc (measured 1.0e-37 m/s at 80 s)
    result = _air(80, initial_temperature=300.0, prescribed_temperature={"left": 310.0, "right": 300.0},
                  isobaric_expansion_coefficient=0.0, initial_velocity=_quench_velocity)
    speeds = np.max(np.abs(np.asarray(result.velocity)), axis=(1, 2))
    print(f"Kelvin (d): max|u| {speeds[0]:.1e}, {speeds[20]:.1e}, {speeds[40]:.1e}, {speeds[-1]:.1e} m/s")
    assert speeds[-1] <= 1e-25 and np.max(speeds[40:]) <= 1e-15


@pytest.mark.slow  # 1.4 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_kelvin_e_a_late_ramp_after_equilibrium_responds_as_at_zero_kelvin():
    # the left wall at 310 K, the others insulated, isothermal at 310 K for 10 s, then the left wall rises by 1e-3 K
    # over 10 s. At 310 K this raised at the first step; now it runs, and T - 310 K and u agree with the same case at
    # 0 K (T_ref shifted with it) to what the floor allows: residuals of 100 eps at the 310 K level,
    # 100 eps 310 K / 1e-3 K = 6.9e-9 of the ramp per step (measured u 7.6e-9, T 1.1e-8 after 25 steps; the bound
    # 5e-8 is post hoc)
    def run(level):
        ramp = lambda x, y, t: level + 1e-3 * np.clip((t - 10.0) / 10.0, 0.0, 1.0) + 0 * x  # noqa: E731
        return _air(25, initial_temperature=level, prescribed_temperature={"left": ramp}, reference_temperature=level)
    hot, zero = run(310.0), run(0.0)
    du = float(np.max(np.abs(hot.velocity - zero.velocity)) / np.max(np.abs(zero.velocity)))
    dT = float(np.max(np.abs((hot.temperature - 310.0) - zero.temperature)) / 1e-3)
    inside = float(np.max(hot.temperature[-1]) - 310.0)
    print(f"Kelvin (e): against 0 K u {du:.1e}, T {dT:.1e}; T - 310 K up to {inside:.2e} K at 25 s, max|u| "
          f"{float(np.max(np.abs(hot.velocity[-1]))):.1e} m/s")
    assert du <= 5e-8 and dT <= 5e-8
    assert np.all(np.abs(hot.velocity[:11]) <= 1e-15) and float(np.max(np.abs(hot.velocity[-1]))) > 1e-9


@pytest.mark.parametrize("kind", ["prescribed", "convection"])
def test_kelvin_f_the_same_run_shifted_by_300_k(kind):
    # the gate of the rounding floor: the same case at 300 K and at 0 K (T_ref, the initial and the boundary
    # temperatures shifted together) gives the same u and T - 300 K. Walls at +-10 K about the level, or (convection
    # only) h = 10 W/(m^2 K) to ambients at +-10 K; from the level, 12 steps of 1 s. Measured u 1.6e-15, T 2.4e-15
    # (prescribed) and u 2.2e-15, T 3.7e-15 (convection); the bound 1e-12 is the gate's. The balance of the
    # convection-only run read 1.4e-8 at 300 K before its scale held the gross convective heat (bound post hoc).
    # The prescribed case passed before too: it guards the change
    def run(level):
        if kind == "prescribed":
            boundary = dict(prescribed_temperature={"left": level + 10.0, "right": level - 10.0})
        else:
            boundary = dict(convection={"left": (10.0, level + 10.0), "right": (10.0, level - 10.0)})
        return _air(12, initial_temperature=level, reference_temperature=level, **boundary)
    hot, zero = run(300.0), run(0.0)
    du = float(np.max(np.abs(hot.velocity - zero.velocity)) / np.max(np.abs(zero.velocity)))
    dT = float(np.max(np.abs((hot.temperature - 300.0) - zero.temperature)) / np.ptp(zero.temperature[-1]))
    print(f"Kelvin (f) {kind}: 300 K against 0 K u {du:.1e}, T {dT:.1e}; balance "
          f"{float(np.max(hot.relative_energy_balance)):.1e}")
    assert du <= 1e-12 and dT <= 1e-12 and float(np.max(hot.relative_energy_balance)) <= 1e-12


def test_kelvin_g_a_step_stalled_at_rounding_says_rounding(monkeypatch):
    # with the floor taken away, heating from every wall stalls again at step 14; the error then names the cause
    import galerkin._rounding_floor as floor
    monkeypatch.setattr(floor, "FACTOR", 0.0)
    with pytest.raises(TransientBuoyantFlowConvergenceError, match="rounding level of its terms") as caught:
        _air(20, initial_temperature=300.0, prescribed_temperature={t: 310.0 for t in cases.WALLS})
    assert caught.value.time_index == 14



def _strong_air(level, difference, rayleigh=1e5):
    """The air square at ``level`` K with ``difference`` K between left and right, gravity scaled to ``rayleigh``,
    from ``level``: 4 steps of 0.5 s."""
    nu, alpha = AIR["dynamic_viscosity"] / AIR["mass_density"], AIR["thermal_conductivity"] / AIR[
        "volumetric_heat_capacity"]
    g = rayleigh * nu * alpha / (AIR["isobaric_expansion_coefficient"] * difference * AIR_SIDE ** 3)
    return _air(4, 0.5, initial_temperature=level, reference_temperature=level, gravitational_acceleration=(0.0, -g),
                prescribed_temperature={"left": level + difference, "right": level})


def test_kelvin_h_a_difference_below_the_rounding_of_its_level_is_warned():
    # as the steady engine: with the floor, 1e-8 K at 300 K converges, and the floor of the heat rows is then above
    # 1e6 times their own scale, which is warned ("rounding limits the resolution"), here at the step where it is
    # largest. The same case at 0 K, 1e-4 K at 300 K and an isothermal start stay quiet. Ra 1e5, 4 x 4, 4 steps
    def kinds(result):
        return [w.split(":")[0] for w in result.warnings]
    loud, quiet = _strong_air(300.0, 1e-8), _strong_air(0.0, 1e-8)
    error = float(np.max(np.abs(loud.velocity[-1] - quiet.velocity[-1])) / np.max(np.abs(quiet.velocity[-1])))
    print(f"Kelvin (h): 1e-8 K at 300 K, Ra 1e5: velocity off by {error:.1e}; warnings {kinds(loud)}")
    assert "rounding limits the resolution" in kinds(loud)
    assert [w for w in loud.warnings if w.startswith("rounding")][0].endswith(")")   # the step's instant
    assert "rounding limits the resolution" not in kinds(quiet)
    assert "rounding limits the resolution" not in kinds(_strong_air(300.0, 1e-4))
    room = _air(3, initial_temperature=310.0, prescribed_temperature={t: 310.0 for t in cases.WALLS})
    assert "rounding limits the resolution" not in kinds(room)

def test_kelvin_h_the_resolution_warning_says_its_number_needs_a_developed_velocity():
    # the warning's eps T0 / dT is relative to a velocity that has had time to develop; over the first very short
    # steps the relative error can be far larger (measured in review: water at 300 K, 1e-9 K, steps of 1e-4 of the
    # diffusion time, 4.3e-2 against 5.7e-5), and the warning says so, with that case
    loud = _strong_air(300.0, 1e-8)
    text = [w for w in loud.warnings if w.startswith("rounding limits the resolution")]
    assert len(text) == 1 and "has had time to develop" in text[0] and "4.3e-2 against 5.7e-5" in text[0], text
    assert text[0].endswith(")")                                                      # the step's instant, last

# ------------------------------------------------------------------------------------------------- the page's example

def _page_example(path):
    import re
    from pathlib import Path
    text = (Path(__file__).resolve().parents[2] / path).read_text(encoding="utf-8")
    return re.search(r"```python\n(.*?)```", text, re.S).group(1)


@pytest.mark.slow  # 2.6 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_the_first_example_of_the_page_runs_as_printed():
    # the page's example was a 1 m air cavity at 10 K (Ra about 1e9) on a mesh it did not define; on 16 x 16 it
    # raised at step 5. It is now a 20 mm cavity (Ra 8.0e3) with its mesh; it runs here exactly as printed, and the
    # Korean page prints the same code (its comments translated). The checks on its result are post hoc
    english = _page_example("docs/packages/galerkin/transient_buoyant_flow.md")
    korean = _page_example("docs/locales/ko/pages/packages/galerkin/transient_buoyant_flow.md")

    def code(block):
        return [line.split("#")[0].rstrip() for line in block.splitlines()]
    assert code(english) == code(korean)
    namespace = {}
    exec(compile(english, "transient_buoyant_flow.md", "exec"), namespace)  # noqa: S102 - the page's own code
    result = namespace["result"]
    centre = result.probe_temperature["centre"]
    hot = float(result.reaction_heat_rate_per_depth["left"][-1])
    print(f"page example: Ra {result.rayleigh_number['air']:.3g}, centre {centre[-1]:.4f} K, max|u| "
          f"{float(np.max(np.abs(result.velocity[-1]))):.3e} m/s, hot wall {hot:.4f} W/m")
    assert result.time[-1] == 60.0 and len(result.time) == 31 and list(result.field_steps) == [0, 10, 20, 29, 30] and not result.warnings
    assert 300.0 < centre[-1] < 310.0 and result.reaction_heat_rate_per_depth["left"][-1] > 0
    assert namespace["result"].fields_at(namespace["points"])["temperature"].shape == (2,)


# ------------------------------------------------------------------------------------------------- the heat defect

def test_the_divergence_defect_of_a_closed_cavity_is_reported_and_warned():
    # the closed cavity at Ra 1e6, 8 x 8, without SUPG, from T = 0 (walls 1 and 0): int rho_c u . grad T is all
    # divergence defect (no heat crosses the closed boundary by flow), 8.5 % of the stored heat at the last step,
    # while relative_energy_balance, which holds it, read 7.7e-15. It is now its own series and a warning (the
    # warning level 1e-3 is post hoc: normal runs read 1e-14)
    mesh = cases.square(8)
    result = solve_transient_buoyant_flow(mesh, time=np.linspace(0.0, 0.01, 11), initial_temperature=0.0,
                                          **tc.cavity_data(1e6))
    defect = np.asarray(result.divergence_heat_defect_per_depth)
    share = float(defect[-1] / result.heat_storage_rate_per_depth[-1])
    print(f"heat defect: {share:.3f} of the storage, relative_heat_defect {np.max(result.relative_heat_defect):.2e}, "
          f"balance {np.max(result.relative_energy_balance):.1e}")
    assert np.max(np.abs(result.enthalpy_outflow_per_depth)) <= 1e-12 * np.max(np.abs(defect))
    np.testing.assert_allclose(defect, result.advective_heat_rate_per_depth, rtol=1e-12)
    assert share > 0.05 and np.max(result.relative_heat_defect) > tbf.HEAT_DEFECT
    assert np.max(result.relative_energy_balance) <= 1e-10
    assert any(w.startswith("heat balance:") for w in result.warnings)


def test_a_step_stopped_far_from_its_solution_is_warned():
    # newton_tolerance 0.5 on the cavity at Ra 1e6 from rest, 5 steps of 0.01: one solve a step, the velocity off by
    # 478 % of the converged run's, and relative_energy_balance 1.5e-14 (the free rows' residual is one of its
    # terms; the cavity's symmetry cancels its net sum). The gross residual now warns
    _mesh, result = tc.from_rest(8, 1e6, np.linspace(0.0, 0.05, 6), newton_tolerance=0.5)
    assert list(result.newton_solves) == [1] * 5 and np.max(result.relative_energy_balance) <= 1e-10
    assert any(w.startswith("Newton's residual:") for w in result.warnings)
    _mesh, converged = tc.from_rest(8, 1e6, np.linspace(0.0, 0.05, 6))
    assert not any(w.startswith(("Newton's residual:", "heat balance:")) for w in converged.warnings)


def test_the_enthalpy_outflow_of_fields_exact_in_space():
    # T3b(i)'s velocity is divergence-free and exact in P2: no defect, and all of int rho_c u . grad T crosses the
    # prescribed boundary as enthalpy (3.57 W/m at the last step)
    _mesh, result, _f = tc.manufactured("linear", None, "none", 0.1, 6)
    np.testing.assert_allclose(result.enthalpy_outflow_per_depth, result.advective_heat_rate_per_depth, rtol=1e-12)
    assert np.max(np.abs(result.divergence_heat_defect_per_depth)) <= 1e-12 * np.max(
        np.abs(result.advective_heat_rate_per_depth))
    assert not any(w.startswith(("Newton's residual:", "heat balance:")) for w in result.warnings)


# ------------------------------------------------------------------------------------------------- jumps in time

JUMP_AT, JUMP_END = 0.05, 0.1


def _jump_wall(x, y, t):
    """The hot wall of the Ra 1e3 cavity, 1 up to t = 0.05 and 1.5 after."""
    return np.where(t > JUMP_AT + 1e-12, 1.5, 1.0) + 0 * x


def _jump_run(dt, start=0.0, end=JUMP_END, **initial):
    mesh = cases.square(4)
    data = {**tc.cavity_data(1e3), "prescribed_temperature": {"left": _jump_wall, "right": 0.0}}
    if not initial:
        initial = dict(initial_temperature=tc.half_inside(mesh))
    return solve_transient_buoyant_flow(mesh, time=np.linspace(start, end, int(round((end - start) / dt)) + 1),
                                        **data, **initial)


def _restarted(dt):
    before = _jump_run(dt, end=JUMP_AT)
    after = _jump_run(dt, start=JUMP_AT, initial_temperature=np.asarray(before.temperature[-1]),
                      initial_velocity=np.asarray(before.velocity[-1]))
    return before, after


def test_a_jump_in_the_inputs_is_warned_and_a_restart_is_not():
    # a prescribed temperature that jumps during the run: BDF2 is first order from there on (below). The jump is found
    # by bisecting the step; the warning names its instant and advises the restart, whose runs are not warned. A
    # jump in a heat source is found the same way; the kinked ramp of the page's example is not warned (its test)
    through = _jump_run(0.01)
    jumps = [w for w in through.warnings if w.startswith("time-dependent inputs jump")]
    print(jumps)
    assert len(jumps) == 1 and "t = 0.05 s" in jumps[0] and "initial_temperature=result.temperature[-1]" in jumps[0]
    before, after = _restarted(0.01)
    assert not any(w.startswith("time-dependent inputs jump") for w in before.warnings + after.warnings)
    mesh = cases.square(4)
    source = solve_transient_buoyant_flow(
        mesh, time=np.linspace(0.0, 0.05, 6), initial_temperature=0.5,
        **{**tc.cavity_data(1e3), "heat_source_density": lambda points, t: np.full(len(points), 5.0 * (t > 0.031))})
    assert any(w.startswith("time-dependent inputs jump: t = 0.031 s") for w in source.warnings), source.warnings


@pytest.mark.slow                  # about 8 s with its reference of 640 steps; placement post hoc
def test_a_jump_drops_the_order_and_a_restart_recovers_it():
    # max|T - T_ref| at t = 0.1 against a restarted run at dt 0.01/64: through the jump 2.5e-2, 1.06e-2, 4.9e-3 at
    # dt 0.01, 0.005, 0.0025 (order 1.2, 1.1); restarted at the jump 7.9e-3, 1.9e-3, 4.6e-4 (order 2.0, 2.1). The
    # bounds (order <= 1.3 through, >= 1.8 restarted) are post hoc
    reference = _restarted(0.01 / 64)[1]
    through, restarted = [], []
    for dt in (0.01, 0.005, 0.0025):
        through.append(float(np.max(np.abs(_jump_run(dt).temperature[-1] - reference.temperature[-1]))))
        restarted.append(float(np.max(np.abs(_restarted(dt)[1].temperature[-1] - reference.temperature[-1]))))
    orders = np.log2(np.array(through[:-1]) / through[1:]), np.log2(np.array(restarted[:-1]) / restarted[1:])
    print(f"jump: through {through}, orders {orders[0]}; restarted {restarted}, orders {orders[1]}")
    assert np.all(orders[0] <= 1.3) and np.all(orders[1] >= 1.8)


# ------------------------------------------------------------------------------------------------- initial= checks

def test_an_initial_result_of_other_fluid_regions_is_refused():
    # two halves of one 4 x 4 square, "low" and "high", have the same counts of nodes and dofs: a result with the
    # fluid "low" passed as initial= to a run with the fluid "high" was accepted, its velocity put on other nodes
    from galerkin.buoyant_flow import solve_buoyant_flow
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    regions = (m.nodes[m.triangles][:, :, 1].mean(axis=1) > 0.5).astype(int)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions, ["low", "high"])
    common = dict(mass_density=1.0, dynamic_viscosity=1.0, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                  isobaric_expansion_coefficient=1e-3, reference_temperature=0.5,
                  gravitational_acceleration=(0.0, -10.0), prescribed_temperature={"left": 1.0, "right": 0.0})
    low = solve_transient_buoyant_flow(mesh, fluid_regions="low", time=np.linspace(0.0, 0.02, 3),
                                       initial_temperature=0.5, **common)
    steady = solve_buoyant_flow(mesh, fluid_regions="low", **common)
    for initial, start in ((low, 0.02), (steady, 0.0)):
        with pytest.raises(ValueError, match=r"fluid regions \['low'\].*not of \['high'\]"):
            solve_transient_buoyant_flow(mesh, fluid_regions="high", time=np.linspace(start, start + 0.02, 3),
                                         initial=initial, **common)
    again = solve_transient_buoyant_flow(mesh, fluid_regions="low", time=np.linspace(0.02, 0.04, 3), initial=low,
                                         **common)
    assert again.time[0] == 0.02



def test_instants_at_a_level_are_uniform_to_their_rounding():
    # np.linspace(600, 660, 601) has steps that differ by 1.1e-12 of the step (0.78 eps 660 s), above 1e-12 relative;
    # the shared check (core.checks.uniform_step) accepts the rounding of the instants, 4 eps max|t| and 1e-9 of a
    # step. The same holds for np.linspace(600, 600.6, 7), used here, run whole and continued. A grid that is not
    # uniform is still refused. A guard: it passes on this base before the commit too
    mesh = cases.square(4, width=AIR_SIDE, height=AIR_SIDE)
    data = dict(initial_temperature=300.0, prescribed_temperature={"left": 310.0, "right": 300.0}, **AIR)
    whole = solve_transient_buoyant_flow(mesh, time=np.linspace(600.0, 600.6, 7), **data)
    first = solve_transient_buoyant_flow(mesh, time=np.linspace(600.0, 600.3, 4), **data)
    data.pop("initial_temperature")
    second = solve_transient_buoyant_flow(mesh, time=np.linspace(600.3, 600.6, 4), initial=first, **data)
    assert tc.relative(second.temperature[-1], whole.temperature[-1]) <= 1e-12
    assert tc.relative(second.velocity[-1], whole.velocity[-1]) <= 1e-12
    with pytest.raises(ValueError, match="uniformly spaced"):
        solve_transient_buoyant_flow(mesh, time=np.array([600.0, 600.1, 600.2 + 1e-9]), initial_temperature=300.0,
                                     **data)


def test_a_failed_step_keeps_the_levels_computed_before_it(monkeypatch):
    # a failed step discarded the whole run. Its error now carries them: here the floor is taken away so that the
    # heated air square fails at step 14 (as test_kelvin_g); the partial result holds time[:14], the levels stored
    # every 5th and the last two, bit for bit those of the same run stopped after 13 steps
    import galerkin._rounding_floor as floor
    monkeypatch.setattr(floor, "FACTOR", 0.0)
    data = dict(initial_temperature=300.0, prescribed_temperature={t: 310.0 for t in cases.WALLS}, field_interval=5)
    with pytest.raises(TransientBuoyantFlowConvergenceError) as caught:
        _air(20, **data)
    partial = caught.value.partial
    assert caught.value.time_index == 14 and isinstance(partial, tbf.TransientBuoyantFlowResult)
    stopped = _air(13, **data)
    assert np.array_equal(partial.time, np.arange(14.0)) and list(partial.field_steps) == [0, 5, 10, 12, 13]
    for name in ("velocity", "pressure", "temperature", "stored_heat_per_depth", "heat_storage_rate_per_depth"):
        assert np.array_equal(getattr(partial, name), getattr(stopped, name), equal_nan=True), name
    assert partial.newton_residuals == stopped.newton_residuals

# ------------------------------------------------------------------------------------------------- warnings over the run

def test_the_temperature_warnings_keep_their_largest_over_the_steps():
    # the left wall of the air square rises by 40 K and comes back within 10 s; by 40 s the cavity is at 300 K again
    # (6e-9 K). The warnings and the Rayleigh estimate looked at the last level only: no non-Boussinesq warning
    # (beta 40 K = 0.133 at t = 5 s) and Ra about 5e-6. Now both are the largest over the steps: Ra = g beta 40 K L^3 /
    # (nu alpha) = 3.22e4 at t = 5 s
    pulse = lambda x, y, t: 300.0 + 40.0 * np.sin(np.pi * np.minimum(t, 10.0) / 10.0) + 0 * x  # noqa: E731
    result = _air(40, initial_temperature=300.0, prescribed_temperature={"left": pulse, "right": 300.0})
    nu, alpha = AIR["dynamic_viscosity"] / AIR["mass_density"], AIR["thermal_conductivity"] / AIR[
        "volumetric_heat_capacity"]
    expected = 9.81 * AIR["isobaric_expansion_coefficient"] * 40.0 * AIR_SIDE ** 3 / (nu * alpha)
    boussinesq = [w for w in result.warnings if w.startswith("non-Boussinesq")]
    print(boussinesq, dict(result.rayleigh_number))
    assert float(np.max(np.abs(result.temperature[-1] - 300.0))) < 1e-6
    assert len(boussinesq) == 1 and "is 0.133" in boussinesq[0] and "at t = 5 s" in boussinesq[0]
    assert result.rayleigh_number["fluid"] == pytest.approx(expected, rel=1e-9)


# ------------------------------------------------------------------------------------------------- an insulated domain

def test_a_fully_insulated_domain_is_well_posed_in_time():
    # with no prescribed temperature anywhere the steady system is singular and was refused ("each connected component
    # requires prescribed_temperature ..."); in time c M_T fixes the level. A uniform source Q in the insulated air
    # square from a uniform 300 K heats it uniformly, T = 300 K + Q t / rho_c, exact under BDF2 (linear in t), at rest;
    # from 300 K + 10 K x / L the stored heat stays (7.2e-14) and T tends to the mean 305 K (range 3.2e-10 K at 60 s).
    # Measured 3.8e-12 K and 3.1e-15 m/s for the source; bounds post hoc
    q = 1e3
    heated = _air(10, initial_temperature=300.0, heat_source_density=q)
    expected = 300.0 + q * 10.0 / AIR["volumetric_heat_capacity"]
    print(f"insulated: T - expected {float(np.max(np.abs(heated.temperature[-1] - expected))):.1e} K, max|u| "
          f"{float(np.max(np.abs(heated.velocity[-1]))):.1e} m/s")
    assert np.max(np.abs(heated.temperature[-1] - expected)) <= 1e-10 and np.max(np.abs(heated.velocity)) <= 1e-12
    mixed = _air(30, 2.0, initial_temperature=lambda x, y: 300.0 + 10.0 * x / AIR_SIDE)
    heat = np.asarray(mixed.stored_heat_per_depth)
    print(f"insulated: stored heat drift {float(np.max(np.abs(heat - heat[0])) / heat[0]):.1e}, T range "
          f"{float(np.ptp(mixed.temperature[-1])):.2e} K about {float(np.mean(mixed.temperature[-1])):.4f} K")
    assert np.max(np.abs(heat - heat[0])) <= 1e-12 * heat[0]
    assert np.ptp(mixed.temperature[-1]) < 1e-8 and abs(float(np.mean(mixed.temperature[-1])) - 305.0) < 1e-6


# ------------------------------------------------------------------------------------------------- shared edges

def test_two_conditions_on_the_same_edges_are_refused():
    # a tag "hot" on the lower half of the left wall: a flux on "left" and on "hot" was applied twice there, and a
    # flux or convection on "hot" under a prescribed "left", or a traction on "hot" under a prescribed velocity on
    # "left", was ignored, all silently. Each is refused, naming both tags; conditions that share only a corner
    # (a flux on "top" with "left" prescribed) are not
    from galerkin.mesh import Mesh
    base = cases.square(4)
    left = np.asarray(base.boundary_edges["left"])
    lower = left[base.nodes[left].mean(axis=1)[:, 1] < 0.5]
    mesh = Mesh(base.nodes, base.triangles, {**base.boundary, "hot": np.unique(lower)},
                {**base.boundary_edges, "hot": lower}, base.regions, base.region_names)
    kwargs = dict(time=np.linspace(0.0, 0.02, 3), initial_temperature=0.5, **tc.cavity_data(1e3))
    walls = kwargs.pop("prescribed_velocity")
    cases_ = [
        (dict(prescribed_temperature={"right": 0.0}, inward_heat_flux={"left": 1.0, "hot": 1.0}),
         "'left' and inward_heat_flux tag 'hot'"),
        (dict(prescribed_temperature={"right": 0.0}, convection={"left": (1.0, 1.0), "hot": (1.0, 1.0)}),
         "'left' and convection tag 'hot'"),
        (dict(inward_heat_flux={"hot": 1.0}), "prescribed_temperature tag 'left' and inward_heat_flux tag 'hot'"),
        (dict(convection={"hot": (1.0, 1.0)}), "prescribed_temperature tag 'left' and convection tag 'hot'"),
        (dict(traction={"hot": (0.0, 0.0)}), "prescribed_velocity tag 'left' and traction tag 'hot'"),
    ]
    for extra, named in cases_:
        data = {**kwargs, "prescribed_velocity": walls, **extra}
        with pytest.raises(ValueError, match=named.replace("(", r"\(")):
            solve_transient_buoyant_flow(mesh, **data)
    result = solve_transient_buoyant_flow(mesh, **{**kwargs, "prescribed_velocity": walls,
                                                   "inward_heat_flux": {"top": 1.0}})
    assert len(result.time) == 3


def test_complex_initial_and_prescribed_values_are_refused():
    # a callback for initial_temperature returning complex values was cast to real with only a NumPy ComplexWarning
    # (the imaginary part dropped); arrays and scalars were refused already. Callbacks of initial_temperature,
    # initial_velocity and prescribed_temperature are now refused with the argument named
    mesh, kwargs = _small()
    with pytest.raises(ValueError, match="initial_temperature: the callback returned complex"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_temperature": lambda x, y: 0.5 + 1e-3j + 0 * x})
    with pytest.raises(ValueError, match="initial_velocity: the callback returned complex"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_velocity": lambda x, y: np.stack(
            [0 * x + 0j, 0 * x], axis=-1)})
    with pytest.raises(ValueError, match=r"prescribed_temperature\['left'\]: the callback returned complex"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "prescribed_temperature": {
            "left": lambda x, y, t: 1.0 + 0j + 0 * x, "right": 0.0}})
    with pytest.raises(ValueError, match="initial_temperature must be"):
        solve_transient_buoyant_flow(mesh, **{**kwargs, "initial_temperature": 0.5 + 1e-3j})


def test_kelvin_i_the_floor_never_ends_a_falling_step():
    # as the steady engine: Ra 1e5 at 300 K with 1e-6 K, 4 steps: each step's floored norm reached the tolerance
    # while its own-scale residual was still falling, and it stopped; u was 4.9e-5 off the same run at 0 K. The floor
    # now accepts only a stalled iteration: 4.1e-8, with each step marked stopped_at_rounding. Bound post hoc
    loud, quiet = _strong_air(300.0, 1e-6), _strong_air(0.0, 1e-6)
    error = float(np.max(np.abs(loud.velocity[-1] - quiet.velocity[-1])) / np.max(np.abs(quiet.velocity[-1])))
    print(f"Kelvin (i): 1e-6 K at 300 K, Ra 1e5: velocity off by {error:.1e}; solves {list(loud.newton_solves)}")
    assert error <= 1e-6 and np.all(loud.stopped_at_rounding) and not np.any(quiet.stopped_at_rounding)


def _falling_at_the_last_solve(level, difference=2e-7):
    """Ra 1e5 without SUPG, ``difference`` K across a 6 x 6 air square at ``level`` K from its mean, 2 steps of 10 s:
    the first step needs 12 or 13 solves."""
    nu, alpha = AIR["dynamic_viscosity"] / AIR["mass_density"], AIR["thermal_conductivity"] / AIR[
        "volumetric_heat_capacity"]
    g = 1e5 * nu * alpha / (AIR["isobaric_expansion_coefficient"] * difference * AIR_SIDE ** 3)
    return _air(2, 10.0, n=6, stabilization="none", initial_temperature=level + difference / 2,
                reference_temperature=level, gravitational_acceleration=(0.0, -g),
                prescribed_temperature={"left": level + difference, "right": level})


def _starts_that_converge(monkeypatch, tries=12):
    """``(level, solves of step 1)`` at levels 3e-11 K apart round 300 K, with the solves the step needs. Which solve meets
    the floor is chance there: rounding alone moves it between the 11th and the 15th, and near one level in ten Newton
    leaves the solution altogether (that level is passed over)."""
    for k in range(tries):
        level = 300.0 * (1 + k * 1e-13)
        monkeypatch.setattr(tbf, "NEWTON_STEPS", 60)
        try:
            yield level, int(_falling_at_the_last_solve(level).newton_solves[0])
        except TransientBuoyantFlowConvergenceError:
            continue


def test_kelvin_j_the_floor_does_not_end_a_step_falling_at_its_last_solve(monkeypatch):
    # 2e-7 K at 300 K: at the last solve of step 1 the floored norm was at 1e-10 while the own-scale residual still
    # fell (1e-2, 2e-3, 4e-5), and "no solve left" made it a rounding stop: u 2.6e-4 off the 0 K run (given the solves
    # it needs), without a warning. Past NEWTON_STEPS a step falling clearly with the floored norm at the tolerance
    # gets up to ROUNDING_EXTRA_STEPS more: 1.2e-7 off, below eps T0 / dT = 3.3e-7 (the bound; post hoc). The limit is
    # set two solves short of what the step takes without one, and not at 10 (post hoc: at 10 the last digit of the
    # matrix decided whether the step was falling there)
    monkeypatch.setattr(tbf, "NEWTON_STEPS", 60)
    quiet = _falling_at_the_last_solve(0.0)
    for level, solves in _starts_that_converge(monkeypatch):
        monkeypatch.setattr(tbf, "NEWTON_STEPS", solves - 2)
        loud = _falling_at_the_last_solve(level)
        error = float(np.max(np.abs(loud.velocity[1] - quiet.velocity[1])) / np.max(np.abs(quiet.velocity[1])))
        print(f"Kelvin (j): 2e-7 K at 300 K: step 1 off by {error:.1e}; solves {list(loud.newton_solves)} of "
              f"{solves - 2}, at 0 K {list(quiet.newton_solves)}")
        assert error <= np.finfo(float).eps * 300.0 / 2e-7 and loud.stopped_at_rounding[0]
        if loud.newton_solves[0] > solves - 2:
            return
    pytest.fail("no level needed a solve past the limit")


def test_kelvin_j_a_step_still_falling_after_the_extra_solves_is_refused(monkeypatch):
    # the same with one extra solve and a limit three or four short: after it the own-scale residual still falls, so it
    # is not a rounding stop; the step is refused as unconverged, as at 0 K, and the error says why
    for level, solves in _starts_that_converge(monkeypatch):
        for limit in (solves - 3, solves - 4):
            with monkeypatch.context() as patch:
                patch.setattr(tbf, "ROUNDING_EXTRA_STEPS", 1)
                patch.setattr(tbf, "NEWTON_STEPS", limit)
                try:
                    _falling_at_the_last_solve(level)
                except TransientBuoyantFlowConvergenceError as error:
                    if "still falling" in str(error):
                        assert error.time_index == 1 and len(error.history) == limit + 2
                        return
    pytest.fail("no level was still falling at its last solve")


def test_kelvin_k_an_isothermal_room_does_not_warn_of_its_heat_balance():
    # every wall and the start at 300 K: every heat rate is about 1e-30 W/m, about 1e-16 of the rounding of the heat
    # terms at 300 K (eps times them, summed over the rows). The relative tests warned that the balance missed 1 of
    # the largest heat term and that Newton's residual left 0.04 of it; measured against at least that rounding over
    # HEAT_DEFECT they stay quiet. A real defect at the same level (1e-8 K, Ra 1e5: its largest heat term 350 times
    # the rounding, the balance missing 4.8e-2 of it, as at 0 K) is still warned
    def kinds(result):
        return [w.split(":")[0] for w in result.warnings]
    room = _air(15, 2.0, initial_temperature=300.0, prescribed_temperature={t: 300.0 for t in cases.WALLS})
    print(f"Kelvin (k): isothermal room: warnings {kinds(room)}, largest |heat rate| "
          f"{np.max(np.abs(room.prescribed_heat_rate_per_depth)):.1e} W/m")
    assert "heat balance" not in kinds(room) and "Newton's residual" not in kinds(room)
    assert "heat balance" in kinds(_strong_air(300.0, 1e-8)) and "heat balance" in kinds(_strong_air(0.0, 1e-8))


def _liquid_between_slabs(gravity, beta, steps=8):
    """Two solid slabs of 8 mm around a 4 mm liquid layer (20 x 4 over 20 x 10 mm), at 300 K, the left face stepped
    to 310 K and the right held at 300 K, dt 0.25 s."""
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(0.02, 0.01, 20, 4)
    cx = m.nodes[m.triangles][:, :, 0].mean(axis=1)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, np.where(cx < 0.008, 0, np.where(cx < 0.012, 1, 2)),
                ["slab1", "liquid", "slab2"])
    return solve_transient_buoyant_flow(
        mesh, time=np.arange(steps + 1) * 0.25, initial_temperature=300.0, fluid_regions="liquid",
        mass_density={"liquid": 1000.0}, dynamic_viscosity={"liquid": 1e-3}, isobaric_expansion_coefficient={"liquid": beta},
        thermal_conductivity={"slab1": 1.0, "liquid": 0.6, "slab2": 1.0},
        volumetric_heat_capacity={"slab1": 2e6, "liquid": 4.2e6, "slab2": 2e6}, reference_temperature=300.0,
        gravitational_acceleration=(0.0, -gravity), prescribed_temperature={"left": 310.0, "right": 300.0})


@pytest.mark.slow  # 3.7 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_kelvin_l_a_fluid_that_nothing_drives_converges_at_rest():
    # g = 0, or beta = 0: the liquid stays at rest, its momentum and continuity rows have zero terms, and the run had
    # no velocity scale to floor them with. From step 6 a coupled solve left 1e-34 m/s there, which was measured
    # against its own rounding (normalized residual 0.4-1) and the step was refused. The viscous velocity nu / L
    # now gives that scale: 20 steps converge, the liquid at rest to 1e-25 m/s, and both are the same run. With
    # buoyancy on, the same layer starts moving from exact rest (its scale the free fall, unchanged). The bounds
    # (1e-20 m/s, 4 solves; the moving layer above 1e-9 m/s) are post hoc
    still = []
    for gravity, beta in ((0.0, 2e-4), (9.81, 0.0)):
        result = _liquid_between_slabs(gravity, beta, steps=20)
        print(f"Kelvin (l): g {gravity}, beta {beta}: solves {list(map(int, result.newton_solves))}, "
              f"max|u| {np.max(np.abs(result.velocity)):.1e} m/s")
        assert np.max(np.abs(result.velocity)) <= 1e-20 and np.all(result.newton_solves <= 4)
        still.append(result.temperature[-1])
    assert np.array_equal(still[0], still[1])
    moving = _liquid_between_slabs(9.81, 2e-4, steps=20)
    speed = np.max(np.abs(moving.velocity[-1]))
    print(f"Kelvin (l): g 9.81, beta 2e-4 from rest: solves {list(map(int, moving.newton_solves))}, max|u| {speed:.1e}")
    assert np.max(np.abs(moving.velocity[0])) == 0.0 and speed > 1e-9 and np.all(moving.newton_solves <= 4)


def test_kelvin_m_a_slow_phase_at_a_few_eps_is_no_rounding_stop():
    # the air square heated through the left wall by the flux k dT / L (dT 3e-12 K, Ra 1e5 on it), the right wall at
    # 300 K, dt 100 s, 6 x 6: step 1 stopped at 2.7 eps of its terms, within the earlier STOP_NOISE (4) though a
    # stalled residual is 0.1-0.3 eps, and was 1.0 off the same run at 0 K. With STOP_NOISE 1 it takes 5 solves and
    # is 5.4e-2 off, within 5 eps T0 / dT (0.11; post hoc)
    k = AIR["thermal_conductivity"]
    nu, alpha = AIR["dynamic_viscosity"] / AIR["mass_density"], k / AIR["volumetric_heat_capacity"]
    difference = 3e-12
    g = 1e5 * nu * alpha / (AIR["isobaric_expansion_coefficient"] * difference * AIR_SIDE ** 3)

    def run(level):
        return _air(1, 100.0, n=6, initial_temperature=level, reference_temperature=level,
                    gravitational_acceleration=(0.0, -g), prescribed_temperature={"right": level},
                    inward_heat_flux={"left": k * difference / AIR_SIDE})
    loud, quiet = run(300.0), run(0.0)
    error = float(np.max(np.abs(loud.velocity[1] - quiet.velocity[1])) / np.max(np.abs(quiet.velocity[1])))
    print(f"Kelvin (m): flux, 3e-12 K at 300 K, dt 100 s: step 1 off by {error:.1e}; solves {list(loud.newton_solves)}")
    assert error <= 5 * np.finfo(float).eps * 300.0 / difference
