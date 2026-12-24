# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow with temperature-dependent viscosity and conductivity (the Boussinesq level): the registered
checks V1-V4, V4b, V10, V11, V13 and V14 and their fault injections; V12 is in
test_crosscheck_skfem_buoyant_flow_variable_properties.py.

Thresholds were registered before the code: V1 (a) 1e-14 and 1e-7, (b) 2e-3; V2 (a) 1e-6 in 20 random directions,
(b) an order of at least 1.8 of the last three Newton residuals without SUPG; V3 the L2 orders u, T >= 2.8, p >= 1.8,
H1 >= 1.8 on the last pair of h = 1/8, 1/16, 1/32 (slow), and u, T >= 2.6, p >= 1.6 on the pre-asymptotic pair
1/8, 1/16 (default); V4 the base engine's numbers to 1e-11 with scalar inputs and 1e-12 with constant laws; V4b convergence to 1e-10
in 30 iterations per step with no more continuation than the Sutherland run, and the mean Nu within 2e-3; V10 the
heat-rate identities 1e-10 of their absolute sums and the two walls within the balance; V11 1e-9. The physmat
table's derivative jumps at its breakpoints, so its Newton order is reported, not judged. Every new test exercises
code that does not exist on the base (a new function or argument), so none can fail there except as an error;
V4's hashes were recorded on the base and hold there too.
"""

from dataclasses import replace

import numpy as np
import pytest
import scipy.sparse as sp

import buoyant_flow_cases as cases
import buoyant_flow_variable_cases as vcases
import galerkin.buoyant_flow as bf
import galerkin.property_laws as laws
from galerkin.buoyant_flow import BuoyantFlowConvergenceError, solve_buoyant_flow
from galerkin.property_laws import SutherlandLaw, TemperatureLaw
from galerkin.thermal import ThermalConductivityModel

ARGUMENTS = ("mesh", "fluid_regions", "mass_density", "dynamic_viscosity", "volumetric_heat_capacity",
             "isobaric_expansion_coefficient", "reference_temperature", "gravitational_acceleration",
             "thermal_conductivity", "prandtl_number", "prescribed_velocity", "traction", "prescribed_temperature",
             "inward_heat_flux", "convection", "heat_source_density", "body_force_density", "stabilization", "initial",
             "continuation_steps", "newton_iterations")
DEFAULTS = {"stabilization": "supg", "newton_iterations": bf.NEWTON_ITERATIONS}


def _air_viscosity_table():
    import physmat
    return physmat.material("dry_air_vs_temperature").properties["dynamic_viscosity"].value


def _order(residuals):
    r = [x for x in residuals if x > 0][-3:]
    return float(np.log(r[2] / r[1]) / np.log(r[1] / r[0]))


def _prepared(mesh, data):
    data = dict(data, mesh=mesh)
    return bf._prepared(*[data.get(name, DEFAULTS.get(name)) for name in ARGUMENTS])


def _spread(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(float(np.ptp(a)), np.finfo(float).tiny))


# ------------------------------------------------------------------------------------------------- V1 the laws

def test_v1a_sutherland_law_equals_the_closed_form_and_its_derivative_the_differences():
    T = np.linspace(200.0, 1000.0, 801)
    for constants in (vcases.AIR, vcases.BENCHMARK):
        law = SutherlandLaw(**constants, temperature_range=(200.0, 1000.0))
        exact = vcases.sutherland(constants["reference_value"], constants["reference_temperature"],
                                  constants["sutherland_temperature"], T)
        value = law.values(temperature=T)
        assert np.max(np.abs(value / exact - 1)) <= 1e-14
        h = 1e-5 * T                 # post hoc: first 1e-3 T, whose own truncation error (1.4e-7) exceeded 1e-7
        inner = (T - h >= 200.0) & (T + h <= 1000.0)
        difference = (law.values(temperature=T[inner] + h[inner]) - law.values(temperature=T[inner] - h[inner])) \
            / (2 * h[inner])
        slope = law.slopes(temperature=T[inner])
        worst = float(np.max(np.abs(slope / difference - 1)))
        print(f"V1a {constants['reference_value']:g}: value {np.max(np.abs(value / exact - 1)):.1e}, slope {worst:.1e}")
        assert worst <= 1e-7


def test_v1b_the_air_constants_against_the_c564_viscosity_table():
    table = _air_viscosity_table()
    points = np.array([t for t, _v in table.points if 200.0 <= t <= 1000.0])
    values = np.array([v for t, v in table.points if 200.0 <= t <= 1000.0])
    law = vcases.benchmark_law(vcases.AIR)
    spread = np.abs(law.values(temperature=points) / values - 1)
    print(f"V1b: {len(points)} points, largest {spread.max():.2e} at {points[np.argmax(spread)]:g} K")
    assert len(points) == 65 and spread.max() <= 2e-3


def test_v1c_the_laws_refuse_outside_their_range_and_at_or_below_zero_kelvin():
    sutherland = SutherlandLaw(**vcases.AIR, temperature_range=(200.0, 1000.0))
    general = TemperatureLaw(lambda T: 1.0 + 1e-3 * T, (0.0, 500.0))
    table = TemperatureLaw.from_table(_air_viscosity_table())
    model = TemperatureLaw.from_model(ThermalConductivityModel(lambda T: 0.02 + 0 * T, (100.0, 400.0)))
    for law, outside in ((sutherland, (199.0, 1001.0)), (general, (501.0,)), (table, (199.0, 1001.0)),
                         (model, (99.0, 401.0))):
        for T in outside + (0.0, -5.0, np.nan):
            for method in (law.values, law.slopes):
                with pytest.raises(ValueError):
                    method(temperature=np.array([300.0, T]))
    with pytest.raises(ValueError, match="> 0"):
        TemperatureLaw(lambda T: -T, (1.0, 10.0)).values(temperature=np.array([2.0]))
    with pytest.raises(ValueError, match="shape"):
        TemperatureLaw(lambda T: T, (1.0, 10.0), lambda T: T[:1]).slopes(temperature=np.array([2.0, 3.0]))
    for bad in (dict(reference_value=0.0), dict(reference_temperature=-1.0), dict(sutherland_temperature=-1.0),
                dict(temperature_range=(5.0, 2.0))):
        with pytest.raises(ValueError):
            SutherlandLaw(**{**vcases.AIR, "temperature_range": (200.0, 1000.0), **bad})


def test_v1_the_table_law_is_the_table_with_the_slope_of_the_segment_holding_t():
    raw = _air_viscosity_table()
    law = TemperatureLaw.from_table(raw)
    t, v = np.array(raw.temperature), np.array(raw.values)
    T = np.array([200.0, 205.0, 250.0, 333.3, 800.0, 999.0, 1000.0])
    assert np.array_equal(law.values(temperature=T), raw(T))
    slope = law.slopes(temperature=T)
    for x, s in zip(T, slope):
        i = min(int(np.searchsorted(t, x, side="right")) - 1, len(t) - 2)
        assert s == (v[i + 1] - v[i]) / (t[i + 1] - t[i])
    # at a tabulated temperature the segment above it (250 K: the segment 250-260 K), at the top the last segment
    assert slope[2] == (raw(260.0) - raw(250.0)) / 10.0 and slope[-1] == (v[-1] - v[-2]) / (t[-1] - t[-2])
    assert law.temperature_range == raw.range_k


def test_v1_a_conductivity_model_is_accepted_unchanged():
    model = ThermalConductivityModel(lambda T: 1.0 + 0 * T, (0.5, 3.0), lambda T: 0 * T)
    law = TemperatureLaw.from_model(model)
    assert (law.evaluate, law.temperature_range, law.derivative) == (model.evaluate, model.temperature_range,
                                                                     model.derivative)
    assert not isinstance(model, TemperatureLaw)
    _m, by_model = cases.cavity(8, 1e4, prescribed_temperature={"left": 2.0, "right": 1.0}, reference_temperature=1.5,
                                thermal_conductivity=model)
    _m, by_law = cases.cavity(8, 1e4, prescribed_temperature={"left": 2.0, "right": 1.0}, reference_temperature=1.5,
                              thermal_conductivity=law)
    assert np.array_equal(by_model.temperature, by_law.temperature)


# ------------------------------------------------------------------------------------------------- V2 Newton

def _jacobian_misfit(system, state, count=20, h=1e-6, seed=0, grouped=True):
    """max |J d - central difference| / max |J d| over 20 random directions d (scaled to the state's u, p and T),
    per group of rows (momentum, continuity, heat; post hoc, see V2a) or over all rows at once."""
    u, p, m, T = state
    _norm, _r, J = system.residual(u, p, m, T, 1.0, jacobian=True)
    rng = np.random.default_rng(seed)
    nu, n_p = len(system.free_u), len(system.free_p)
    worst = 0.0
    for _ in range(count):
        d = rng.standard_normal(J.shape[0])
        d[:nu] *= np.max(np.abs(u))
        d[nu:nu + n_p] *= np.max(np.abs(p))
        d[nu + n_p:] *= np.ptp(T)
        plus = system.residual(*system.update(u, p, m, T, h * d), 1.0)[1]
        minus = system.residual(*system.update(u, p, m, T, -h * d), 1.0)[1]
        jd = J @ d
        miss = np.abs(jd - (plus - minus) / (2 * h))
        groups = (slice(0, nu), slice(nu, nu + n_p), slice(nu + n_p, None)) if grouped else (slice(None),)
        worst = max([worst] + [float(np.max(miss[g]) / np.max(np.abs(jd[g]))) for g in groups])
    return worst


def _v2_state(**kwargs):
    mesh, data, _scales = vcases.cavity_data(8, 1e4, 0.6, **kwargs)
    system, start, _steps = _prepared(mesh, data)
    state, _history, _ok = bf._newton(system, start, 1.0, 2)          # a state off the start, mid-Newton
    return system, state


def test_v2a_the_jacobian_against_central_differences():
    """V2a, the registered threshold 1e-6, in the per-row-group form: each group of rows (momentum, continuity, heat)
    is measured against its own scale, max |J d - difference| / max |J d| within the group.

    This form was chosen post hoc, after the form over all rows at once missed injection (d) (dmu/dT left out) at
    9.3e-9: in SI units the heat rows are about 1e6 times the momentum rows and set that scale. Per group (d) gives
    5.1e-2. The all-rows value is still printed; its miss stays recorded as registered, not met."""
    system, state = _v2_state()
    worst, whole = _jacobian_misfit(system, state), _jacobian_misfit(system, state, grouped=False)
    print(f"V2a: largest |J d - central difference| / |J d| over 20 directions, per row group {worst:.1e} "
          f"(all rows at once, reported: {whole:.1e})")
    assert worst <= 1e-6


@pytest.mark.parametrize("n", [8, 16])
def test_v2b_newton_is_quadratic_without_stabilization(n):
    _m, result, _s = vcases.cavity(n, 1e4, 0.6)
    order = _order(result.newton_residuals)
    print(f"V2b {n} x {n}: residuals {', '.join(f'{x:.1e}' for x in result.newton_residuals)}; order {order:.2f}")
    assert order >= 1.8
    _m, supg, _s = vcases.cavity(n, 1e4, 0.6, stabilization="supg")
    print(f"V2b {n} x {n} SUPG (reported): order {_order(supg.newton_residuals):.2f}")


def test_v2b_reported_and_injection_q_the_table_law_with_its_derivative_taken_as_zero(monkeypatch):
    table = TemperatureLaw.from_table(_air_viscosity_table())
    frozen = TemperatureLaw(table.evaluate, table.temperature_range, lambda T: np.zeros(T.shape))
    orders = {}
    for name, law in (("table", table), ("derivative 0", frozen)):
        _m, result, _s = vcases.cavity(8, 1e4, 0.6, viscosity=law, length_law=vcases.benchmark_law())
        orders[name] = _order(result.newton_residuals)
        print(f"V2b on the table law, {name}: {len(result.newton_residuals) - 1} iterations, order {orders[name]:.2f}")
    assert orders["derivative 0"] < 1.8 <= orders["table"]


def test_injection_d_dmu_dt_left_out_is_caught_by_v2a_and_v2b(monkeypatch):
    monkeypatch.setattr(bf._VariableCoupled, "_viscosity_tangent",
                        lambda self, part, u_k, dmu_q: sp.csr_matrix((2 * part.flow.n2, self.n_t)))
    system, state = _v2_state()
    worst, whole = _jacobian_misfit(system, state), _jacobian_misfit(system, state, grouped=False)
    _m, result, _s = vcases.cavity(8, 1e4, 0.6)
    order = _order(result.newton_residuals)
    print(f"injection (d): V2a per row group {worst:.1e} (all rows at once {whole:.1e}: not caught there), V2b order "
          f"{order:.2f}")
    assert worst > 1e-6 and order < 1.8


def test_injection_e_dk_dt_left_out_is_caught_by_v2a_and_v2b(monkeypatch):
    monkeypatch.setattr(bf._VariableCoupled, "_conductivity_tangent",
                        lambda self, temperature, dk_q: sp.csr_matrix((self.n_t, self.n_t)))
    system, state = _v2_state()
    worst = _jacobian_misfit(system, state)
    _m, result, _s = vcases.cavity(8, 1e4, 0.6)
    order = _order(result.newton_residuals)
    print(f"injection (e): V2a {worst:.1e}, V2b order {order:.2f}")
    assert worst > 1e-6 and order < 1.8


# ------------------------------------------------------------------------------------------------- V3 manufactured

def _v3(sizes, layer=None, stabilization="none"):
    errors = [vcases.mms(n, layer, stabilization)[0] for n in sizes]
    out = {key: cases.orders([e[key] for e in errors])[-1] for key in errors[0]}
    print(f"V3 {layer} {stabilization} {sizes}: " + ", ".join(f"{k} {e:.3e}/{out[k]:.2f}" for k, e in
                                                                   errors[-1].items()))
    return out


def _v3_default_met(orders):
    return orders["u_L2"] >= 2.6 and orders["T_L2"] >= 2.6 and orders["p_L2"] >= 1.6


def test_v3_the_manufactured_solution_on_the_pre_asymptotic_pair():
    assert _v3_default_met(_v3((8, 16)))


@pytest.mark.slow
@pytest.mark.parametrize("stabilization", ["none", "supg"])
@pytest.mark.parametrize("layer", [None, 0.25])
def test_v3_the_manufactured_solution_converges_at_the_element_orders(layer, stabilization):
    orders = _v3((8, 16, 32), layer, stabilization)
    for key, least in (("u_L2", 2.8), ("T_L2", 2.8), ("p_L2", 1.8), ("u_H1", 1.8), ("T_H1", 1.8)):
        assert orders[key] >= least, (key, orders)


def _sutherland_exponent_half(T, value, t0, s):
    return value * (T / t0) ** 0.5 * (t0 + s) / (T + s)


def _celsius_offset(T, value, t0, s):
    return value * (T / t0) ** 1.5 * (t0 + s - 273.15) / (T + s - 273.15)


def test_injection_a_the_exponent_one_half_is_caught_by_v1b_and_v3(monkeypatch):
    monkeypatch.setattr(laws, "_sutherland", _sutherland_exponent_half)
    monkeypatch.setattr(laws, "_sutherland_slope", lambda T, value, s: value * (0.5 / T - 1 / (T + s)))
    with pytest.raises(AssertionError):
        test_v1b_the_air_constants_against_the_c564_viscosity_table()
    assert not _v3_default_met(_v3((8, 16)))


def test_injection_b_s_in_celsius_is_caught_by_v1b_and_v11c(monkeypatch):
    monkeypatch.setattr(laws, "_sutherland", _celsius_offset)
    monkeypatch.setattr(laws, "_sutherland_slope", lambda T, value, s: value * (1.5 / T - 1 / (T + s - 273.15)))
    with pytest.raises(AssertionError):
        test_v1b_the_air_constants_against_the_c564_viscosity_table()
    misfit = _v11_misfit((1.0, 1.0, 2.0))
    print(f"injection (b): V11c misfit {misfit:.1e}")
    assert misfit > 1e-9


def test_injection_b_273_added_to_t_is_caught_by_v1b_and_v11c(monkeypatch):
    def shifted(T, value, t0, s):
        return value * ((T + 273.15) / t0) ** 1.5 * (t0 + s) / (T + 273.15 + s)
    monkeypatch.setattr(laws, "_sutherland", shifted)
    monkeypatch.setattr(laws, "_sutherland_slope",
                        lambda T, value, s: value * (1.5 / (T + 273.15) - 1 / (T + 273.15 + s)))
    with pytest.raises(AssertionError):
        test_v1b_the_air_constants_against_the_c564_viscosity_table()
    misfit = _v11_misfit((1.0, 1.0, 2.0))
    print(f"injection (b): V11c misfit {misfit:.1e}")
    assert misfit > 1e-9


def test_injection_c_k_held_at_k_of_t_ref_is_caught_by_v3(monkeypatch):
    original = bf._VariableCoupled._conductivity

    def at_reference(self, T_q):
        k, _dk = original(self, np.full(T_q.shape, self.t_ref))
        return k, np.zeros(T_q.shape)
    monkeypatch.setattr(bf._VariableCoupled, "_conductivity", at_reference)
    assert not _v3_default_met(_v3((8, 16)))


def test_injection_j_the_laplacian_form_is_caught_by_v3(monkeypatch):
    def laplacian_blocks(gradients, wmu):
        weighted = gradients * wmu[..., None, None]
        gg = sum(np.matmul(np.swapaxes(weighted[..., d], 1, 2), gradients[..., d]) for d in range(2))
        return {(c, d): (gg if c == d else np.zeros_like(gg)) for c in range(2) for d in range(2)}
    monkeypatch.setattr(bf, "_viscous_blocks", laplacian_blocks)
    monkeypatch.setattr(bf, "_viscous_flux", lambda grad_u: grad_u)
    assert not _v3_default_met(_v3((8, 16)))


def test_injection_k_properties_on_the_cell_mean_temperature_is_caught_by_v3(monkeypatch):
    mean = np.zeros(6)
    mean[:3] = 1 / 3
    monkeypatch.setattr(bf._VariableCoupled, "_at_points", lambda self, temperature: np.repeat(
        (temperature[self.cells] @ mean)[:, None], len(self.phi), axis=1))
    monkeypatch.setattr(bf._VariableCoupled, "_point_basis", lambda self: np.broadcast_to(mean, self.phi.shape))
    orders = _v3((8, 16))
    print(f"injection (k): orders {orders}")
    assert not _v3_default_met(orders)


# ------------------------------------------------------------------------------------------------- V4 regression

def _measures(result):
    return (np.abs(result.velocity).max(), np.ptp(result.pressure), np.linalg.norm(result.velocity),
            np.linalg.norm(result.temperature), np.abs(result.heat.heat_flux).max())


# Largest speed, pressure range, norms of velocity and temperature, largest heat flux of the base engine, before any change.
# On the machine that recorded them the arrays were equal bit for bit (the page names the hashes); another BLAS kernel
# changes the last bits, so the test compares these numbers (two kernels here: at most 1e-14 apart).
V4_CASES = {
    "cavity_1e4_none": (lambda: cases.cavity(16, 1e4), (19.597127214524694, 1268.076653406148, 364.3272754769655,
                                                        18.94045217787753, 3.5077145577326827)),
    "cavity_1e4_supg": (lambda: cases.cavity(16, 1e4, stabilization="supg"), (
        19.59732829046331, 1268.0604663442891, 364.331700981373, 18.940377165695473, 3.5075840356049355)),
    "layer_1e4_none": (lambda: cases.cavity(16, 1e4, layer=0.25, solid={"solid": 4.0, "fluid": 0.0}), (
        15.709372079068546, 1576.4475339836317, 268.9953452999924, 20.486829444336074, 5.703444014696305)),
    "cavity_1e6_32": (lambda: cases.cavity(32, 1e6), (218.2440224117523, 90880.62079920065, 4506.985179384895,
                                                      36.34686256908572, 16.58959914008274)),
}


@pytest.mark.parametrize("case", [c if c != "cavity_1e6_32" else pytest.param(c, marks=pytest.mark.slow)
                                  for c in V4_CASES])
def test_v4_scalar_inputs_give_the_result_of_the_base_engine(case):
    run, expected = V4_CASES[case]
    _mesh, result = run()
    found = _measures(result)
    print(f"V4 {case}: largest difference {max(abs(f / e - 1) for f, e in zip(found, expected)):.1e}")
    assert found == pytest.approx(expected, rel=1e-11, abs=0)
    assert result.dynamic_viscosity == {"fluid": (cases.PR, cases.PR)}


SHIFTED = dict(prescribed_temperature={"left": 2.0, "right": 1.0}, reference_temperature=1.5)


@pytest.mark.parametrize("case", ["none", "supg", "layer"])
def test_v4_constant_laws_equal_the_scalar_run(case):
    extra = dict(stabilization="supg") if case == "supg" else {}
    layer = dict(layer=0.25, solid={"solid": 4.0, "fluid": 0.0}) if case == "layer" else {}
    _m, scalar = cases.cavity(16, 1e4, **SHIFTED, **extra, **layer)
    mu = vcases.constant_law(cases.PR, (0.5, 3.0))
    k = vcases.constant_law(1.0, (0.5, 3.0)) if case != "layer" else \
        {"solid": vcases.constant_law(5.0, (0.5, 3.0)), "fluid": vcases.constant_law(1.0, (0.5, 3.0))}
    _m, law = cases.cavity(16, 1e4, **SHIFTED, **extra, **layer, dynamic_viscosity=mu, thermal_conductivity=k)
    worst = {name: _spread(getattr(scalar, name), getattr(law, name)) for name in ("velocity", "pressure",
                                                                                  "temperature")}
    hot = abs(cases.nusselt(law)[0] / cases.nusselt(scalar)[0] - 1)
    print(f"V4 constant laws {case}: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()) + f", Q_hot {hot:.1e}")
    assert max(worst.values()) <= 1e-12 and hot <= 1e-12


# ------------------------------------------------------------------------------------------------- V4b the table law

@pytest.mark.slow
def test_v4b_the_physmat_table_law_converges_as_the_sutherland_law():
    air = vcases.benchmark_law(vcases.AIR)
    table = TemperatureLaw.from_table(_air_viscosity_table())
    runs = {}
    for name, law in (("sutherland", air), ("table", table)):
        _m, result, scales = vcases.cavity(32, 1e5, 0.2, t0=300.0, viscosity=law, length_law=air)
        runs[name] = (result, vcases.mean_nusselt(result, scales))
        print(f"V4b {name}: Nu {runs[name][1][0]:.8f} (cold {runs[name][1][1]:.8f}); continuation "
              f"{[(f, i, f'{r:.1e}') for f, i, r, _ok in result.continuation]}; last residuals "
              f"{[f'{x:.1e}' for x in result.newton_residuals[-3:]]}")
    (sutherland, nu_s), (table_run, nu_t) = runs["sutherland"], runs["table"]
    assert all(i <= 30 for _f, i, _r, _ok in table_run.continuation)
    assert table_run.continuation[-1][2] <= bf.TOLERANCE and table_run.continuation[-1][3]
    assert len(table_run.continuation) <= len(sutherland.continuation)
    print(f"V4b: mean Nu table / Sutherland - 1 = {nu_t[0] / nu_s[0] - 1:.2e}")
    assert abs(nu_t[0] / nu_s[0] - 1) <= 2e-3


@pytest.mark.slow
def test_v4b_reported_the_table_law_with_no_wall_on_a_table_point():
    table = TemperatureLaw.from_table(_air_viscosity_table())
    _m, result, scales = vcases.cavity(32, 1e5, 0.2, t0=300.0, viscosity=table,
                                       length_law=vcases.benchmark_law(vcases.AIR),
                                       prescribed_temperature={"left": 359.5, "right": 240.5})
    print(f"V4b, walls at 359.5 and 240.5 K (reported): continuation {result.continuation}; residuals "
          f"{[f'{x:.1e}' for x in result.newton_residuals]}")


# ------------------------------------------------------------------------------------------------- V10 energy

def _identities(result):
    heat = result.heat
    gen, reaction = np.sum(heat.generated_heat_rate_per_depth), np.sum(heat.reaction_heat_rate_per_depth)
    advective = np.sum(heat.advective_heat_rate_per_depth)
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else np.sum(
        heat.outward_prescribed_heat_rate_per_depth)
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else np.sum(
        heat.outward_convective_heat_rate_per_depth)
    first = abs(gen + reaction - flux - conv - advective) / (
        np.sum(np.abs(heat.generated_heat_rate_per_depth)) + np.sum(np.abs(heat.reaction_heat_rate_per_depth))
        + np.sum(np.abs(heat.advective_heat_rate_per_depth)))
    parts = (heat.exterior_enthalpy_outflow_per_depth, heat.velocity_divergence_heat_rate_per_depth,
             heat.interior_jump_heat_rate_per_depth)
    second = abs(advective - sum(parts)) / (np.sum(np.abs(heat.advective_heat_rate_per_depth))
                                            + sum(abs(x) for x in parts))
    return float(first), float(second)


@pytest.mark.parametrize("case", ["cavity", "cavity supg", "manufactured layer"])
def test_v10_heat_rate_identities_and_the_two_walls(case):
    if case.startswith("cavity"):
        _m, result, _s = vcases.cavity(16, 1e4, 0.6, stabilization="supg" if "supg" in case else "none")
    else:
        _e, result = vcases.mms(8, 0.25)
    first, second = _identities(result)
    print(f"V10 {case}: identities {first:.1e}, {second:.1e}; balance {result.relative_energy_balance:.2e}; "
          f"temperature agreement {result.temperature_agreement:.1e}")
    assert first <= 1e-10 and second <= 1e-10
    if case.startswith("cavity"):
        hot, cold = cases.nusselt(result)
        print(f"V10 {case}: |hot - cold| / hot {abs(hot - cold) / hot:.2e}")
        assert abs(hot - cold) / max(hot, cold) <= result.relative_energy_balance * (1 + 1e-9) + 1e-15


# ------------------------------------------------------------------------------------------------- V11 invariance

_V11_BASE = {}                 # the unscaled run, per Sutherland formula (an injection gets its own)


def _v11_run(scale):
    _m, result, scales = vcases.cavity(16, 1e4, 0.6, scale=scale)
    u, T = vcases.nondimensional_fields(result, scales)
    return vcases.mean_nusselt(result, scales)[0], u, T


def _v11_misfit(scale):
    """The largest of |Nu / Nu_base - 1| and the nondimensional fields' max |difference| / range against the
    unscaled case."""
    key = (laws._sutherland, laws._sutherland_slope)
    if key not in _V11_BASE:
        _V11_BASE[key] = _v11_run((1.0, 1.0, 1.0))
    base = _V11_BASE[key]
    nu, u, T = _v11_run(scale)
    nu0, u0, T0 = base
    assert np.array_equal(u[:, :2], u0[:, :2]) and np.array_equal(T[:, :2], T0[:, :2])
    return max(abs(nu / nu0 - 1), _spread(u0[:, 2:], u[:, 2:]), _spread(T0[:, 2:], T[:, 2:]))


@pytest.mark.parametrize("scale", [(1e-1, 1.0, 1.0), (1e1, 1.0, 1.0), (1.0, 1e-1, 1.0), (1.0, 1e1, 1.0),
                                   (1.0, 1.0, 2.0), (1.0, 1.0, 0.5)],
                         ids=["a mu x 0.1", "a mu x 10", "b P x 0.1", "b P x 10", "c T x 2", "c T x 0.5"])
def test_v11_invariance(scale):
    misfit = _v11_misfit(scale)
    print(f"V11 {scale}: {misfit:.1e}")
    assert misfit <= 1e-9


# ------------------------------------------------------------------------------------------------- V13 refusals

def test_v13_a_prescribed_temperature_outside_a_law_s_range_is_refused_before_the_solve():
    narrow = vcases.benchmark_law(temperature_range=(250.0, 1000.0))
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6, viscosity=narrow)
    with pytest.raises(ValueError, match=r"'right'.*240.*dynamic_viscosity law of fluid region 'fluid'"):
        solve_buoyant_flow(mesh, **data)
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6, conductivity=narrow)
    with pytest.raises(ValueError, match=r"'right'.*thermal_conductivity law of region 'fluid'"):
        solve_buoyant_flow(mesh, **data)
    law = SutherlandLaw(**vcases.MMS_MU, temperature_range=(0.0, 3.0))
    with pytest.raises(ValueError, match="at or below 0 K"):
        cases.cavity(8, 1e4, dynamic_viscosity=law)                   # the cold wall at 0 K


def test_v13_prandtl_number_refusals():
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6)
    for bad in (0.0, -0.7, np.inf):
        with pytest.raises(ValueError, match="prandtl_number"):
            solve_buoyant_flow(mesh, **{**data, "prandtl_number": bad})
    for k in (0.03, {"fluid": 0.03}):
        with pytest.raises(ValueError, match="prandtl_number"):
            solve_buoyant_flow(mesh, **{**data, "thermal_conductivity": k})
    with pytest.raises(TypeError):
        solve_buoyant_flow(mesh, **{**data, "prandtl_number": "0.71"})
    with pytest.raises(ValueError, match="thermal_conductivity is required"):
        solve_buoyant_flow(mesh, **{k: v for k, v in data.items() if k != "prandtl_number"})
    layered = cases.square(8, 0.25)
    with pytest.raises(ValueError, match=r"solid regions \['solid'\]"):
        solve_buoyant_flow(layered, **{**data, "prescribed_velocity": {t: (0.0, 0.0) for t in ("left", "right", "top")}})


def test_v13_a_law_that_refuses_an_iterate_raises_the_convergence_error_with_its_cause():
    def nan_above(T):
        return np.where(T > 900.0, np.nan, 1.68e-5 * (T / 273.0) ** 0.7)
    for law in (TemperatureLaw(nan_above, (200.0, 1000.0)),
                TemperatureLaw(lambda T: 1e-5 + 0 * T, (200.0, 1000.0), lambda T: np.zeros(len(T) + 1))):
        mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6, viscosity=law, length_law=vcases.benchmark_law())
        with pytest.raises(BuoyantFlowConvergenceError, match="dynamic_viscosity law") as error:
            solve_buoyant_flow(mesh, **data)
        assert isinstance(error.value.__cause__, ValueError)
        print(f"V13: {error.value}")


def test_v13_a_step_outside_a_law_s_range_after_the_halvings_raises_the_convergence_error(monkeypatch):
    calls = []
    original = bf._VariableCoupled.outside

    def outside_after_the_start(self, temperature):           # the first call checks the start
        calls.append(1)
        if len(calls) == 1:
            return original(self, temperature)
        return ("the dynamic_viscosity law of fluid region 'fluid'", self.mu_groups[0][2], 1234.5)
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6)
    monkeypatch.setattr(bf._VariableCoupled, "outside", outside_after_the_start)
    with pytest.raises(BuoyantFlowConvergenceError, match=r"after 30 halvings.*1234.5 K") as error:
        solve_buoyant_flow(mesh, **data)
    assert len(calls) == 1 + 31                                # the full step and 30 halvings
    print(f"V13: {error.value}")


def test_v13_reported_a_law_range_ending_at_the_wall_temperatures(monkeypatch):
    # the walls at the ends of the viscosity law's range: a step that overshoots them at a point is halved
    found = []
    original = bf._VariableCoupled.outside

    def record(self, temperature):
        found.append(original(self, temperature))
        return found[-1]
    monkeypatch.setattr(bf._VariableCoupled, "outside", record)
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6, viscosity=vcases.benchmark_law(temperature_range=(240.0, 960.0)),
                                        length_law=vcases.benchmark_law())
    try:
        result = solve_buoyant_flow(mesh, **data)
        outcome = f"converged, continuation {[(f, i) for f, i, _r, _ok in result.continuation]}"
    except BuoyantFlowConvergenceError as error:
        outcome = f"raised: {error}"
    halved = sum(1 for x in found if x is not None)
    print(f"V13 (reported): range 240-960 K: {outcome}; {halved} of {len(found)} trial steps halved")


def test_a_temperature_outside_its_data_is_said_with_laws_as_with_constants(monkeypatch):
    # the coupled solution's heat with one node a tenth of the range below the cold wall; and the solution itself
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6)
    assert not any("outside its data" in w for w in solve_buoyant_flow(mesh, **data).warnings)
    original = bf._VariableCoupled.law_heat

    def low(self, u, temperature):
        heat = original(self, u, temperature)
        changed = np.array(heat.temperature)
        changed[self.free_t[0]] = changed.min() - 0.1 * np.ptp(changed)
        return replace(heat, temperature=changed)
    monkeypatch.setattr(bf._VariableCoupled, "law_heat", low)
    said = [w for w in solve_buoyant_flow(mesh, **data).warnings if w.startswith("temperature outside its data: ")]
    assert len(said) == 1 and "below the lowest prescribed or ambient temperature" in said[0]


def test_v13_the_rayleigh_estimate_takes_the_laws_at_the_region_s_mean_temperature():
    _m, result, scales = vcases.cavity(8, 1e4, 0.6)
    mesh = result.mesh
    import galerkin._electrostatics_p2 as p2
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    space = p2.space(mesh)
    T_q = np.einsum("qi,ti->tq", p2.basis(bary), np.asarray(result.temperature)[space.cells])
    w = area[:, None] * weights[None, :]
    mean = float(np.sum(w * T_q) / np.sum(w))
    mu = float(vcases.benchmark_law().values(temperature=np.array([mean]))[0])
    k = mu * vcases.CP / vcases.PR
    rho = scales["rho0"]
    ra = vcases.G_ABS / scales["t0"] * np.ptp(result.temperature) * scales["length"] ** 3 / ((mu / rho) *
                                                                                            (k / (rho * vcases.CP)))
    assert abs(result.rayleigh_number["fluid"] / ra - 1) <= 1e-6
    assert result.dynamic_viscosity["fluid"][0] < mu < result.dynamic_viscosity["fluid"][1]
    assert any("non-Boussinesq" in w for w in result.warnings)


def test_v13_the_non_boussinesq_warning_says_the_density_stays_constant_with_laws():
    # with a law for mu or k the warning adds that the density is still constant (Boussinesq); with constants it is
    # unchanged. A new sentence: on the base the law path does not exist.
    _m, result, scales = vcases.cavity(8, 1e4, 0.6)
    warned = [w for w in result.warnings if w.startswith("non-Boussinesq")]
    assert len(warned) == 1 and "the density is still constant (Boussinesq)" in warned[0] \
        and "density effect is not modelled" in warned[0]
    mu0 = float(vcases.benchmark_law().values(temperature=np.array([vcases.T0]))[0])
    _m, constant, _s = vcases.cavity(8, 1e4, 0.6, viscosity=mu0, conductivity=mu0 * vcases.CP / vcases.PR,
                                     length_law=vcases.benchmark_law())
    plain = [w for w in constant.warnings if w.startswith("non-Boussinesq")]
    assert len(plain) == 1 and "still constant" not in plain[0]
    assert plain[0].endswith("models the variable density (an ideal gas in enclosed fluid parts, steady)")


# ------------------------------------------------------------------------------------------------- V14 reported

@pytest.mark.slow
@pytest.mark.parametrize("ra", [1e5, 1e6])
def test_v14_reported_the_cavity_against_the_constant_property_engine(ra):
    rows = []
    law = vcases.benchmark_law()
    mu0 = float(law.values(temperature=np.array([vcases.T0]))[0])
    for eps in (0.083, 0.2, 0.33, 0.6):
        for model in ("constant", "sutherland"):
            constant = model == "constant"
            # reported on 32 cells on the page; a test that asserts nothing but that every run converges takes 16
            _m, result, scales = vcases.cavity(16, ra, eps, viscosity=mu0 if constant else law, length_law=law,
                                               conductivity=mu0 * vcases.CP / vcases.PR if constant else "prandtl")
            nu = vcases.mean_nusselt(result, scales)
            velocity = np.asarray(result.velocity) / (scales["alpha0"] / scales["length"])
            points = cases.velocity_points(result) / scales["length"]
            iu, iv = np.argmax(np.abs(velocity[:, 0])), np.argmax(np.abs(velocity[:, 1]))
            rows.append(f"| {ra:g} | {eps:g} | {model} | {nu[0]:.5f} | {nu[1]:.5f} | {velocity[iu, 0]:.3f} at "
                        f"({points[iu, 0]:.3f}, {points[iu, 1]:.3f}) | {velocity[iv, 1]:.3f} at ({points[iv, 0]:.3f}, "
                        f"{points[iv, 1]:.3f}) | {_largest_local_nusselt(result, scales, not constant):.3f} |")
    print("\n".join(["V14:"] + rows))


def _largest_local_nusselt(result, scales, variable):
    """The largest local Nu = L / (k_0 dT) k dT/dx on the hot wall (x = 0), at the wall edges' Gauss points."""
    import galerkin._electrostatics_p2 as p2
    mesh = result.mesh
    space = p2.space(mesh)
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    law = vcases.benchmark_law()
    best = 0.0
    tri = mesh.triangles
    on = np.isclose(mesh.nodes[tri][:, :, 0], 0.0)
    for t in np.flatnonzero(on.sum(axis=1) == 2):
        a, b = [i for i in range(3) if on[t, i]]
        for s in np.polynomial.legendre.leggauss(5)[0]:
            lam = np.zeros((1, 3))
            lam[0, a], lam[0, b] = (1 - s) / 2, (1 + s) / 2
            dphi = p2.basis_gradients(grad[t:t + 1], lam)[0, 0]
            values = np.asarray(result.temperature)[space.cells[t]]
            T = float(p2.basis(lam)[0] @ values)
            k = float(law.values(temperature=np.array([T]))[0]) * vcases.CP / vcases.PR if variable else scales["k0"]
            best = max(best, -k * float(dphi[:, 0] @ values) * scales["length"] / (scales["k0"] * (scales["t_h"]
                                                                                                    - scales["t_c"])))
    return best


# ------------------------------------------------------------------------------------------------- review follow-ups

def _physmat_table(material, key):
    import physmat
    return physmat.material(material).properties[key].value


def test_a_table_law_keeps_its_unit_and_key_and_a_plain_law_has_none():
    law = TemperatureLaw.from_table(_air_viscosity_table())
    assert (law.unit, law.property_key) == ("Pa s", "dynamic_viscosity")
    assert TemperatureLaw(lambda T: 1.0 + 0 * T, (1.0, 2.0)).unit is None


@pytest.mark.parametrize("slot, material, key, units", [
    ("viscosity", "liquid_water_vs_temperature", "density", ("kg/m^3", "Pa s")),
    ("viscosity", "copper_vs_temperature", "thermal_conductivity", ("W/(m K)", "Pa s")),
    ("conductivity", "dry_air_vs_temperature", "dynamic_viscosity", ("Pa s", "W/(m K)"))])
def test_a_table_in_another_unit_is_refused_naming_both_units(slot, material, key, units):
    law = TemperatureLaw.from_table(_physmat_table(material, key))
    extra = dict(viscosity=law) if slot == "viscosity" else dict(conductivity=law)
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.2, t0=300.0, length_law=vcases.benchmark_law(vcases.AIR), **extra)
    if slot == "viscosity":
        data["dynamic_viscosity"] = {"fluid": law}
    with pytest.raises(ValueError) as error:
        solve_buoyant_flow(mesh, **data)
    assert all(repr(u) in str(error.value) for u in units), str(error.value)


def test_a_table_of_another_property_is_refused_even_in_the_right_unit():
    from types import SimpleNamespace
    raw = _air_viscosity_table()
    table = SimpleNamespace(temperature=raw.temperature, values=raw.values, range_k=raw.range_k,
                            interpolation="linear", unit="Pa s", key="bulk_viscosity")
    law = TemperatureLaw.from_table(table)
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.2, t0=300.0, viscosity=law,
                                        length_law=vcases.benchmark_law(vcases.AIR))
    with pytest.raises(ValueError, match="'bulk_viscosity', not 'dynamic_viscosity'"):
        solve_buoyant_flow(mesh, **data)


@pytest.mark.parametrize("law_range, boundary", [
    ((250.0, 320.0), dict(convection={"right": (10.0, 400.0)})),
    ((250.0, 305.0), dict(inward_heat_flux={"right": 40.0}))], ids=["convection to 400 K", "flux 40 W/m^2"])
def test_a_stall_after_halvings_names_the_law_and_the_temperature(law_range, boundary):
    # the stall rule ends the attempt before 30 halvings; the error still names the law whose range a step left
    mesh, data, _s = vcases.cavity_data(8, 1e4, 0.05, t0=300.0,
                                        viscosity=vcases.benchmark_law(vcases.AIR, temperature_range=law_range),
                                        length_law=vcases.benchmark_law(vcases.AIR),
                                        prescribed_temperature={"left": 300.0}, **boundary)
    with pytest.raises(BuoyantFlowConvergenceError) as error:
        solve_buoyant_flow(mesh, **data)
    text = str(error.value)
    print(f"stalled with halvings: {text}")
    assert "the dynamic_viscosity law of fluid region 'fluid'" in text
    assert f"[{law_range[0]!r}, {law_range[1]!r}] K" in text and "trial temperature" in text


def test_the_result_says_what_temperature_agreement_is_with_a_law():
    # the heat result is a re-solve with k frozen: its agreement is the Newton tolerance's effect, not 0
    _m, result, _s = vcases.cavity(8, 1e4, 0.6)
    print(f"temperature_agreement with laws: {result.temperature_agreement:.1e}")
    assert 0 < result.temperature_agreement <= 1e-9
    doc = " ".join(bf.BuoyantFlowResult.__doc__.split())
    assert "temperature_agreement is 0" not in doc and "temperature_agreement is, as with constants" in doc


def _transient_data(data, scales, **extra):
    out = {k: v for k, v in data.items() if k not in ("prandtl_number", "dynamic_viscosity", "thermal_conductivity")}
    out.update(dynamic_viscosity=scales["mu0"], thermal_conductivity=scales["k0"], time=np.array([0.0, 0.01]), **extra)
    return out


def test_the_transient_engine_refuses_a_law_as_steady_only():
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    mesh, data, scales = vcases.cavity_data(8, 1e4, 0.05, t0=300.0, length_law=vcases.benchmark_law(vcases.AIR))
    law = vcases.benchmark_law(vcases.AIR)
    for name, value in (("dynamic_viscosity", law), ("thermal_conductivity", {"fluid": law})):
        with pytest.raises(ValueError, match=f"{name}: temperature laws are for the steady engine only"):
            solve_transient_buoyant_flow(mesh, **{**_transient_data(data, scales, initial_temperature=300.0),
                                                  name: value})


def test_the_transient_engine_warns_when_it_continues_a_steady_result_of_laws():
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    mesh, data, scales = vcases.cavity_data(8, 1e4, 0.05, t0=300.0, viscosity=vcases.benchmark_law(vcases.AIR),
                                            length_law=vcases.benchmark_law(vcases.AIR))
    steady = solve_buoyant_flow(mesh, **data)
    run = solve_transient_buoyant_flow(mesh, **_transient_data(data, scales, initial=steady))
    noted = [w for w in run.warnings if w.startswith("initial: the steady result was computed with other properties")]
    print(f"continued from laws: {noted}")
    assert len(noted) == 1 and "dynamic_viscosity of region 'fluid'" in noted[0] and "steady engine only" in noted[0]
    mesh, data, scales = vcases.cavity_data(8, 1e4, 0.05, t0=300.0, viscosity=1.85e-5,
                                            conductivity=1.85e-5 * vcases.CP / vcases.PR,
                                            length_law=vcases.benchmark_law(vcases.AIR))
    steady = solve_buoyant_flow(mesh, **data)
    scales.update(mu0=1.85e-5, k0=1.85e-5 * vcases.CP / vcases.PR)
    run = solve_transient_buoyant_flow(mesh, **_transient_data(data, scales, initial=steady))
    assert not any(w.startswith("initial:") for w in run.warnings)


def test_the_rayleigh_estimate_with_a_strong_viscosity_law_is_far_below_the_hot_wall_s_and_the_page_says_so():
    # the estimate takes mu at the region's mean temperature; with mu falling by 3.0e3 across the cavity the hot wall's
    # own Rayleigh number is about sqrt(3.0e3) = 55 times larger (unit square, k = rho = rho_c = 1)
    from pathlib import Path
    tc, th = 300.0, 360.0
    a = np.log(3.0e3) / (th - tc)
    law = TemperatureLaw(lambda T: np.exp(-a * (T - tc)), (250.0, 400.0), lambda T: -a * np.exp(-a * (T - tc)))
    _m, result = cases.cavity(8, 1e4, prescribed_temperature={"left": th, "right": tc}, reference_temperature=330.0,
                              dynamic_viscosity=law, isobaric_expansion_coefficient=1e-3,
                              gravitational_acceleration=(0.0, -1.0))
    hot = 1.0 * 1e-3 * (th - tc) / np.exp(-a * (th - tc))
    ratio = hot / result.rayleigh_number["fluid"]
    print(f"hot wall Rayleigh / estimate: {ratio:.1f}")
    assert 50 <= ratio <= 60
    root = Path(__file__).resolve().parents[2] / "docs"
    assert "the hot wall's Rayleigh number is 55 times the estimate (54.8 measured" in " ".join(
        (root / "packages/galerkin/buoyant_flow.md").read_text(encoding="utf-8").split())
    assert "뜨거운 벽의 Rayleigh 수는 추정의 55배입니다(측정 54.8" in " ".join(
        (root / "locales/ko/pages/packages/galerkin/buoyant_flow.md").read_text(encoding="utf-8").split())


@pytest.mark.parametrize("laws", [False, True], ids=["constant", "Sutherland"])
def test_without_gravity_the_conduction_state_is_returned_converged(laws):
    # g = 0 with the walls at different temperatures: u = 0, p = 0 is the exact flow. Before the fix (in the shared
    # Newton loop) the velocity stayed at round-off, judged against a scale of the same round-off, and the solve
    # raised "the largest fraction of g reached is 0", with constant properties and with laws.
    if laws:
        mesh, data, _s = vcases.cavity_data(8, 1e4, 0.6)
    else:
        mesh = cases.square(8)
        data = dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=cases.PR, thermal_conductivity=1.0,
                    volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=cases.BETA,
                    reference_temperature=0.5, prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                    prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization="none")
    result = solve_buoyant_flow(mesh, **dict(data, gravitational_acceleration=(0.0, 0.0)))
    hot, cold = cases.nusselt(result)
    print(f"g = 0, laws {laws}: {result.continuation}; hot {hot:.15g}, cold {cold:.15g}")
    assert result.continuation[-1][3] and len(result.continuation) == 1
    assert np.max(np.abs(result.velocity)) == 0.0 and abs(hot / cold - 1) <= 1e-12
    # the converged-velocity stop (galerkin._buoyant_flow_stop) does not wait on a velocity that is exactly zero: the
    # iterations are those before it (1 and 5)
    assert result.continuation[-1][1] == (5 if laws else 1)
    if not laws:
        assert abs(hot - 1) <= 1e-12                  # k = 1, dT = 1, a unit square: the linear profile


def test_without_buoyancy_and_with_a_driven_flow_the_iterations_stay_as_before():
    # beta = 0 with gravity: nothing drives the flow either (u stays exactly 0), 1 iteration; and the side-heated
    # cavity at Ra 1e4 (16 x 16, constant and Sutherland), 6 iterations, as before the converged-velocity stop and
    # the g = 0 hold met
    mesh = cases.square(8)
    still = solve_buoyant_flow(mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=cases.PR,
                               thermal_conductivity=1.0, volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=0.0,
                               reference_temperature=0.5, gravitational_acceleration=(0.0, -1e4),
                               prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                               prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization="none")
    _m, driven = cases.cavity(16, 1e4)
    _m, law, _s = vcases.cavity(16, 1e4, 0.6)
    print(f"beta 0: {still.continuation}; driven: {driven.continuation}; Sutherland: {law.continuation}")
    assert [c[1] for c in still.continuation] == [1] and np.max(np.abs(still.velocity)) == 0.0
    assert [c[1] for c in driven.continuation] == [6] and [c[1] for c in law.continuation] == [6]
