# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.buoyant2d: the registered checks S1-S8 (registration of 2026-12-23 and its amendments), through
documents.

Thresholds, registered before the code: S1 bit for bit; S2 1e-9 of the range (u, T and the pressure itself);
S3 1e-15 relative; S6 zero mean per part 1e-12 of its range. Anything chosen after a result is labelled post hoc.
"""

import copy

import numpy as np
import pytest

import physmat
import simcase
from simcase import Document, examples
from simcase import buoyant2d as kind
from simcase.diagnostics import DocumentError

CAVITY = examples.EXAMPLES["buoyant_cavity"]
GLAZING = examples.EXAMPLES["buoyant_double_glazing"]
BETA = kind.BETA_KEY
T_REF, T_HOT, T_COLD, WIDTH = 293.15, 298.15, 288.15, 0.05


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def same_bits(a, b):
    """Bit for bit: equal values (NaN where the other is NaN), compared as numbers, not as hashes."""
    return np.array_equal(np.asarray(a, dtype=float), np.asarray(b, dtype=float), equal_nan=True)


def refusal(tree):
    with pytest.raises(DocumentError) as error:
        run(tree)
    return error.value


def codes_of(error):
    return [(d.code, d.path) for d in getattr(error, "diagnostics", ())] or [(error.code, error.path)]


def with_(tree, path, value):
    """A copy of ``tree`` with the dotted ``path`` set to ``value`` (None deletes it)."""
    out = copy.deepcopy(tree)
    keys = path.split(".")
    node = out
    for k in keys[:-1]:
        node = node[k]
    if value is None:
        node.pop(keys[-1], None)
    else:
        node[keys[-1]] = value
    return out


def air(t=T_REF):
    """Dry air at t from physmat's own tables: rho, mu, c_p."""
    m = physmat.material("dry_air_vs_temperature").properties
    return tuple(float(m[k].value(t)) for k in ("density", "dynamic_viscosity", "specific_heat"))


@pytest.fixture(scope="module")
def cavity():
    return run(CAVITY)


# ---------------------------------------------------------------------------------------------- S1 run = engine

def _engine_call(result, stabilization="supg"):
    from galerkin.buoyant_flow import solve_buoyant_flow
    rho, mu, cp = air()
    walls = {t: (0.0, 0.0) for t in ("left", "right", "bottom", "top")}
    return solve_buoyant_flow(
        result.mesh, fluid_regions=("background",), mass_density={"background": rho},
        dynamic_viscosity={"background": mu}, **{BETA: {"background": 0.003411}},
        thermal_conductivity={"background": 0.0257}, volumetric_heat_capacity={"background": rho * cp},
        reference_temperature=T_REF, gravitational_acceleration=(0.0, -9.80665), prescribed_velocity=walls,
        traction=None, prescribed_temperature={"left": T_HOT, "right": T_COLD}, heat_source_density=None,
        inward_heat_flux=None, convection=None, body_force_density=None, stabilization=stabilization)


def test_s1_the_cavity_run_equals_the_direct_engine_call_bit_for_bit(cavity):
    direct = _engine_call(cavity)                     # the run's (split) mesh; the inputs are the test's own
    for name in ("velocity", "pressure", "temperature"):
        assert same_bits(getattr(cavity.engine, name), getattr(direct, name)), name
    assert cavity.engine.continuation == direct.continuation


@pytest.mark.slow
def test_s1_without_stabilization():
    result = run(with_(CAVITY, "physics.convection.stabilization", "none"))
    direct = _engine_call(result, "none")
    for name in ("velocity", "pressure", "temperature"):
        assert same_bits(getattr(result.engine, name), getattr(direct, name)), name


# ---------------------------------------------------------------------------------------------- S2 similarity

def _nondimensional(result):
    """The engine's nondimensional cavity on the run's mesh scaled by 1/L, at the run's Ra and Pr: (result, Ra, Pr,
    alpha)."""
    from galerkin.buoyant_flow import solve_buoyant_flow
    from galerkin.mesh import Mesh
    rho, mu, cp = air()
    k = 0.0257
    alpha, nu = k / (rho * cp), mu / rho
    pr = nu / alpha
    ra = 9.80665 * 0.003411 * (T_HOT - T_COLD) * WIDTH ** 3 / (nu * alpha)
    m = result.mesh
    mesh = Mesh(np.asarray(m.nodes) / WIDTH, m.triangles, m.boundary, m.boundary_edges, m.regions, m.region_names)
    beta = 1e-3
    walls = {t: (0.0, 0.0) for t in ("left", "right", "bottom", "top")}
    out = solve_buoyant_flow(
        mesh, fluid_regions="background", mass_density=1.0, dynamic_viscosity=pr, **{BETA: beta},
        thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
        reference_temperature=(T_REF - T_COLD) / (T_HOT - T_COLD), gravitational_acceleration=(0.0, -ra * pr / beta),
        prescribed_velocity=walls, prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization="supg")
    return out, ra, pr, alpha


def _similarity(result, nondim):
    out, _ra, _pr, alpha = nondim
    rho = air()[0]
    u_scale, p_scale = alpha / WIDTH, rho * (alpha / WIDTH) ** 2
    e = result.engine
    worst = {}
    for name, mine, theirs in (("velocity", np.asarray(e.velocity) / u_scale, out.velocity),
                               ("pressure", np.asarray(e.pressure) / p_scale, out.pressure),
                               ("temperature", (np.asarray(e.temperature) - T_COLD) / (T_HOT - T_COLD),
                                out.temperature)):
        theirs = np.asarray(theirs)
        worst[name] = float(np.max(np.abs(mine - theirs))) / float(np.ptp(theirs))
    return worst


def test_s2_the_si_document_equals_the_nondimensional_engine_case(cavity):
    nondim = _nondimensional(cavity)
    worst = _similarity(cavity, nondim)
    print(f"S2: Ra {nondim[1]:.6g}, Pr {nondim[2]:.6g}: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-9, worst


# ---------------------------------------------------------------------------------------------- S3 physmat values

def test_s3_table_properties_are_physmat_s_at_the_reference_temperature(cavity):
    rho, mu, cp = air()
    values = cavity.prepared.material_values["air"]
    for key, expected in (("mass_density", rho), ("dynamic_viscosity", mu), ("specific_heat_capacity", cp)):
        assert abs(values[key]["value"] - expected) <= 1e-15 * expected, key
        assert values[key]["temperature"] == T_REF
    assert abs(values["volumetric_heat_capacity"]["value"] - rho * cp) <= 1e-15 * rho * cp


def test_s3_a_reference_temperature_outside_the_table_is_refused():
    error = refusal(with_(CAVITY, "physics.convection.reference_temperature", "150 K"))
    assert ("E-OUTSIDE-VALID", "materials.air.mass_density") in codes_of(error), codes_of(error)
    assert "200 K to 1000 K" in str(error)


def test_s3_a_constant_library_value_is_physmat_s_own(cavity):
    result = run(GLAZING)
    pane = result.prepared.material_values["physmat:fused_silica"]["thermal_conductivity"]
    prop = physmat.material("fused_silica").properties["thermal_conductivity"]
    assert pane["value"] == float(prop.value) and pane["temperature"] == float(prop.reference_temperature)
    assert "I-LIBRARY-TEMPERATURE" in [d.code for d in result.warnings]
    _s6(result)


def test_s3_other_kinds_still_refuse_a_table_of_these_properties():
    chip = examples.EXAMPLES["conjugate_chip_channel"]
    for key in ("mass_density", "dynamic_viscosity"):
        tree = with_(chip, f"materials.water.{key}", "physmat:liquid_water_vs_temperature")
        error = refusal(tree)
        assert any(code == "E-CONTRACT" and key in path for code, path in codes_of(error)), codes_of(error)


# ---------------------------------------------------------------------------------------------- S4 refusals

@pytest.mark.parametrize("path, value, code, where, text", [
    ("physics.convection.reference_temperature", None, "E-KEY-MISSING", "physics.convection.reference_temperature",
     "reference_temperature"),
    ("physics.convection.gravitational_acceleration", None, "E-KEY-MISSING",
     "physics.convection.gravitational_acceleration", "gravitational_acceleration"),
    (f"materials.air.{BETA}", None, "E-PROPERTY-MISSING", f"materials.air.{BETA}", "write 0.00341122 1/K"),
    (f"materials.air.{BETA}", "physmat:dry_air_vs_temperature", "E-CONTRACT", f"materials.air.{BETA}", ""),
    ("materials.air.linear_expansion_coefficient", "3e-3 1/K", "E-CONTRACT",
     "materials.air.linear_expansion_coefficient", BETA),
    ("materials.air.volumetric_expansion_coefficient", "3e-3 1/K", "E-CONTRACT",
     "materials.air.volumetric_expansion_coefficient", BETA),
    ("physics.convection.element_order", 2, "E-CONTRACT", "physics.convection.element_order", "P2"),
    ("physics.convection.flow.model", "flow.stokes2d", "E-CONTRACT", "physics.convection.flow.model", "Boussinesq"),
    ("physics.convection.radiation", {}, "E-CONTRACT", "physics.convection.radiation", "radiation"),
    ("physics.convection.turbulence", {}, "E-CONTRACT", "physics.convection.turbulence", "laminar"),
    ("physics.convection.load_step_count", 0, "E-DOMAIN", "physics.convection.load_step_count", ">= 1"),
])
def test_s4_refusals_by_name(path, value, code, where, text):
    error = refusal(with_(CAVITY, path, value))
    found = codes_of(error)
    assert any(c == code and p == where for c, p in found), (found, str(error))
    assert text in str(error) or text in " ".join(getattr(d, "message", "") for d in getattr(error, "diagnostics", ()))


def test_s4_fluid_parts_touching_at_one_point_are_refused_naming_it():
    tree = copy.deepcopy(CAVITY)
    comp = tree["geometry"]["components"]["cavity"]
    comp["background"] = {"material": "wall"}
    comp["features"] = [{"name": "low", "type": "rect", "x": 0, "y": 0, "w": 25, "h": 25, "material": "air"},
                        {"name": "high", "type": "rect", "x": 25, "y": 25, "w": 25, "h": 25, "material": "air"}]
    tree["materials"]["wall"] = {"thermal_conductivity": "1 W/(m K)", "source": "test"}
    tree["physics"]["convection"]["flow"]["prescribed_velocity"] = {
        side: ["0 m/s", "0 m/s"] for side in ("left", "bottom", "top", "right")}
    error = refusal(tree)
    assert ("E-CONTRACT", "physics.convection") in codes_of(error)
    assert "touch at the single point (0.025, 0.025)" in str(error)


# ---------------------------------------------------------------------------------------------- S5 diagnostics

def test_s5_the_continuation_path_is_an_info_diagnostic(cavity):
    # the example converges at full gravity at once: no I-CONTINUATION; ten times its gravity needs the ramp
    assert len(cavity.engine.continuation) == 1 and "I-CONTINUATION" not in [d.code for d in cavity.warnings]
    assert not {"W-NON-BOUSSINESQ", "W-TURBULENCE-LIKELY", "W-ENERGY-BALANCE"} & set(cavity.summary()["warnings"])
    tree = with_(CAVITY, "physics.convection.gravitational_acceleration", ["0 m/s^2", "-98.0665 m/s^2"])
    result = run(with_(tree, "mesh.element_size", "6.25 mm"))
    found = [d for d in result.warnings if d.code == "I-CONTINUATION"]
    assert len(found) == 1 and len(result.engine.continuation) > 1
    summary = result.summary()
    assert [s["fraction_of_gravity"] for s in summary["continuation"]] == [c[0] for c in result.engine.continuation]


def test_s5_non_boussinesq_where_the_engine_warns():
    tree = with_(CAVITY, f"materials.air.{BETA}", {"value": "0.05 1/K", "accept": {"W-MAGNITUDE": "test"}})
    tree = with_(tree, "mesh.element_size", "12.5 mm")
    tree = with_(tree, "physics.convection.gravitational_acceleration", ["0 m/s^2", "-0.01 m/s^2"])
    result = run(tree)
    assert any(w.startswith("non-Boussinesq") for w in result.engine.warnings)
    assert [d.code for d in result.warnings if d.code.startswith("W-")] == ["W-NON-BOUSSINESQ"]


def test_s5_turbulence_likely_where_the_engine_warns():
    # a stable stratification (hot top): nearly at rest, a Rayleigh estimate of 2e8, on the engine test's 16 x 16
    # (8 x 8 does not converge: Taylor–Hood's spurious flow at rest grows with Ra on a coarse mesh)
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"top": "298.15 K", "bottom": "288.15 K"})
    tree = with_(tree, "mesh.element_size", "3.125 mm")
    tree = with_(tree, "physics.convection.gravitational_acceleration", ["0 m/s^2", "-1.5e4 m/s^2"])
    result = run(tree)
    assert any(w.startswith("turbulence likely") for w in result.engine.warnings)
    assert [d.code for d in result.warnings if d.code.startswith("W-")] == ["W-TURBULENCE-LIKELY"]


def test_s5_an_engine_warning_without_a_code_is_w_buoyant_engine_and_the_run_succeeds(monkeypatch):
    # it was an internal error (RuntimeError); now the warning is kept with the engine's text at physics.<n>
    assert kind.warning_code("a new warning") == "W-BUOYANT-ENGINE"
    from galerkin import buoyant_flow
    original = buoyant_flow.solve_buoyant_flow

    def warned(*args, **kwargs):
        out = original(*args, **kwargs)
        object.__setattr__(out, "warnings", tuple(out.warnings) + ("a new warning: its text",))
        return out
    monkeypatch.setattr(buoyant_flow, "solve_buoyant_flow", warned)
    result = run(with_(CAVITY, "mesh.element_size", "12.5 mm"))
    found = [(d.code, d.path, d.message) for d in result.warnings if d.code == "W-BUOYANT-ENGINE"]
    assert found == [("W-BUOYANT-ENGINE", "physics.convection", "a new warning: its text")], found
    assert "W-BUOYANT-ENGINE" in result.summary()["warnings"]


def test_s5_a_stopped_continuation_is_a_coded_error_with_how_much_gravity():
    tree = with_(CAVITY, "physics.convection.load_step_count", 1)
    tree = with_(tree, "physics.convection.iteration_limit", 2)
    error = refusal(tree)
    assert error.code == "E-CONTINUATION-STOPPED" and error.path == "physics.convection.load_step_count"
    assert error.fraction == 0.0 and error.residual > 1e-10 and len(error.steps) == 1
    assert "largest fraction of g reached is 0" in str(error)


# ---------------------------------------------------------------------------------------------- S6 double glazing

def _s6(result):
    e = result.engine
    assert [p["enclosed"] for p in e.fluid_parts] == [True, True]
    hot, cold = (result.heat_by_tag()[t] for t in ("left", "right"))
    balance = e.relative_energy_balance
    print(f"S6: hot {hot:.9g} W/m, cold {cold:.9g} W/m, balance {balance:.2e}; Nu per gap "
          + ", ".join(f"{k} {v['nusselt_number']:.4f}" for k, v in result.gap_nusselt()[0].items()))
    assert abs(hot + cold) <= max(balance, 1e-14) * 10 * abs(hot)
    fm = e.fluid_mesh
    p = np.asarray(e.pressure)
    for part in e.fluid_parts:
        nodes = np.asarray(part["nodes"])
        tri = fm.triangles[np.isin(fm.triangles, nodes).all(axis=1)]
        x = fm.nodes[tri]
        area = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                            - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
        mean = float(np.sum(area * p[tri].mean(axis=1)) / area.sum())
        assert abs(mean) <= 1e-12 * float(np.ptp(p[nodes]))
    summary = result.summary()
    assert [p["enclosed"] for p in summary["fluid_parts"]] == [True, True]
    assert len(summary["nusselt_number_by_part"]) == 2
    assert all(v["nusselt_number"] > 1.5 for v in summary["nusselt_number_by_part"].values())


# ---------------------------------------------------------------------------------------------- S8 injections

@pytest.mark.slow
def test_s8a_t_ref_zero_to_the_engine_is_caught_by_the_pressure_in_s2(cavity, monkeypatch):
    original = kind.prepare

    def zero(doc, meshed=None):
        prep = original(doc, meshed)
        prep.kwargs["reference_temperature"] = 0.0
        return prep
    monkeypatch.setattr(kind, "prepare", zero)
    injected = run(CAVITY)
    worst = _similarity(injected, _nondimensional(cavity))
    print("S8 (a): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert worst["pressure"] > 1e-9
    assert max(worst["velocity"], worst["temperature"]) <= 1e-9       # recorded: u and T cannot see it


@pytest.mark.slow
def test_s8b_gravity_flipped_is_caught_by_s2(cavity, monkeypatch):
    original = kind.prepare

    def flipped(doc, meshed=None):
        prep = original(doc, meshed)
        gx, gy = prep.kwargs["gravitational_acceleration"]
        prep.kwargs["gravitational_acceleration"] = (-gx, -gy)
        return prep
    monkeypatch.setattr(kind, "prepare", flipped)
    worst = _similarity(run(CAVITY), _nondimensional(cavity))
    print("S8 (b): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) > 1e-9


def test_s8c_tables_at_300_k_are_caught_by_s3(monkeypatch):
    original = kind._table_value
    monkeypatch.setattr(kind, "_table_value", lambda record, t_ref, where: original(record, 300.0, where))
    result = run(with_(CAVITY, "physics.convection.load_step_count", 8))
    rho, mu, cp = air()
    values = result.prepared.material_values["air"]
    misfit = max(abs(values[k]["value"] / v - 1) for k, v in (("mass_density", rho), ("dynamic_viscosity", mu)))
    print(f"S8 (c): S3 misfit {misfit:.1e}")
    assert misfit > 1e-15


def test_s8d_the_warning_codes_swapped_are_caught_by_s5(monkeypatch):
    monkeypatch.setattr(kind, "WARNING_CODES", (("non-Boussinesq", "W-TURBULENCE-LIKELY"),
                                                ("turbulence likely", "W-NON-BOUSSINESQ")))
    with pytest.raises(AssertionError):
        test_s5_non_boussinesq_where_the_engine_warns()


def test_s8e_beta_read_as_ppm_per_kelvin_is_caught_by_s2(cavity, monkeypatch):
    original = kind.material_values

    def slip(doc, used, fluids, t_ref):
        out = original(doc, used, fluids, t_ref)
        out["air"][BETA]["value"] *= 1e-6
        return out
    monkeypatch.setattr(kind, "material_values", slip)
    worst = _similarity(run(CAVITY), _nondimensional(cavity))
    print("S8 (e): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) > 1e-9


# ---------------------------------------------------------------------------------------------- review items

def test_review_1_a_net_flux_into_an_enclosed_fluid_is_refused_through_the_document():
    tree = with_(CAVITY, "physics.convection.flow.prescribed_velocity.left", ["1 mm/s", "0 m/s"])
    error = refusal(tree)
    assert ("E-CONTRACT", "physics.convection") in codes_of(error), codes_of(error)
    assert "must carry zero net flux" in str(error)


def test_review_5_a_boundary_with_a_temperature_and_a_flux_is_refused():
    tree = with_(CAVITY, "physics.convection.inward_heat_flux", {"left": "10 W/m^2"})
    error = refusal(tree)
    assert any(code in ("E-CONTRACT", "E-ID-CLASH") for code, _p in codes_of(error)), codes_of(error)


def test_review_2_a_fluid_heated_from_below_at_rest_above_onset_is_warned():
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"bottom": "298.15 K", "top": "288.15 K"})
    tree = with_(tree, "mesh.element_size", "6.25 mm")
    result = run(tree)
    assert "W-REST-ABOVE-ONSET" in [d.code for d in result.warnings], [d.code for d in result.warnings]


def test_kind_review_7_the_rest_warning_says_what_a_document_can_do():
    # the engine's recipe ends in initial=, which no document key gives
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"bottom": "298.15 K", "top": "288.15 K"})
    result = run(with_(tree, "mesh.element_size", "6.25 mm"))
    (text,) = [d.message for d in result.warnings if d.code == "W-REST-ABOVE-ONSET"]
    assert "A document has no initial state" in text and "solve_buoyant_flow" in text, text
    assert "pass that result as initial=" not in text


def test_kind_review_7_adjacent_walls_at_different_temperatures_are_refused_as_the_page_says():
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"left": "298.15 K", "bottom": "288.15 K"})
    error = refusal(with_(tree, "mesh.element_size", "12.5 mm"))
    assert ("E-CONTRACT", "physics.convection.prescribed_temperature.bottom") in codes_of(error), codes_of(error)
    assert "corner" in str(error)
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    for page in ("docs/packages/simcase/buoyant_flow.md", "docs/locales/ko/pages/packages/simcase/buoyant_flow.md"):
        assert "`W-REST-ABOVE-ONSET`" in (root / page).read_text(encoding="utf-8")
        assert "adjacent-walls" in (root / page).read_text(encoding="utf-8"), page


def test_review_4_fluid_entering_without_a_temperature_is_warned():
    # the top is open (a zero traction): fluid enters there, and the top has no prescribed temperature
    tree = copy.deepcopy(CAVITY)
    flow = tree["physics"]["convection"]["flow"]
    del flow["prescribed_velocity"]["top"]
    flow["traction"] = {"top": ["0 Pa", "0 Pa"]}
    tree = with_(tree, "mesh.element_size", "6.25 mm")
    tree = with_(tree, "physics.convection.load_step_count", 8)
    tree = with_(tree, "physics.convection.gravitational_acceleration", ["0 m/s^2", "-0.980665 m/s^2"])
    result = run(tree)
    assert "W-BACKFLOW-TEMPERATURE" in [d.code for d in result.warnings], [d.code for d in result.warnings]


# ---------------------------------------------------------------------------------------------- review of the kind

def test_kind_review_1_a_fluid_border_without_a_flow_condition_is_refused_naming_it():
    # the left wall forgotten: it was open (a zero traction) with no word, speed 0.0078 instead of 0.0035 m/s
    tree = copy.deepcopy(CAVITY)
    del tree["physics"]["convection"]["flow"]["prescribed_velocity"]["left"]
    error = refusal(tree)
    assert ("E-KEY-MISSING", "physics.convection.flow.prescribed_velocity") in codes_of(error), codes_of(error)
    assert "'left'" in str(error) and "traction" in str(error)
    # named open, it runs
    tree["physics"]["convection"]["flow"]["traction"] = {"left": ["0 Pa", "0 Pa"]}
    tree = with_(tree, "mesh.element_size", "12.5 mm")
    tree["physics"]["convection"]["prescribed_temperature"] = {"right": "288.15 K", "left": "298.15 K"}
    assert run(tree).engine.fluid_parts[0]["enclosed"] is False


def _hollow_brick(velocity):
    """A 20 mm air cavity inside a 50 mm brick (k 0.8), hot on the left, cold on the right: every fluid border is
    the fluid-solid interface."""
    tree = copy.deepcopy(CAVITY)
    comp = tree["geometry"]["components"]["cavity"]
    comp["background"] = {"material": "brick"}
    comp["features"] = [{"name": "gap", "type": "rect", "x": 15, "y": 15, "w": 20, "h": 20, "material": "air"}]
    tree["materials"]["brick"] = {"thermal_conductivity": "0.8 W/(m K)", "source": "test value"}
    tree["physics"]["convection"]["flow"]["prescribed_velocity"] = velocity
    return with_(tree, "mesh.element_size", "5 mm")


def test_kind_review_3_a_cavity_inside_a_solid_takes_an_empty_velocity_map():
    result = run(_hollow_brick({}))
    assert result.engine.fluid_parts[0]["enclosed"] and result.engine.continuation[-1][3]
    hot, cold = (result.heat_by_tag()[t] for t in ("left", "right"))
    # hot = cold within the run's energy balance (Taylor–Hood's divergence term; the case is not symmetric)
    assert abs(hot + cold) <= 10 * result.engine.relative_energy_balance * abs(hot)


def test_kind_review_2_the_gap_nusselt_number_follows_g_and_is_left_out_where_the_layout_does_not_fit():
    base = run(CAVITY).summary()["nusselt_number_by_part"]["part 0"]["nusselt_number"]
    # the same cavity turned by 90 degrees: g along -x, hot top, cold bottom (it was 9.32 against 4.90)
    turned = copy.deepcopy(CAVITY)
    p = turned["physics"]["convection"]
    p["gravitational_acceleration"] = ["-9.80665 m/s^2", "0 m/s^2"]
    p["prescribed_temperature"] = {"top": "298.15 K", "bottom": "288.15 K"}
    rotated = run(turned).summary()["nusselt_number_by_part"]["part 0"]["nusselt_number"]
    print(f"kind review 2: Nu {base:.6f}, turned {rotated:.6f}")
    assert abs(rotated / base - 1) < 1e-3
    # layouts it does not describe: left out with the reason
    below = with_(CAVITY, "physics.convection.prescribed_temperature", {"bottom": "298.15 K", "top": "288.15 K"})
    framed = _hollow_brick({})
    stacked = copy.deepcopy(CAVITY)
    stacked["geometry"]["components"]["cavity"]["features"] = [
        {"name": "shelf", "type": "rect", "x": 0, "y": 24, "w": 50, "h": 2, "material": "brick"}]
    stacked["materials"]["brick"] = {"thermal_conductivity": "0.8 W/(m K)", "source": "test value"}
    for label, tree, reason in (("heated from below", with_(below, "mesh.element_size", "12.5 mm"), "across g"),
                                ("a gap in a frame", framed, "full-height"),
                                ("two gaps one above the other", with_(stacked, "mesh.element_size", "5 mm"),
                                 "full-height")):
        summary = run(tree).summary()
        assert summary["nusselt_number_by_part"] == {}, (label, summary["nusselt_number_by_part"])
        assert reason in summary["nusselt_number_note"], (label, summary["nusselt_number_note"])


def _with_selection(name, boundary):
    tree = copy.deepcopy(CAVITY)
    tree["geometry"]["components"]["cavity"]["selections"] = {name: {"boundary": boundary}}
    return with_(tree, "mesh.element_size", "12.5 mm")


@pytest.mark.parametrize("key, entries, where", [
    # a lid velocity after the top wall: the wall's value was kept, the lid ignored
    ("flow.prescribed_velocity", {"lid": ["0.01 m/s", "0 m/s"]}, "flow.prescribed_velocity.lid"),
    # a traction under a wall: dropped
    ("flow.traction", {"lid": ["0 Pa", "0 Pa"]}, "flow.traction.lid"),
])
def test_kind_review_4_two_flow_names_on_the_same_edges_are_refused(key, entries, where):
    tree = _with_selection("lid", "top")
    node = tree["physics"]["convection"]
    for k in key.split(".")[:-1]:
        node = node[k]
    node.setdefault(key.split(".")[-1], {}).update(entries)
    error = refusal(tree)
    assert ("E-CONTRACT", f"physics.convection.{where}") in codes_of(error), codes_of(error)
    assert "'lid'" in str(error) and "top" in str(error)


@pytest.mark.parametrize("key, value", [
    ("inward_heat_flux", "50 W/m^2"),       # a flux on a fixed-temperature edge: it was solved, no word
    ("convection", {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "293.15 K"}),
])
def test_kind_review_4_a_natural_condition_on_a_fixed_temperature_edge_is_refused(key, value):
    tree = _with_selection("strip", "left")
    tree["physics"]["convection"][key] = {"strip": value}
    error = refusal(tree)
    assert ("E-CONTRACT", f"physics.convection.{key}.strip") in codes_of(error), codes_of(error)
    assert "prescribed_temperature.left" in str(error)


def test_kind_review_4_two_equal_fluxes_on_the_same_edges_are_refused():
    # they doubled: 2 x 20 W/m^2 went in
    tree = _with_selection("strip", "left")
    physics = tree["physics"]["convection"]
    physics["prescribed_temperature"] = {"right": "288.15 K"}
    physics["inward_heat_flux"] = {"left": "20 W/m^2", "strip": "20 W/m^2"}
    error = refusal(tree)
    assert ("E-CONTRACT", "physics.convection.inward_heat_flux.strip") in codes_of(error), codes_of(error)
    # one entry runs
    physics["inward_heat_flux"] = {"left": "20 W/m^2"}
    assert run(tree).engine.continuation[-1][3]


def _glazing_with_a_gap_without_viscosity(drop_beta):
    tree = copy.deepcopy(GLAZING)
    gas = copy.deepcopy(tree["materials"]["air"])
    del gas["dynamic_viscosity"]
    if drop_beta:
        del gas[BETA]
    tree["materials"]["still_air"] = gas
    for f in tree["geometry"]["components"]["glazing"]["features"]:
        if f["name"] == "outer_gap":
            f["material"] = "still_air"
    del tree["physics"]["convection"]["flow"]["prescribed_velocity"]["right"]    # it borders the solid gap only
    return with_(tree, "mesh.element_size", "5 mm")


def test_kind_review_5_a_gas_without_dynamic_viscosity_is_refused_not_solved_as_a_solid():
    # it was solved as a solid: 2.473 W/m instead of 3.643 W/m through the glazing
    error = refusal(_glazing_with_a_gap_without_viscosity(drop_beta=False))
    assert ("E-PROPERTY-MISSING", "materials.still_air.dynamic_viscosity") in codes_of(error), codes_of(error)
    assert BETA in str(error)


def test_kind_review_5_a_solid_with_fluid_properties_is_noted():
    result = run(_glazing_with_a_gap_without_viscosity(drop_beta=True))
    notes = [d for d in result.doc.diagnostics if d.code == "I-UNUSED-PROPERTY" and d.path == "materials.still_air"]
    assert len(notes) == 1 and "solid" in notes[0].message and "mass_density" in notes[0].message, notes
    assert "still_air" not in result.prepared.kwargs["dynamic_viscosity"]


def test_kind_review_6_the_heat_leaving_with_the_fluid_is_reported():
    # an open top: 1.23 W/m enters through the walls and leaves with the fluid, which the summary did not show.
    # in - out: 7e-2, 7e-3, 1.4e-4 of in at 12.5, 6.25, 3.125 mm (measured; the bound is post hoc)
    tree = copy.deepcopy(CAVITY)
    flow = tree["physics"]["convection"]["flow"]
    del flow["prescribed_velocity"]["top"]
    flow["traction"] = {"top": ["0 Pa", "0 Pa"]}
    summary = run(with_(tree, "mesh.element_size", "6.25 mm")).summary()
    out = {t: v["value"] for t, v in summary["outward_enthalpy_flow_per_depth"].items()}
    assert out["left"] == out["right"] == out["bottom"] == 0.0 and out["top"] > 1.0, out
    balance = {k: v["value"] for k, v in summary["energy_balance"].items()}
    assert balance["enthalpy_outflow_per_depth"] == pytest.approx(out["top"], rel=1e-12)
    inward = sum(v["value"] for v in summary["inward_heat_rate_per_depth"].values())
    assert balance["conductive_in_per_depth"] == pytest.approx(inward, rel=1e-12)
    assert abs(inward - out["top"]) <= 2e-2 * inward


@pytest.mark.parametrize("key, value, word", [
    # the reviewer's air cavity (2 K, true Nu 3.019) gave 3.199, 3.056 and 3.644 by averaging intake and release
    ("inward_heat_flux", {"top": "1 W/m^2"}, "inward_heat_flux"),
    ("heat_source_density", "50 W/m^3", "heat_source_density"),
    ("convection", {"top": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "293.15 K"}},
     "convection"),
])
def test_kind_recheck_the_gap_nusselt_number_is_left_out_when_heat_enters_elsewhere(key, value, word):
    tree = with_(with_(CAVITY, f"physics.convection.{key}", value), "mesh.element_size", "12.5 mm")
    summary = run(tree).summary()
    assert summary["nusselt_number_by_part"] == {}
    assert word in summary["nusselt_number_note"], summary["nusselt_number_note"]


def test_kind_recheck_a_hot_temperature_on_part_of_its_side_is_not_the_layout():
    # the hot tag on the lower half of the left side only: Nu 2.795 with intake = release
    tree = copy.deepcopy(CAVITY)
    comp = tree["geometry"]["components"]["cavity"]
    comp["features"] = [{"name": "low", "type": "rect", "x": 0, "y": 0, "w": 25, "h": 25, "material": "air"}]
    comp["selections"] = {"lower_left": {"boundary": "low.left"}}
    tree["physics"]["convection"]["prescribed_temperature"] = {"lower_left": "298.15 K", "right": "288.15 K"}
    summary = run(with_(tree, "mesh.element_size", "6.25 mm")).summary()
    assert summary["nusselt_number_by_part"] == {}
    assert "covers only part of its side" in summary["nusselt_number_note"], summary["nusselt_number_note"]


def test_kind_recheck_the_heat_carried_by_a_through_flow():
    # 1 mm/s in through the bottom (293.15 K), out through the open top, 1 W/m^2 into each side wall. Net heat out
    # with the fluid against the conductive heat in: 3.3e-3, 7.7e-4, 1.0e-4 of it at 12.5, 6.25, 3.125 mm (measured;
    # the bound is post hoc)
    tree = copy.deepcopy(CAVITY)
    physics = tree["physics"]["convection"]
    physics["flow"] = {"prescribed_velocity": {"left": ["0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s"],
                                               "bottom": ["0 m/s", "1 mm/s"]},
                       "traction": {"top": ["0 Pa", "0 Pa"]}}
    physics["prescribed_temperature"] = {"bottom": "293.15 K"}
    physics["inward_heat_flux"] = {"left": "1 W/m^2", "right": "1 W/m^2"}
    summary = run(with_(tree, "mesh.element_size", "6.25 mm")).summary()
    flow = {t: v["value"] for t, v in summary["volumetric_flow_rate_per_depth"].items()}
    assert flow["bottom"] < 0 < flow["top"] and abs(flow["top"] + flow["bottom"]) <= 1e-12 * flow["top"], flow
    out = {t: v["value"] for t, v in summary["outward_enthalpy_flow_per_depth"].items()}
    assert out["bottom"] < 0 < out["top"], out
    balance = {k: v["value"] for k, v in summary["energy_balance"].items()}
    assert balance["enthalpy_outflow_per_depth"] == pytest.approx(sum(out.values()), rel=1e-9)
    assert abs(balance["enthalpy_outflow_per_depth"] - balance["conductive_in_per_depth"]) \
        <= 2e-3 * balance["conductive_in_per_depth"]


def test_kind_review_a_document_with_a_small_difference_at_a_kelvin_level_runs():
    # 1e-4 K between the walls at 293.15 K raised E-PATH-STOPPED (the engine's rounding at the Kelvin level)
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"left": "293.1501 K", "right": "293.15 K"})
    result = run(with_(tree, "mesh.element_size", "12.5 mm"))
    assert result.engine.continuation[-1][3]
    hot, cold = (result.heat_by_tag()[t] for t in ("left", "right"))
    # conduction: k dT H / W = 0.0257 * 1e-4 = 2.57e-6 W/m (Ra far below onset)
    assert hot == pytest.approx(0.0257e-4, rel=1e-3) and cold == pytest.approx(-hot, rel=1e-6)


def test_kind_review_a_difference_below_rounding_is_a_coded_warning():
    tree = with_(CAVITY, "physics.convection.prescribed_temperature", {"left": "293.15000001 K", "right": "293.15 K"})
    result = run(with_(tree, "mesh.element_size", "12.5 mm"))
    found = [(d.code, d.path) for d in result.warnings]
    assert ("W-ROUNDING-RESOLUTION", "physics.convection.prescribed_temperature") in found, found


def _reversed_through_flow(top_temperature=None):
    """The through-flow layout above with the inlet reversed: 10 mm/s out through the bottom (293.15 K), so fluid
    enters through the open top, which has no prescribed_temperature unless one is given."""
    tree = copy.deepcopy(CAVITY)
    physics = tree["physics"]["convection"]
    physics["flow"] = {"prescribed_velocity": {"left": ["0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s"],
                                               "bottom": ["0 m/s", "-10 mm/s"]},
                       "traction": {"top": ["0 Pa", "0 Pa"]}}
    physics["prescribed_temperature"] = {"bottom": "293.15 K"}
    if top_temperature is not None:
        physics["prescribed_temperature"]["top"] = top_temperature
    physics["inward_heat_flux"] = {"left": "1 W/m^2", "right": "1 W/m^2"}
    return with_(tree, "mesh.element_size", "12.5 mm")


def test_kind_recheck_a_stopped_solve_names_the_side_where_fluid_enters_without_a_temperature():
    # it ended in E-CONTINUATION-STOPPED advising "raise load_step_count or iteration_limit"; the cause is the fluid
    # entering through the open top, which has no temperature (with 300 K there it solves)
    error = refusal(_reversed_through_flow())
    assert error.code == "E-CONTINUATION-STOPPED" and error.path == "physics.convection.load_step_count"
    text = str(error)
    assert "fluid enters through 'top'" in text and "no prescribed_temperature" in text, text
    assert "reverse the flow" in text and "raise load_step_count" not in text, text
    result = run(_reversed_through_flow("300 K"))
    assert result.engine.continuation[-1][3]
    # a stop with every border a wall names no side
    tree = with_(CAVITY, "physics.convection.load_step_count", 1)
    error = refusal(with_(tree, "physics.convection.iteration_limit", 2))
    assert "fluid enters" not in str(error) and "raise load_step_count" in str(error)


# ---------------------------------------------------------------------------------------------- user findings
# Findings on thermal.transient_buoyant2d checked here as well: each test failed before its fix.

WATER = {"mass_density": "physmat:liquid_water_vs_temperature",
         "dynamic_viscosity": "physmat:liquid_water_vs_temperature",
         "specific_heat_capacity": "physmat:liquid_water_vs_temperature", "thermal_conductivity": "0.598 W/(m K)"}


def _water_cavity(beta=None):
    tree = copy.deepcopy(CAVITY)
    tree["materials"] = {"water": dict(WATER, **({BETA: f"{beta!r} 1/K"} if beta is not None else {}))}
    (comp,) = tree["geometry"]["components"].values()
    comp["background"]["material"] = "water"
    return tree


def test_user_b1_a_liquid_is_offered_its_table_s_beta_and_warned_at_the_ideal_gas_s():
    rho = physmat.material("liquid_water_vs_temperature").properties["density"].value
    beta = -(rho(T_REF + 1.0) - rho(T_REF - 1.0)) / 2.0 / rho(T_REF)       # the neighbours' central difference
    error = refusal(_water_cavity())
    assert (error.code, error.path) == ("E-PROPERTY-MISSING", f"materials.water.{BETA}")
    assert f"{beta:.3g} 1/K" in str(error) and "0.00341122" not in str(error), str(error)
    doc = Document.from_dict(_water_cavity(round(1.0 / T_REF, 8)))
    doc.validate()
    found = [(d.code, d.path) for d in doc.diagnostics if d.code.startswith("W-")]
    assert found == [("W-IDEAL-GAS-EXPANSION", f"materials.water.{BETA}")], found
    doc = Document.from_dict(_water_cavity(2.05e-4))
    doc.validate()
    assert not [d for d in doc.diagnostics if d.code == "W-IDEAL-GAS-EXPANSION"]


def test_user_b2_a_stopped_continuation_names_the_document_s_keys_not_the_engine_s():
    # the engine's "raise continuation_steps or newton_iterations, start from ... (initial=...)" was passed on
    tree = with_(CAVITY, "physics.convection.load_step_count", 1)
    error = refusal(with_(tree, "physics.convection.iteration_limit", 2))
    assert error.code == "E-CONTINUATION-STOPPED"
    text = str(error)
    for word in ("continuation_steps", "newton_iterations", "initial="):
        assert word not in text, text
    assert "load_step_count 1" in text and "raise load_step_count or iteration_limit" in text, text


def test_user_b4_a_physmat_name_under_materials_names_the_region_s_material_key():
    tree = copy.deepcopy(GLAZING)
    tree["materials"]["fused_silica"] = "physmat:fused_silica"
    error = refusal(tree)
    assert ("E-VALUE-FORM", "materials.fused_silica") in codes_of(error), codes_of(error)
    assert '"material": "physmat:fused_silica"' in str(error), str(error)


def test_user_b6_a_refusal_after_meshing_names_its_path_and_code():
    # a fluid border without a flow condition is found on the mesh: its text was the message alone
    tree = copy.deepcopy(CAVITY)
    del tree["physics"]["convection"]["flow"]["prescribed_velocity"]["left"]
    Document.from_dict(copy.deepcopy(tree)).validate()                     # validate passes it
    text = str(refusal(tree))
    assert text.startswith("physics.convection.flow.prescribed_velocity: the fluid border 'left'"), text
    assert text.endswith("(E-KEY-MISSING)"), text
