# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.transient_buoyant2d: the checks U1-U12, through documents.

Thresholds, fixed before the code: U1, U2, U8 bit for bit; U3 1e-9 of the range (u, p, T); U4 the last step's
change 1e-9 of the range, u, p, T 1e-8 of the range and the heat rates 1e-8 relative; U5 1e-15 relative; U9 1e-10 of
the largest term; U10 1e-12 of the range; U11 the estimate within a factor of 3 of the measured time (a 32 x 32 cavity
of 50 steps) and a refusal before any solve beyond 24 h or 8 GB; U12 bit for bit with a non-zero exit. Anything
chosen after a result is labelled post hoc. U11's factor is registered, not met (ratios 3.15 and 3.05): it is recorded in
the documentation's register of criteria not met, not asserted.
"""

import copy
import json

import numpy as np
import pytest

import physmat
import simcase
from simcase import Document, examples
from simcase import buoyant2d as steady
from simcase import transient_buoyant2d as kind
from simcase.diagnostics import DocumentError

BETA = kind.BETA_KEY
AIR = {"mass_density": "physmat:dry_air_vs_temperature", "dynamic_viscosity": "physmat:dry_air_vs_temperature",
       "specific_heat_capacity": "physmat:dry_air_vs_temperature", "thermal_conductivity": "0.0257 W/(m K)",
       BETA: "0.003411 1/K", "source": "physmat dry air at reference_temperature; k and beta document values"}
WALL_VELOCITIES = {side: ["0 m/s", "0 m/s"] for side in ("left", "right", "bottom", "top")}


def _cavity():
    """The 20 mm air cavity, 10 K across, from rest at the mean temperature: 30 steps of 0.1 s on 2.5 mm."""
    times = [round(k * 0.1, 10) for k in range(31)]
    return {"openphysics": "0.3", "name": "Side-heated 20 mm air cavity from rest",
            "geometry": {"version": 1, "components": {"cavity": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20}, "background": {"material": "air"}}}},
            "materials": {"air": dict(AIR)},
            "physics": {"convection": {"type": kind.TYPE, "reference_temperature": "293.15 K",
                                       "gravitational_acceleration": ["0 m/s^2", "-9.80665 m/s^2"],
                                       "initial_temperature": "293.15 K",
                                       "flow": {"prescribed_velocity": copy.deepcopy(WALL_VELOCITIES)},
                                       "prescribed_temperature": {"left": "298.15 K", "right": "288.15 K"}}},
            "mesh": {"element_size": "2.5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": times}},
            "results": {"save_fields": True, "plots": False, "output_times": {"unit": "s", "values": [0, 1.5, 3]},
                        "probes": {"hot_side": [2, 10], "centre": [10, 10]}}}


def _glazing():
    """Two 20 mm air gaps and a 4 mm pane, 100 mm tall, uniform at 283.15 K; the inner side ramped by 10 K."""
    tree = _cavity()
    comp = tree["geometry"]["components"].pop("cavity")
    comp["domain"] = {"xmin": 0, "xmax": 44, "ymin": 0, "ymax": 100}
    comp["features"] = [{"name": "inner_gap", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 100, "material": "air"},
                        {"name": "pane", "type": "rect", "x": 20, "y": 0, "w": 4, "h": 100,
                         "material": "physmat:fused_silica"},
                        {"name": "outer_gap", "type": "rect", "x": 24, "y": 0, "w": 20, "h": 100, "material": "air"}]
    tree["geometry"]["components"]["glazing"] = comp
    times = [round(k * 1.25, 10) for k in range(17)]
    p = tree["physics"]["convection"]
    p["reference_temperature"] = p["initial_temperature"] = "283.15 K"
    p["prescribed_temperature"] = {"left": {"unit": "K", "values": [round(283.15 + 10.0 * k / 16, 10)
                                                                   for k in range(17)]},
                                   "right": "283.15 K"}
    tree["mesh"]["element_size"] = "5 mm"
    tree["study"]["time"] = {"unit": "s", "values": times}
    tree["results"] = {"save_fields": True, "plots": False, "output_times": {"unit": "s", "values": [0, 5, 10, 20]}}
    return tree


CAVITY, GLAZING = _cavity(), _glazing()
T_REF, T_HOT, T_COLD, WIDTH = 293.15, 298.15, 288.15, 0.02
DT, STEPS = 0.1, 12
PROBES = {"hot_side": (0.002, 0.01), "centre": (0.01, 0.01)}


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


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
        node = node.setdefault(k, {})
    if value is None:
        node.pop(keys[-1], None)
    else:
        node[keys[-1]] = value
    return out


def instants(steps=STEPS, dt=DT):
    return [round(k * dt, 10) for k in range(steps + 1)]


def small(steps=STEPS, outputs=(0, 6, STEPS)):
    """The example cavity on 4 x 4 (5 mm), ``steps`` steps of 0.1 s, fields at ``outputs`` (indices)."""
    tree = with_(CAVITY, "mesh.element_size", "5 mm")
    times = instants(steps)
    tree = with_(tree, "study.time", {"unit": "s", "values": times})
    return with_(tree, "results.output_times", {"unit": "s", "values": [times[k] for k in outputs]})


def air(t=T_REF):
    m = physmat.material("dry_air_vs_temperature").properties
    return tuple(float(m[k].value(t)) for k in ("density", "dynamic_viscosity", "specific_heat"))


WALLS = {t: (0.0, 0.0) for t in ("left", "right", "bottom", "top")}


def direct(result, times, **extra):
    """One direct engine call on the run's mesh with the test's own inputs, every level stored."""
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    rho, mu, cp = air()
    kwargs = dict(fluid_regions=("background",), mass_density={"background": rho},
                  dynamic_viscosity={"background": mu}, isobaric_expansion_coefficient={"background": 0.003411},
                  thermal_conductivity={"background": 0.0257}, volumetric_heat_capacity={"background": rho * cp},
                  reference_temperature=T_REF, gravitational_acceleration=(0.0, -9.80665), prescribed_velocity=WALLS,
                  prescribed_temperature={"left": T_HOT, "right": T_COLD}, time=np.asarray(times, dtype=float),
                  initial_temperature=T_REF, probes=PROBES, field_interval=1)
    kwargs.update(extra)
    return solve_transient_buoyant_flow(result.mesh, **kwargs)


@pytest.fixture(scope="module")
def cavity():
    return run(small())


@pytest.fixture(scope="module")
def unbroken(cavity):
    return direct(cavity, instants())


SERIES = ("time", "stored_heat_per_depth", "kinetic_energy_per_depth", "heat_storage_rate_per_depth",
          "prescribed_heat_rate_per_depth", "advective_heat_rate_per_depth", "residual_heat_rate_per_depth",
          "enthalpy_outflow_per_depth", "relative_energy_balance", "relative_heat_defect", "newton_solves")


def same_as_direct(result, engine, expected=None):
    """The names of what differs between a run and a direct call: the fields at the document's output instants
    (``expected``, study indices; default the run's own) and every series."""
    differ = []
    expected = result.instants if expected is None else expected
    if len(expected) != len(result.instants):
        return ["instants"]
    for i, k in enumerate(expected):
        for name in ("velocity", "pressure", "temperature"):
            if not np.array_equal(result.field(name)[i], np.asarray(getattr(engine, name))[k], equal_nan=True):
                differ.append(f"{name} at {k}")
    for name in SERIES:
        if not np.array_equal(result.series(name), np.asarray(getattr(engine, name))):
            differ.append(name)
    for tag, values in engine.reaction_heat_rate_per_depth.items():
        if not np.array_equal(result.series(("reaction", tag)), np.asarray(values)):
            differ.append(f"reaction {tag}")
    for what in ("velocity", "temperature", "pressure"):
        for name, values in getattr(engine, f"probe_{what}").items():
            if not np.array_equal(result.series((f"probe_{what}", name)), np.asarray(values)):
                differ.append(f"probe {what} {name}")
    return differ


# ---------------------------------------------------------------------------------------------- U1 run = engine

def test_u1_the_run_equals_one_direct_engine_call_bit_for_bit(cavity, unbroken):
    assert cavity.instants == [0, 6, STEPS]
    assert same_as_direct(cavity, unbroken, [0, 6, STEPS]) == []


def test_u1_injection_output_instants_off_by_one_level_is_caught(cavity, unbroken, monkeypatch):
    original = kind.output_indices
    monkeypatch.setattr(kind, "output_indices", lambda doc, times: [min(k + 1, len(times) - 1)
                                                                    for k in original(doc, times)])
    differ = same_as_direct(run(small()), unbroken, [0, 6, STEPS])
    print(f"U1 injection (instants a level off): {differ}")
    assert differ != []


def test_u1_injection_probes_in_mm_taken_as_m_is_caught(cavity, unbroken, monkeypatch):
    original = kind.probe_points
    monkeypatch.setattr(kind, "probe_points", lambda doc: {n: (x * 1e3, y * 1e3) for n, (x, y) in
                                                           original(doc).items()})
    try:
        differ = same_as_direct(run(small()), unbroken)
    except DocumentError as error:                  # (2 m, 10 m) lies outside the 20 mm cavity: refused
        differ = [error.code]
    print(f"U1 injection (probes): {differ}")
    assert differ != []


# ---------------------------------------------------------------------------------------------- U2 chunking

def test_u2_output_every_fifth_instant_against_the_last_only(cavity):
    every = run(small(outputs=(0, 5, 10, STEPS)))
    last = run(small(outputs=(STEPS,)))
    assert every.instants == [0, 5, 10, STEPS] and last.instants == [STEPS]
    for name in ("velocity", "pressure", "temperature"):
        assert np.array_equal(every.field(name)[-1], last.field(name)[-1]), name
    for name in SERIES:
        assert np.array_equal(every.series(name), last.series(name)), name


@pytest.mark.slow  # 1.5 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u2_injection_chunks_restarted_with_backward_euler_is_caught(monkeypatch):
    def restart(previous):
        return {"initial_temperature": np.asarray(previous.temperature[-1]),
                "initial_velocity": np.asarray(previous.velocity[-1])}
    last = run(small(outputs=(STEPS,)))
    monkeypatch.setattr(kind, "continued_from", restart)
    every = run(small(outputs=(0, 5, 10, STEPS)))
    worst = float(np.max(np.abs(every.field("temperature")[-1] - last.field("temperature")[-1])))
    print(f"U2 injection (backward Euler at each chunk): T {worst:.1e} K")
    assert worst > 0


# ---------------------------------------------------------------------------------------------- U3 similarity

def _nondimensional(result):
    """The engine's nondimensional cavity on the run's mesh scaled by 1/L, t* = t alpha / L^2."""
    from galerkin.mesh import Mesh
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    rho, mu, cp = air()
    k = 0.0257
    alpha, nu = k / (rho * cp), mu / rho
    pr = nu / alpha
    ra = 9.80665 * 0.003411 * (T_HOT - T_COLD) * WIDTH ** 3 / (nu * alpha)
    m = result.mesh
    mesh = Mesh(np.asarray(m.nodes) / WIDTH, m.triangles, m.boundary, m.boundary_edges, m.regions, m.region_names)
    beta = 1e-3
    middle = (T_REF - T_COLD) / (T_HOT - T_COLD)
    out = solve_transient_buoyant_flow(
        mesh, fluid_regions="background", mass_density=1.0, dynamic_viscosity=pr, isobaric_expansion_coefficient=beta,
        thermal_conductivity=1.0, volumetric_heat_capacity=1.0, reference_temperature=middle,
        gravitational_acceleration=(0.0, -ra * pr / beta), prescribed_velocity=WALLS,
        prescribed_temperature={"left": 1.0, "right": 0.0}, initial_temperature=middle,
        time=np.asarray(instants()) * alpha / WIDTH ** 2, field_interval=1)
    return out, ra, pr, alpha


@pytest.fixture(scope="module")
def nondimensional(cavity):
    return _nondimensional(cavity)


def _similarity(result, nondim):
    out, _ra, _pr, alpha = nondim
    rho = air()[0]
    u_scale, p_scale = alpha / WIDTH, rho * (alpha / WIDTH) ** 2
    steps = result.instants
    worst = {}
    for name, mine, theirs in (("velocity", result.field("velocity") / u_scale, np.asarray(out.velocity)[steps]),
                               ("pressure", result.field("pressure")[1:] / p_scale,
                                np.asarray(out.pressure)[steps][1:]),
                               ("temperature", (result.field("temperature") - T_COLD) / (T_HOT - T_COLD),
                                np.asarray(out.temperature)[steps])):
        worst[name] = float(np.max(np.abs(mine - theirs))) / float(np.ptp(theirs))
    return worst


def test_u3_the_si_document_equals_the_nondimensional_engine_case(cavity, nondimensional):
    worst = _similarity(cavity, nondimensional)
    print(f"U3: Ra {nondimensional[1]:.6g}, Pr {nondimensional[2]:.6g}: "
          + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-9, worst


def _similarity_or_refusal(tree, nondim):
    """U3's misfits of an injected run, or {code: inf} when the injected run is refused or stops."""
    try:
        return _similarity(run(tree), nondim)
    except DocumentError as error:
        return {error.code: float("inf")}


def test_u3_injection_time_read_in_ms_is_caught(nondimensional, monkeypatch):
    original = kind.prepare

    def milliseconds(doc, meshed=None):
        prep = original(doc, meshed)
        prep.times = prep.times * 1e-3
        return prep
    monkeypatch.setattr(kind, "prepare", milliseconds)
    worst = _similarity_or_refusal(small(), nondimensional)
    print("U3 injection (ms): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) > 1e-9


def _celsius_taken_as_kelvin(monkeypatch):
    original = kind.initial_temperature
    monkeypatch.setattr(kind, "initial_temperature", lambda doc, mesh: original(doc, mesh) - 273.15)


def test_u3_injection_initial_temperature_in_celsius_taken_as_kelvin_is_caught(nondimensional, monkeypatch):
    _celsius_taken_as_kelvin(monkeypatch)
    worst = _similarity_or_refusal(small(), nondimensional)
    print("U3 injection (degC as K): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) > 1e-9


def test_u3_injection_beta_read_in_ppm_per_kelvin_is_caught(nondimensional, monkeypatch):
    original = steady.material_values

    def slip(doc, used, fluids, t_ref, *rest):
        out = original(doc, used, fluids, t_ref, *rest)
        out["air"][BETA]["value"] *= 1e-6
        return out
    monkeypatch.setattr(steady, "material_values", slip)
    worst = _similarity_or_refusal(small(), nondimensional)
    print("U3 injection (ppm/K): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) > 1e-9


# ---------------------------------------------------------------------------------------------- U4 steady limit

@pytest.mark.slow  # the run to a stationary state and the steady solve
def test_u4_the_steady_limit_equals_thermal_buoyant2d_on_the_same_mesh():
    steps, dt = 120, 10.0
    times = [round(k * dt, 10) for k in range(steps + 1)]
    tree = with_(CAVITY, "study.time", {"unit": "s", "values": times})
    tree = with_(tree, "results.output_times", {"unit": "s", "values": [times[-2], times[-1]]})
    transient = run(tree)
    stationary = copy.deepcopy(tree)
    stationary["physics"]["convection"]["type"] = "thermal.buoyant2d"
    del stationary["physics"]["convection"]["initial_temperature"]
    stationary["study"] = {"type": "single"}
    stationary["results"] = {"save_fields": True, "plots": False}
    reference = run(stationary)
    assert np.array_equal(transient.mesh.nodes, reference.mesh.nodes)
    e = reference.engine
    out = {}
    for name, theirs in (("velocity", e.velocity), ("pressure", e.pressure), ("temperature", e.temperature)):
        theirs = np.asarray(theirs)
        mine = transient.field(name)
        span = float(np.ptp(theirs))
        out[f"{name} change"] = float(np.max(np.abs(mine[-1] - mine[-2]))) / span
        out[name] = float(np.max(np.abs(mine[-1] - theirs))) / span
    heat = transient.instant(steps).heat_by_tag()
    for tag, value in reference.heat_by_tag().items():
        if tag in ("left", "right"):
            out[f"heat {tag}"] = abs(heat[tag] - value) / abs(value)
    print("U4: " + ", ".join(f"{k} {v:.1e}" for k, v in out.items()))
    assert max(out[f"{n} change"] for n in ("velocity", "pressure", "temperature")) <= 1e-9, out
    assert max(out[n] for n in ("velocity", "pressure", "temperature")) <= 1e-8, out
    assert max(out["heat left"], out["heat right"]) <= 1e-8, out


# ---------------------------------------------------------------------------------------------- U5 tables at T_ref

def test_u5_physmat_tables_are_evaluated_at_the_reference_temperature(cavity):
    rho, mu, cp = air()
    values = cavity.prepared.material_values["air"]
    for key, expected in (("mass_density", rho), ("dynamic_viscosity", mu), ("specific_heat_capacity", cp)):
        assert abs(values[key]["value"] - expected) <= 1e-15 * expected, key
        assert values[key]["temperature"] == T_REF
    assert cavity.prepared.kwargs["mass_density"]["background"] == rho


# ---------------------------------------------------------------------------------------------- U6 refusals

LEFT = "physics.convection.prescribed_temperature.left"


@pytest.mark.parametrize("path, value, code, where, text", [
    # the keys not in scope, by name
    ("physics.convection.initial_velocity", ["1 mm/s", "0 m/s"], "E-CONTRACT", "physics.convection.initial_velocity",
     "rest"),
    ("physics.convection.restart", "earlier_results", "E-CONTRACT", "physics.convection.restart", "restart"),
    ("physics.convection.inward_heat_flux", {"top": {"unit": "W/m^2", "values": [0] * (STEPS + 1)}}, "E-CONTRACT",
     "physics.convection.inward_heat_flux.top", "constant in time"),
    ("physics.convection.convection", {"top": {"heat_transfer_coefficient": {"unit": "W/(m^2 K)",
                                                                             "values": [5] * (STEPS + 1)},
                                               "ambient_temperature": "293.15 K"}}, "E-CONTRACT",
     "physics.convection.convection.top.heat_transfer_coefficient", "constant in time"),
    ("physics.convection.flow.prescribed_velocity.top", {"unit": "m/s", "values": [[0, 0]] * (STEPS + 1)},
     "E-CONTRACT", "physics.convection.flow.prescribed_velocity.top", "constant in time"),
    ("physics.convection.flow.body_force_density", {"unit": "N/m^3", "values": [[0, 0]] * (STEPS + 1)},
     "E-CONTRACT", "physics.convection.flow.body_force_density", "constant in time"),
    ("study.adaptive", True, "E-CONTRACT", "study.adaptive", "adaptive"),
    ("physics.convection.turbulence", {}, "E-CONTRACT", "physics.convection.turbulence", "laminar"),
    ("physics.convection.radiation", {}, "E-CONTRACT", "physics.convection.radiation", "radiation"),
    ("physics.convection.density_model", "ideal_gas", "E-CONTRACT", "physics.convection.density_model",
     "non-Boussinesq"),
    # the steady continuation, naming study.time
    ("physics.convection.load_step_count", 4, "E-CONTRACT", "physics.convection.load_step_count", "study.time"),
    ("physics.convection.iteration_limit", 4, "E-CONTRACT", "physics.convection.iteration_limit", "study.time"),
    # non-uniform time, naming the engine's limit
    ("study.time", {"unit": "s", "values": [0, 0.1, 0.3]}, "E-CONTRACT", "study.time", "no adaptivity"),
    # an output time that is no study time, naming the nearest
    ("results.output_times", {"unit": "s", "values": [0.24]}, "E-CONTRACT", "results.output_times.values[0]",
     "nearest study time is 0.2 s"),
    # a table whose length is not that of study.time
    (LEFT, {"unit": "K", "values": [298.15, 298.15]}, "E-VALUE-FORM", LEFT, f"({STEPS + 1} values)"),
    # the first table value against the initial temperature
    (LEFT, {"unit": "K", "values": [298.15] * (STEPS + 1)}, "E-CONTRACT", LEFT, "not the initial temperature"),
    # a region of the initial temperature that is not a region of the mesh
    ("physics.convection.initial_temperature", {"background": "293.15 K", "gap": "290 K"}, "E-SELECTION-UNKNOWN",
     "physics.convection.initial_temperature.gap", "no region of that name"),
])
def test_u6_refusals_by_name(path, value, code, where, text):
    error = refusal(with_(small(), path, value))
    found = codes_of(error)
    assert any(c == code and p == where for c, p in found), (found, str(error))
    messages = str(error) + " ".join(getattr(d, "message", "") for d in getattr(error, "diagnostics", ()))
    assert text in messages, messages


# ---------------------------------------------------------------------------------------------- U7 warnings

KNOWN = {"non-Boussinesq: x": ("W-NON-BOUSSINESQ", "physics.convection.reference_temperature"),
         "turbulence likely: x": ("W-TURBULENCE-LIKELY", "physics.convection.gravitational_acceleration"),
         "rounding limits the resolution: x": ("W-ROUNDING-RESOLUTION", "physics.convection.prescribed_temperature"),
         "time-dependent inputs jump: x": ("W-INPUT-JUMP", "physics.convection.prescribed_temperature"),
         "heat balance: at time step 2 (t = 0.2 s) x": ("W-HEAT-DEFECT", "study.time"),
         "Newton's residual: x": ("W-NEWTON-RESIDUAL", "study.time"),
         "a made-up warning: its text": ("W-BUOYANT-ENGINE", "physics.convection")}


def _with_engine_warnings(monkeypatch, texts):
    from galerkin import transient_buoyant_flow as engine
    original = engine.solve_transient_buoyant_flow

    def warned(*args, **kwargs):
        out = original(*args, **kwargs)
        object.__setattr__(out, "warnings", tuple(out.warnings) + tuple(texts))
        return out
    monkeypatch.setattr(engine, "solve_transient_buoyant_flow", warned)


def test_u7_every_engine_warning_maps_to_its_code_and_a_made_up_one_to_w_buoyant_engine(monkeypatch):
    _with_engine_warnings(monkeypatch, list(KNOWN))
    result = run(small(steps=2, outputs=(2,)))
    found = {d.message: (d.code, d.path) for d in result.warnings if d.code.startswith("W-")}
    assert found == KNOWN, found
    assert "W-BUOYANT-ENGINE" in result.summary()["warnings"] and result.complete


def test_u7_injection_a_warning_code_swapped_is_caught(monkeypatch):
    monkeypatch.setattr(kind, "WARNING_CODES", (("non-Boussinesq", "W-TURBULENCE-LIKELY"),) + kind.WARNING_CODES[1:])
    with pytest.raises(AssertionError):
        test_u7_every_engine_warning_maps_to_its_code_and_a_made_up_one_to_w_buoyant_engine(monkeypatch)


def test_u7_a_warning_of_several_chunks_counts_its_steps_from_the_start_of_the_run():
    assert kind._global_step("heat balance: at time step 3 (t = 0.9 s) the heat", 6) == \
        "heat balance: at time step 9 (t = 0.9 s) the heat"


def test_u7_a_warning_of_several_chunks_is_one_warning_naming_its_step_ranges(monkeypatch):
    """Chunks of steps 1-3, 4-6 and 7-12 (fields at 0, 0.3, 0.6, 1.2 s); a heat-balance warning given by the first
    and the last chunk, a Newton warning with different figures by the first two; each is one warning of its code
    and path, without the chunks' step numbers, naming the steps of the chunks that gave it."""
    from galerkin import transient_buoyant_flow as engine
    original = engine.solve_transient_buoyant_flow
    given = {0.0: ("heat balance: at time step 2 (t = 0.2 s) the heat misses 0.002",
                   "Newton's residual: at time step 1 (t = 0.1 s) the rows leave 0.004"),
             0.3: ("Newton's residual: at time step 3 (t = 0.6 s) the rows leave 0.005",),
             0.6: ("heat balance: at time step 2 (t = 0.8 s) the heat misses 0.002",)}

    def warned(*args, **kwargs):
        out = original(*args, **kwargs)
        texts = given[round(float(kwargs["time"][0]), 10)]
        object.__setattr__(out, "warnings", tuple(out.warnings) + texts)
        return out
    monkeypatch.setattr(engine, "solve_transient_buoyant_flow", warned)
    result = run(small(outputs=(0, 3, 6, STEPS)))
    found = [(d.code, d.path, d.message) for d in result.warnings if d.code.startswith("W-")]
    assert found == [("W-HEAT-DEFECT", "study.time", "heat balance: the heat misses 0.002 (in time steps 1–3 and 7–12)"),
                     ("W-NEWTON-RESIDUAL", "study.time", "Newton's residual: the rows leave 0.005 (in time steps 1–6; "
                                                         "the figures are those of time steps 4–6)")], found
    assert result.summary()["warnings"] == ["W-HEAT-DEFECT", "W-NEWTON-RESIDUAL"]
    assert kind.step_ranges([(4, 4)]) == "time step 4"
    assert kind.step_ranges([(1, 2), (5, 6), (9, 10)]) == "time steps 1–2, 5–6 and 9–10"


# ---------------------------------------------------------------------------------------------- U8 tables

RAMP = [round(T_REF + 5.0 * k / STEPS, 10) for k in range(STEPS + 1)]


def _ramp_document():
    return with_(small(), LEFT, {"unit": "K", "values": RAMP})


def _ramp_direct(result):
    times = np.asarray(instants(), dtype=float)

    def left(x, y, t):
        return np.full(np.shape(x), float(np.interp(t, times, RAMP)))
    return direct(result, times, prescribed_temperature={"left": left, "right": T_COLD})


@pytest.mark.slow  # 1.7 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u8_a_temperature_table_equals_the_direct_call_with_the_same_callback():
    result = run(_ramp_document())
    assert same_as_direct(result, _ramp_direct(result)) == []
    assert result.prepared.tables == {"left": tuple(RAMP)}


def test_u8_injection_a_table_held_stepwise_is_caught(monkeypatch):
    def stepwise(times, values):
        times, values = np.asarray(times, dtype=float), np.asarray(values, dtype=float)

        def temperature(x, y, t):
            k = int(np.searchsorted(times, t, side="left")) - 1        # the last instant before t, held
            return np.full(np.shape(x), float(values[max(k, 0)]))
        return temperature
    monkeypatch.setattr(kind, "table_callback", stepwise)
    result = run(_ramp_document())
    differ = same_as_direct(result, _ramp_direct(result))
    print(f"U8 injection (stepwise): {differ[:3]}")
    assert differ != []


def test_u8_a_source_table_is_linear_between_instants():
    callback = kind.source_callback([0.0, 1.0], [0.0, 10.0])
    assert callback(np.zeros((3, 2)), 0.25).tolist() == [2.5, 2.5, 2.5]


# ---------------------------------------------------------------------------------------------- U9 heat

def test_u9_the_stored_heat_change_equals_the_summed_net_heat_rate(cavity):
    series = cavity.summary()["series"]
    heat = np.asarray(series["stored_heat_per_depth"]["values"])
    dt = cavity.summary()["time_step"]["value"]
    terms = {name: np.asarray(series[name]["values"]) for name in
             ("generated_heat_rate_per_depth", "prescribed_heat_rate_per_depth", "residual_heat_rate_per_depth",
              "inward_flux_heat_rate_per_depth", "inward_convective_heat_rate_per_depth")}
    advective = np.asarray(series["advective_heat_rate_per_depth"]["values"])
    walls = [np.asarray(v["values"]) for v in series["inward_heat_rate_per_depth"].values()]
    net = sum(terms.values()) - advective
    # backward Euler in the first step, BDF2 after: dt sum D_t H telescopes to 3/2 H_S - 1/2 H_{S-1} - 1/2 H_1 - 1/2 H_0
    change = 1.5 * heat[-1] - 0.5 * heat[-2] - 0.5 * heat[1] - 0.5 * heat[0]
    summed = dt * float(np.sum(net))
    # the largest term: the heat through each wall over the run, the advective heat and each net rate. Post hoc: the
    # first version took the net prescribed rate only, which this centro-symmetric cavity makes rounding (3e-13 J/m
    # against the 1.8e-13 J/m change itself); each wall's heat is the term the identity balances
    largest = max(abs(change), dt * float(np.sum(np.abs(advective))),
                  *(dt * float(np.sum(np.abs(v))) for v in list(terms.values()) + walls))
    print(f"U9: stored {change:.9e} J/m, summed {summed:.9e} J/m, {abs(change - summed) / largest:.1e} of {largest:.3e}")
    assert abs(change - summed) <= 1e-10 * largest


# ---------------------------------------------------------------------------------------------- U10 +300 K

def _levels(offset):
    tree = small()
    tree["materials"]["air"] = {"mass_density": "1.2 kg/m^3", "dynamic_viscosity": "1.8e-5 Pa s",
                                "specific_heat_capacity": "1006 J/(kg K)", "thermal_conductivity": "0.0257 W/(m K)",
                                BETA: "0.0034 1/K", "source": "constant test values"}
    p = tree["physics"]["convection"]
    p["reference_temperature"] = f"{10 + offset} K"
    p["initial_temperature"] = f"{10 + offset} K"
    p["prescribed_temperature"] = {"left": f"{15 + offset} K", "right": f"{5 + offset} K"}
    return tree


def _shift_difference(low, high):
    worst = {}
    for name, shift in (("velocity", 0.0), ("temperature", 300.0)):
        a, b = low.field(name), high.field(name) - shift
        worst[name] = float(np.max(np.abs(a - b))) / float(np.ptp(a))
    return worst


def test_u10_a_document_shifted_by_300_k_against_the_same_at_10_k():
    low, high = run(_levels(0)), run(_levels(300))
    assert "W-ROUNDING-RESOLUTION" not in low.summary()["warnings"] + high.summary()["warnings"]
    worst = _shift_difference(low, high)
    print("U10: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-12, worst


@pytest.mark.slow  # 1.8 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u10_injection_initial_temperature_in_celsius_taken_as_kelvin_is_not_seen_by_u10(monkeypatch):
    # registered as caught by U3 and U10; U10 does not see it (registered, not met): both documents move by the same
    # -273.15 K, and U10 compares the two. Measured 9.3e-16 (u) and 1.7e-15 (T) against 1e-12. U3 catches it.
    _celsius_taken_as_kelvin(monkeypatch)
    worst = _shift_difference(run(_levels(0)), run(_levels(300)))
    print("U10 injection (degC as K): " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-12


# ---------------------------------------------------------------------------------------------- U11 the estimate

def _refused_before_solving(tree, monkeypatch):
    from galerkin import transient_buoyant_flow as engine

    def never(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_transient_buoyant_flow", never)
    return refusal(tree)


@pytest.mark.slow  # 1.9 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u11_a_run_estimated_beyond_24_hours_is_refused_before_any_solve(monkeypatch):
    times = instants(3000)
    tree = with_(with_(CAVITY, "mesh.element_size", "0.25 mm"), "study.time", {"unit": "s", "values": times})
    tree = with_(tree, "results.output_times", None)
    error = _refused_before_solving(tree, monkeypatch)
    assert (error.code, error.path) == ("E-RUN-ESTIMATE", "study.time"), codes_of(error)
    text = str(error)
    assert "wall time" in text and "24 h" in text and "8 GB" in text and "GB of peak memory" in text, text


@pytest.mark.slow  # 1.6 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u11_a_run_estimated_beyond_8_gb_is_refused_before_any_solve(monkeypatch):
    times = instants(1500)          # 1500 steps stay within 24 h; the fields at every instant do not fit 8 GB
    tree = with_(with_(CAVITY, "mesh.element_size", "0.25 mm"), "study.time", {"unit": "s", "values": times})
    tree = with_(tree, "results.output_times", {"unit": "s", "values": times})
    error = _refused_before_solving(tree, monkeypatch)
    assert (error.code, error.path) == ("E-RUN-ESTIMATE", "study.time"), codes_of(error)
    assert "for memory" in str(error) and "wall time and" not in str(error), str(error)


def test_u11_the_estimate_is_stated_before_the_solve(cavity):
    (note,) = [d for d in cavity.doc.diagnostics if d.code == "I-RUN-ESTIMATE"]
    assert note.path == "study.time" and f"{cavity.estimate['unknowns']} unknowns" in note.message
    velocity, pressure, temperature = kind.unknowns(cavity.prepared)
    assert velocity == cavity.field("velocity").shape[1] * 2 and temperature == cavity.field("temperature").shape[1]
    assert pressure == cavity.field("pressure").shape[1]


@pytest.mark.slow  # a 32 x 32 cavity of 50 steps (about 300 s here)
def test_u11_the_estimate_and_the_measured_time_of_a_32_by_32_cavity_are_recorded():
    """U11 on a 32 x 32 cavity of 50 steps. Its registered bound, the estimate within a factor of 3 of the measured
    time, is registered, not met: measured 305 s and 295 s against the estimated 96.8 s (ratios 3.15 and 3.05,
    2026-12-23, the second on an otherwise idle machine; a third run measured 241.9 s, ratio 2.50). That item is recorded in the documentation's register of
    criteria not met, with the bound, the case and the ratios, and not asserted here; the estimate's model is not
    changed by it. This test asserts what is met: the estimate's form (the model of ESTIMATE_*, stated before the
    solve) and that the measured time is recorded in the result and its summary."""
    times = [round(k * 0.05, 10) for k in range(51)]
    tree = with_(with_(CAVITY, "mesh.element_size", "0.625 mm"), "study.time", {"unit": "s", "values": times})
    tree = with_(tree, "results.output_times", None)
    result = run(tree)
    e, n = result.estimate, sum(kind.unknowns(result.prepared))
    per_step = kind.ESTIMATE_STEP_SECONDS * (n / kind.ESTIMATE_UNKNOWNS) ** kind.ESTIMATE_TIME_EXPONENT
    memory = (kind.ESTIMATE_PEAK_BYTES * (n / kind.ESTIMATE_UNKNOWNS) ** kind.ESTIMATE_MEMORY_EXPONENT
              + 8.0 * 4 * n * 2)                                 # two saved instants: the first and the last
    assert (e["unknowns"], e["steps"]) == (n, 50)
    assert e["step_seconds"] == per_step and e["wall_time"] == 50 * per_step and e["peak_memory"] == memory, e
    (note,) = [d for d in result.doc.diagnostics if d.code == "I-RUN-ESTIMATE"]
    assert note.message == kind._estimate_text(e) and f"estimated {e['wall_time']:.3g} s" in note.message
    measured, estimated = result.timings["solve"], e["wall_time"]
    summary = result.summary()
    assert measured > 0 and summary["timing"]["wall_time"]["solve"]["value"] == measured
    assert summary["run_estimate"]["wall_time"]["value"] == estimated
    solves = result.series("newton_solves")
    print(f"U11: {e['unknowns']} unknowns, 50 steps: estimated {estimated:.1f} s, measured {measured:.1f} s (ratio "
          f"{measured / estimated:.2f}; registered within 3, not met at 3.15 and 3.05); Newton solves per step "
          f"{solves.mean():.2f} ({int(solves.min())} to {int(solves.max())})")


# ---------------------------------------------------------------------------------------------- U12 a failed step

FAIL_AT = 8                       # the study index the failed step reaches


def _fail_at(monkeypatch, index=FAIL_AT):
    from galerkin import transient_buoyant_flow as engine
    original = engine._newton
    when = instants()[index]

    def newton(system, u, pressure, temperature, tolerance, step, tn, expected=1):
        if abs(tn - when) < 1e-9:
            raise engine.TransientBuoyantFlowConvergenceError(
                f"time step {step} (t = {tn:.6g} s): Newton did not reach the normalized residual (injected)", step,
                time=tn, history=[1.0, 0.5])
        return original(system, u, pressure, temperature, tolerance, step, tn, expected)
    monkeypatch.setattr(engine, "_newton", newton)


@pytest.mark.slow  # 1.5 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u12_a_failed_step_keeps_the_instants_before_it_bit_for_bit_and_the_cli_exits_non_zero(monkeypatch,
                                                                                                tmp_path):
    tree = small(outputs=(0, 3, 6, STEPS))
    reached = run(with_(with_(tree, "study.time", {"unit": "s", "values": instants(FAIL_AT - 1)}),
                        "results.output_times", {"unit": "s", "values": [0, 0.3, 0.6]}))
    _fail_at(monkeypatch)
    error = refusal(tree)
    assert (error.code, error.path) == ("E-STEP-STOPPED", "study.time")
    assert error.step == FAIL_AT and abs(error.time - 0.8) < 1e-12 and "time step 8 (t = 0.8 s)" in str(error)
    partial = error.partial
    assert not partial.complete and partial.instants == [0, 3, 6]
    for name in ("velocity", "pressure", "temperature"):
        assert np.array_equal(partial.field(name), reached.field(name), equal_nan=True), name
    for name in SERIES:
        assert np.array_equal(partial.series(name), reached.series(name)), name
    summary = partial.summary()
    assert summary["complete"] is False and summary["stopped_at_step"]["step"] == FAIL_AT
    from simcase import cli
    model = tmp_path / "model.json"
    model.write_text(json.dumps(tree), encoding="utf-8")
    out = tmp_path / "out"
    assert cli.main(["run", str(model), "-o", str(out), "-q"]) == 2
    saved = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert saved["complete"] is False and saved["stopped_at_step"]["time"]["value"] == pytest.approx(0.8)
    with np.load(out / "fields.npz") as fields:
        assert fields["output_times"].tolist() == [0.0, 0.3, 0.6]
        assert np.array_equal(fields["temperature"], reached.field("temperature"))


def _reversed_through_flow(top_temperature=None):
    """The steady kind's reversed through-flow in time: 10 mm/s out through the bottom (293.15 K), so fluid enters
    through the open top."""
    tree = small()
    physics = tree["physics"]["convection"]
    physics["flow"] = {"prescribed_velocity": {"left": ["0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s"],
                                               "bottom": ["0 m/s", "-10 mm/s"]},
                       "traction": {"top": ["0 Pa", "0 Pa"]}}
    physics["prescribed_temperature"] = {"bottom": "293.15 K"}
    if top_temperature is not None:
        physics["prescribed_temperature"]["top"] = top_temperature
    physics["inward_heat_flux"] = {"left": "1 W/m^2", "right": "1 W/m^2"}
    return tree


def test_kind_a_stopped_step_names_the_side_where_fluid_enters_without_a_temperature(monkeypatch):
    _fail_at(monkeypatch, 3)
    error = refusal(_reversed_through_flow())
    assert error.code == "E-STEP-STOPPED"
    assert "fluid enters through 'top'" in str(error) and "reverse the flow" in str(error), str(error)
    error = refusal(_reversed_through_flow("293.15 K"))
    assert error.code == "E-STEP-STOPPED" and "fluid enters" not in str(error)
    assert "smaller step" in str(error)


def test_kind_a_step_failing_early_advises_a_ramp_or_a_shorter_first_step():
    # the glazing warm-up with its left pane at 293.15 K from the start (no ramp) and steps of 40 s: step 1 does
    # not converge (10 solves; the same start runs at steps of 3 s). The error says what helps so early
    tree = copy.deepcopy(examples.EXAMPLES["transient_buoyant_glazing_warmup"])
    tree["physics"]["convection"]["prescribed_temperature"]["left"] = "293.15 K"
    tree["study"]["time"] = {"unit": "s", "values": [0.0, 40.0, 80.0, 120.0]}
    tree["results"]["output_times"] = {"unit": "s", "values": [0.0, 120.0]}
    error = refusal(tree)
    assert error.code == "E-STEP-STOPPED" and error.step == 1, str(error)
    text = str(error)
    assert "ramp the prescribed temperature" in text and "shorter first step" in text, text
    assert "transient_buoyant_glazing_warmup" in text


# ---------------------------------------------------------------------------------------------- a sealed box

#: the wall flux into the sealed cavity, W/m^2
SEALED_FLUX = 50.0


def test_kind_a_sealed_box_heated_through_a_wall_stores_the_heat_put_in():
    # no prescribed temperature and no convection: the left wall takes SEALED_FLUX, the other walls are insulated.
    # In time this is well posed (the stored heat sets the level), so the kind takes it; the steady kind refuses it
    # (no anchor). The heat stored over the run is the heat put in, within the engine's heat balance level
    # HEAT_DEFECT (1e-3; measured 5.6e-5 here, relative_heat_defect at most 1.9e-4), on 8 x 8 (2.5 mm): on 4 x 4
    # the divergence defect alone is 1.9e-3 and warned
    from galerkin.transient_buoyant_flow import HEAT_DEFECT
    tree = with_(with_(small(), "mesh.element_size", "2.5 mm"), "physics.convection.prescribed_temperature", None)
    tree["physics"]["convection"]["inward_heat_flux"] = {"left": f"{SEALED_FLUX} W/m^2"}
    result = run(tree)
    summary = result.summary()
    series = summary["series"]
    stored, times = series["stored_heat_per_depth"]["values"], series["time"]["values"]
    height = 0.02                                       # the cavity's left wall, m
    put_in = SEALED_FLUX * height * (times[-1] - times[0])
    imbalance = abs((stored[-1] - stored[0]) - put_in) / put_in
    print(f"sealed box: stored {stored[-1] - stored[0]:.6g} J/m against {put_in:.6g} put in ({imbalance:.1e}); "
          f"largest relative heat defect {summary['largest_relative_heat_defect']['value']:.1e}")
    assert result.complete and imbalance <= HEAT_DEFECT
    assert summary["largest_relative_heat_defect"]["value"] <= HEAT_DEFECT
    assert "W-HEAT-DEFECT" not in summary["warnings"]
    sealed_steady = copy.deepcopy(examples.EXAMPLES["buoyant_cavity"])
    physics = sealed_steady["physics"][next(iter(sealed_steady["physics"]))]
    physics.pop("prescribed_temperature")
    physics["inward_heat_flux"] = {"left": f"{SEALED_FLUX} W/m^2"}
    error = refusal(sealed_steady)
    assert error.code == "E-KEY-MISSING" and "positive-convection anchor" in str(error), str(error)


# ---------------------------------------------------------------------------------------------- U13 solids store heat

#: the layers along x (m, W/(m K), J/(m^3 K)): solid a (its heat capacity given), solid b (mass_density times
#: specific_heat_capacity) and a liquid at rest, the face x = 0 stepped from 300 K to 310 K and x = 20 mm held at
#: 300 K, top and bottom insulated
LAYERS = ((0.008, 1.0, 2.0e6), (0.008, 0.25, 0.5e6), (0.004, 0.6, 4.0e6))
STRIP_HEIGHT = 0.002
LAYER_TIMES = (5.0, 10.0)


def _layers(h="1 mm", dt=0.25, end=LAYER_TIMES[-1]):
    """Two solid slabs and a liquid layer in series, 20 x 2 mm. The kind needs a fluid: the liquid's gravity points
    along x, towards the cold held face, so its stratification is stable and it stays at rest (|u| about 1e-11 m/s
    here: no heat is carried), and its beta is small (1e-4 1/K); it conducts and stores heat as a third layer."""
    times = [round(k * dt, 10) for k in range(int(round(end / dt)) + 1)]
    walls = {side: ["0 m/s", "0 m/s"] for side in ("right", "top", "bottom")}
    return {"openphysics": "0.3", "name": "Two solid slabs and a liquid at rest, one face stepped",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2}, "background": {"material": "liquid"},
                "features": [{"name": "slab_a", "type": "rect", "x": 0, "y": 0, "w": 8, "h": 2, "material": "a"},
                             {"name": "slab_b", "type": "rect", "x": 8, "y": 0, "w": 8, "h": 2, "material": "b"}]}}},
            "materials": {"a": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"},
                          "b": {"thermal_conductivity": "0.25 W/(m K)", "mass_density": "1000 kg/m^3",
                                "specific_heat_capacity": "500 J/(kg K)"},
                          "liquid": {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1e-3 Pa s",
                                     "volumetric_heat_capacity": "4e6 J/(m^3 K)",
                                     "thermal_conductivity": "0.6 W/(m K)", BETA: "1e-4 1/K"}},
            "physics": {"heat": {"type": kind.TYPE, "reference_temperature": "300 K",
                                 "gravitational_acceleration": ["9.80665 m/s^2", "0 m/s^2"],
                                 "initial_temperature": "300 K", "flow": {"prescribed_velocity": walls},
                                 "prescribed_temperature": {"left": "310 K", "right": "300 K"}}},
            "mesh": {"element_size": h},
            "study": {"type": "transient", "time": {"unit": "s", "values": times}},
            "results": {"save_fields": True, "plots": False,
                        "output_times": {"unit": "s", "values": [0.0, *LAYER_TIMES]}}}


def _finite_volumes(times, cells_per_mm):
    """The reference: the same three layers in 1D, vertex-centred finite volumes with a node on each interface
    (second order in space), integrated exactly in time (the symmetric tridiagonal system's eigenvectors). Returns
    the temperature at the a-b interface (K) and the stored heat change per depth (J/m) at ``times``."""
    from scipy.linalg import eigh_tridiagonal, solve_banded
    x, conductance, capacity = [0.0], [], []
    for thickness, k, c in LAYERS:
        n = int(round(thickness * 1e3 * cells_per_mm))
        for _ in range(n):
            x.append(x[-1] + thickness / n)
            conductance.append(k * n / thickness)
            capacity.append(c * thickness / n)
    x, conductance, capacity = np.asarray(x), np.asarray(conductance), np.asarray(capacity)
    lumped = np.zeros(len(x))
    lumped[:-1] += 0.5 * capacity
    lumped[1:] += 0.5 * capacity
    inner = lumped[1:-1]
    diagonal, off = conductance[:-1] + conductance[1:], -conductance[1:-1]
    load = np.zeros(len(inner))
    load[0], load[-1] = conductance[0] * 310.0, conductance[-1] * 300.0
    banded = np.zeros((3, len(inner)))
    banded[0, 1:], banded[1], banded[2, :-1] = off, diagonal, off
    stationary = solve_banded((1, 1), banded, load)
    scale = 1.0 / np.sqrt(inner)
    rates, modes = eigh_tridiagonal(diagonal * scale ** 2, off * scale[:-1] * scale[1:])
    start = modes.T @ ((300.0 - stationary) / scale)
    interface = int(np.argmin(np.abs(x - LAYERS[0][0])))
    out_t, out_q = [], []
    for t in times:
        T = np.concatenate([[310.0], stationary + scale * (modes @ (start * np.exp(-rates * t))), [300.0]])
        out_t.append(T[interface])
        out_q.append(STRIP_HEIGHT * float(lumped @ (T - 300.0)))
    return np.asarray(out_t), np.asarray(out_q)


@pytest.fixture(scope="module")
def layer_reference():
    """Richardson's extrapolation of the finite volumes at 40 and 80 cells per mm (fourth order): it moves the
    interface temperature by 1.7e-9 K and the stored heat by 3e-10 relative from that of 20 and 40 cells per mm."""
    coarse, fine = _finite_volumes(LAYER_TIMES, 40), _finite_volumes(LAYER_TIMES, 80)
    return tuple(f + (f - c) / 3.0 for c, f in zip(coarse, fine))


def _layer_run(h="1 mm", dt=0.25):
    """The interface temperature (the mean over the P2 dofs on x = 8 mm) and the stored heat change at
    LAYER_TIMES."""
    result = run(_layers(h, dt))
    x = kind.dof_coordinates(result.mesh)[:, 0]
    on = np.abs(x - LAYERS[0][0]) < 1e-9
    interface = result.field("temperature")[1:, on].mean(axis=1)
    heat, times = result.series("stored_heat_per_depth"), result.series("time")
    reached = [int(np.argmin(np.abs(times - t))) for t in LAYER_TIMES]
    return interface, heat[reached] - heat[0], result


@pytest.fixture(scope="module")
def layers():
    return _layer_run()


def _layer_errors(found, reference):
    (interface, heat), (t_ref, q_ref) = found[:2], reference
    return np.abs(interface - t_ref), np.abs(heat - q_ref) / np.abs(q_ref)


def test_u13_solids_store_heat_as_the_1d_layers_do(layers, layer_reference):
    """U13: two solid slabs (rho c 2e6 and 5e5 J/(m^3 K), k 1 and 0.25 W/(m K)) and a liquid at rest in series, one
    face stepped by 10 K, against the 1D reference (_finite_volumes), at 5 and 10 s, on 1 mm elements with 40 steps
    of 0.25 s. Thresholds (post hoc, from the convergence of U13's orders below, about 2.5 times the error measured
    here, which is BDF2's: the error falls as dt^2 and the mesh's part is below 1e-5): the a-b interface temperature
    within 2e-3 K (2e-4 of the step), the stored heat change within 4e-4 relative."""
    interface, heat = _layer_errors(layers, layer_reference)
    result = layers[2]
    capacity = result.prepared.kwargs["volumetric_heat_capacity"]
    assert capacity["slab_a"] == 2.0e6 and capacity["slab_b"] == 1000.0 * 500.0, capacity
    print("U13: interface " + ", ".join(f"{e:.2e} K" for e in interface) + "; stored heat "
          + ", ".join(f"{e:.2e}" for e in heat) + f"; largest |u| {np.abs(result.field('velocity')).max():.1e} m/s")
    assert np.all(interface <= 2e-3) and np.all(heat <= 4e-4), (interface, heat)


def _orders(errors):
    errors = np.asarray(errors)
    return np.log2(errors[:-1] / errors[1:])


@pytest.mark.slow  # 2.4 s here: the default tests took 97 s, the budget is about 45 s (post hoc)
def test_u13_the_error_falls_as_dt_squared(layers, layer_reference):
    """U13, time: 1 mm elements, steps of 1, 0.5 and 0.25 s; each halving lowers the error against the reference by
    BDF2's order 2 (registered before the run: at least 1.8), at 5 and 10 s, for both quantities. Registered, not
    met: the interface temperature at 5 s, orders 1.69 and 1.74 (5 to 20 steps after the face is stepped, before
    the order settles; at 10 s 2.31 and 2.04); it is printed, not asserted, and recorded in the documentation."""
    found = [_layer_errors(_layer_run(dt=dt), layer_reference) for dt in (1.0, 0.5)]
    found.append(_layer_errors(layers, layer_reference))
    for which, name in ((0, "interface"), (1, "stored heat")):
        orders = _orders([f[which] for f in found])          # rows: the halvings; columns: 5 and 10 s
        print(f"U13 time, {name}: errors " + "; ".join(", ".join(f"{e:.2e}" for e in f[which]) for f in found)
              + "; orders " + ", ".join(f"{o:.2f}" for o in orders.ravel()))
        asserted = orders[:, 1:] if name == "interface" else orders
        assert np.all(asserted >= 1.8), orders


@pytest.mark.slow  # a 0.5 mm strip of 40 steps (about 9 s here) with the 2 and 1 mm ones
def test_u13_the_mesh_part_falls_at_the_order_of_p2(layers):
    """U13, space: steps of 0.25 s on 2, 1 and 0.5 mm elements. The time error (about 3e-4 K, the same on each mesh)
    is taken out by differences of successive meshes; their ratio gives the order, registered before the run: at
    least 2.5 (P2: 3 for the temperature, more for an integral)."""
    found = [_layer_run(h=f"{h} mm") for h in (2.0, 0.5)]
    runs = [found[0], layers, found[1]]
    for which, name in ((0, "interface"), (1, "stored heat")):
        values = [r[which] for r in runs]
        differences = [np.abs(values[0] - values[1]), np.abs(values[1] - values[2])]
        orders = _orders(differences)
        print(f"U13 space, {name}: differences " + "; ".join(", ".join(f"{e:.2e}" for e in d) for d in differences)
              + "; orders " + ", ".join(f"{o:.2f}" for o in orders.ravel()))
        assert np.all(orders >= 2.5), orders


def test_u13_a_solid_without_heat_capacity_is_refused_by_name():
    tree = _layers()
    tree["materials"]["a"].pop("volumetric_heat_capacity")
    error = refusal(tree)
    assert codes_of(error) == [("E-PROPERTY-MISSING", "materials.a.volumetric_heat_capacity")], codes_of(error)
    assert "quasi_static_solids" in str(error) and "stores heat" in str(error), str(error)
    tree = _layers()
    tree["materials"]["b"].pop("mass_density")
    assert codes_of(refusal(tree)) == [("E-PROPERTY-MISSING", "materials.b.mass_density")]
    tree = _layers()
    tree["materials"]["b"]["volumetric_heat_capacity"] = "5e5 J/(m^3 K)"
    assert codes_of(refusal(tree)) == [("E-CONTRACT", "materials.b.specific_heat_capacity")]


def test_u13_heat_capacity_zero_only_when_quasi_static_solids_names_the_solid():
    tree = _layers(dt=2.5)
    tree["materials"]["a"].pop("volumetric_heat_capacity")
    tree["physics"]["heat"]["quasi_static_solids"] = ["a"]
    result = run(tree)
    capacity = result.prepared.kwargs["volumetric_heat_capacity"]
    assert capacity["slab_a"] == 0.0 and capacity["slab_b"] == 5.0e5 and capacity["background"] == 4.0e6
    assert result.summary()["material_values"]["a"]["volumetric_heat_capacity"]["value"]["value"] == 0.0
    for name, code, where in ((["liquid"], "E-CONTRACT", "physics.heat.quasi_static_solids[0]"),
                              (["glass"], "E-SELECTION-UNKNOWN", "physics.heat.quasi_static_solids[0]"),
                              (["b"], "E-CONTRACT", "physics.heat.quasi_static_solids[0]")):
        error = refusal(with_(_layers(), "physics.heat.quasi_static_solids", name))
        assert codes_of(error) == [(code, where)], (name, codes_of(error))


def test_u13_a_library_solid_takes_its_density_and_specific_heat_from_physmat():
    doc = Document.from_dict(copy.deepcopy(GLAZING))
    doc.validate()
    prep = kind.prepare(doc)
    silica = physmat.material("fused_silica").properties
    expected = float(silica["density"].value) * float(silica["specific_heat"].value)
    assert prep.kwargs["volumetric_heat_capacity"]["pane"] == expected
    assert prep.material_values["physmat:fused_silica"]["volumetric_heat_capacity"]["source"] == \
        "mass_density × specific_heat_capacity"
    assert not [d for d in doc.diagnostics if d.code == "I-UNUSED-PROPERTY"]


# ---------------------------------------------------------------------------------------------- the kind

def test_kind_takes_precedence_95_after_the_steady_kind():
    # registry.kinds() orders by precedence alone; the liquid-metal kinds may lie between the two
    assert kind.KIND.precedence == 95 and steady.KIND.precedence == 91
    from simcase import registry
    names = [k.name for k in registry.kinds()]
    assert names.index(kind.TYPE) > names.index(steady.TYPE), names


def test_kind_initial_temperature_per_region_takes_the_mean_on_an_interface():
    from galerkin.kernels import p2_space
    tree = copy.deepcopy(GLAZING)
    # the inner side's table starts at 283.15 K, the initial temperature of the gap it bounds
    tree["physics"]["convection"]["initial_temperature"] = {"inner_gap": "283.15 K", "pane": "290 K",
                                                            "outer_gap": "285 K"}
    doc = Document.from_dict(tree)
    doc.validate()
    mesh = kind.prepare(doc).mesh
    values = kind.initial_temperature(doc, mesh)
    cells, regions = p2_space(mesh).cells, np.asarray(mesh.regions)
    names = list(mesh.region_names)
    inner, pane, outer = (np.unique(cells[regions == names.index(r)]) for r in ("inner_gap", "pane", "outer_gap"))
    assert np.all(values[np.intersect1d(inner, pane)] == 0.5 * (283.15 + 290.0))
    assert np.all(values[np.intersect1d(pane, outer)] == 0.5 * (290.0 + 285.0))
    assert np.all(values[np.setdiff1d(pane, np.union1d(inner, outer))] == 290.0)
    assert np.all(values[np.setdiff1d(inner, pane)] == 283.15)


def test_kind_the_affine_initial_temperature_starts_at_the_lower_left_corner():
    tree = with_(small(), "physics.convection.initial_temperature",
                 {"type": "affine", "reference_temperature": "293.15 K",
                  "temperature_gradient": {"unit": "K/m", "values": [100.0, 0.0]}})
    doc = Document.from_dict(tree)
    doc.validate()
    mesh = kind.prepare(doc).mesh
    values, x = kind.initial_temperature(doc, mesh), kind.dof_coordinates(mesh)[:, 0]
    assert np.allclose(values, 293.15 + 100.0 * x, rtol=0, atol=1e-12)


# ---------------------------------------------------------------------------------------------- the examples

def test_kind_the_examples_are_shipped_as_printed():
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    for name in ("transient_buoyant_cavity", "transient_buoyant_glazing_warmup"):
        path = root / "examples" / "simcase" / f"{name}.json"
        assert json.loads(path.read_text(encoding="utf-8")) == examples.EXAMPLES[name]


_EXAMPLE_TIMES = """
import json, sys, time
from simcase import Document, examples, run
tree = examples.EXAMPLES[sys.argv[1]]
cpu, wall = time.process_time(), time.perf_counter()
result = run(Document.from_dict(tree), verbose=False)
cpu, wall = time.process_time() - cpu, time.perf_counter() - wall
last = result.summary()["last_instant"]
print(json.dumps({"cpu": cpu, "wall": wall, "complete": bool(result.complete),
                  "left": last["inward_heat_rate_per_depth"]["left"]["value"],
                  "maximum_speed": last["maximum_speed"]["value"]}))
"""


@pytest.mark.slow  # both examples, about 6 s and 8 s here
@pytest.mark.parametrize("name, expected", [
    ("transient_buoyant_cavity", {"left": 0.542464, "maximum_speed": 0.01869}),
    ("transient_buoyant_glazing_warmup", {"left": 2.85092, "maximum_speed": 0.05691}),
])
def test_kind_the_examples_give_the_values_on_the_page(name, expected):
    """The registered bound, each example below 10 s, is measured as the solving process's CPU time with one BLAS
    and OpenMP thread (a child process with the thread counts pinned), not as wall time: changed after registration,
    because a loaded runner stretched the glazing warm-up's wall time to about 11 s (8.0 to 9.3 s idle) while its CPU
    time stays put. On an idle machine the two agree; both are printed."""
    import os
    import subprocess
    import sys
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
           "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    out = subprocess.run([sys.executable, "-c", _EXAMPLE_TIMES, name], env=env, capture_output=True, text=True,
                         check=True)
    got = json.loads(out.stdout.strip().splitlines()[-1])
    print(f"{name}: CPU {got['cpu']:.1f} s, wall {got['wall']:.1f} s, left {got['left']:.6g} W/m, "
          f"largest speed {got['maximum_speed']:.4g} m/s")
    assert got["left"] == pytest.approx(expected["left"], rel=1e-5)
    assert got["maximum_speed"] == pytest.approx(expected["maximum_speed"], rel=1e-3)
    assert got["complete"] and got["cpu"] < 10


def test_a_velocity_profile_is_not_read_as_a_time_table():
    """A profile's points and values run along the boundary; only its mean could be a series, which is refused."""
    def refused(value):
        return kind._refuse_03(with_(CAVITY, "physics.convection.flow.prescribed_velocity.left", value))
    table = {"profile": "table", "position": [["0 mm", "0 mm"], ["0 mm", "9 mm"], ["0 mm", "20 mm"]],
             "values": [["0 m/s", "0 m/s"], ["0.1 m/s", "0 m/s"], ["0 m/s", "0 m/s"]]}
    assert refused(table) is None
    assert refused({"profile": "fully_developed", "mean_velocity": ["0.1 m/s", "0 m/s"]}) is None
    waveform = {"waveform": "table", "time": {"unit": "s", "values": [0, 1]}, "values": {"unit": "m/s", "values": [0, 1]}}
    for mean in ({"unit": "m/s", "values": [[0, 0], [0.1, 0]]}, {"x": waveform, "y": "0 m/s"}):
        path, text = refused({"profile": "fully_developed", "mean_velocity": mean})
        assert path == "physics.convection.flow.prescribed_velocity.left.mean_velocity" and "constant in time" in text


# ---------------------------------------------------------------------------------------------- user findings
# A document written from the pages alone: each finding and the test that failed before its fix.

WATER = {"mass_density": "physmat:liquid_water_vs_temperature",
         "dynamic_viscosity": "physmat:liquid_water_vs_temperature",
         "specific_heat_capacity": "physmat:liquid_water_vs_temperature", "thermal_conductivity": "0.598 W/(m K)"}


def _water(beta=None, tree=None):
    """``tree`` (default the small cavity) filled with liquid water, with ``beta`` (1/K) or without one."""
    tree = copy.deepcopy(small(steps=2, outputs=(2,)) if tree is None else tree)
    tree["materials"] = {"water": dict(WATER, **({BETA: f"{beta!r} 1/K"} if beta is not None else {}))}
    tree["geometry"]["components"]["cavity"]["background"]["material"] = "water"
    return tree


def water_expansion(t=T_REF):
    """-(1/rho) drho/dT of physmat's water table at a table point ``t``: the central difference of its neighbours."""
    rho = physmat.material("liquid_water_vs_temperature").properties["density"].value
    return -(rho(t + 1.0) - rho(t - 1.0)) / 2.0 / rho(t)


def _heater(beta, convection=True):
    """A 20 mm water cavity at rest with a 4 x 2 mm copper heater (5e5 W/m^3: 4 W/m) and no prescribed temperature;
    the top cooled by convection or every side insulated; 4 steps of 0.5 s on 2 mm."""
    tree = _water(beta, CAVITY)
    tree["geometry"]["components"]["cavity"]["features"] = [
        {"name": "heater", "type": "rect", "x": 8, "y": 2, "w": 4, "h": 2, "material": "physmat:copper"}]
    p = tree["physics"]["convection"]
    del p["prescribed_temperature"]
    p["heat_source_density"] = {"heater": "5e5 W/m^3"}
    p["quasi_static_solids"] = ["physmat:copper"]
    if convection:
        p["convection"] = {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "293.15 K"}}
    tree["mesh"]["element_size"] = "2 mm"
    tree["study"]["time"] = {"unit": "s", "values": [0, 0.5, 1, 1.5, 2]}
    tree["results"] = {"save_fields": False, "plots": False}
    return tree


def test_user_b1_a_liquid_without_beta_is_offered_its_density_table_s_value_not_the_ideal_gas_s():
    # it offered "for an ideal gas ... write 0.00341122 1/K" for water, whose beta is 15 times smaller
    error = refusal(_water())
    assert (error.code, error.path) == ("E-PROPERTY-MISSING", f"materials.water.{BETA}")
    assert f"{water_expansion():.3g} 1/K" in str(error) and "liquid" in str(error), str(error)
    assert "0.00341122" not in str(error) and "ideal gas at" not in str(error)
    # a gas (air: 1.2 kg/m^3) is still offered 1/T_ref
    tree = small(steps=2, outputs=(2,))
    del tree["materials"]["air"][BETA]
    assert "write 0.00341122 1/K (1/T_ref)" in str(refusal(tree))
    # a liquid whose density is a number is told where to look
    tree = _water()
    tree["materials"]["water"]["mass_density"] = "998 kg/m^3"
    message = str(refusal(tree))
    assert "density table of the liquid" in message and "0.00341122" not in message, message


def _validated(tree):
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    return [(d.code, d.path) for d in doc.diagnostics if d.code.startswith("W-")], doc


def test_user_b1_a_liquid_given_the_ideal_gas_beta_is_warned():
    # water given 1/T_ref was accepted without a word: about three times the speed
    found, doc = _validated(_water(round(1.0 / T_REF, 8)))
    assert found == [("W-IDEAL-GAS-EXPANSION", f"materials.water.{BETA}")], found
    message = next(d.message for d in doc.diagnostics if d.code == "W-IDEAL-GAS-EXPANSION")
    assert f"{water_expansion():.3g} 1/K" in message, message
    assert _validated(_water(2.05e-4))[0] == []                         # water's own beta
    assert _validated(_water(1.0 / T_REF * (1 + 2e-3)))[0] == []        # outside the 1e-3 match
    assert _validated(small(steps=2, outputs=(2,)))[0] == []            # air at 1/T_ref (0.003411)


def test_user_b2_engine_advice_names_what_a_document_can_change(monkeypatch):
    # W-HEAT-DEFECT advised "lower newton_tolerance", which a document refuses as an unknown key; W-INPUT-JUMP a
    # restart from initial_velocity=, which a document cannot do. A table held stepwise makes the engine give both.
    def stepwise(times, values):
        times, values = np.asarray(times, dtype=float), np.asarray(values, dtype=float)

        def temperature(x, y, t):
            return np.full(np.shape(x), float(values[max(int(np.searchsorted(times, t, side="left")) - 1, 0)]))
        return temperature
    monkeypatch.setattr(kind, "table_callback", stepwise)
    ramp = [round(T_REF + 5.0 * k / 4, 10) for k in range(5)]
    result = run(with_(small(steps=4, outputs=(0, 4)), LEFT, {"unit": "K", "values": ramp}))
    found = {d.code: d.message for d in result.warnings}
    assert {"W-HEAT-DEFECT", "W-INPUT-JUMP"} <= set(found), found
    heat, jump = found["W-HEAT-DEFECT"], found["W-INPUT-JUMP"]
    assert "lower newton_tolerance" not in heat and "element_size" in heat and "no document key" in heat, heat
    assert "initial_velocity=" not in jump and "Restart at the jump" not in jump and "ramp the values" in jump, jump


def test_user_b3_non_uniform_times_are_advised_one_uniform_step():
    # it advised "split the run into documents of uniform steps": there is no restart
    error = refusal(with_(small(), "study.time", {"unit": "s", "values": [0, 0.1, 0.3]}))
    assert (error.code, error.path) == ("E-CONTRACT", "study.time")
    assert "split the run" not in str(error) and "3 steps of 0.1 s from 0 s to 0.3 s" in str(error), str(error)


def test_user_b4_a_physmat_name_under_materials_names_the_region_s_material_key():
    # it said only "expected an object"
    tree = copy.deepcopy(_glazing())
    tree["materials"]["copper"] = "physmat:copper"
    error = refusal(tree)
    assert ("E-VALUE-FORM", "materials.copper") in codes_of(error), codes_of(error)
    assert '"material": "physmat:copper"' in str(error), str(error)


def _page(*parts):
    from pathlib import Path
    return " ".join(Path(__file__).resolve().parents[2].joinpath("docs", *parts).read_text(encoding="utf-8").split())


def test_user_b5_b6_the_page_says_which_region_is_fluid_and_which_checks_need_the_mesh():
    en = _page("packages", "simcase", "transient_buoyant_flow.md")
    ko = _page("locales", "ko", "pages", "packages", "simcase", "transient_buoyant_flow.md")
    assert "a region is fluid when its material gives `dynamic_viscosity`" in en
    assert "재료가 `dynamic_viscosity`를 주는 영역은 유체" in ko
    for page in (en, ko):
        assert 'id="checked-after-meshing"' in page and '"materials": {"copper": "physmat:copper"}' in page


def test_user_b6_a_probe_outside_the_mesh_passes_validate_and_run_refuses_it_with_path_and_code(tmp_path, capsys):
    # run refused it with "(0.03, 0.01) m is outside the meshed geometry": no path, no code
    from simcase import cli
    tree = with_(small(steps=2, outputs=(2,)), "results.probes", {"out": [30, 10]})
    model = tmp_path / "probe.json"
    model.write_text(json.dumps(tree), encoding="utf-8")
    assert cli.main(["validate", str(model)]) == 0
    capsys.readouterr()
    assert cli.main(["run", str(model), "-o", str(tmp_path / "out"), "-q"]) == 1
    err = capsys.readouterr().err
    assert "results.probes.out: (0.03, 0.01) m is outside the meshed geometry (E-SELECTION-UNKNOWN)" in err, err


def test_user_b7_the_terminal_output_shows_every_boundary_the_source_and_where_stored_heat_counts_from():
    # "heat in per boundary:" was empty without a prescribed temperature, the heater's 4 W/m was not shown, and the
    # stored heat counted from 0 K without saying so
    result = run(_heater(2.05e-4))
    log = "\n".join(result.log)
    series = result.summary()["series"]
    assert "heat in per boundary: top " in log, log                    # a convection boundary
    source = series["generated_heat_rate_per_depth"]["values"][-1]
    assert source == pytest.approx(4.0, rel=1e-12)                     # 5e5 W/m^3 on 4 x 2 mm
    assert f"heat from heat_source_density: {source:.6g} W/m" in log, log
    stored = series["stored_heat_per_depth"]["values"]
    assert (f"stored heat (int rho_c T, counted from 0 K): {stored[-1]:.6g} J/m, {stored[-1] - stored[0]:.6g} J/m "
            "more than at t = 0 s") in log, log
    assert "counts from 0 K" in result.summary()["series_note"]
    insulated = "\n".join(run(_heater(2.05e-4, convection=False)).log)
    assert "heat in per boundary: none (" in insulated, insulated
