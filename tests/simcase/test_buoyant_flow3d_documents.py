# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.buoyant3d: the registered criteria K1-K11 (registration v1 and its amendments 1 and 2), through
documents.

Thresholds, registered before the code: K1 bit for bit (SHA-256); K2 the chosen solver and its code, "gmres"
within 1e-7 of "direct"; K4 1e-9 (velocity, T - T_ref, heat rates); K5 1e-12; K11 1e-7 at 1e-6 K and, at
1e-10 K, the stated resolution at least the measured velocity error. Anything chosen after a result is labelled
post hoc. The meshes are the smallest that keep each criterion meaningful: the cube example at its own 6 mm
where the registration names it, and the same cube at 10 mm (n = 2) for the codes.
"""

import copy
import dataclasses
import hashlib
import re

import numpy as np
import pytest

import physmat
import simcase
from simcase import Document, examples
from simcase import buoyant3d as kind
from simcase.diagnostics import DocumentError

CUBE = examples.EXAMPLES["buoyant_cube3d"]
GLAZING = examples.EXAMPLES["buoyant_double_glazing3d"]
BETA = kind.BETA_KEY
P = "physics.convection"
SIDES = ("left", "right", "bottom", "top", "z0", "z1")
#: every warning text the engine is known to give, by its first words
ENGINE_PREFIXES = ("plain energy balance", "hydrostatic load", "inflow without temperature", "open boundary",
                   "non-Boussinesq", "rounding limits the resolution", "turbulence likely", "at rest above onset",
                   "thermal layer under-resolved", "temperature outside its data", "cells across", "rest between onsets")


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.fixture(scope="module", autouse=True)
def no_mesh_check():
    """The mesh check (results.mesh_check) has its own tests, test_buoyant_flow3d_document_checks.py; here it is
    left out, so that each run is the coupled solve these criteria judge, at its cost."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(kind, "_mesh_check", lambda doc, prep, result: None)
        yield


def sha(array):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(array, dtype=float)).tobytes()).hexdigest()


def refusal(tree, call=run):
    with pytest.raises(DocumentError) as error:
        call(tree)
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


def coarse(tree=CUBE):
    """The cube at 10 mm: n = 2 across it."""
    return with_(tree, "mesh.element_size", "10 mm")


def air(t=293.15):
    """Dry air at t from physmat's own tables: rho, mu, c_p."""
    m = physmat.material("dry_air_vs_temperature").properties
    return tuple(float(m[k].value(t)) for k in ("density", "dynamic_viscosity", "specific_heat"))


def constant_air(tree):
    """``tree`` with air's table values written as the constants the kind took at 293.15 K (SI, exact repr)."""
    rho, mu, cp = air()
    out = copy.deepcopy(tree)
    out["materials"]["air"] = {"mass_density": f"{rho!r} kg/m^3", "dynamic_viscosity": f"{mu!r} Pa s",
                               "volumetric_heat_capacity": f"{rho * cp!r} J/(m^3 K)",
                               "thermal_conductivity": "0.0257 W/(m K)", BETA: "0.003411 1/K",
                               "source": "physmat dry air at 293.15 K, written out (test value)"}
    return out


def shifted(tree, offset):
    """``tree`` with every temperature (reference and walls) raised by ``offset`` K."""
    out = copy.deepcopy(tree)
    p = out["physics"]["convection"]
    t_ref = float(p["reference_temperature"].split()[0])
    p["reference_temperature"] = f"{t_ref + offset!r} K"
    p["prescribed_temperature"] = {t: f"{float(v.split()[0]) + offset!r} K"
                                   for t, v in p["prescribed_temperature"].items()}
    return out


def misfit(a, b):
    """max |a - b| over max |b|."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), np.finfo(float).tiny))


@pytest.fixture(scope="module")
def cube():
    return run(CUBE)


@pytest.fixture(scope="module")
def glazing():
    return run(GLAZING)


@pytest.fixture(scope="module")
def coarse_run():
    return run(coarse())


#: the cube at 10 mm with gravity along -z (across the extrude route's layers): its plain balance is above 1e-2
DOWN_Z = ["0 m/s^2", "0 m/s^2", "-9.80665 m/s^2"]


@pytest.fixture(scope="module")
def coarse_z():
    return run(with_(coarse(), f"{P}.gravitational_acceleration", DOWN_Z))


def again(result):
    """``result`` with its diagnostics made again (under whatever map or rule is in force now)."""
    out = copy.copy(result)
    out.doc = result.doc.copy()
    out.add_warnings()
    return out


# ---------------------------------------------------------------------------------------------- K1 run = engine

def _engine_call(result, *, regions_k, fluid_k, t_ref, g, walls_t, beta):
    """solve_buoyant_flow_3d on the run's (split, tagged) mesh, with inputs the test writes itself."""
    from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
    rho, mu, cp = air(t_ref)
    mesh = result.prepared.mesh
    fluid = tuple(r for r in mesh.region_names if r == "air")
    return solve_buoyant_flow_3d(
        mesh, fluid_regions=fluid, mass_density={r: rho for r in fluid}, dynamic_viscosity={r: mu for r in fluid},
        isobaric_expansion_coefficient={r: beta for r in fluid},
        thermal_conductivity={r: regions_k.get(r, fluid_k) for r in mesh.region_names},
        volumetric_heat_capacity={r: (rho * cp if r in fluid else 0.0) for r in mesh.region_names},
        reference_temperature=t_ref, gravitational_acceleration=g,
        prescribed_velocity={t: (0.0, 0.0, 0.0) for t in SIDES}, traction=None, prescribed_temperature=walls_t,
        heat_source_density=None, inward_heat_flux=None, convection=None, body_force_density=None,
        stabilization="supg", continuation_steps=8, newton_iterations=30, solver="direct")


def _identical(result, direct):
    for name in ("velocity", "pressure", "temperature"):
        assert sha(getattr(result.engine, name)) == sha(getattr(direct, name)), name
    for name in ("reaction_heat_rate", "advective_heat_rate", "outward_prescribed_heat_rate"):
        assert sha(getattr(result.heat, name)) == sha(getattr(direct.heat, name)), name
    assert result.engine.continuation == direct.continuation


def test_k1_the_cube_example_equals_the_direct_engine_call_bit_for_bit(cube):
    direct = _engine_call(cube, regions_k={}, fluid_k=0.0257, t_ref=293.15, g=(0.0, -9.80665, 0.0),
                          walls_t={"left": 299.15, "right": 287.15}, beta=0.003411)
    _identical(cube, direct)
    s = cube.summary()
    print(f"K1 cube: {s['solver']['unknowns']} unknowns, Ra {s['rayleigh_number']['air']:.4g}, Nu "
          f"{s['nusselt_number']:.6f}, heat in {s['inward_heat_rate']['left']['value']:.9g} W, balance "
          f"{s['relative_energy_balance']:.2e} (plain {s['plain_energy_balance']:.2e}), {cube.timings['solve']:.1f} s")
    assert s["solver"]["name"] == "direct" and cube.timings["solve"] < 15.0
    assert abs(s["rayleigh_number"]["air"] / 1e4 - 1) < 0.01


def test_k1_the_double_glazing_example_equals_the_direct_engine_call_bit_for_bit(glazing):
    pane = physmat.material("fused_silica").properties["thermal_conductivity"]
    direct = _engine_call(glazing, regions_k={"physmat:fused_silica": float(pane.value)}, fluid_k=0.0257,
                          t_ref=283.15, g=(0.0, -9.80665, 0.0), walls_t={"z0": 293.15, "z1": 273.15},
                          beta=0.003532)
    _identical(glazing, direct)
    s = glazing.summary()
    print(f"K1 glazing: parts {[p['enclosed'] for p in s['fluid_parts']]}, heat in "
          f"{s['inward_heat_rate']['z0']['value']:.9g} W, out {s['inward_heat_rate']['z1']['value']:.9g} W, Nu "
          f"{s['nusselt_number']:.6f}, balance {s['relative_energy_balance']:.2e} (plain "
          f"{s['plain_energy_balance']:.2e})")
    assert [p["enclosed"] for p in s["fluid_parts"]] == [True, True]


def k1_energy_balance_row(coarse_run):
    """The W-ENERGY-BALANCE row of K1's corpus: the cube at 10 mm with gravity along -z, whose published balance (with the
    -int rho_c T div u term) is at round-off while the plain balance, without it, is above 1e-2. The engine warns
    the plain balance ("plain energy balance:"), which the kind gives as W-ENERGY-BALANCE at mesh.element_size; the
    kind's own check of the published balance stays silent, so the code comes exactly once."""
    result = again(coarse_run)
    e = result.engine
    print(f"K1 energy row: relative_energy_balance {e.relative_energy_balance:.2e}, plain_energy_balance "
          f"{e.plain_energy_balance:.2e}")
    assert e.relative_energy_balance <= kind.ENERGY_BALANCE_LIMIT < e.plain_energy_balance
    found = [d for d in result.warnings if d.code == "W-ENERGY-BALANCE"]
    assert [(d.path, d.message.split(":")[0]) for d in found] == [("mesh.element_size", "plain energy balance")], found
    return result


def test_k1_the_energy_balance_code_reads_the_published_balance(coarse_z):
    k1_energy_balance_row(coarse_z)


# ---------------------------------------------------------------------------------------------- K2 the solver

def test_k2_the_solver_is_chosen_by_size_just_below_and_just_above_the_direct_limit():
    assert kind.DIRECT_LIMIT == __import__("galerkin.buoyant_flow3d", fromlist=["x"]).MAX_DIRECT_UNKNOWNS
    # the nearest counts the cube's element_size gives on either side of the limit (2.085 to 2.1 mm give 49,307
    # unknowns, 2.0 to 2.08 mm 99,695)
    below = kind.check_buoyant3d(with_(CUBE, "mesh.element_size", "2.1 mm"))
    doc = Document.from_dict(with_(CUBE, "mesh.element_size", "2 mm"))
    doc.validate()
    above = kind.check_buoyant3d(doc)
    print(f"K2: {below['unknowns']:,} unknowns at 2.1 mm -> {below['solver']}; {above['unknowns']:,} at 2 mm -> "
          f"{above['solver']} (direct limit {kind.DIRECT_LIMIT:,})")
    assert below["unknowns"] <= kind.DIRECT_LIMIT < above["unknowns"]
    assert below["solver"] == "direct" and above["solver"] == "gmres"
    notes = [(d.code, d.path, d.message) for d in doc.diagnostics if d.code == "I-ITERATIVE-SOLVE"]
    assert len(notes) == 1 and notes[0][1] == "mesh.element_size", notes
    assert f"{above['unknowns']:,}" in notes[0][2] and f"{kind.DIRECT_LIMIT:,}" in notes[0][2]


def test_k2_without_pyamg_above_the_direct_limit_is_refused_with_the_install_hint(monkeypatch):
    monkeypatch.setattr(kind, "pyamg_available", lambda: False)
    error = refusal(with_(CUBE, "mesh.element_size", "1.9 mm"), kind.check_buoyant3d)
    assert (error.code, error.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert "install galerkin[amg]" in str(error) and "use a larger mesh.element_size" in str(error)


def test_k2_above_the_iterative_limit_is_refused(monkeypatch):
    from galerkin import buoyant_flow3d as bf
    monkeypatch.setattr(bf, "MAX_ITERATIVE_UNKNOWNS", 50_000)
    error = refusal(with_(CUBE, "mesh.element_size", "1.9 mm"), kind.check_buoyant3d)
    assert (error.code, error.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert "50,000" in str(error) and "use a larger mesh.element_size" in str(error).lower()


def _gmres_against_direct(direct, monkeypatch):
    monkeypatch.setattr(kind, "DIRECT_LIMIT", 0)
    tree = copy.deepcopy(direct.doc.data)
    result = run(tree)
    worst = {name: misfit(getattr(result.engine, name), getattr(direct.engine, name))
             for name in ("velocity", "pressure", "temperature")}
    s = result.summary()
    print(f"K2 gmres at {tree['mesh']['element_size']}: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items())
          + f"; {s['gmres']}")
    assert s["solver"]["name"] == "gmres" and "I-ITERATIVE-SOLVE" in s["warnings"]
    assert s["gmres"]["mean_iterations"] > 0 and s["gmres"]["stalled_linear_solves"] == 0
    assert max(worst.values()) <= 1e-7, worst


def test_k2_light_gmres_agrees_with_direct_at_n_2(coarse_run, monkeypatch):
    _gmres_against_direct(coarse_run, monkeypatch)


@pytest.mark.slow
def test_k2_registered_gmres_agrees_with_direct_at_n_6(monkeypatch):
    direct = run(with_(CUBE, "mesh.element_size", f"{20 / 6!r} mm"))
    _gmres_against_direct(direct, monkeypatch)


# ---------------------------------------------------------------------------------------------- K3 warning codes

def _forced_runs():
    """One run per engine warning, each forced by its case or a hook on the engine's own threshold: ``[(prefix,
    result)]``."""
    from galerkin import buoyant_flow3d as bf
    out = []
    with pytest.MonkeyPatch.context() as mp:            # a face left open: the kind's refusal of it skipped
        mp.setattr(kind, "_refuse_unnamed_fluid_borders", lambda *a: None)
        out.append(("open boundary", run(with_(coarse(), f"{P}.flow.prescribed_velocity.top", None))))
    tree = with_(coarse(), f"materials.air.{BETA}", {"value": "0.05 1/K", "accept": {"W-MAGNITUDE": "test"}})
    out.append(("non-Boussinesq", run(with_(tree, f"{P}.gravitational_acceleration",
                                            ["0 m/s^2", "-0.01 m/s^2", "0 m/s^2"]))))
    # 3e-10 K at 593 K: eps T0 / dT 4.4e-4, below the engine's refusal at 1e-3
    out.append(("rounding limits the resolution", run(shifted(_walls(constant_air(coarse()), 3e-10), 300.0))))
    # the cube at 10 mm: wall cells up to 6.25 mm against the calibrated 2.6674 times its 2 mm layer (a case, no hook)
    out.append(("thermal layer under-resolved", run(coarse())))
    with pytest.MonkeyPatch.context() as mp:            # the engine's threshold lowered below the cube's 1e4,
        mp.setattr(bf, "TURBULENT_RAYLEIGH", 1e3)
        mp.setattr(bf, "HYDROSTATIC_RATIO", 0.0)        # and its hydrostatic-load threshold to zero
        mp.setattr(bf, "PLAIN_BALANCE_WARN", 0.0)       # and its plain-balance threshold to zero
        hooked = run(coarse())
    out += [("turbulence likely", hooked), ("hydrostatic load", hooked), ("plain energy balance", hooked)]
    # an open top without a temperature: fluid enters there (the engine's warning, from the converged state)
    tree = with_(coarse(), f"{P}.flow.prescribed_velocity.top", None)
    out.append(("inflow without temperature", run(with_(tree, f"{P}.flow.traction", {"top": ["0 Pa"] * 3}))))
    # held beside a face cooled at h = 500: the corner takes the temperature below the coldest datum
    tree = with_(coarse(), f"{P}.prescribed_temperature", {"left": "303.15 K"})
    out.append(("temperature outside its data", run(with_(tree, f"{P}.convection", {"top": {
        "heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "288.15 K"}}))))
    # one cell across the 20 mm between the held walls
    out.append(("cells across", run(with_(CUBE, "mesh.element_size", "20 mm"))))
    # heated from below at n = 3 (at n = 2 Taylor-Hood's spurious flow carries 1.3 % more than conduction)
    out.append(("at rest above onset", run(with_(with_(CUBE, "mesh.element_size", f"{20 / 3!r} mm"),
                                                  f"{P}.prescribed_temperature",
                                                  {"bottom": "299.15 K", "top": "287.15 K"}))))
    # a box of unequal widths, 20 x 20 x 10 mm, heated from below at Ra 4000: between the square boxes of its
    # widths (3393 and 17181) and below its own mesh's onset (about 5300)
    tree = with_(with_(CUBE, "mesh.element_size", "5.0 mm"), "geometry.components.cube.domain.zmax", 10)
    tree["geometry"]["components"]["cube"]["features"][0]["layers"][0]["thickness"] = 10
    out.append(("rest between onsets", run(with_(tree, f"{P}.prescribed_temperature",
                                                 {"bottom": "295.55 K", "top": "290.75 K"}))))
    return out


@pytest.fixture(scope="module")
def forced():
    return _forced_runs()


#: the code and path each engine warning becomes
EXPECTED = {"plain energy balance": ("W-ENERGY-BALANCE", "mesh.element_size"),
            "hydrostatic load": ("W-HYDROSTATIC-LOAD", f"{P}.flow"),
            "inflow without temperature": ("W-BACKFLOW-TEMPERATURE", f"{P}.flow"),
            "open boundary": ("W-OPEN-BOUNDARY", f"{P}.flow"),
            "non-Boussinesq": ("W-NON-BOUSSINESQ", f"{P}.reference_temperature"),
            "rounding limits the resolution": ("W-ROUNDING-RESOLUTION", f"{P}.prescribed_temperature"),
            "turbulence likely": ("W-TURBULENCE-LIKELY", f"{P}.gravitational_acceleration"),
            "at rest above onset": ("W-REST-ABOVE-ONSET", f"{P}.flow"),
            "thermal layer under-resolved": ("W-THERMAL-LAYER", "mesh.element_size"),
            "temperature outside its data": ("W-TEMPERATURE-OUTSIDE-DATA", "mesh.element_size"),
            "cells across": ("W-CELLS-ACROSS", "mesh.element_size"),
            "rest between onsets": ("I-REST-BETWEEN-ONSETS", f"{P}.flow")}


def k3_check(forced):
    assert {prefix for prefix, _r in forced} == set(ENGINE_PREFIXES) == set(EXPECTED)
    for prefix, result in forced:
        assert any(w.startswith(prefix) for w in result.engine.warnings), (prefix, result.engine.warnings)
        result.add_warnings()                         # under the current map
        found = [(d.code, d.path) for d in result.warnings if d.code.startswith(("W-", "I-REST"))]
        assert EXPECTED[prefix] in found, (prefix, found)
        assert "W-BUOYANT-ENGINE" not in [code for code, _p in found], (prefix, found)


def test_k3_every_engine_warning_has_its_own_code_at_its_path(forced):
    k3_check(forced)
    rest = dict(forced)["at rest above onset"]
    (text,) = [d.message for d in rest.warnings if d.code == "W-REST-ABOVE-ONSET"]
    assert "A document has no initial state" in text and "solve_buoyant_flow_3d" in text, text
    assert "pass that result as initial=" not in text


def test_k3_an_unknown_engine_warning_is_the_general_diagnostic_never_dropped(cube):
    assert kind.warning_code("a warning the engine may add later") == "W-BUOYANT-ENGINE"
    result = copy.copy(cube)
    result.doc = cube.doc.copy()
    result.engine = dataclasses.replace(cube.engine, warnings=("a warning the engine may add later",))
    result.add_warnings()
    found = [(d.code, d.path, d.message) for d in result.warnings if d.code.startswith("W-")]
    assert found == [("W-BUOYANT-ENGINE", P, "a warning the engine may add later")], found


# ---------------------------------------------------------------------------------------------- K4 Kelvin

def k4(cube):
    """The cube at T + 300 K in every temperature against ``cube`` (its run at the same mesh); the table values
    written as the constants the run took, so that only the temperature level changes."""
    base_tree = constant_air(cube.doc.data)
    base = kind.prepare((lambda d: (d.validate(), d)[1])(Document.from_dict(copy.deepcopy(base_tree))))
    for key in ("mass_density", "dynamic_viscosity", "volumetric_heat_capacity", "thermal_conductivity", BETA):
        assert base.kwargs[key] == cube.prepared.kwargs[key], key   # so the constants' run is the cube's own
    hot = run(shifted(base_tree, 300.0))
    worst = {"velocity": misfit(hot.engine.velocity, cube.engine.velocity),
             "T - T_ref": misfit(np.asarray(hot.engine.temperature) - 593.15,
                                 np.asarray(cube.engine.temperature) - 293.15),
             "heat rates": max(abs(hot.heat_by_tag()[t] / cube.heat_by_tag()[t] - 1) for t in ("left", "right"))}
    print(f"K4 at {cube.doc.data['mesh']['element_size']}: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-9, worst
    assert [d.code for d in hot.warnings] == [d.code for d in cube.warnings]


def test_k4_light_the_cube_at_300_k_more_is_the_same_flow_at_n_2(coarse_run):
    k4(coarse_run)


@pytest.mark.slow
def test_k4_the_cube_example_at_300_k_more_is_the_same_flow(cube):
    k4(cube)


# ---------------------------------------------------------------------------------------------- K5 Nusselt

def k5_side_heated(result):
    """Nu equal to Q L / (k A dT) from the engine's own reaction heat rates on the hot plane."""
    from galerkin import QuadraticMesh3D
    e = result.engine
    mesh = e.mesh
    dofs = np.unique(QuadraticMesh3D(mesh).lift_faces(np.asarray(mesh.tagged_faces["left"])))
    q = float(np.asarray(e.heat.reaction_heat_rate)[dofs].sum())
    expected = q * 0.02 / (0.0257 * 0.02 * 0.02 * 12.0)
    s = result.summary()
    print(f"K5: Nu {s['nusselt_number']:.15g}, engine-derived {expected:.15g}")
    assert "nusselt_number_note" not in s
    assert abs(s["nusselt_number"] - expected) <= 1e-12 * expected


def k5_left_out(tree, words):
    s = run(tree).summary()
    assert "nusselt_number" not in s, s.get("nusselt_number")
    assert words in s["nusselt_number_note"], s["nusselt_number_note"]
    return s["nusselt_number_note"]


#: a third heated face: 1 W/m^2 into the top, about 3 % of the heat through the cube
THIRD_FACE = with_(coarse(), f"{P}.inward_heat_flux", {"top": "1 W/m^2"})
CONVECTION_ONLY = with_(with_(coarse(), f"{P}.prescribed_temperature", None), f"{P}.convection",
                        {"left": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "299.15 K"},
                         "right": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "287.15 K"}})


def test_k5_the_nusselt_number_of_the_side_heated_cube(cube):
    k5_side_heated(cube)


def test_k5_left_out_with_a_third_heated_face_and_with_convection_only():
    print("K5 notes: " + k5_left_out(THIRD_FACE, "heat enters or leaves elsewhere") + " | "
          + k5_left_out(CONVECTION_ONLY, "exactly two prescribed-temperature boundaries"))


# ---------------------------------------------------------------------------------------------- K6 refusals

def _interface_selection():
    tree = copy.deepcopy(coarse())
    comp = tree["geometry"]["components"]["cube"]
    comp["background"] = {"material": "air"}
    del comp["features"]
    comp["selections"] = {"interface": {"boundary": "domain.x0"}}
    p = tree["physics"]["convection"]
    p["flow"]["prescribed_velocity"] = {t: ["0 m/s"] * 3 for t in ("x0", "x1", "y0", "y1", "z0", "z1")}
    p["prescribed_temperature"] = {"x0": "299.15 K", "x1": "287.15 K"}
    return tree


def _two_dimensional():
    return with_(examples.EXAMPLES["buoyant_cavity"], f"{P}.type", "thermal.buoyant3d")


@pytest.mark.parametrize("path, value, code, where, text", [
    (f"{P}.reference_temperature", None, "E-KEY-MISSING", f"{P}.reference_temperature", "reference_temperature"),
    (f"{P}.gravitational_acceleration", None, "E-KEY-MISSING", f"{P}.gravitational_acceleration",
     "gravitational_acceleration"),
    (f"{P}.gravitational_acceleration", ["0 m/s^2", "-9.8 m/s^2"], "E-VALUE-FORM", f"{P}.gravitational_acceleration",
     "[x, y, z]"),
    (f"{P}.flow.prescribed_velocity", None, "E-KEY-MISSING", f"{P}.flow.prescribed_velocity", "prescribed_velocity"),
    ("mesh.element_size", None, "E-KEY-MISSING", "mesh.element_size", "element_size"),
    ("materials.air.mass_density", None, "E-PROPERTY-MISSING", "materials.air.mass_density", "mass_density"),
    (f"materials.air.{BETA}", None, "E-PROPERTY-MISSING", f"materials.air.{BETA}", "write 0.00341122 1/K"),
    (f"materials.air.{BETA}", "physmat:dry_air_vs_temperature", "E-CONTRACT", f"materials.air.{BETA}", ""),
    ("materials.air.volumetric_heat_capacity", "1200 J/(m^3 K)", "E-CONTRACT",
     "materials.air.specific_heat_capacity", "not both"),
    ("materials.air.specific_heat_capacity", None, "E-PROPERTY-MISSING", "materials.air.volumetric_heat_capacity",
     "specific_heat_capacity"),
    ("materials.air.linear_expansion_coefficient", "3e-3 1/K", "E-CONTRACT",
     "materials.air.linear_expansion_coefficient", BETA),
    ("materials.air.volumetric_expansion_coefficient", "3e-3 1/K", "E-CONTRACT",
     "materials.air.volumetric_expansion_coefficient", BETA),
    (f"{P}.element_order", 2, "E-CONTRACT", f"{P}.element_order", "P2"),
    (f"{P}.flow.model", "flow.stokes3d", "E-CONTRACT", f"{P}.flow.model", "Boussinesq"),
    (f"{P}.radiation", {}, "E-CONTRACT", f"{P}.radiation", "radiation"),
    (f"{P}.enclosure_radiation", {}, "E-CONTRACT", f"{P}.enclosure_radiation", "radiation"),
    (f"{P}.natural_convection", {}, "E-CONTRACT", f"{P}.natural_convection", "natural convection"),
    (f"{P}.turbulence", {}, "E-CONTRACT", f"{P}.turbulence", "laminar"),
    (f"{P}.initial_temperature", "300 K", "E-CONTRACT", f"{P}.initial_temperature", "steady"),
    (f"{P}.load_step_count", 0, "E-DOMAIN", f"{P}.load_step_count", ">= 1"),
    ("results.plots", True, "E-CONTRACT", "results.plots", "headless"),
    ("study", {"type": "sweep", "parameter": "x", "values": [1]}, None, "study", ""),
])
def test_k6_refusals_by_name(path, value, code, where, text):
    error = refusal(with_(coarse(), path, value))
    found = codes_of(error)
    if code is None:                          # a study other than single: refused at the study, whatever the code
        assert any(p.startswith(where) for _c, p in found), (found, str(error))
        return
    assert any(c == code and p == where for c, p in found), (found, str(error))
    assert text in str(error) or text in " ".join(getattr(d, "message", "") for d in getattr(error, "diagnostics", ()))


def test_k6_a_2d_component_and_an_interface_boundary_are_refused():
    error = refusal(_two_dimensional())
    assert any(p == "geometry.components.cavity.dimension" for _c, p in codes_of(error)), codes_of(error)
    error = refusal(_interface_selection())
    assert ("E-CONTRACT", "geometry") in codes_of(error) and "'interface'" in str(error), codes_of(error)


def test_k6_a_fluid_border_without_a_flow_condition_is_refused_naming_it():
    error = refusal(with_(coarse(), f"{P}.flow.prescribed_velocity.top", None))
    assert ("E-KEY-MISSING", f"{P}.flow.prescribed_velocity") in codes_of(error), codes_of(error)
    assert "'top'" in str(error) and "traction" in str(error)


def test_k6_adjacent_walls_at_different_temperatures_are_refused():
    error = refusal(with_(coarse(), f"{P}.prescribed_temperature", {"left": "299.15 K", "bottom": "287.15 K"}))
    assert ("E-CONTRACT", f"{P}.prescribed_temperature.bottom") in codes_of(error), codes_of(error)
    assert "conflicting corner temperatures" in str(error)


def test_k6_a_gas_without_dynamic_viscosity_is_refused_not_solved_as_a_solid():
    tree = with_(coarse(), "materials.air.dynamic_viscosity", None)
    tree["materials"]["air"]["thermal_conductivity"] = "0.0257 W/(m K)"
    error = refusal(tree)
    assert any(c == "E-PROPERTY-MISSING" for c, _p in codes_of(error)), codes_of(error)


# ---------------------------------------------------------------------------------------------- K7 continuation

def test_k7_a_ramped_gravity_is_an_info_diagnostic_with_its_steps():
    # ten times the cube's gravity (Ra 1e5) along -z does not converge at full gravity at once at n = 2; three steps
    tree = with_(coarse(), f"{P}.gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-98.0665 m/s^2"])
    tree = with_(tree, f"{P}.load_step_count", 3)
    result = run(tree)
    e = result.engine
    print(f"K7 ramp: {e.continuation}")
    assert len(e.continuation) > 1 and all(len(step) == 5 for step in e.continuation)
    (note,) = [d for d in result.warnings if d.code == "I-CONTINUATION"]
    assert note.path == f"{P}.load_step_count"
    for f, n, r, _ok, _s in e.continuation:
        assert f"{f:g} g: {n} iterations, residual {r:.2e}" in note.message
    steps = result.summary()["continuation"]
    assert [list(s) for s in zip(*[(c["fraction_of_gravity"], c["iterations"], c["residual"], c["converged"],
                                    c["stalled_linear_solves"]) for c in steps])] == [list(c) for c in
                                                                                        zip(*e.continuation)]


@pytest.fixture
def gmres_stall(monkeypatch):
    from galerkin import buoyant_flow3d as bf
    monkeypatch.setattr(kind, "DIRECT_LIMIT", 0)

    def stall_at(n):
        monkeypatch.setitem(bf.KRYLOV_INJECT, "stall_at", n)
    return stall_at


def test_k7_a_stalled_linear_solve_shows_in_the_steps(gmres_stall, coarse_run):
    gmres_stall(1)                                      # the full-gravity attempt's first linear solve
    result = run(with_(coarse(), f"{P}.load_step_count", 2))
    honest = coarse_run
    e = result.engine
    print(f"K7 stall: {e.continuation}")
    assert e.continuation[0][3] is False and e.continuation[0][4] == 1 and e.continuation[-1][3]
    (note,) = [d for d in result.warnings if d.code == "I-CONTINUATION"]
    assert "1 stalled linear solve(s)" in note.message
    assert result.summary()["continuation"][0]["stalled_linear_solves"] == 1
    assert misfit(e.velocity, honest.engine.velocity) <= 1e-7


def test_k7_a_stopped_continuation_carries_the_stall_count(gmres_stall):
    gmres_stall(1)
    error = refusal(with_(coarse(), f"{P}.load_step_count", 1))
    assert (error.code, error.path) == ("E-CONTINUATION-STOPPED", f"{P}.load_step_count")
    assert error.stalls == 1 and len(error.steps) == 1 and error.steps[0][4] == 1 and error.fraction == 0.0
    assert "1 stalled linear solve(s)" in str(error)
    # amendment 1, item 3: the system fits the direct solve, and the refusal says so; it never switches solver
    assert "the direct solve would fit this size" in str(error) and "larger mesh.element_size" in str(error)


def test_k7_a_stopped_direct_continuation_is_the_2d_refusal():
    error = refusal(with_(with_(coarse(), f"{P}.load_step_count", 1), f"{P}.iteration_limit", 2))
    assert (error.code, error.path) == ("E-CONTINUATION-STOPPED", f"{P}.load_step_count")
    assert error.fraction == 0.0 and error.residual > 1e-10 and error.stalls == 0 and len(error.steps) == 1
    assert "largest fraction of g reached is 0" in str(error) and "stalled" not in str(error)


def _engine_refusal(shortfall):
    """The engine's convergence error as it words a state whose residual is met but which is not accepted."""
    from galerkin import buoyant_flow3d as bf
    return bf.BuoyantFlow3DConvergenceError(
        f"Newton did not reach the normalized residual {bf.TOLERANCE:g} at full gravity: the largest fraction of g "
        f"reached is 0, the last residual 1.000e-11 after 30 iterations at 1 g (1 attempt(s), continuation_steps 1); "
        f"{shortfall}; raise continuation_steps or newton_iterations, start from a solution at lower gravity "
        "(initial=...), or the flow may have no steady solution here", 0.0, 1e-11, [(1.0, 30, 1e-11, False, 0)])


def test_k7_the_engine_s_refusals_of_an_unconverged_state_are_e_continuation_stopped():
    """The final engine's two refusals of a state whose residual is met: "the velocity or the temperature is not
    converged" (either solver) and, with "gmres", "the error estimate's iterative solve did not converge", whose
    advice to use solver="direct" a document follows by its size."""
    import types
    from galerkin._buoyant_flow_stop import Settled
    unsettled = Settled.shortfall.fget(types.SimpleNamespace(smallest=2e-3))
    assert unsettled.startswith("the normalized residual is met but the velocity or the temperature is not converged")
    stalled = ("the normalized residual is met but the error estimate's iterative solve did not converge (stall), so "
               "the velocity and the temperature are not known to be converged; use solver=\"direct\" or start from "
               "a solution at a lower Rayleigh number (initial=...)")
    for solver, unknowns, shortfall in (("direct", 4_553, unsettled), ("gmres", 99_695, unsettled),
                                        ("gmres", 99_695, stalled)):
        prep = types.SimpleNamespace(solver=solver, unknowns=unknowns)
        with pytest.raises(DocumentError) as caught:
            kind.continuation_refusal(_engine_refusal(shortfall), P, prep)
        error = caught.value
        assert (error.code, error.path, error.stalls) == ("E-CONTINUATION-STOPPED", f"{P}.load_step_count", 0)
        assert shortfall in str(error) and "raise load_step_count or iteration_limit" in str(error)
        assert ("a document has no solver key" in str(error)) == (shortfall is stalled), str(error)
        assert "the direct solve would fit" not in str(error)        # no stalled Newton solve, and above the limit


# ---------------------------------------------------------------------------------------------- K8 injections

def test_k8a_a_prefix_map_with_one_entry_removed_is_caught_by_k3(forced, monkeypatch):
    for removed in kind.WARNING_CODES:
        monkeypatch.setattr(kind, "WARNING_CODES", tuple(e for e in kind.WARNING_CODES if e != removed))
        with pytest.raises(AssertionError):
            k3_check(forced)
        monkeypatch.undo()
    k3_check(forced)                                  # restored


def test_k8b_the_energy_balance_code_reading_the_plain_balance_is_caught_by_k1(coarse_z, monkeypatch):
    original = kind.Buoyant3DRunResult.add_warnings

    def plain(self):
        engine = self.engine
        self.engine = dataclasses.replace(engine, relative_energy_balance=engine.plain_energy_balance)
        try:
            original(self)
        finally:
            self.engine = engine
    monkeypatch.setattr(kind.Buoyant3DRunResult, "add_warnings", plain)
    with pytest.raises(AssertionError):
        k1_energy_balance_row(coarse_z)


def test_k8c_the_nusselt_rule_without_its_share_test_is_caught_by_k5(monkeypatch):
    monkeypatch.setattr(kind, "NUSSELT_SHARE", 0.0)
    with pytest.raises(AssertionError):
        k5_left_out(THIRD_FACE, "heat enters or leaves elsewhere")


# ---------------------------------------------------------------------------------------------- K10 examples

def test_k10_the_examples_are_their_json_files():
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    for name in ("buoyant_cube3d", "buoyant_double_glazing3d"):
        assert json.loads((root / f"{name}.json").read_text(encoding="utf-8")) == examples.EXAMPLES[name], name


def test_k10_the_page_names_the_codes_and_the_direct_limit():
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    for page in ("docs/packages/simcase/buoyant_flow3d.md", "docs/locales/ko/pages/packages/simcase/buoyant_flow3d.md"):
        text = (root / page).read_text(encoding="utf-8")
        for code in [c for _p, c in kind.WARNING_CODES] + ["W-BUOYANT-ENGINE", "I-ITERATIVE-SOLVE",
                                                           "E-CONTINUATION-STOPPED", "E-MESH-COUNT"]:
            assert f"`{code}`" in text, (page, code)
        assert "stopped_at_rounding" in text and f"{kind.DIRECT_LIMIT:,}" in text, page


# ---------------------------------------------------------------------------------------------- K11 rounding

def _walls(tree, difference):
    """``tree`` with the walls at T_ref +- difference / 2."""
    out = copy.deepcopy(tree)
    p = out["physics"]["convection"]
    t_ref = float(p["reference_temperature"].split()[0])
    p["prescribed_temperature"] = {"left": f"{t_ref + difference / 2!r} K", "right": f"{t_ref - difference / 2!r} K"}
    return out


def _at_zero(result):
    """The engine on the run's mesh and arguments with every temperature measured from T_ref (the same
    differences, at a level of 0 K: a document refuses 0 K)."""
    from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
    kwargs = dict(result.prepared.kwargs)
    t_ref = kwargs["reference_temperature"]
    kwargs["reference_temperature"] = 0.0
    kwargs["prescribed_temperature"] = {t: v - t_ref for t, v in kwargs["prescribed_temperature"].items()}
    return solve_buoyant_flow_3d(result.prepared.mesh, **kwargs)


def _stated_resolution(text):
    """The velocity error the rounding warning states ("at least about ..."), as a number."""
    return float(re.search(r"at least about (?:eps T0 / dT = )?([0-9.]+e[+-][0-9]+)", text).group(1))


def _w_codes(result):
    return sorted({d.code for d in result.warnings if d.code.startswith("W-")})


def test_k11_rounding_at_1e_6_and_1e_10_k_on_a_300_k_level():
    """Registered: 1e-6 K within 1e-7 with no warning beyond the 2D ones; 1e-10 K warned, the stated resolution at
    least the measured error. At 593 K the engine now refuses 1e-10 K (eps T0 / dT 1.3e-3, above its limit 1e-3):
    that row is registered, not met, and held at its refusal; 3e-10 K (4.4e-4) is the post hoc warned row."""
    result = run(shifted(_walls(constant_air(coarse()), 1e-6), 300.0))
    zero = _at_zero(result)
    error = misfit(result.engine.velocity, zero.velocity)
    print(f"K11 1e-06 K: velocity misfit {error:.2e} against 0 K; codes {_w_codes(result)} (0 K: "
          f"{sorted({kind.warning_code(w) for w in zero.warnings})}); stopped_at_rounding "
          f"{result.engine.stopped_at_rounding}")
    assert error <= 1e-7
    assert "W-ROUNDING-RESOLUTION" not in _w_codes(result)
    assert _w_codes(result) == sorted({kind.warning_code(w) for w in zero.warnings})   # the same as at 0 K
    error = refusal(shifted(_walls(constant_air(coarse()), 1e-10), 300.0))
    resolved = float(re.search(r"eps T0 / dT = ([0-9.]+e[+-][0-9]+)", str(error)).group(1))
    print(f"K11 1e-10 K: refused, {error.code} at {error.path}, eps T0 / dT {resolved:.1e}")
    assert (error.code, error.path) == ("E-CONTRACT", f"{P}.prescribed_temperature")
    assert "rounding refuses this solve" in str(error) and 1.2e-3 <= resolved <= 1.4e-3    # registered, not met
    result = run(shifted(_walls(constant_air(coarse()), 3e-10), 300.0))
    zero = _at_zero(result)
    error = misfit(result.engine.velocity, zero.velocity)
    found = [d for d in result.warnings if d.code == "W-ROUNDING-RESOLUTION"]
    assert [d.path for d in found] == [f"{P}.prescribed_temperature"]
    stated = _stated_resolution(found[0].message)
    print(f"K11 3e-10 K (post hoc): stated {stated:.1e}, measured {error:.2e}")
    assert stated >= error


def test_k3_fluid_entering_without_a_temperature_is_refused_by_strict_after_the_run(forced, tmp_path, capsys):
    """The engine's "inflow without temperature" is W-BACKFLOW-TEMPERATURE, raised after the solve: ``run --strict``
    writes the results and exits 3, naming it."""
    import json
    from simcase import cli
    inflow = dict(forced)["inflow without temperature"]
    path = tmp_path / "open_top.json"
    path.write_text(json.dumps(inflow.doc.data), encoding="utf-8")
    capsys.readouterr()
    assert cli.main(["run", str(path), "-q", "--strict", "-o", str(tmp_path / "strict")]) == 3
    assert "W-BACKFLOW-TEMPERATURE" in capsys.readouterr().err
    assert (tmp_path / "strict" / "summary.json").exists()
