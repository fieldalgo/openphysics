# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``model`` and ``load_cases`` keys of ``mechanics.plasticity3d``: Chaboche and Drucker-Prager plasticity, and loads
with a path of their own.

The laws themselves are tested in galerkin. Checks registered before the implementation (2026-12-23), by their names in the
documentation: D1 and D10 (a document equals the direct engine call, SHA-256), D2 (``model`` j2 is no ``model``), D3 (one
load case is the plain path), D4 and D11 (refusals before the mesh, by path), D5 (units), D6 (closed forms), D8 (saved
files), D9 (the examples).
"""
import copy
from decimal import Decimal
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d  # noqa: E402
from galerkin.drucker_prager3d import solve_drucker_prager_3d  # noqa: E402
from galerkin.plasticity3d import solve_j2_plasticity_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_plasticity3d, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, plasticity3d_supports, run, solve_plasticity3d)
from simcase.examples import EXAMPLES  # noqa: E402

BAR = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase" / "plasticity_bar_cycle.json")
                 .read_text(encoding="utf-8"))
AREA = 0.010 * 0.010
#: 30 degrees is the double nearest to pi/6, which math.pi / 6 is not
PI = Decimal("3.14159265358979323846264338327950288")
ROLLERS = {"left": 0, "bottom": 1, "z0": 2}
CHABOCHE = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
            "back_stresses": [{"modulus": "60 GPa", "recovery": 400}, {"modulus": "5 GPa", "recovery": 0}],
            "isotropic_saturation_stress": "80 MPa", "isotropic_saturation_rate": 8}
SOIL = {"youngs_modulus": "50 MPa", "poisson_ratio": 0.3, "friction_angle": "30 deg", "dilation_angle": "10 deg",
        "cohesion": "20 kPa", "cohesion_hardening_modulus": "100 kPa"}
FACTORS = [0.5, 1.0, 0.0, -1.0]
#: the pull along x, the pressure on the top face and the weight, each on its own path
CASES = {"pull": {"prescribed_displacement": {"right": {"x": "0.1 mm"}}, "load_factors": [0.5, 1, 1]},
         "press": {"gauge_pressure": {"top": "5 MPa"}, "traction": {"z1": ["1 MPa", "0 MPa", "2 MPa"]},
                   "body_force_density": ["0 N/m^3", "0 N/m^3", "-1e6 N/m^3"], "load_factors": [0, 0, 1]}}


def bar(model=None, material=None, **physics):
    """The bar of the J2 example with another model, material or physics keys (None takes a key out)."""
    data = copy.deepcopy(BAR)
    entry = data["physics"]["cycle"]
    if model is not None:
        entry["model"] = {"type": model}
    if material is not None:
        data["materials"]["steel"] = copy.deepcopy(material)
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = copy.deepcopy(value)
    return data


def chaboche(**physics):
    return bar("chaboche", CHABOCHE, **{"load_factors": {"values": FACTORS}, **physics})


def soil(cone=None, **physics):
    data = bar("drucker_prager", SOIL, **{"prescribed_displacement": {"right": {"x": "-0.2 mm"}},
                                          "load_factors": {"values": [0.5, 1.0]}, **physics})
    if cone is not None:
        data["physics"]["cycle"]["model"]["cone"] = cone
    return data


def cases(data, load_cases=CASES):
    entry = data["physics"]["cycle"]
    for key in ("prescribed_displacement", "load_factors"):
        entry.pop(key, None)
    entry["load_cases"] = copy.deepcopy(load_cases)
    return data


def solve(data):
    return run(Document.from_dict(data), verbose=False)


def by_region(mesh, value):
    return {r: value for r in mesh.region_names}


def held(mesh, moved=(), quadratic=None):
    """{(node, component): m}: the rollers at 0 and ``moved`` (tag, component, m)."""
    out = {}
    for tag, c, value in [*((tag, c, 0.0) for tag, c in ROLLERS.items()), *moved]:
        faces = np.asarray(mesh.tagged_faces[tag])
        for n in np.unique(faces if quadratic is None else quadratic.lift_faces(faces)):
            out[(int(n), c)] = value
    return dict(sorted(out.items()))


def material_arguments(mesh, model):
    def region(value):
        return by_region(mesh, value)
    elastic = dict(youngs_modulus=region(200e9), poisson_ratio=region(0.3))
    if model == "chaboche":
        return solve_chaboche_plasticity_3d, dict(
            elastic, yield_stress=region(250e6), back_stress_modulus=[region(60e9), region(5e9)],
            back_stress_recovery=[region(400.0), region(0.0)], isotropic_saturation_stress=region(80e6),
            isotropic_saturation_rate=region(8.0))
    if model == "drucker_prager":
        return solve_drucker_prager_3d, dict(
            youngs_modulus=region(50e6), poisson_ratio=region(0.3), friction_angle=region(float(PI / 6)),
            dilation_angle=region(float(PI / 18)), cohesion=region(20e3), cohesion_hardening_modulus=region(100e3),
            cone="compression")
    return solve_j2_plasticity_3d, dict(elastic, yield_stress=region(250e6), isotropic_hardening_modulus=region(10e9),
                                        kinematic_hardening_modulus=region(5e9))


def bits(solid):
    """Every array of an engine result, as bytes."""
    names = [n for n in ("displacement", "strain", "stress", "plastic_strain", "back_stress", "cohesion", "apex_points",
                         "equivalent_plastic_strain", "von_mises_stress", "applied_force", "reaction_force", "residual_force",
                         "load_factor", "displacement_history", "equivalent_plastic_strain_history",
                         "reaction_force_history") if n in solid.__dataclass_fields__]
    return {n: (np.asarray(getattr(solid, n)).shape, np.asarray(getattr(solid, n)).tobytes()) for n in names}


def refusal(data, call=None):
    with pytest.raises(DocumentError) as err:
        document = Document.from_dict(data)
        document.validate() if call is None else call(document)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return errors[0].code, errors[0].path, errors[0].message


# ----------------------------------------------------------------------------- D1, D10: the direct engine call

@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("model", ["chaboche", "drucker_prager"])
def test_a_model_equals_the_direct_engine_call_bit_for_bit(model, order):
    data = (chaboche if model == "chaboche" else soil)(element_order=order)
    result = solve(data)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    engine, material = material_arguments(mesh, model)
    pull = 0.2e-3 if model == "chaboche" else -0.2e-3
    direct = engine(quadratic or mesh, **material, prescribed_displacement=held(mesh, [("right", 0, pull)], quadratic),
                    load_factors=FACTORS if model == "chaboche" else [0.5, 1.0])
    assert np.max(direct.equivalent_plastic_strain) > 1e-4
    assert bits(result.solid) == bits(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert bits(solve_plasticity3d(Document.from_dict(data), back, verbose=False).solid) == bits(direct)
    name = "back_stress" if model == "chaboche" else "cohesion"
    assert result.arrays()[name].tobytes() == np.asarray(getattr(direct, name)).tobytes()


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("model", ["j2", "chaboche", "drucker_prager"])
def test_load_cases_equal_the_direct_engine_call_bit_for_bit(model, order):
    scale = 1e-3 if model == "drucker_prager" else 1.0
    data = cases({"j2": bar, "chaboche": chaboche, "drucker_prager": soil}[model](element_order=order))
    if model == "drucker_prager":
        press = data["physics"]["cycle"]["load_cases"]["press"]
        press.update(gauge_pressure={"top": "5 kPa"}, traction={"z1": ["1 kPa", "0 kPa", "2 kPa"]},
                     body_force_density=["0 N/m^3", "0 N/m^3", "-1e3 N/m^3"])
        data["physics"]["cycle"]["load_cases"]["pull"]["prescribed_displacement"]["right"]["x"] = "-0.1 mm"
    result = solve(data)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    engine, material = material_arguments(mesh, model)
    rollers = held(mesh, (), quadratic)
    moved = held(mesh, [("right", 0, -1e-4 if model == "drucker_prager" else 1e-4)], quadratic)
    direct = engine(
        quadratic or mesh, **material, prescribed_displacement=rollers,
        load_cases={"pull": {"prescribed_displacement": {k: v for k, v in moved.items() if k not in rollers or v}},
                    "press": {"traction": {"top": [0.0, -5e6 * scale, 0.0], "z1": [1e6 * scale, 0.0, 2e6 * scale]},
                              "body_force_density": [0.0, 0.0, -1e6 * scale]}},
        load_factors={"pull": [0.5, 1.0, 1.0], "press": [0.0, 0.0, 1.0]})
    assert bits(result.solid) == bits(direct)
    arrays = result.arrays()
    assert result.load_case_names == ("pull", "press")
    assert arrays["load_factor"].shape == (len(arrays["load_step"]), 2) and arrays["applied_force"].shape[0] == 2
    assert np.max(direct.equivalent_plastic_strain) > 0


# ----------------------------------------------------------------------------- D2, D3

def test_the_j2_model_is_the_document_without_a_model():
    plain, named = solve(bar()), solve(bar("j2"))
    assert type(named) is type(plain) and named.result_format == "mechanics.plasticity3d-result-v1"
    a, b = plain.arrays(), named.arrays()
    assert list(a) == list(b) and all(a[k].tobytes() == b[k].tobytes() for k in a)
    first, second = plain.summary(), named.summary()
    for summary in (first, second):
        del summary["timing"], summary["resolved_inputs"]
    assert first == second and plain.log == named.log


def test_one_load_case_is_the_plain_path_bit_for_bit():
    loads = {"prescribed_displacement": {"right": {"x": "0.2 mm"}}, "gauge_pressure": {"top": "20 MPa"},
             "load_factors": {"values": FACTORS}}
    plain = solve(chaboche(**loads))
    case = solve(cases(chaboche(), {"all": loads}))
    for name, (shape, data) in bits(plain.solid).items():
        got = bits(case.solid)[name]
        assert got[1] == data, name
        assert got[0] == shape or name in ("load_factor", "applied_force")


# ----------------------------------------------------------------------------- D4, D11: refusals before the mesh

def changed(data, where, value):
    """The document with ``value`` at the dotted path ``where`` (None takes the key out)."""
    *parts, last = where.split(".")
    node = data
    for part in parts:
        node = node[part]
    if value is None:
        node.pop(last)
    else:
        node[last] = value
    return data


STEEL = "materials.steel"
CASE = "physics.cycle.load_cases"


@pytest.mark.parametrize("data, code, path, words", [
    # a key of another model, by its owner
    (lambda: changed(soil(), f"{STEEL}.yield_stress", "1 MPa"), "E-CONTRACT", f"{STEEL}.yield_stress", "j2 and chaboche models"),
    (lambda: changed(chaboche(), f"{STEEL}.isotropic_hardening_modulus", "1 GPa"), "E-CONTRACT",
     f"{STEEL}.isotropic_hardening_modulus", "belongs to the j2 model"),
    (lambda: changed(chaboche(), f"{STEEL}.cohesion", "1 kPa"), "E-CONTRACT", f"{STEEL}.cohesion", "drucker_prager model"),
    (lambda: changed(bar(), f"{STEEL}.back_stresses", CHABOCHE["back_stresses"]), "E-CONTRACT", f"{STEEL}.back_stresses",
     "belongs to the chaboche model"),
    (lambda: changed(chaboche(), "physics.cycle.model.cone", "tension"), "E-CONTRACT", "physics.cycle.model.cone",
     "belongs to the drucker_prager model"),
    # missing or impossible constants
    (lambda: changed(chaboche(), f"{STEEL}.back_stresses", None), "E-PROPERTY-MISSING", f"{STEEL}.back_stresses", "back stresses"),
    (lambda: changed(soil(), f"{STEEL}.cohesion", None), "E-PROPERTY-MISSING", f"{STEEL}.cohesion", "gives no cohesion"),
    (lambda: changed(chaboche(), f"{STEEL}.isotropic_saturation_rate", None), "E-KEY-MISSING",
     f"{STEEL}.isotropic_saturation_rate", "both or neither"),
    (lambda: changed(chaboche(), f"{STEEL}.isotropic_saturation_stress", "-250 MPa"), "E-DOMAIN",
     f"{STEEL}.isotropic_saturation_stress", "must stay positive"),
    (lambda: changed(changed(chaboche(), f"{STEEL}.isotropic_saturation_stress", "-200 MPa"),
                     f"{STEEL}.isotropic_saturation_rate", 1200), "E-DOMAIN", f"{STEEL}.isotropic_saturation_rate", "too fast"),
    (lambda: changed(chaboche(), f"{STEEL}.back_stresses", [{"modulus": "1 GPa", "recovery": -1}]), "E-DOMAIN",
     f"{STEEL}.back_stresses[0].recovery", "back_stress_recovery"),
    (lambda: changed(chaboche(), f"{STEEL}.back_stresses", CHABOCHE["back_stresses"] * 5), "E-DOMAIN",
     f"{STEEL}.back_stresses", "at most 8"),
    (lambda: changed(soil(), f"{STEEL}.friction_angle", "95 deg"), "E-DOMAIN", f"{STEEL}.friction_angle", "0 and 90 degrees"),
    (lambda: changed(soil(), f"{STEEL}.dilation_angle", "31 deg"), "E-DOMAIN", f"{STEEL}.dilation_angle", "the friction_angle"),
    (lambda: changed(soil(), f"{STEEL}.dilation_angle", "0 deg"), "E-DOMAIN", f"{STEEL}.cohesion_hardening_modulus",
     "dilation_angle above 0"),
    (lambda: changed(soil(), f"{STEEL}.cohesion", "0 kPa"), "E-DOMAIN", f"{STEEL}.cohesion", "cohesion"),
    # load cases
    (lambda: changed(cases(bar()), "physics.cycle.load_factors", {"values": [1]}), "E-CONTRACT", "physics.cycle.load_factors",
     "inside a case"),
    (lambda: changed(cases(bar()), "physics.cycle.traction", {"top": ["1 MPa", "0 MPa", "0 MPa"]}), "E-CONTRACT",
     "physics.cycle.traction", "inside a case"),
    (lambda: cases(bar(), {}), "E-KEY-MISSING", CASE, "at least one load case"),
    (lambda: changed(cases(bar()), f"{CASE}.press.load_factors", [0, 1]), "E-CONTRACT", f"{CASE}.press.load_factors",
     "one factor for every step"),
    (lambda: changed(cases(bar()), f"{CASE}.pull.load_factors", None), "E-KEY-MISSING", f"{CASE}.pull.load_factors",
     "load_factors"),
    (lambda: cases(bar(), {"idle": {"load_factors": [1]}}), "E-KEY-MISSING", f"{CASE}.idle", "no load"),
    (lambda: changed(cases(bar()), f"{CASE}.press.gauge_pressure", {"nowhere": "1 MPa"}), "E-SELECTION-UNKNOWN",
     f"{CASE}.press.gauge_pressure.nowhere", "nowhere"),
    (lambda: changed(cases(bar()), f"{CASE}.pull.prescribed_displacement", {"left": {"x": "1 mm"}}), "E-CONTRACT",
     f"{CASE}.pull.prescribed_displacement.left", "also has a support"),
])
def test_refusals_before_the_mesh(data, code, path, words, monkeypatch):
    import simcase.thermal3d
    monkeypatch.setattr(simcase.thermal3d, "build", lambda *a, **k: pytest.fail("a mesh was built"))
    got = refusal(data(), lambda document: run(document, verbose=False))
    assert got[:2] == (code, path) and words in got[2]


def test_materials_with_different_numbers_of_back_stresses_are_refused():
    data = chaboche()
    data["materials"]["liner"] = {**CHABOCHE, "back_stresses": CHABOCHE["back_stresses"][:1]}
    data["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "steel", "thickness": 5, "material": "steel"}, {"name": "liner", "thickness": 5, "material": "liner"}]
    assert refusal(data)[:2] == ("E-CONTRACT", "materials.liner.back_stresses")


@pytest.mark.parametrize("extra, path, words", [
    ({"other": {"prescribed_displacement": {"right": {"y": "0.1 mm"}}, "load_factors": [0, 0, 1]}},
     f"{CASE}.other.prescribed_displacement.right", "'bottom'"),
    ({"other": {"traction": {"right": ["1 MPa", "0 MPa", "0 MPa"]}, "load_factors": [0, 0, 1]}},
     f"{CASE}.other.traction.right", "holds")])
def test_load_cases_that_meet_are_refused_on_the_mesh(extra, path, words):
    data = cases(bar(), {**CASES, **extra})
    mesh = build_thermal3d_mesh(data)
    code, got, message = refusal(data, lambda document: check_plasticity3d(document, mesh))
    assert (code, got) == ("E-CONTRACT", path) and words in message


def test_two_boundaries_that_meet_move_different_components():
    data = cases(bar(supports={"left": "roller", "z0": "roller"}),
                 {"end": {"prescribed_displacement": {"right": {"y": "0.1 mm"}}, "load_factors": [1]},
                  "side": {"prescribed_displacement": {"top": {"y": "0.1 mm"}}, "load_factors": [1]}})
    mesh = build_thermal3d_mesh(data)
    code, path, message = refusal(data, lambda document: check_plasticity3d(document, mesh))
    assert (code, path) == ("E-CONTRACT", f"{CASE}.side.prescribed_displacement.top")
    assert "'right' sets in another load case" in message


def test_the_same_boundary_in_two_cases_adds():
    whole = solve(cases(bar(), {"a": CASES["pull"]}))
    half = {**CASES["pull"], "prescribed_displacement": {"right": {"x": "0.05 mm"}}}
    data = cases(bar(), {"a": half, "b": half})
    halves = solve(data)
    assert np.allclose(halves.displacement, whole.displacement, rtol=0, atol=1e-12 * np.abs(whole.displacement).max())
    assert plasticity3d_supports(Document.from_dict(data), build_thermal3d_mesh(data)) == {
        "left": ("x",), "bottom": ("y",), "z0": ("z",), "right": ("x",)}


def test_a_load_past_the_limit_names_every_case():
    perfect = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa"}
    data = cases(bar(material=perfect), {"pull": {"traction": {"right": ["300 MPa", "0 MPa", "0 MPa"]}, "load_factors": [0.5, 1]},
                                         "press": {"gauge_pressure": {"top": "1 MPa"}, "load_factors": [1, 1]}})
    code, path, message = refusal(data, lambda document: run(document, verbose=False))
    assert (code, path) == ("E-DOMAIN", CASE) and "pull 0." in message and "press 1" in message


@pytest.mark.parametrize("data, key", [(chaboche, "model"), (soil, "model"), (lambda: cases(bar()), "load_cases")])
def test_studio_refuses_what_it_has_no_form_for_by_name(data, key):
    from simcase.studio.heat3d_runs import Refused, read_document
    read_document(bar())
    read_document(bar("j2"))
    with pytest.raises(Refused, match=f"physics.cycle.{key}: Studio runs J2 plasticity along one load path"):
        read_document(data())


# ----------------------------------------------------------------------------- D5: units

@pytest.mark.parametrize("make, units", [
    (chaboche, {"youngs_modulus": "200e9 Pa", "yield_stress": "2.5e8 Pa", "isotropic_saturation_stress": "0.08 GPa",
                "back_stresses": [{"modulus": "6e10 Pa", "recovery": 400}, {"modulus": "5000 MPa", "recovery": 0}]}),
    (soil, {"youngs_modulus": "5e7 Pa", "friction_angle": f"{math.pi / 6!r} rad", "dilation_angle": f"{math.pi / 18!r} rad",
            "cohesion": "0.02 MPa", "cohesion_hardening_modulus": "1e5 Pa"})])
def test_other_units_give_the_same_fields(make, units):
    data = make()
    first = solve(data)
    data["materials"]["steel"].update(units)
    component = data["geometry"]["components"]["bar"]
    component["length_unit"] = "m"
    component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
    component["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.005 m"
    second = solve(data)
    for name in ("displacement", "stress", "plastic_strain"):
        a, b = np.asarray(getattr(first, name)), np.asarray(getattr(second, name))
        assert np.max(np.abs(a - b)) <= 1e-12 * np.max(np.abs(a)), name


# ----------------------------------------------------------------------------- D6: closed forms

def test_the_stable_chaboche_cycle_reaches_its_closed_amplitude():
    # sigma_a = sigma_y + sum C/gamma tanh(gamma dep/2) for a strain-controlled uniaxial cycle without isotropic hardening
    material = {k: v for k, v in CHABOCHE.items() if not k.startswith("isotropic")}
    material["back_stresses"] = [{"modulus": "60 GPa", "recovery": 400}, {"modulus": "20 GPa", "recovery": 60}]
    errors = []
    for steps in (5, 10, 20):
        rise = np.linspace(-1, 1, 2 * steps + 1)[1:]
        path = [*np.linspace(0, 1, steps + 1)[1:], *(np.tile(np.r_[-rise, rise], 4)[:200 - steps])]
        result = solve(bar("chaboche", material, prescribed_displacement={"right": {"x": "0.24 mm"}},
                           load_factors={"values": [float(v) for v in path]}))
        stress = np.array([s["reaction_force_by_support"]["right"]["values"][0] for s in result.summary()["steps"]]) / AREA
        strain = 0.006 * result.arrays()["load_factor"]
        turns = np.flatnonzero(np.abs(np.abs(result.arrays()["load_factor"]) - 1) < 1e-12)[-2:]
        plastic = (strain - stress / 200e9)[turns]
        half = abs(plastic[1] - plastic[0]) / 2
        closed = 250e6 + sum(c / g * math.tanh(g * half) for c, g in ((60e9, 400), (20e9, 60)))
        errors.append(abs(abs(stress[turns[1]] - stress[turns[0]]) / 2 / closed - 1))
    assert errors[2] <= 1e-2 and errors[2] < errors[1] < errors[0]


def test_the_uniaxial_strength_of_a_soil_is_mohr_coulombs():
    data = soil("compression", prescribed_displacement={"right": {"x": "-0.4 mm"}})
    del data["materials"]["steel"]["cohesion_hardening_modulus"]
    result = solve(data)
    phi = math.radians(30)
    strength = 2 * 20e3 * math.cos(phi) / (1 - math.sin(phi))
    assert np.asarray(result.stress)[:, 0, 0] == pytest.approx(-strength, rel=1e-6)
    assert result.summary()["hardening_taken_as_zero"] == {"steel": ["cohesion_hardening_modulus"]}


# ----------------------------------------------------------------------------- D8: saved files

@pytest.mark.parametrize("make", [chaboche, soil, lambda: cases(chaboche())])
def test_the_saved_files_hold_the_arrays_and_the_summary(make, tmp_path):
    result = solve(make())
    out = tmp_path / "out"
    result.save(out)
    arrays = result.arrays()
    with np.load(out / "fields.npz") as saved:
        for name, value in arrays.items():
            assert saved[name].dtype == value.dtype and saved[name].tobytes() == value.tobytes(), name
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.plasticity3d-models-result-v1"
    assert summary["field_shapes"] == {name: list(value.shape) for name, value in arrays.items()}
    assert summary["model"]["type"] == result.model and summary["field_layout"] == result.field_layout
    axis = "load_step" if result.load_case_names else "load_factor"
    assert summary["field_time_axes"]["displacement"] == axis and arrays[axis].ndim == 1


@pytest.mark.parametrize("make", [chaboche, soil, lambda: cases(chaboche())])
def test_the_command_line_saves_the_same_arrays(make, tmp_path):
    from simcase.cli import main
    document = tmp_path / "document.json"
    document.write_text(json.dumps(make()), encoding="utf-8")
    assert main(["run", str(document), "-q", "-o", str(tmp_path / "out")]) == 0
    arrays = solve(make()).arrays()
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        assert set(saved.files) == set(arrays) | {"field_layout", "metadata_json", "result_format"}
        for name, value in arrays.items():
            assert saved[name].dtype == value.dtype and saved[name].tobytes() == value.tobytes(), name


# ----------------------------------------------------------------------------- the length of a path

def test_ratcheting_converges_with_the_factors_and_a_long_path_is_taken():
    """Four cycles between 340 and -220 MPa: the plastic strain at the end against 256 factors a half cycle (1.696e-3)."""
    ends = []
    for steps in (1, 16, 64):
        turns = [0.0] + [340.0, -220.0] * 4
        factors = [float(f) for a, b in zip(turns, turns[1:]) for f in np.linspace(a, b, steps + 1)[1:]]
        data = copy.deepcopy(EXAMPLES["plasticity_chaboche_cycle"])
        entry = next(iter(data["physics"].values()))
        del entry["prescribed_displacement"]
        entry |= {"traction": {"right": ["1 MPa", "0 MPa", "0 MPa"]}, "load_factors": {"values": factors}}
        data["mesh"]["element_size"] = "10 mm"
        ends.append(solve(data).solid.plastic_strain[:, 0, 0].mean())
    assert ends == pytest.approx([2.060e-3, 1.814e-3, 1.720e-3], rel=1e-3)
    entry["load_factors"] = {"values": [1.0] * 2001}
    code, path, message = refusal(data, Document.validate)
    assert code == "E-DOMAIN" and "at most 2000 load factors" in message
    entry["load_factors"] = [1.0, 2.0, 3.0, 4.0]
    assert "a list of numbers has at most 3 entries; write a tagged array {'values': [...]}" in refusal(data, Document.validate)[2]


def test_a_material_may_have_no_back_stress():
    data = changed(chaboche(), f"{STEEL}.back_stresses", [])
    assert solve(data).arrays()["back_stress"].shape[1:] == (0, 3, 3)


# ----------------------------------------------------------------------------- D9: the examples

@pytest.mark.parametrize("name", ["plasticity_chaboche_cycle", "plasticity_soil_triaxial", "plasticity_load_cases"])
def test_the_shipped_examples_run(name):
    data = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))
    assert data == EXAMPLES[name]
    result = solve(data)
    assert np.max(result.equivalent_plastic_strain) > 1e-4
    if name == "plasticity_soil_triaxial":
        # Mohr-Coulomb in triaxial compression: sigma_1 = sigma_3 (1 + sin)/(1 - sin) + 2 c cos/(1 - sin)
        phi, confinement = math.radians(30), 100e3
        closed = (confinement * (1 + math.sin(phi)) + 2 * 10e3 * math.cos(phi)) / (1 - math.sin(phi))
        assert -np.asarray(result.stress)[:, 2, 2] == pytest.approx(closed, rel=1e-6)
