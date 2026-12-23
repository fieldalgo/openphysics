# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase run --strict`` ends with 3 on every coded warning that the mesh or the solve raises, and with 0 once it is accepted.

One document for each warning that the exit code used to miss or that no ``accept`` could acknowledge. ``accept`` stands on
the physics entry or the geometry component; the results are written either way. Every warning code of the registry is
counted: raised through ``diagnostics.found_by_run``, which every physics entry can acknowledge, or listed with the reason.
"""
import ast
import copy
import json
from pathlib import Path

import pytest

from simcase import Document
from simcase.cli import main
from simcase.diagnostics import found_by_run
from simcase.examples import EXAMPLES


def plane(name, x, y, features=(), dimension="2d", unit="mm", material="water"):
    component = {"dimension": dimension, "length_unit": unit, "domain": {"xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1]},
                 "background": {"material": material}, "features": list(features)} | ({"depth": None} if dimension == "2d" else {})
    return {"version": 1, "components": {name: component}}


def document(geometry, materials, entry, size, **more):
    return {"openphysics": "0.3", "name": "late", "geometry": geometry, "materials": materials, "physics": {"p": entry},
            "mesh": {"element_size": size}} | more


def layer(size="5 um", volts=(1000.0,), **entry):
    """The shipped soft layer: ripples come before its voltage maximum."""
    d = copy.deepcopy(EXAMPLES["em_rippling_layer"])
    cell = d["geometry"]["components"]["cell"]
    cell["domain"]["xmax"] = cell["features"][0]["w"] = 20
    d["physics"] = {"p": d["physics"]["actuator"] | {"prescribed_electric_potential": {"unit": "V", "values": list(volts)}} | entry}
    for material in d["materials"].values():
        if "youngs_modulus" in material:
            material["mass_density"] = "1.2 g/cm^3"
    d["mesh"]["element_size"] = size
    return d


def soft_block():
    d = layer(volts=(500, 2000))
    cell, p = d["geometry"]["components"]["cell"], d["physics"]["p"]
    cell["domain"]["xmax"] = 40
    cell["features"][0].update(x=15, w=10)
    p["prescribed_displacement"] = {"top": {"x": "0 um", "y": "0 um"}}
    del p["sliding_boundary"], p["maximum_travel"]
    return d


def column():
    """An elastic column on rollers, close to its pull-in at 68.8 V."""
    roll = {"x": "0 um"}
    return document(plane("c", (0, 1), (0, 11), [{"name": "solid", "type": "rect", "x": 0, "y": 1, "w": 1, "h": 10, "material": "m"}],
                          unit="um", material="physmat:vacuum"),
                    {"m": {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3}},
                    {"type": "em.electrostatic_actuation2d", "solid_regions": ["solid"], "ground": ["bottom"], "sliding_boundary": ["left", "right"],
                     "prescribed_displacement": {"top": {"x": "0 um", "y": "0 um"}, "left": roll, "right": roll},
                     "prescribed_electric_potential": {"unit": "V", "values": [68.7]}}, "0.5 um")


def optimization(**entry):
    d = copy.deepcopy(EXAMPLES["topology_cantilever2d"])
    d["physics"] = {"p": d["physics"]["design"] | entry}
    return d


def pipe():
    return document(plane("duct", (0, 5), (0, 20), dimension="axisymmetric"),
                    {"water": {"dynamic_viscosity": "1.002e-3 Pa s", "mass_density": "998 kg/m^3"}},
                    {"type": "flow.navier_stokes2d", "prescribed_velocity": {"right": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0.5 m/s"]}},
                    "1 mm")


def duct():
    """One square of elements across: the inlet cannot carry its flow beside the walls."""
    wall = ["0 m/s", "0 m/s", "0 m/s"]
    box = {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 2},
           "background": {"material": None},
           "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "water", "thickness": 2, "material": "water"}]}]}
    return document({"version": 1, "components": {"duct": box}}, {"water": {"dynamic_viscosity": "1e-3 Pa s"}},
                    {"type": "flow.stokes3d", "prescribed_velocity": {
                        **dict.fromkeys(("left", "right", "bottom", "top"), wall), "z0": ["0 m/s", "0 m/s", "1 mm/s"]}}, "2 mm")


def depleted():
    """An outward flux of twice what diffusion can bring."""
    return document(plane("cell", (0, 100), (0, 25), unit="um", material="el"), {"el": {"electrical_conductivity": "1 S/m"}},
                    {"type": "electrochemistry.tertiary2d", "temperature": "298.15 K", "transport": "supporting-electrolyte",
                     "species": {"O": {"charge_number": 0, "diffusion_coefficient": "1e-9 m^2/s"}},
                     "bulk": {"right": {"concentration": {"O": "10 mol/m^3"}, "electric_potential": "0 V"}},
                     "inward_species_flux": {"left": {"O": "-2e-4 mol/(m^2 s)"}}}, "10 um")


def electrons():
    d = json.loads(json.dumps(EXAMPLES["tracing_electron_gap"]))
    d["physics"] = {"p": d["physics"]["beam"] | {"steps_per_interval": 1}}
    return d


def rects(*sizes):
    """Heat conduction in 1 mm with small steel rectangles, (name, x, w, h) in um."""
    return document(plane("main", (-500, 500), (-500, 500), [
        {"id": n, "name": n, "type": "rect", "x": x, "y": 100, "w": w, "h": h, "material": "steel"} for n, x, w, h in sizes], unit="um", material="steel"),
        {"steel": {"thermal_conductivity": "50 W/(m K)"}},
        {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K", "right": "301 K"}, "heat_source_density": "0 W/m^3"}, "100 um")


def outside():
    d = copy.deepcopy(EXAMPLES["soi_strip"])
    d["geometry"]["shapes"].append({"name": "far", "type": "rect", "x": 10.0, "y": 10.0, "w": 1.0, "h": 1.0, "material": "physmat:Si"})
    return d


def one_period():
    import test_em_core_loss_document as core
    d = core.resistive(core.periodic_table(core.TRIANGLE, 40))
    d["study"]["time"]["values"] = d["study"]["time"]["values"][:21]
    d["physics"]["field"]["core_loss"]["period"] = "0.5 ms"
    return d


def edges_between_steps():
    import test_em_core_loss_document as core
    return core.resistive(core.periodic_table(core.SQUARE, 40))


def torn():
    import test_fatigue_life as fatigue
    d = fatigue.insulated(mean_stress_correction="goodman")
    d["physics"]["cycle"]["stress_free_temperature"] = "400 K"
    d["materials"]["copper"]["ultimate_tensile_strength"] = "100 MPa"
    return d


def flat_cells():
    import test_mechanics_hexahedra3d as hexahedra
    d = hexahedra.shaped("a box in a box")
    d["geometry"]["components"]["c"]["features"].append(hexahedra.box("slip", 5.0001, 7, 3, 6, 1, 4, "copper"))
    return d


def drying():
    stack = {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "resin", "thickness": 1, "material": "resin"}]}
    box = {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.5, "zmin": 0, "zmax": 1},
           "background": {"material": None}, "features": [stack]}
    return document({"version": 1, "components": {"c": box}},
                    {"resin": {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "1 kg/m^3"}},
                    {"type": "moisture.transient3d", "initial_relative_humidity": "0 %", "prescribed_relative_humidity": {"z1": "50 %"}}, "0.5 mm",
                    study={"type": "transient", "time": {"unit": "h", "values": [0, 10, 20]}})


def thick_and_thin():
    import test_flow_pressure_uncertain as pressure
    return pressure.layers(1e13)


CASES = {
    "W-ACTUATION-EARLY-INSTABILITY": layer, "W-ACTUATION-ABOVE-LIMIT": lambda: layer(volts=(9000.0,)),
    "W-ACTUATION-MESH-MODES": lambda: layer(mode_count=8), "W-ACTUATION-CORNERS": soft_block, "W-ACTUATION-NEAR-LIMIT": column,
    "W-FILTER-RADIUS": lambda: optimization(filter_radius="1 mm", iteration_limit=0), "W-ITERATION-LIMIT": lambda: optimization(iteration_limit=1),
    "W-LAMINAR-LIMIT": pipe, "W-PRESCRIBED-FLOW": duct, "W-NEGATIVE-CONCENTRATION": depleted, "W-TRACE-LIMITED": electrons,
    "W-PIECE-DROPPED": lambda: rects(("core", 100, 0.5, 0.005), ("cover", 100.0001, 0.4999, 0.005)), "W-SHAPE-DROPPED": outside,
    "W-MESH-ASPECT": flat_cells, "W-FATIGUE-UNBOUNDED": torn, "W-PERIODIC-STATE": one_period,
    "W-WAVEFORM-SAMPLING": edges_between_steps, "W-STEP-UNBOUNDED": drying, "W-PRESSURE-UNCERTAIN": thick_and_thin,
}
#: raised while the document is read, so that --strict stops before the run
EARLY = {"W-WAVEFORM-SAMPLING", "W-STEP-UNBOUNDED"}


def strict(d, tmp_path, name, capsys):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(d), encoding="utf-8")
    code = main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)])
    return code, capsys.readouterr().err


@pytest.mark.parametrize("code", CASES)
def test_strict_ends_with_3_until_the_warning_is_accepted(code, tmp_path, capsys):
    d = CASES[code]()
    before = [x.as_dict() for x in Document.from_dict(copy.deepcopy(d)).diagnostics if x.severity == "warning"]
    assert [x["code"] for x in before] == ([code] if code in EARLY else [])
    status, err = strict(d, tmp_path, "asis", capsys)
    assert status == 3 and (code in EARLY or code in err), err
    found = before if code in EARLY else [x for x in json.loads((tmp_path / "asis" / "summary.json").read_text(encoding="utf-8"))["diagnostics"] if x["severity"] == "warning"]
    reasons = {x["code"]: "known" for x in found}
    (entry,) = d["physics"].values()
    holder = entry if not code.endswith("-DROPPED") else (
        d["geometry"] if "shapes" in d["geometry"] else d["geometry"]["components"]["main"])
    holder["accept"] = reasons
    status, err = strict(d, tmp_path, "accepted", capsys)
    assert status == 0, err
    kept = [x for x in json.loads((tmp_path / "accepted" / "summary.json").read_text(encoding="utf-8"))["diagnostics"] if x["code"] in reasons]
    assert len(kept) == len(found) and all(x["acknowledged"] == "known" for x in kept)
    if len(reasons) > 1:                                    # the one that is not accepted still counts
        del reasons[code]
        assert strict(d, tmp_path, "partly", capsys)[0] == 3


def test_accept_beside_the_element_size_covers_a_warning_of_the_mesh(tmp_path, capsys):
    d = flat_cells()
    d["mesh"]["element_size"] = {"value": d["mesh"]["element_size"], "accept": {"W-MESH-ASPECT": "a thin slip"}}
    others = strict(d, tmp_path, "size", capsys)[1]
    assert "W-MESH-ASPECT" not in others


#: warning codes that ``found_by_run`` does not raise, and why
OTHERWISE = {
    **dict.fromkeys(("W-CAVITY-SCALE", "W-CELSIUS-AS-KELVIN", "W-DEPTH-RATIO", "W-GEOMETRY-SCALE", "W-MAGNITUDE", "W-PM-ROUNDING"),
                    "of a written value: accept stands beside it or on the geometry, as simcase.checks and simcase.resolve read it"),
    "W-MESHER-MISSING": "simcase validate only: run refuses the document",
    **dict.fromkeys(("W-ANISOTROPY-MISSING", "W-DATUM-FAR", "W-EFFECTIVE-INDEX-RANGE", "W-GAUGE-ATMOSPHERIC", "W-LIBRARY-RATIO", "W-SOUND-SPEED",
                     "W-STRAIN-LARGE", "W-TEMPERATURE-RANGE", "W-TIME-SCALE", "W-WIEDEMANN-FRANZ"), "no document kind raises it"),
}


#: the calls through which a mesh or a solve raises a warning: each ends in ``found_by_run``
RAISING = {"found_by_run", "warn", "warn_released", "warn_unstable", "_warn", "_note"}


def _codes_of_runs():
    """The W- codes inside the arguments of those calls, or in the function that makes one, by reading the source."""
    import simcase
    found = set()
    for path in Path(simcase.__file__).parent.rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        names = {}
        for n in (n for n in tree.body if isinstance(n, ast.Assign)):
            for target in n.targets:
                pairs = zip(target.elts, n.value.elts) if isinstance(target, ast.Tuple) and isinstance(n.value, ast.Tuple) else [(target, n.value)]
                names |= {t.id: v.value for t, v in pairs if isinstance(t, ast.Name) and isinstance(v, ast.Constant)}
        for function in (n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)):
            inside = list(ast.walk(function))
            if any(isinstance(n, ast.Call) and getattr(n.func, "id", getattr(n.func, "attr", "")) in RAISING for n in inside):
                found |= {n.value for n in inside if isinstance(n, ast.Constant) and isinstance(n.value, str)}
                found |= {names.get(n.id) for n in inside if isinstance(n, ast.Name)}
    return found & WARNINGS


def _warnings():
    from physmat import units
    return {code for code, d in units.DIAGNOSTIC_CODES.items() if d["severity"] == "warning"}


WARNINGS = _warnings()


def test_each_warning_code_can_be_accepted_or_says_why_not():
    raised = _codes_of_runs()
    assert raised | set(OTHERWISE) == WARNINGS, (WARNINGS - raised - set(OTHERWISE), set(OTHERWISE) - WARNINGS)
    assert raised & set(OTHERWISE) == {"W-MAGNITUDE"}               # em.modes2d also raises it for a dispersive material
    # the entry of every type takes accept, and there it covers each code at any path of the document
    from simcase import registry, slots
    patterns = {e["pattern"] for e in json.loads(slots.generate())["slots"]}
    types = {t for kind in registry.kinds() if kind.slots is not None for t in kind.types}
    assert not [t for t in types if "physics.*{" + t + "}.accept" not in patterns]


def test_an_accept_that_nothing_needed_is_reported(tmp_path, capsys):
    d = pipe()
    d["physics"]["p"]["accept"] = {"W-LAMINAR-LIMIT": "known", "W-SKIN-DEPTH": "never"}
    assert strict(d, tmp_path, "unused", capsys)[0] == 0
    found = json.loads((tmp_path / "unused" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
    assert [x["path"] for x in found if x["code"] == "I-ACCEPT-UNUSED"] == ["physics.p.accept.W-SKIN-DEPTH"]


def test_an_unused_accept_says_what_became_of_its_warning():
    from types import SimpleNamespace

    from physmat.units import Diagnostic

    from simcase.diagnostics import acknowledge, note_unused_accepts

    def notes(accepts, *found):
        doc = SimpleNamespace(_resolution=SimpleNamespace(accepts=accepts), data={"physics": {"p": {}}}, views=None)
        doc.diagnostics = [found_by_run(doc, d) if late else d for d, late in found]
        note_unused_accepts(doc)
        note_unused_accepts(doc)                            # once each
        return {d.path: d.message for d in doc.diagnostics if d.code == "I-ACCEPT-UNUSED"}
    skin, size = Diagnostic("W-SKIN-DEPTH", "mesh.element_size", ""), "mesh.element_size"
    # covered beside the value: the entry's is the one that is left, with the same reason or another
    for reason in ("known", "other"):
        (said,) = notes({size: {"W-SKIN-DEPTH": "known"}, "physics.p": {"W-SKIN-DEPTH": reason}}, (skin, True)).items()
        assert said == ("physics.p.accept.W-SKIN-DEPTH", "W-SKIN-DEPTH was already acknowledged at mesh.element_size; this acknowledgement can be removed")
    # a warning of a written value, which the entry's accept does not reach
    (said,) = notes({"physics.p": {"W-MAGNITUDE": "known"}}, (Diagnostic("W-MAGNITUDE", "materials.m.density", ""), False)).items()
    assert said == ("physics.p.accept.W-MAGNITUDE", "W-MAGNITUDE was raised at materials.m.density, which this accept does not reach: "
                                                    "write it beside that value")
    assert list(notes({"physics.p": {"W-SKIN-DEPTH": "known"}}).values()) == ["the run raised no W-SKIN-DEPTH; this acknowledgement can be removed"]
    assert notes({size: {"W-SKIN-DEPTH": "known"}}, (skin, True)) == {}
    assert notes({"materials.m.density": {"W-MAGNITUDE": "x"}}, (acknowledge(Diagnostic("W-MAGNITUDE", "materials.m.density.value", ""), "x"), False)) == {}


def test_accept_is_found_at_the_path_and_in_the_blocks_above_it():
    from types import SimpleNamespace

    from physmat.units import Diagnostic
    accepts = {"physics.p": {"W-SKIN-DEPTH": "entry"}, "physics.p.voltages": {"W-TRACE-LIMITED": "value"}}
    doc = SimpleNamespace(_resolution=SimpleNamespace(accepts=accepts), data={"physics": {"p": {}}})
    reason = lambda code, path: found_by_run(doc, Diagnostic(code, path, "")).acknowledged
    assert reason("W-TRACE-LIMITED", "physics.p.voltages.values[1]") == "value"
    assert reason("W-SKIN-DEPTH", 'physics.p.voltages["a b"][0]') == "entry"
    assert reason("W-SKIN-DEPTH", "results.fatigue") == "entry" and reason("W-TRACE-LIMITED", "physics.p") is None


def test_strict_sees_the_warnings_of_a_multiphysics_document(tmp_path, capsys):
    """The findings of its mesh stand on the documents of its single physics."""
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "multiphysics_joule_thermoelastic_strip.json"
    d = json.loads(path.read_text(encoding="utf-8"))
    strip = d["geometry"]["components"]["strip"]
    strip["domain"] = {"xmin": -0.5, "xmax": 0.5, "ymin": -0.5, "ymax": 0.5}
    # a sliver of 0.1 nm x 5 nm stays of the first rectangle
    strip["features"] = [{"id": n, "name": n, "type": "rect", "x": x, "y": 0.1, "w": w, "h": 5e-6, "material": "strip"}
                         for n, x, w in (("core", 0.1, 5e-4), ("cover", 0.1000001, 4.999e-4))]
    status, err = strict(d, tmp_path, "asis", capsys)
    assert status == 3 and "W-PIECE-DROPPED" in err
    strip["accept"] = {"W-PIECE-DROPPED": "known"}
    assert strict(d, tmp_path, "accepted", capsys)[0] == 0
