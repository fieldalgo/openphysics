# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase run --strict`` ends with 3 on every warning that the mesh or the solve raises, and with 0 once it is accepted.

One document for each warning that the exit code used to miss. ``accept`` stands on the physics entry or the geometry
component; the results are written either way.
"""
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


CASES = {
    "W-ACTUATION-EARLY-INSTABILITY": layer, "W-ACTUATION-ABOVE-LIMIT": lambda: layer(volts=(9000.0,)),
    "W-ACTUATION-MESH-MODES": lambda: layer(mode_count=8), "W-ACTUATION-CORNERS": soft_block, "W-ACTUATION-NEAR-LIMIT": column,
    "W-FILTER-RADIUS": lambda: optimization(filter_radius="1 mm", iteration_limit=0), "W-ITERATION-LIMIT": lambda: optimization(iteration_limit=1),
    "W-LAMINAR-LIMIT": pipe, "W-PRESCRIBED-FLOW": duct, "W-NEGATIVE-CONCENTRATION": depleted, "W-TRACE-LIMITED": electrons,
    "W-PIECE-DROPPED": lambda: rects(("core", 100, 0.5, 0.005), ("cover", 100.0001, 0.4999, 0.005)), "W-SHAPE-DROPPED": outside,
}


def strict(d, tmp_path, name, capsys):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(d), encoding="utf-8")
    code = main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)])
    return code, capsys.readouterr().err


@pytest.mark.parametrize("code", CASES)
def test_strict_ends_with_3_until_the_warning_is_accepted(code, tmp_path, capsys):
    d = CASES[code]()
    assert not [x for x in Document.from_dict(copy.deepcopy(d)).diagnostics if x.severity == "warning"]       # none before the run
    status, err = strict(d, tmp_path, "asis", capsys)
    assert (status, code in err) == (3, True), err
    found = [x for x in json.loads((tmp_path / "asis" / "summary.json").read_text(encoding="utf-8"))["diagnostics"] if x["severity"] == "warning"]
    reasons = {x["code"]: "known" for x in found}
    holder = d["physics"]["p"] if "p" in d["physics"] and not code.endswith("-DROPPED") else (
        d["geometry"] if "shapes" in d["geometry"] else d["geometry"]["components"]["main"])
    holder["accept"] = reasons
    status, err = strict(d, tmp_path, "accepted", capsys)
    assert status == 0, err
    kept = [x for x in json.loads((tmp_path / "accepted" / "summary.json").read_text(encoding="utf-8"))["diagnostics"] if x["code"] in reasons]
    assert len(kept) == len(found) and all(x["acknowledged"] == "known" for x in kept)
    if len(reasons) > 1:                                    # the one that is not accepted still counts
        del reasons[code]
        assert strict(d, tmp_path, "partly", capsys)[0] == 3


def test_accept_is_found_at_the_path_and_in_the_blocks_above_it():
    from types import SimpleNamespace

    from physmat.units import Diagnostic
    accepts = {"physics.p": {"W-SKIN-DEPTH": "entry"}, "physics.p.voltages": {"W-TRACE-LIMITED": "value"}}
    doc = SimpleNamespace(_resolution=SimpleNamespace(accepts=accepts))
    reason = lambda code, path: found_by_run(doc, Diagnostic(code, path, "")).acknowledged
    assert reason("W-TRACE-LIMITED", "physics.p.voltages.values[1]") == "value"
    assert reason("W-SKIN-DEPTH", 'physics.p.voltages["a b"][0]') == "entry"
    assert reason("W-SKIN-DEPTH", "physics.other") is None and reason("W-TRACE-LIMITED", "physics.p") is None
    assert reason("W-SKIN-DEPTH", "") is None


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
