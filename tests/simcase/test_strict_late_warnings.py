# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase run --strict`` ends with 3 on every coded warning that the mesh or the solve raises, and with 0 once it is accepted.

One document for each warning that the exit code used to miss or that no ``accept`` could acknowledge. ``accept`` stands on
the physics entry or the geometry component; the results are written either way. Every warning code of the registry counts.
"""
import copy
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from physmat import units

from simcase import Document
from simcase.cli import _strict_exit, main
from simcase.diagnostics import DiagnosticList, found_by_run
from simcase.examples import EXAMPLES


def plane(name, x, y, features=(), dimension="2d", unit="mm", material="water"):
    component = {"dimension": dimension, "length_unit": unit, "domain": {"xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1]},
                 "background": {"material": material}, "features": list(features)} | ({"depth": None} if dimension == "2d" else {})
    return {"version": 1, "components": {name: component}}


def document(geometry, materials, entry, size, **more):
    return {"openphysics": "0.3", "name": "late", "geometry": geometry, "materials": materials, "physics": {"p": entry},
            "mesh": {"element_size": size}} | more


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


def rects(*sizes):
    """Heat conduction in 1 mm with small steel rectangles, (name, x, w, h) in um."""
    return document(plane("main", (-500, 500), (-500, 500), [
        {"id": n, "name": n, "type": "rect", "x": x, "y": 100, "w": w, "h": h, "material": "steel"} for n, x, w, h in sizes], unit="um", material="steel"),
        {"steel": {"thermal_conductivity": "50 W/(m K)"}},
        {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K", "right": "301 K"}, "heat_source_density": "0 W/m^3"}, "100 um")


def coarse_channel():
    """The shipped cooled block with two elements across its duct: the heat balance is off by 0.23."""
    d = copy.deepcopy(EXAMPLES["conjugate_block_duct3d"])
    d["mesh"]["element_size"] = "1.6 mm"
    return d


def outside():
    d = copy.deepcopy(EXAMPLES["soi_strip"])
    d["geometry"]["shapes"].append({"name": "far", "type": "rect", "x": 10.0, "y": 10.0, "w": 1.0, "h": 1.0, "material": "physmat:Si"})
    return d


def torn():
    import test_fatigue_life as fatigue
    d = fatigue.insulated(mean_stress_correction="goodman")
    d["physics"]["cycle"]["stress_free_temperature"] = "400 K"
    d["materials"]["copper"]["ultimate_tensile_strength"] = "100 MPa"
    return d


CASES = {
    "W-LAMINAR-LIMIT": pipe, "W-PRESCRIBED-FLOW": duct, "W-NEGATIVE-CONCENTRATION": depleted, "W-ENERGY-BALANCE": coarse_channel,
    "W-PIECE-DROPPED": lambda: rects(("core", 100, 0.5, 0.005), ("cover", 100.0001, 0.4999, 0.005)), "W-SHAPE-DROPPED": outside,
    "W-FATIGUE-UNBOUNDED": torn,
}


def strict(d, tmp_path, name, capsys):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(d), encoding="utf-8")
    code = main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)])
    return code, capsys.readouterr().err


@pytest.mark.parametrize("code", CASES)
def test_strict_ends_with_3_until_the_warning_is_accepted(code, tmp_path, capsys):
    d = CASES[code]()
    assert not [x for x in Document.from_dict(copy.deepcopy(d)).diagnostics if x.severity == "warning"]
    status, err = strict(d, tmp_path, "asis", capsys)
    assert status == 3 and code in err, err
    found = [x for x in json.loads((tmp_path / "asis" / "summary.json").read_text(encoding="utf-8"))["diagnostics"] if x["severity"] == "warning"]
    reasons = {x["code"]: "known" for x in found}
    (entry,) = d["physics"].values()
    holder = entry if not code.endswith("-DROPPED") else (
        d["geometry"] if "shapes" in d["geometry"] else d["geometry"]["components"]["main"])
    holder["accept"] = reasons
    status, err = strict(d, tmp_path, "accepted", capsys)
    assert status == 0, err
    kept = json.loads((tmp_path / "accepted" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
    assert not [x for x in kept if x["code"] == "I-ACCEPT-UNUSED"]
    kept = [x for x in kept if x["code"] in reasons]
    assert len(kept) == len(found) and all(x["acknowledged"] == "known" for x in kept)
    if len(reasons) > 1:                                    # the one that is not accepted still counts
        del reasons[code]
        assert strict(d, tmp_path, "partly", capsys)[0] == 3


WARNINGS = sorted(code for code, d in units.DIAGNOSTIC_CODES.items() if d["severity"] == "warning")


@pytest.mark.parametrize("accepted", (False, True))
def test_every_warning_code_counts_and_can_be_accepted_on_the_physics_entry(accepted, capsys):
    """No list of codes: a code that a later kind adds counts from the day it is registered."""
    args, late = SimpleNamespace(strict=True), []
    for code in WARNINGS:
        d = pipe()
        if accepted:
            d["physics"]["p"]["accept"] = {code: "known"}
        doc = Document.from_dict(d)
        again = doc.copy()
        again.diagnostics = DiagnosticList()                # a stage that runs again starts a new list
        for one in (doc, doc.copy(), again):                # most kinds solve a copy of the document
            one.diagnostics.append(units.Diagnostic(code, "results.somewhere", "raised by the run"))
            if _strict_exit(args, doc, SimpleNamespace(doc=one)) != (0 if accepted else 3):
                late.append(code)
            assert _strict_exit(SimpleNamespace(strict=False), doc, SimpleNamespace(doc=one)) == 0
    assert late == []


def test_the_physics_entry_of_every_type_takes_accept():
    from simcase import registry, slots
    patterns = {e["pattern"] for e in json.loads(slots.generate())["slots"]}
    types = {t for kind in registry.kinds() if kind.slots is not None for t in kind.types}
    assert not [t for t in types if "physics.*{" + t + "}.accept" not in patterns]


def test_an_accept_that_nothing_needed_is_reported(tmp_path, capsys):
    d = pipe()
    d["physics"]["p"]["accept"] = {"W-LAMINAR-LIMIT": "known", "W-COIL-RESOLUTION": "never"}
    assert strict(d, tmp_path, "unused", capsys)[0] == 0
    found = json.loads((tmp_path / "unused" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
    assert [x["path"] for x in found if x["code"] == "I-ACCEPT-UNUSED"] == ["physics.p.accept.W-COIL-RESOLUTION"]


def test_an_unused_accept_says_what_became_of_its_warning():
    from physmat.units import Diagnostic

    from simcase.diagnostics import acknowledge, note_unused_accepts

    def notes(accepts, *found):
        doc = SimpleNamespace(_resolution=SimpleNamespace(accepts=accepts), data={"physics": {"p": {}}}, views=None)
        doc.diagnostics = [found_by_run(doc, d) if late else d for d, late in found]
        note_unused_accepts(doc)
        note_unused_accepts(doc)                            # once each
        return {d.path: d.message for d in doc.diagnostics if d.code == "I-ACCEPT-UNUSED"}
    skin, size = Diagnostic("W-COIL-RESOLUTION", "mesh.element_size", ""), "mesh.element_size"
    # covered beside the value: the entry's is the one that is left, with the same reason or another
    for reason in ("known", "other"):
        (said,) = notes({size: {"W-COIL-RESOLUTION": "known"}, "physics.p": {"W-COIL-RESOLUTION": reason}}, (skin, True)).items()
        assert said == ("physics.p.accept.W-COIL-RESOLUTION", "W-COIL-RESOLUTION was already acknowledged at mesh.element_size; this acknowledgement can be removed")
    # a warning of a written value, which the entry's accept does not reach
    (said,) = notes({"physics.p": {"W-MAGNITUDE": "known"}}, (Diagnostic("W-MAGNITUDE", "materials.m.density", ""), False)).items()
    assert said == ("physics.p.accept.W-MAGNITUDE", "W-MAGNITUDE was raised at materials.m.density, which this accept does not reach: "
                                                    "write it beside that value")
    assert list(notes({"physics.p": {"W-COIL-RESOLUTION": "known"}}).values()) == ["the run raised no W-COIL-RESOLUTION; this acknowledgement can be removed"]
    assert notes({size: {"W-COIL-RESOLUTION": "known"}}, (skin, True)) == {}
    assert notes({"materials.m.density": {"W-MAGNITUDE": "x"}}, (acknowledge(Diagnostic("W-MAGNITUDE", "materials.m.density.value", ""), "x"), False)) == {}


def test_accept_is_found_at_the_path_and_in_the_blocks_above_it():
    from physmat.units import Diagnostic
    accepts = {"physics.p": {"W-COIL-RESOLUTION": "entry"}, "physics.p.voltages": {"W-LAMINAR-LIMIT": "value"}}
    doc = SimpleNamespace(_resolution=SimpleNamespace(accepts=accepts), data={"physics": {"p": {}}})
    reason = lambda code, path: found_by_run(doc, Diagnostic(code, path, "")).acknowledged
    assert reason("W-LAMINAR-LIMIT", "physics.p.voltages.values[1]") == "value"
    assert reason("W-COIL-RESOLUTION", 'physics.p.voltages["a b"][0]') == "entry"
    assert reason("W-COIL-RESOLUTION", "results.fatigue") == "entry" and reason("W-LAMINAR-LIMIT", "physics.p") is None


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
