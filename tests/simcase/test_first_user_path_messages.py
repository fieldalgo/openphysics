# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a first user reads when an example is changed in one place: each message names the way on, and following it works."""
import copy
import json
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.cli import main

EXAMPLES = Path(__file__).parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def through(data):
    lines = run(Document.from_dict(data), verbose=False).log
    (line,) = [x for x in lines if x.startswith("heat through the boundary: ")]
    return [float(x) for x in re.findall(r"([0-9.e+-]+) W(?:/m)? (?:in|out)", line)]


def test_a_steady_heat_run_prints_the_heat_that_crosses_the_boundary():
    """Net outward heat is zero without a source; the series resistance of the tutorial gives what flows."""
    wall = example("layered_wall")
    assert through(wall) == pytest.approx([50 / 0.051 * 0.01] * 2, rel=1e-5)
    wall["materials"]["low_k"]["thermal_conductivity"] = "2 W/(m K)"
    assert through(wall) == pytest.approx([50 / 0.036 * 0.01] * 2, rel=1e-5)
    assert through(example("thermal_slab")) == pytest.approx([12.5 * 35 / 0.030 * 0.020] * 2, rel=1e-5)     # two fixed sides
    mixed = run(Document.from_dict(example("thermal_mixed")), verbose=False).summary()
    into, out = through(example("thermal_mixed"))
    assert out - into == pytest.approx(mixed["generated_heat_rate_per_depth"]["value"], rel=1e-5)


@pytest.mark.parametrize("written", ["physmat:copper", "copper"])
def test_a_library_name_in_place_of_a_record_says_where_it_goes(written):
    wall = example("layered_wall")
    wall["materials"]["low_k"] = written
    with pytest.raises(DocumentError, match='write "physmat:copper" where the geometry says "low_k"') as caught:
        Document.from_dict(wall).validate()
    assert caught.value.code == "E-VALUE-FORM"
    del wall["materials"]["low_k"]                                                   # as the message says
    wall["geometry"]["background"]["material"] = "physmat:copper"
    Document.from_dict(wall).validate()
    wall["materials"]["low_k"] = "no such name"
    with pytest.raises(DocumentError, match=r"materials\.low_k: expected an object \(E-VALUE-FORM\)$"):
        Document.from_dict(wall).validate()


def test_a_refusal_that_says_no_record_is_needed_is_right():
    """In one shipped document of each physics: written as told, the library name is taken; elsewhere the message says
    to write values. (It used to promise it for every physics, and 5 in 92 took it.)"""
    told, seen = 0, set()
    for path in sorted(EXAMPLES.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        types = tuple(entry["type"] for entry in data["physics"].values())
        records = [name for name, record in (data.get("materials") or {}).items() if isinstance(record, dict)]
        if types in seen or not records:
            continue
        seen.add(types)
        for library in ("physmat:copper", "physmat:Si"):
            tree = {**data, "materials": {**data["materials"], records[0]: library}}
            with pytest.raises(DocumentError) as caught:
                Document.from_dict(tree).validate()
            if "needs no record" not in str(caught.value):
                assert "write the values" in str(caught.value).lower(), path.name
                continue
            told += 1
            follow = {**data, "materials": {k: v for k, v in data["materials"].items() if k != records[0]},
                      "geometry": json.loads(json.dumps(data["geometry"]).replace(f'"material": {json.dumps(records[0])}',
                                                                                  f'"material": "{library}"'))}
            Document.from_dict(follow).validate()
    assert told >= 5 and len(seen) > 80


def test_heat_that_enters_and_leaves_through_one_face_is_counted_both_ways():
    """1000 W/m^2 of sunlight on a face that convection cools: 10 W/m in and 10 W/m out of a 10 mm face, not nothing."""
    slab = {"openphysics": "0.3", "name": "sun", "materials": {},
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10}},
            "physics": {"heat": {"type": "thermal.steady2d", "thermal_conductivity": "1 W/(m K)", "prescribed_temperature": {},
                                 "inward_heat_flux": {"right": "1000 W/m^2"},
                                 "convection": {"right": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}}},
            "mesh": {"subdivision_count": [8, 4]}}
    assert through(slab) == pytest.approx([10, 10], rel=1e-5)
    slab["geometry"] = {"version": 1, "components": {"c": {"dimension": "2d", "length_unit": "mm", "depth": None,
                        "domain": slab["geometry"]["domain"], "background": {"material": "brick"}}}}
    slab["materials"] = {"brick": {"thermal_conductivity": "1 W/(m K)"}}
    del slab["physics"]["heat"]["thermal_conductivity"], slab["physics"]["heat"]["prescribed_temperature"]
    slab["mesh"] = {"element_size": "2 mm"}
    assert through(slab) == pytest.approx([10, 10], rel=1e-5)


def test_radiation_across_a_cavity_is_not_heat_through_the_boundary():
    """A hot and a cold side, and a hole whose faces radiate to each other: what enters at one side leaves at the other,
    and the exchange in the hole is not added to it."""
    size = {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40}
    block = {"openphysics": "0.3", "name": "cavity", "materials": {"brick": {"thermal_conductivity": "0.5 W/(m K)"}},
             "geometry": {"version": 1, "components": {"c": {
                 "dimension": "2d", "length_unit": "mm", "depth": None, "domain": size, "background": {"material": "brick"},
                 "features": [{"name": "hole", "type": "rect", "x": 10, "y": 10, "w": 20, "h": 20, "material": None}]}}},
             "physics": {"heat": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "600 K", "right": "400 K"},
                                  "enclosure_radiation": {"outer": {"emissivity": 0.8, "ambient_temperature": "300 K"}}}},
             "mesh": {"element_size": "2 mm"}}
    result = run(Document.from_dict(block), verbose=False)
    into, out = through(block)
    exchange = np.asarray(result.solution.outward_enclosure_radiative_heat_rate_per_depth)
    held = np.asarray(result.solution.reaction_heat_rate_per_depth)
    assert exchange[exchange > 0].sum() > 0.02 * into
    assert into == pytest.approx(held[held > 0].sum(), rel=1e-5) and out == pytest.approx(into, rel=1e-3)


def test_a_source_on_a_material_name_lists_the_regions():
    wall = example("layered_wall")
    wall["physics"]["heat"]["heat_source_density"] = {"high_k": "2e5 W/m^3"}
    with pytest.raises(DocumentError, match=r"expected one of \['background', 'left_layer'\]"):
        Document.from_dict(wall).validate()


def test_an_output_point_outside_the_body_names_the_output_and_the_body():
    chip = example("state_space_chip_plate")
    chip["physics"]["heat"]["outputs"]["corner"]["position"] = ["0 mm", "0 mm", "9 mm"]
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(chip), verbose=False)
    assert str(caught.value) == ("physics.heat.outputs.corner.position: the point (0, 0, 0.009) m is outside the body, which lies in "
                                 "x = 0 to 0.02 m; y = 0 to 0.02 m; z = 0 to 0.007 m")
    assert caught.value.code == "E-SELECTION-UNKNOWN"


@pytest.mark.parametrize("command", [["validate"], ["run", "-q"]])
def test_strict_names_the_open_warnings_even_when_quiet(command, tmp_path, capsys):
    wall = example("layered_wall")
    wall["mesh"]["element_size"] = "30 mm"
    path = tmp_path / "wall.json"
    path.write_text(json.dumps(wall), encoding="utf-8")
    assert main([*command, str(path), "--strict"]) == 3
    said = capsys.readouterr()
    assert "W-GEOMETRY-SCALE at geometry" in said.out + said.err


def test_a_compressible_document_shows_the_mach_number_of_each_state():
    wedge = example("compressible_wedge_oblique_shock")
    assert "supersonic_inflow on left (Mach 2), top (Mach 2)" in Document.from_dict(copy.deepcopy(wedge)).summary()
    wedge["physics"]["gas"]["supersonic_inflow"]["left"]["prescribed_velocity"] = ["1041.6 m/s", "0 m/s"]
    text = Document.from_dict(wedge).summary()
    assert "supersonic_inflow on left (Mach 3), top (Mach 2)" in text and "initial state: one state (Mach 2)" in text


def test_a_plate_gives_its_largest_stress():
    """A shelf on two supports, 800 x 250 x 18 mm with 20 kg on it: 6 M / t^2 = 1.45 MPa in the middle, 5 w L^4 / (384 E I)."""
    shelf = example("plate_mindlin_square")
    shelf["geometry"].update(length_unit="mm", domain={"xmin": 0, "xmax": 800, "ymin": 0, "ymax": 250})
    shelf["mesh"]["subdivision_count"] = [48, 16]
    shelf["physics"]["plate"].update(youngs_modulus="9 GPa", thickness="18 mm", gauge_pressure="981 Pa",
                                     supports={"left": "simply_supported", "right": "simply_supported"})
    result = run(Document.from_dict(shelf), verbose=False)
    summary = result.summary()
    assert summary["maximum_displacement"]["value"] == pytest.approx(1.196e-3, rel=0.03)
    assert summary["maximum_von_mises_stress"] == {"value": pytest.approx(1.453e6, rel=0.05), "unit": "Pa"}
    assert any(line.startswith("largest von Mises stress on the faces") for line in result.log)
    assert "maximum_von_mises_stress" not in run(Document.from_dict(example("plate_angle_ply_clamped")), verbose=False).summary()


@pytest.mark.parametrize("key, written, way", [
    ("heat_source_density", "60 W", "Divide the power of the part by its volume."),
    ("gauge_pressure", "20 kg", "The weight of a mass is 9.81 N per kg; divide it by the area that carries it."),
    ("gauge_pressure", "200 N", "Divide the force by the area that carries it.")])
def test_a_power_or_a_weight_says_how_it_becomes_a_density_or_a_pressure(key, written, way):
    from physmat import units
    message = units.convert(written, key).error.message
    assert message.endswith(way) and "Did you mean" not in message


def test_a_run_whose_document_writes_celsius_prints_celsius_too():
    slab = example("thermal_slab")
    ((name, side),) = [(n, s) for n, p in slab["physics"].items() for s in list(p["prescribed_temperature"])[:1]]
    line = lambda: next(x for x in run(Document.from_dict(slab), verbose=False).log if x.startswith("temperature: "))
    assert "degC" not in line()
    slab["physics"][name]["prescribed_temperature"][side] = "20 degC"
    assert "degC)" in line()
    chip = example("thermal_chip_stack3d")
    chip["physics"]["heat"]["convection"]["z0"]["ambient_temperature"] = "26.85 degC"
    (warm,) = [x for x in run(Document.from_dict(chip), verbose=False).log if x.startswith("temperature: ")]
    assert warm == "temperature: 340 K to 348.633 K (66.85 to 75.48 degC)"
