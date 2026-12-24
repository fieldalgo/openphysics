# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a first user reads when an example is changed in one place: each message names the way on, and following it works."""
import copy
import json
import re
from pathlib import Path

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
