# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a document is told when a library material is used where its values do not hold.

Registered before the code: the result does not change (compared with the commit before over the examples; here, against a
local record of the same number); a constant used more than 1 K from its temperature is noted, and warned of from 100 K on
or outside the range of the substance's own tables; a value along one direction is warned of; both can be accepted.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

import physmat
from simcase import Document, run
from simcase.cli import main
from simcase.materials import _LIBRARY_PROPERTY, library_constant, temperature_diagnostic

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
INFO, WARN, WAY = "I-LIBRARY-TEMPERATURE", "W-LIBRARY-TEMPERATURE", "W-LIBRARY-DIRECTION"


def wall(material, left, right, accept=None):
    """The two-layer wall with ``material`` on the left 10 mm and k = 1 W/(m K) on the right 30 mm."""
    tree = json.loads((EXAMPLES / "layered_wall.json").read_text(encoding="utf-8"))
    tree["geometry"]["shapes"][0]["material"] = material
    entry = next(iter(tree["physics"].values()))
    entry["prescribed_temperature"] = {"left": f"{left!r} K", "right": f"{right!r} K"}
    del entry["convection"]
    if accept:
        entry["accept"] = accept
    return tree


def block(material, bottom, top):
    """The same question in 3D: one layer of ``material`` under one of k = 1 W/(m K)."""
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 4},
        "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
            {"name": "low", "thickness": 2, "material": material}, {"name": "high", "thickness": 2, "material": "poor"}]}]}}},
        "materials": {"poor": {"thermal_conductivity": "1 W/(m K)"}},
        "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": f"{bottom} K", "z1": f"{top} K"}}},
        "mesh": {"element_size": "2 mm"}}


def told(tree):
    result = run(Document.from_dict(tree), verbose=False)
    return result, {d.code: d for d in result.doc.diagnostics if "LIBRARY" in d.code}


@pytest.mark.parametrize("material", ["copper", "liquid_water", "sac305", "polyimide", "pet", "Si"])
@pytest.mark.parametrize("make", [wall, block])
def test_a_hot_wall_of_a_constant_is_warned_of(make, material):
    result, found = told(make(f"physmat:{material}", 1600.0, 1500.0))
    assert WARN in found and INFO not in found and "reaches 1600 K" in found[WARN].message
    assert found[WARN].path == f"materials.physmat:{material}"
    assert (WAY in found) == (material in ("polyimide", "pet"))
    assert WARN in json.dumps(result.summary())


def test_the_limits():
    def code(name, low, high):
        d = temperature_diagnostic(name, "thermal_conductivity", low, high, "p", "it is")
        return None if d is None else d.code
    assert code("copper", 293.15, 294.15) is None and code("copper", 293.15, 294.16) == INFO
    assert code("copper", 293.15, 393.1) == INFO and code("copper", 293.15, 393.16) == WARN
    assert code("copper", 193.2, 293.15) == INFO and code("copper", 193.0, 293.15) == WARN
    # water leaves the range of its own tables, 273.15 to 368.15 K, before it is 100 K away
    assert code("liquid_water", 293.15, 368.0) == INFO and code("liquid_water", 293.15, 369.0) == WARN
    assert code("liquid_water", 273.0, 293.15) == WARN and code("liquid_water", 274.0, 293.15) == INFO
    assert code("Si", 299.0, 301.0) is None and code("Si", 299.0, 301.1) == INFO              # a 300 K handbook value
    assert code("copper_vs_temperature", 200.0, 1300.0) is None


def test_every_constant_is_quiet_at_its_own_temperature():
    """Tables that start above the constant's own temperature (silicon and molybdenum: 298.15 K) do not make it a warning."""
    seen = 0
    for name in physmat.names() + physmat.thermomechanical_names() + physmat.electrical_names():
        for key in _LIBRARY_PROPERTY:
            if library_constant(name, key) is None:
                continue
            at = physmat.material(name).properties[_LIBRARY_PROPERTY[key][0]].reference_temperature or 300.0
            assert temperature_diagnostic(name, key, at - 1.0, at + 1.0, "p", "it is") is None, (name, key)
            for t in (at - 10.0, at + 10.0):
                assert temperature_diagnostic(name, key, t, t, "p", "it is").code == INFO, (name, key, t)
            assert temperature_diagnostic(name, key, at, at + 101.0, "p", "it is").code == WARN, (name, key)
            seen += 1
    assert seen > 100


@pytest.mark.parametrize("material", ["silicon", "molybdenum"])
def test_a_wall_at_room_temperature_passes_strict(material, tmp_path):
    tree = wall(f"physmat:{material}", 295.0, 293.15)
    found = told(tree)[1]
    assert WARN not in found and INFO in found
    (tmp_path / "d.json").write_text(json.dumps(tree), encoding="utf-8")
    assert main(["run", str(tmp_path / "d.json"), "--strict", "--quiet", "-o", str(tmp_path / "out")]) == 0
    # the other end of the tables, and 100 K, still count
    code = lambda low, high: temperature_diagnostic(material, "thermal_conductivity", low, high, "p", "it is").code  # noqa: E731
    assert code(193.0, 293.15) == WARN and code(293.15, 394.0) == WARN


def test_only_the_region_that_uses_it_counts():
    """The copper stays near 300 K while the far side is at 3000 K (1000 K in 3D)."""
    _result, found = told(wall("physmat:copper", 293.15, 3000.0))
    assert INFO in found and WARN not in found and "reaches 295" in found[INFO].message
    _result, found = told(block("physmat:copper", 293.15, 1000.0))
    assert INFO in found and WARN not in found


def test_tables_and_local_records_are_silent():
    assert told(wall("physmat:copper_vs_temperature", 1300.0, 400.0))[1] == {}
    assert told(wall("high_k", 1600.0, 400.0))[1] == {}
    assert told(wall("physmat:copper", 293.15, 293.15))[1] == {}


def test_the_answer_is_that_of_a_local_record():
    named, _found = told(wall("physmat:copper", 1600.0, 400.0))
    tree = wall("cu", 1600.0, 400.0)
    tree["materials"]["cu"] = {"thermal_conductivity": "396.9 W/(m K)"}
    assert named.temperature.tobytes() == run(Document.from_dict(tree), verbose=False).temperature.tobytes()


def test_a_value_along_one_direction_is_warned_of_once():
    tree = json.loads((EXAMPLES / "soi_strip.json").read_text(encoding="utf-8"))
    text = json.dumps(tree).replace("physmat:SiO2", "physmat:LiNbO3")
    doc = Document.from_dict(json.loads(text))
    doc.validate()
    found = [d for d in doc.diagnostics if d.code == WAY]
    assert len(found) == 1 and "refractive_index: ordinary ray only" in found[0].message
    assert not [d for d in _validated(tree).diagnostics if d.code == WAY]
    fr4 = [d for d in _validated(wall("physmat:fr4_through_thickness", 300.0, 290.0)).diagnostics if d.code == WAY]
    assert "through the thickness" in fr4[0].message
    frame = json.loads((EXAMPLES / "frame_beam_modes.json").read_text(encoding="utf-8"))
    frame = json.loads(json.dumps(frame).replace("physmat:structural_steel", "physmat:Si"))
    assert "along <110>" in next(d for d in _validated(frame).diagnostics if d.code == WAY).message


def _validated(tree):
    doc = Document.from_dict(tree)
    doc.validate()
    return doc


def test_accept_and_strict(tmp_path):
    plain = wall("physmat:pet", 600.0, 500.0)
    reasons = {WARN: "an estimate", WAY: "a thin film, heat crosses it"}
    _result, found = told(wall("physmat:pet", 600.0, 500.0, reasons))
    assert {c: d.acknowledged for c, d in found.items()} == reasons
    codes = {}
    for name, tree in (("plain", plain), ("one", wall("physmat:pet", 600.0, 500.0, {WAY: "y"})),
                       ("both", wall("physmat:pet", 600.0, 500.0, reasons))):
        (tmp_path / f"{name}.json").write_text(json.dumps(tree), encoding="utf-8")
        codes[name] = main(["run", str(tmp_path / f"{name}.json"), "--strict", "--quiet", "-o", str(tmp_path / name)])
    assert codes == {"plain": 3, "one": 3, "both": 0}
    lithium = json.loads((EXAMPLES / "soi_strip.json").read_text(encoding="utf-8"))
    lithium = json.loads(json.dumps(lithium).replace("physmat:SiO2", "physmat:LiNbO3"))
    next(iter(lithium["physics"].values()))["accept"] = {WAY: "TE light, optic axis along z"}
    assert [d.acknowledged for d in _validated(lithium).diagnostics if d.code == WAY] == ["TE light, optic axis along z"]


def test_buoyant_flow_warns_by_its_reference_temperature():
    tree = json.loads((EXAMPLES / "buoyant_double_glazing.json").read_text(encoding="utf-8"))
    doc = json.dumps(tree)
    assert "physmat:" in doc
    from simcase.buoyant2d import material_notes

    class Prepared:
        material_values = {"physmat:copper": {"thermal_conductivity": {"value": 396.9, "temperature": 293.15,
                                                                      "source": "physmat, constant at 293.15 K"}}}
        region_materials, fluid_regions = {}, set()
        mesh = type("M", (), {"region_names": []})
    for t, code in ((293.65, None), (300.0, INFO), (400.0, WARN)):
        changed = copy.deepcopy(tree)
        next(iter(changed["physics"].values()))["reference_temperature"] = f"{t} K"
        notes = [d.code for d in material_notes(_loose(changed), Prepared)]
        assert notes == ([] if code is None else [code]), t


def _loose(tree):
    """The document without its checks of temperatures against the reference (only the notes are asked for)."""
    try:
        return _validated(tree)
    except Exception:
        return Document.from_dict(tree)
