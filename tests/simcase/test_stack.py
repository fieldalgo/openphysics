# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""simcase.stack: the layer stack and material values of one document, as simcase itself uses them.

Identity checks compare doubles by ``float.hex`` (bit-identical), never by a tolerance.
"""

import copy
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import physmat
from simcase import Document, DocumentError, run
from simcase.geometry_document import layer_stack
from simcase.stack import StackError, read_stack

COLUMN = Path(__file__).parent / "data" / "layered_column.json"
CU = "physmat:copper_vs_temperature"
TEMPERATURES = (150.0, 293.15, 316.5, 319.01, 330.26, 1357.6)


def column() -> dict:
    return json.loads(COLUMN.read_text(encoding="utf-8"))


def same(a, b) -> bool:
    return type(a) is type(b) and (a.hex() == b.hex() if isinstance(a, float) else a == b)


@pytest.fixture(scope="module")
def stack():
    return read_stack(COLUMN)


@pytest.fixture(scope="module")
def heat(stack):
    return run(stack.document, verbose=False)


def test_g1_levels_are_the_pm_grid_rounded_once(stack):
    st = layer_stack(stack.document.geometry_model, "column")
    expected = [float(Fraction(k, 10 ** 12)) for k in st.levels]
    assert len(stack.levels) == 6
    assert all(same(a, b) for a, b in zip(stack.levels, expected))
    feature = stack.document.geometry_model.components["column"].features[0]
    for lay, raw in zip(stack.layers, feature.data["layers"]):
        assert same(lay.thickness, float(Fraction(raw["thickness"], 10 ** 12)))
    assert [lay.name for lay in stack.layers] == ["core", "plane", "buildup", "interposer", "memory"]
    assert [lay.material for lay in stack.layers] == ["substrate", CU, "buildup", "silicon", "memory"]
    assert stack.footprint == ((0.0, float(Fraction(115, 10 ** 4))), (0.0, float(Fraction(76, 10 ** 4))))


def test_g2_the_heat_mesh_places_every_level(stack, heat):
    z = set(np.unique(np.asarray(heat.node_coordinates)[:, 2]).tolist())
    for level in stack.levels:
        assert level in z, level.hex()


def test_h2_heat_balance(heat):
    s = heat.summary()
    # the density is written with 7 significant digits, so the heat is 10 W to about 1e-6
    assert s["generated_heat_rate"]["value"] == pytest.approx(10.0, rel=1e-6)
    assert abs(s["heat_rate_imbalance"]["value"]) <= 1e-9


def test_m1_constants_are_the_values_simcase_holds(stack):
    si = stack.document.si["materials"]
    for lay in stack.layers:
        if lay.material.startswith("physmat:"):
            continue
        for key, held in si[lay.material].items():
            assert same(stack.value(lay.name, key), held)
            assert same(stack.value(lay.material, key), held)
    assert stack.value("buildup", "relative_permittivity") == complex(3.3)


def test_m1_a_layer_reads_its_own_material_when_its_name_is_another_materials_name():
    """Added after the first run of injection j5 (look-up by layer name) passed unnoticed: in the column every
    layer named like a material uses that material."""
    doc = column()
    doc["geometry"]["components"]["column"]["features"][0]["layers"][3]["name"] = "substrate"   # silicon layer
    s = read_stack(doc)
    assert s.layer("substrate").material == "silicon"
    assert same(s.value("substrate", "thermal_conductivity"), 120.0)
    assert same(s.value("core", "thermal_conductivity"), 1.1)


def test_m2_tables_are_physmat_tables(stack):
    sigma = physmat.material("copper_vs_temperature").properties["electrical_conductivity"].value
    for t in TEMPERATURES:
        assert same(stack.value("plane", "electrical_conductivity", temperature=t), float(sigma(t)))
    assert same(stack.value("plane", "electrical_conductivity", temperature="316.5 K"), float(sigma(316.5)))
    k = physmat.material("copper_vs_temperature").properties["thermal_conductivity"].value
    held = stack.document.si["materials"][CU]["thermal_conductivity"]
    assert held["model"] == "temperature_table"
    assert np.array_equal(np.asarray(held["temperature"]), np.asarray(k.temperature))
    assert np.array_equal(np.asarray(held["values"]), np.asarray(k.values))
    for t in TEMPERATURES:
        assert same(stack.value("plane", "thermal_conductivity", temperature=t), float(k(t)))


def test_a_local_temperature_table_is_evaluated_and_bounded():
    doc = column()
    doc["materials"]["memory"]["thermal_conductivity"] = {
        "model": "temperature_table", "temperature": {"unit": "K", "values": [250, 350, 450]},
        "values": {"unit": "W/(m K)", "values": [20, 18, 15]}}
    s = read_stack(doc)
    assert same(s.value("memory", "thermal_conductivity", temperature=300.0), 19.0)
    assert same(s.value("memory", "thermal_conductivity", temperature=450.0), 15.0)
    with pytest.raises(StackError) as e:
        s.value("memory", "thermal_conductivity", temperature=450.000001)
    assert e.value.code == "E-DOMAIN"


def test_a_physmat_constant_record_gives_its_constant():
    doc = column()
    doc["geometry"]["components"]["column"]["features"][0]["layers"][3]["material"] = "physmat:silicon"
    s = read_stack(doc)
    assert same(s.value("interposer", "thermal_conductivity"),
                float(physmat.material("silicon").properties["thermal_conductivity"].value))


@pytest.mark.parametrize("call, code", [
    (lambda s: s.layer("lid"), "E-KEY-UNKNOWN"),
    (lambda s: s.value("lid", "thermal_conductivity"), "E-KEY-UNKNOWN"),
    (lambda s: s.value("plane", "conductivity"), "E-KEY-UNKNOWN"),
    (lambda s: s.value("core", "electrical_conductivity"), "E-PROPERTY-MISSING"),
    (lambda s: s.value("plane", "youngs_modulus", temperature=300), "E-PROPERTY-MISSING"),
    (lambda s: s.value("plane", "electrical_conductivity"), "E-KEY-MISSING"),
    (lambda s: s.value("plane", "electrical_conductivity", temperature=149.9), "E-DOMAIN"),
    (lambda s: s.value("plane", "electrical_conductivity", temperature=1357.7), "E-DOMAIN"),
    (lambda s: s.value("plane", "electrical_conductivity", temperature=0.0), "E-DOMAIN"),
    (lambda s: s.value("plane", "electrical_conductivity", temperature=math.nan), "E-DOMAIN"),
    (lambda s: s.value("plane", "electrical_conductivity", temperature="300 m"), "E-UNIT-DIMENSION"),
    (lambda s: s.value("core", "thermal_conductivity", temperature=-1.0), "E-DOMAIN"),
])
def test_r1_refusals_of_the_stack(stack, call, code):
    with pytest.raises(StackError) as e:
        call(stack)
    assert e.value.code == code
    assert e.value.path


@pytest.mark.parametrize("end", [150.0, 1357.6])
def test_r2_no_extrapolation_at_either_end(stack, end):
    assert stack.value("plane", "electrical_conductivity", temperature=end) > 0
    outside = end - 1e-9 if end < 1000 else end + 1e-9
    with pytest.raises(StackError) as e:
        stack.value("plane", "electrical_conductivity", temperature=outside)
    assert e.value.code == "E-DOMAIN"
    assert "150" in str(e.value) and "1357.6" in str(e.value)


def _footprint_layers():
    doc = column()
    doc["geometry"]["components"]["pads"] = {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": 11.5, "ymin": 0, "ymax": 7.6}, "background": {"material": "substrate"},
        "features": [{"name": "pad", "type": "rect", "x": 1, "y": 1, "w": 2, "h": 2, "material": "silicon"}]}
    doc["geometry"]["components"]["column"]["features"][0]["layers"][0] = {"name": "core", "thickness": 1.155,
                                                                          "footprint": "pads"}
    return doc


def _two_features():
    doc = column()
    doc["geometry"]["components"]["column"]["features"].append(
        {"name": "lid", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 1.95, "zmax": 2.0,
         "material": "silicon"})
    doc["geometry"]["components"]["column"]["domain"]["zmax"] = 2.0
    return doc


def _two_d():
    return {"openphysics": "0.3", "name": "plate",
            "geometry": {"version": 1, "components": {"plate": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}, "background": {"material": "m"},
                "features": []}}},
            "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K"}}},
            "mesh": {"element_size": "0.5 mm"}}


@pytest.mark.parametrize("make", [_two_features, _two_d])
def test_r1_unsupported_geometry_is_refused_by_name(make):
    doc = make()
    Document.from_dict(doc)               # simcase accepts the variant: the refusal is the stack's own
    with pytest.raises(StackError) as e:
        read_stack(doc)
    assert e.value.code == "E-CONTRACT"


def test_r1_footprint_layers_are_refused():
    """No 3d kind of this release accepts a footprint component beside the 3d one, so simcase's own reader
    refuses the document before the stack reads it; the stack's own footprint check stays as a guard."""
    with pytest.raises(DocumentError) as e:
        read_stack(_footprint_layers())
    assert "E-CONTRACT" in {d.code for d in e.value.diagnostics if d.severity == "error"}


@pytest.mark.parametrize("edit, code", [
    (lambda d: d["geometry"]["components"]["column"]["features"][0]["layers"][4].update(material="dram"),
     "E-MATERIAL-UNKNOWN"),
    (lambda d: d["geometry"]["components"]["column"]["features"][0]["layers"][1].update(
        material="physmat:copper_vs_temp"), "E-LIBRARY-UNKNOWN"),
    (lambda d: d["materials"]["buildup"].update(electrical_conductivity="-1 S/m"), "E-DOMAIN"),
    (lambda d: d["materials"]["buildup"].update(loss_tangent=0.005), "E-CONTRACT"),
])
def test_r1_refusals_through_simcase(edit, code):
    doc = column()
    edit(doc)
    with pytest.raises(DocumentError) as e:
        read_stack(doc)
    assert code in {d.code for d in e.value.diagnostics if d.severity == "error"}


def test_the_reader_takes_every_form_of_the_same_document(stack):
    text = COLUMN.read_text(encoding="utf-8")
    for form in (str(COLUMN), COLUMN, text, text.encode("utf-8"), column(), Document.loads(text)):
        s = read_stack(form)
        assert s.layers == stack.layers and s.footprint == stack.footprint
    with pytest.raises(TypeError):
        read_stack(3)


def test_a_document_is_not_changed_by_reading_its_stack():
    doc = column()
    before = copy.deepcopy(doc)
    read_stack(doc)
    assert doc == before
