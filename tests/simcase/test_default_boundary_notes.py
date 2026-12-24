# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""I-DEFAULT-BOUNDARY compares the curves or faces that names hold, not the names: a side under a selection has its condition."""
import copy

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from test_shared_boundary_edges import named, strip, with_selection

#: kind -> (example, maps whose boundaries a selection may name instead of the side)
NOTES = {"buoyant_cavity": ("prescribed_temperature",), "elastic_regions": ("prescribed_displacement",), "em_electrostatics_two_layer_capacitor":
         ("prescribed_electric_potential",), "em_magnetostatics_busbar_pair": ("prescribed_magnetic_vector_potential",), "flow_channel_post":
         ("prescribed_velocity", "traction"), "transient_channel_startup": ("prescribed_velocity", "traction"), "joule_temperature_regions":
         ("prescribed_electric_potential", "prescribed_temperature"), "species_tubular_reactor": ("mass_transfer",), "thermoelastic_regions":
         ("prescribed_temperature", "prescribed_displacement"), "phase_field_edge_crack": ("prescribed_displacement",), "conjugate_chip_channel": ("prescribed_temperature",)}


def default_notes(d):
    doc = Document.from_dict(d)
    doc.validate()
    return {str(n.path) for n in doc.diagnostics if n.code == "I-DEFAULT-BOUNDARY"}, [n.message for n in doc.diagnostics if n.code == "I-DEFAULT-BOUNDARY"]


@pytest.mark.parametrize("name, key", [(n, k) for n, keys in NOTES.items() for k in keys])
def test_a_side_held_by_a_selection_is_not_said_to_be_free(name, key):
    d = named(name)
    before, _ = default_notes(copy.deepcopy(d))
    entry = next(e for e in d["physics"].values() if isinstance(e, dict))
    side = next(s for s in entry[key] if s in ("left", "right", "bottom", "top"))
    d, entry = with_selection(d, side, entry["type"])
    entry[key] = {"again" if k == side else k: v for k, v in entry[key].items()}
    assert default_notes(copy.deepcopy(d))[0] == before
    del entry[key]["again"]                                                                # nothing holds it now
    try:
        assert any(p.endswith("." + side) for p in default_notes(d)[0] - before)
    except DocumentError:
        pass                                                                                # the kind needs that condition


@pytest.mark.parametrize("held, said", [({"left": "300 K"}, {"right", "bottom", "top"}), ({"again": "300 K"}, {"right", "bottom", "top"}),
                                        ({"half": "300 K"}, {"left", "right", "bottom", "top"})])
def test_a_part_of_a_side_is_said_to_be_free(held, said):
    d = strip({"type": "thermal.steady2d", "prescribed_temperature": held}, {}, [0, 1])
    d["study"], d["materials"]["m"] = {"type": "single"}, {"source": "test", "thermal_conductivity": "1 W/(m K)"}
    component = d["geometry"]["components"]["c"]
    component["features"] = [{"type": "rect", "name": "low", "material": "m", "x": 0, "y": 0, "w": 0.125, "h": 0.5}]
    component["selections"] = {"again": {"boundary": "left"}, "half": {"boundary": "low.left"}}
    paths, messages = default_notes(d)
    assert {p.rsplit(".", 1)[1] for p in paths} == said
    assert any(m.startswith("a part of side 'left' has no condition") for m in messages) == ("half" in held)


def test_the_inlet_of_a_conjugate_document_may_be_a_selection():
    """It was refused: "fluid enters through 'left' ... and 'left' has no temperature"."""
    temperatures = []
    for named_by in ("left", "again"):
        d, entry = with_selection(named("conjugate_chip_channel"), "left", "thermal.conjugate2d")
        entry["prescribed_temperature"] = {named_by: "300 K"}
        temperatures.append(run(Document.from_dict(d), verbose=False).heat.temperature)
    np.testing.assert_array_equal(*temperatures)
    d, entry = with_selection(named("conjugate_chip_channel"), "right", "thermal.conjugate2d")
    entry["prescribed_temperature"] = {"again": "300 K"}
    with pytest.raises(DocumentError, match="fluid enters through 'left'"):
        run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("kind", ["thermal.steady3d", "thermal.transient3d", "joule.steady3d"])
def test_a_face_held_by_a_selection_in_3d(kind):
    electric = kind.startswith("joule")
    entry = {"type": kind, "prescribed_temperature": {"z0": "300 K"}}
    material = {"source": "test", "thermal_conductivity": "1 W/(m K)"}
    if electric:
        entry["prescribed_electric_potential"], material["electrical_conductivity"] = {"z0": "0 V", "z1": "1 V"}, "1 S/m"
    if "transient" in kind:
        entry["initial_temperature"] = "300 K"
        material |= {"volumetric_heat_capacity": "1e6 J/(m^3 K)"}
    box = {f"{a}{end}": v for a in "xyz" for end, v in (("min", 0), ("max", 1))}
    d = {"openphysics": "0.3", "name": "cube", "geometry": {"version": 1, "components": {"c": {
             "dimension": "3d", "length_unit": "m", "domain": box, "background": {"material": None},
             "features": [{"name": "body", "type": "box", **box, "material": "m"}], "selections": {"again": {"boundary": "z0"}}}}},
         "materials": {"m": material}, "physics": {"p": entry}, "mesh": {"element_size": "0.5 m"},
         "study": {"type": "transient", "time": {"unit": "s", "values": [0, 1]}} if "transient" in kind else {"type": "single"},
         "results": {"save_fields": False, "plots": False}}
    before, _ = default_notes(copy.deepcopy(d))
    assert before and not any(p.endswith(".z0") for p in before)
    for key in ("prescribed_temperature", "prescribed_electric_potential"):
        if key in entry:
            entry[key] = {"again" if k == "z0" else k: v for k, v in entry[key].items()}
    assert default_notes(d)[0] == before
