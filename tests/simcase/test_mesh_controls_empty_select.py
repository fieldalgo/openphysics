# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``mesh.controls`` selector that selects nothing is refused, as an empty named selection is.

A rect feature's parts are ``.left``, ``.right``, ``.bottom`` and ``.top``; ``.boundary`` exists only for
circles, so ``"pin.boundary"`` on a rect, like ``"outer"`` on a component with no outer edge of its own,
resolves to no curve. Such a control was accepted and graded nothing: the mesh was that of no control.

(a) on 2D region documents (axisymmetric steady heat, planar transient heat) an empty select is
    refused at validation with ``E-SELECTION-UNKNOWN`` at ``mesh.controls[i].select``;
(b) a select that names something is taken as before (the node counts of the grading are unchanged);
(c) an empty named selection marked ``optional`` still passes, as it does under ``selections``;
(d) a 3D ``element_size`` control on an empty region selection is refused with ``E-CONTRACT`` at
    ``mesh.controls[i]``, as the 3D distance grading already was.

(b) pins Linux's node counts. A Delaunay refinement's exact node count is not a cross-platform property, so
on macOS and Windows (b) asserts what it claims instead: the select grades its own target. With N(none) the
same document meshed there with no control (1,102 nodes on Linux), r = N(select) / N(none) must lie nearer, in
log, to its Linux ratio than to either outcome (b) excludes: the control ignored (r = 1) or the other target
graded (pin.right 9157/1102 against pin 44424/1102), that is |ln(r / r_Linux)| < ln(44424/9157)/2.
"""
import copy
import json
import math
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, run
from simcase.geometry_document import GeometryError
from simcase.geometry_engine3d import build_mesh3d
from platform_values import ON_LINUX

GRADING = {"near": "0.01 mm", "far": "0.1 mm", "refinement_distance": "0.2 mm"}
CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"


def pin(select, *, kind="thermal.steady2d", dimension="axisymmetric", selections=None, control=GRADING):
    """r (or x) 0..0.5 mm, z (or y) 0..10 mm with a rect "pin" 0..0.2 mm; one control on ``select``."""
    comp = {"dimension": dimension, "length_unit": "mm", "domain": {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 10},
            "background": {"material": "shell"},
            "features": [{"name": "pin", "type": "rect", "x": 0, "y": 0, "w": 0.2, "h": 10, "material": "core"}]}
    if dimension == "2d":
        comp["depth"] = "1 m"
    if selections:
        comp["selections"] = selections
    materials = {"core": {"thermal_conductivity": "2 W/(m K)"}, "shell": {"thermal_conductivity": "0.5 W/(m K)"}}
    physics = {"type": kind, "prescribed_temperature": {"right": "300 K"}}
    study = {"type": "single"}
    if kind == "thermal.transient2d":
        for m in materials.values():
            m["volumetric_heat_capacity"] = "1.8e6 J/(m^3 K)"
        physics["initial_temperature"] = "300 K"
        study = {"type": "transient", "time": {"unit": "s", "values": [0.0, 1.0]}}
    return {"openphysics": "0.3", "name": "pin", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials, "physics": {"h": physics},
            "mesh": {"element_size": "0.1 mm", "controls": [{"select": select, **control}]},
            "study": study, "results": {"save_fields": False, "plots": False}}


def refused(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    return err.value


@pytest.mark.parametrize("kind,dimension", [("thermal.steady2d", "axisymmetric"), ("thermal.transient2d", "2d")])
@pytest.mark.parametrize("select", ["pin.boundary", "outer"])
def test_a_2d_select_that_selects_nothing_is_refused(kind, dimension, select):
    err = refused(pin(select, kind=kind, dimension=dimension))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")
    assert f'select "{select}" selects nothing' in str(err) and "component 'c'" in str(err)


def test_an_empty_size_control_is_refused_too():
    err = refused(pin({"any": []}, control={"element_size": "0.01 mm"}))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")


GRADED = {"pin.right": 9_157, "pin": 44_424}      # Linux node counts with the control
UNGRADED = 1_102                                    # Linux node count with no control


@pytest.mark.parametrize("select,nodes", [("pin.right", 9_157), ("pin", 44_424)])
def test_a_select_that_names_something_is_graded_as_before(select, nodes, record_property):
    result = run(Document.from_dict(pin(select)), verbose=False)
    if ON_LINUX:
        assert len(result.node_coordinates) == nodes
        return
    plain = len(run(Document.from_dict(pin("none", selections={"none": {"boundary": "pin.boundary",
                                                                         "optional": True}})),
                    verbose=False).node_coordinates)
    ratio = len(result.node_coordinates) / plain
    linux = {k: v / UNGRADED for k, v in GRADED.items()}
    distance = abs(math.log(ratio / linux[select]))
    nearest_wrong = min(abs(math.log(wrong / linux[select])) for wrong in [1.0] + [v for k, v in linux.items()
                                                                                    if k != select])
    record_property("grading_ratio", json.dumps({"nodes": len(result.node_coordinates), "no_control": plain,
                                                 "ratio": ratio, "linux_ratio": linux[select]}))
    assert distance < nearest_wrong / 2, (ratio, linux[select], distance, nearest_wrong / 2)


def test_an_optional_empty_named_selection_still_passes():
    data = pin("none", selections={"none": {"boundary": "pin.boundary", "optional": True}})
    Document.from_dict(data).validate()
    assert len(run(Document.from_dict(data), verbose=False).node_coordinates) == 1_102     # as with no control


def test_a_3d_element_size_on_an_empty_region_selection_is_refused():
    data = json.loads(CARD.read_text(encoding="utf-8"))
    data["mesh"]["controls"] = [{"select": {"any": []}, "element_size": "20 um"}]
    with pytest.raises(GeometryError) as err:
        build_mesh3d(data)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "mesh.controls[0]")
    assert "selects no region" in str(err.value)


def test_a_3d_element_size_on_an_optional_empty_selection_passes():
    data = json.loads(CARD.read_text(encoding="utf-8"))
    comp = next(iter(data["geometry"]["components"].values()))
    comp["selections"] = {"none": {"region": {"material": "physmat:vacuum"}, "optional": True}}   # no vacuum cell
    data["mesh"]["controls"] = [{"select": "none", "element_size": "20 um"}]
    plain = copy.deepcopy(data)
    del plain["mesh"]["controls"]
    assert len(build_mesh3d(data).mesh.nodes) == len(build_mesh3d(plain).mesh.nodes)


@pytest.mark.parametrize("select,words", [
    ("nothing", "select \"nothing\": 'nothing' is not a selection, a region or a feature id"),
    ({"feature": "zzz"}, "select {\"feature\": \"zzz\"}: no feature 'zzz'"),
])
def test_an_unknown_select_names_its_path_once(select, words):
    # the entry's path was written three times: "mesh.controls[0].select: mesh.controls[0]: mesh.controls:
    # select ..."; it is now written once, before the select as the document writes it
    err = refused(pin(select))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")
    assert str(err) == f"mesh.controls[0].select: {words} (E-SELECTION-UNKNOWN)"
    assert str(err).count("mesh.controls") == 1
