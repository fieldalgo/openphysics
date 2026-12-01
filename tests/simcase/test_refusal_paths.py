# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Refusals that named no place carry the path of what they refuse.

The flat compile of a version 1 component (``geometry_document.to_flat``) and the one-physics
rule (``Document.sole_physics``) raised without a path, and their words do not open with one, so
the reader's diagnostic had the path ``""``. Each now has the path of the value it is about; the
code and the words are what they were.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, examples, geometry_document
from simcase.geometry_document import GeometryError

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
STACK = "geometry.components.stack3d"
VOID = "component 'stack3d': void (material null) needs the stage 2 engine; the flat block's builder meshes every region"


def card(**physics) -> dict:
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    if physics:
        doc["physics"] = physics["physics"]
    return doc


def component(doc) -> dict:
    return doc["geometry"]["components"]["stack3d"]


def first_error(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    return first.code, first.path, first.message


def thermal_2d() -> dict:
    return copy.deepcopy(examples.EXAMPLES["thermal_regions"]["physics"])


@pytest.mark.parametrize("physics", [{}, {"stress": {}}, thermal_2d()], ids=["empty", "entry without type", "a 2d kind"])
def test_a_void_background_is_refused_at_its_material(physics):
    """The flat compile of a 3D component, whichever 2D kind reads it (the fallback kind included)."""
    assert first_error(card(physics=physics)) == ("E-CONTRACT", f"{STACK}.background.material", VOID)


def boxes_only(material) -> dict:
    doc = card(physics={})
    block = component(doc)
    block["background"] = {"material": "Si"}
    block["features"] = [dict(block["features"][1], material=material)]
    return doc


def test_a_void_feature_is_refused_at_its_material():
    assert first_error(boxes_only(None)) == ("E-CONTRACT", f"{STACK}.features[0].material", VOID)


def test_a_background_element_size_is_refused_at_its_path():
    doc = card(physics={})
    component(doc)["background"] = {"material": "Si", "element_size": "5 um"}
    assert first_error(doc) == ("E-CONTRACT", f"{STACK}.background.element_size",
                                "component 'stack3d': a flat block compiled from a component has no background "
                                "element_size")


def test_a_merged_region_is_refused_at_its_feature():
    doc = boxes_only("Cu")
    component(doc)["features"][0]["region"] = "metal"
    assert first_error(doc) == ("E-CONTRACT", f"{STACK}.features[0].region",
                                "feature 'via': merged regions need the stage 2 hand-off")


def homogeneous(dimension) -> dict:
    doc = copy.deepcopy(examples.EXAMPLES["elastic_regions"])
    block = doc["geometry"]["components"]["main"]
    block.update(features=[], background={}, dimension=dimension)
    if dimension == "axisymmetric":
        del block["depth"]
    return doc


def test_an_axisymmetric_component_is_refused_at_its_dimension():
    assert first_error(homogeneous("axisymmetric")) == (
        "E-CONTRACT", "geometry.components.main.dimension", "component 'main': a flat block has no axisymmetric form")


def test_imprint_is_refused_at_finalize_by_the_flat_builder():
    """Not reached by the reader (it compiles for validation); a direct caller gets the path."""
    doc = copy.deepcopy(examples.EXAMPLES["elastic_regions"])
    doc["geometry"]["components"]["main"]["finalize"] = "imprint"
    with pytest.raises(GeometryError) as caught:
        geometry_document.to_flat(geometry_document.parse(doc))
    assert caught.value.path == "geometry.components.main.finalize" and caught.value.code == "E-CONTRACT"
    assert str(caught.value) == ("component 'main': finalize 'imprint' needs the stage 2 engine; the flat block's "
                                 "builder would remove the covered boundaries")


# ---------------------------------------------------------------------------- one physics

def twice(doc):
    doc = copy.deepcopy(doc)
    name = next(iter(doc["physics"]))
    doc["physics"]["second"] = copy.deepcopy(doc["physics"][name])
    return doc, name


@pytest.mark.parametrize("build", [card, lambda: examples.EXAMPLES["soi_strip"], lambda: examples.EXAMPLES["thermal_regions"]],
                         ids=["thermal.steady3d", "em.modes2d", "thermal.steady2d"])
def test_two_physics_are_refused_at_physics(build):
    doc, name = twice(build())
    assert first_error(doc) == ("E-CONTRACT", "physics", f"this document declares 2 physics ({name}, second); "
                                "solving more than one, and coupling them, is not implemented yet")
