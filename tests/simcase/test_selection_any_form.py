# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``any`` in a selection takes a list.

A selector walked whatever stood under ``any``: a string character by character, an object by its
keys. ``{"any": "s"}`` therefore selected a region, a selection or a feature named "s" by accident,
``{"any": ""}`` and ``{"any": {}}`` selected nothing, and a number raised a bare ``TypeError`` from
a 2D document. Each is refused here in words that start where the selector's other refusals do. A
list reads as before (an empty one too), and a tuple, which is how Python writes a list.

The 3D mesh control's own check of ``select`` is in ``test_mesh3d_grading_routes.py``.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, display_complex3d, examples, parse_geometry
from simcase import geometry_engine
from simcase.geometry_document import GeometryError

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
REGION = "aluminium"                                             # a feature id of the 2D example


def planar(select) -> dict:
    tree = copy.deepcopy(examples.EXAMPLES["thermoelastic_regions"])
    tree["mesh"]["controls"] = [{"select": select, "element_size": "0.1 mm"}]
    return tree


def planar_complex():
    return geometry_engine.evaluate(parse_geometry(examples.EXAMPLES["thermoelastic_regions"]))


def solid_complex():
    return display_complex3d(parse_geometry(json.loads(CARD.read_text(encoding="utf-8"))))


NOT_A_LIST = [("a name", REGION, f'"{REGION}"'), ("one character", "a", '"a"'), ("an empty string", "", '""'),
              ("an object", {REGION: 1}, '{"' + REGION + '": 1}'), ("an empty object", {}, "{}"),
              ("a number", 3, "3"), ("null", None, "null"), ("true", True, "true")]
IDS = [row[0] for row in NOT_A_LIST]


@pytest.mark.parametrize("_label, under, shown", NOT_A_LIST, ids=IDS)
def test_the_2d_selector_refuses_what_is_no_list_under_any(_label, under, shown):
    select = {"any": under}
    with pytest.raises(GeometryError) as caught:
        planar_complex().select(select)
    assert caught.value.code == "E-VALUE-FORM"
    assert str(caught.value) == (f"mesh.controls: select {json.dumps(select)}: under \"any\" expected a list of "
                                 f"selections, got {shown}")


@pytest.mark.parametrize("_label, under, shown", NOT_A_LIST, ids=IDS)
def test_the_3d_selector_refuses_what_is_no_list_under_any(_label, under, shown):
    select = {"any": under}
    with pytest.raises(GeometryError) as caught:
        solid_complex().select(select)
    assert caught.value.code == "E-VALUE-FORM"
    assert str(caught.value) == (f"mesh.controls: select {select!r}: under \"any\" expected a list of selections, "
                                 f"got {shown}")
    with pytest.raises(GeometryError) as caught:
        solid_complex().select(select, where="here")                    # the caller's own opening words
    assert str(caught.value) == f'here: under "any" expected a list of selections, got {shown}'


@pytest.mark.parametrize("select, shown", [({"any": [{"any": REGION}]}, f'"{REGION}"'),
                                           ({"any": [REGION, {"any": {}}]}, "{}")], ids=["string", "object"])
def test_a_nested_any_is_held_to_the_same_rule(select, shown):
    with pytest.raises(GeometryError) as caught:
        planar_complex().select(select)
    assert caught.value.code == "E-VALUE-FORM" and str(caught.value).endswith(
        f': under "any" expected a list of selections, got {shown}')


@pytest.mark.parametrize("_label, under, shown", NOT_A_LIST, ids=IDS)
def test_a_2d_document_with_such_a_control_is_refused_at_the_control(_label, under, shown):
    """A region document reports every selector refusal of a control at its ``select``, under the
    code it gives them all; the sentence inside is the selector's."""
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(planar({"any": under}))
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    assert (first.code, first.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")
    assert first.message.endswith(f': under "any" expected a list of selections, got {shown}')


def test_a_list_under_any_reads_as_it_did():
    assert planar_complex().select({"any": [REGION]}) == planar_complex().select(REGION)
    assert planar_complex().select({"any": (REGION,)}) == planar_complex().select(REGION)        # a tuple
    assert planar_complex().select({"any": []}) == ("region", frozenset())                      # unchanged
    assert Document.from_dict(planar({"any": [REGION]})).canonical_json()
    with pytest.raises(DocumentError) as refused:                # a control on nothing is refused at validation
        Document.from_dict(planar({"any": []})).canonical_json()
    assert (refused.value.code, refused.value.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")
    kind, chosen = solid_complex().select({"any": ["via"]})
    assert (kind, chosen) == solid_complex().select("via") and chosen


def test_a_member_that_is_no_selection_keeps_the_selectors_sentence():
    with pytest.raises(GeometryError) as caught:
        planar_complex().select({"any": ["nope"]})
    assert caught.value.code == "E-CONTRACT"
    assert str(caught.value) == 'mesh.controls: select {"any": ["nope"]}: \'nope\' is not a selection, a region or a feature id'
