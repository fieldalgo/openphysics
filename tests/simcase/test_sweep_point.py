# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.sweep_point`` and ``simcase.sweep_values``: one point of a parametric sweep.

A point is the authored document with one leaf replaced, and it is read by the public reader
(``simcase.Document.from_dict``) exactly as a document a person edited by hand: every check here
compares the two through that reader, and nothing here asks Studio.
"""
import copy
import hashlib
import json
import math
import numbers
import re
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from physmat.units import is_quantity_text as units_is_quantity
from simcase import Document, DocumentError, sweep_point, sweep_values

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"

T_OX = "geometry.parameters.t_ox.value"
VIA_W = "geometry.parameters.via_w.value"
T_Z0 = "physics.heat.prescribed_temperature.z0"
Q_TOP = "physics.heat.heat_source_density.Si (top)"

#: each swept path of the card: its keys in the tree and its authored value
LEAVES = {
    T_OX: (("geometry", "parameters", "t_ox", "value"), "10 um"),
    VIA_W: (("geometry", "parameters", "via_w", "value"), "20 um"),
    T_Z0: (("physics", "heat", "prescribed_temperature", "z0"), "300 K"),
    Q_TOP: (("physics", "heat", "heat_source_density", "Si (top)"), "1e12 W/m^3"),
}


def card() -> dict:
    return json.loads(CARD.read_text(encoding="utf-8"))


def hand_edited(tree: dict, path: str, value) -> dict:
    """The document a person would write: a copy of ``tree`` with the leaf typed over."""
    out = copy.deepcopy(tree)
    node = out
    keys = LEAVES[path][0]
    for key in keys[:-1]:
        node = node[key]
    assert keys[-1] in node
    node[keys[-1]] = value
    return out


def texts(values) -> list[str]:
    """The exact text of each entry (``Decimal('10')`` and ``Decimal('10.0')`` are equal, their texts are not)."""
    return [v if isinstance(v, str) else f"{type(v).__name__}:{v}" for v in values]


RATIO = "geometry.parameters.ratio.value"
NUMBER = re.compile(r"[+-]?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def with_ratio() -> dict:
    """The card with a ratio parameter that nothing uses, beside its two lengths."""
    tree = card()
    tree["geometry"]["parameters"]["ratio"] = {"value": 0.5, "kind": "ratio"}
    return tree


def refusal(call) -> tuple[str, str, str]:
    """``(code, path, words)`` of a request refusal: one diagnostic, raised by the sweep functions."""
    with pytest.raises(DocumentError) as caught:
        call()
    assert len(caught.value.diagnostics) == 1
    return caught.value.code, caught.value.path, str(caught.value)


def read(tree: dict):
    """What the public reader says of a document: ``("accepted", canonical_json)``, or ``("refused",
    code, path, message)`` of its first error. "First" is the first entry of
    ``DocumentError.diagnostics`` whose severity is ``error``, in the order the reader reports them
    (as tests/simcase/test_cavity3d.py reads a refusal)."""
    try:
        doc = Document.from_dict(copy.deepcopy(tree))
    except DocumentError as exc:
        first = [d for d in exc.diagnostics if d.severity == "error"][0]
        return "refused", first.code, first.path, first.message
    return "accepted", doc.canonical_json()


def mutable_ids(node) -> set[int]:
    found = set()
    if isinstance(node, (dict, list)):
        found.add(id(node))
        for child in (node.values() if isinstance(node, dict) else node):
            found |= mutable_ids(child)
    return found


def differences(a, b, path=()) -> list[tuple]:
    """Every path where two trees differ (a key on one side only, another type or another value)."""
    if isinstance(a, dict) and isinstance(b, dict):
        if list(a) != list(b):
            return [path]
        return [d for k in a for d in differences(a[k], b[k], path + (k,))]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in differences(x, y, path + (i,))]
    return [] if type(a) is type(b) and a == b else [path]


def test_the_card_holds_the_four_swept_leaves():
    tree = card()
    for path, (keys, authored) in LEAVES.items():
        node = tree
        for key in keys:
            node = node[key]
        assert node == authored, path


# -- sweep_point ----------------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["dict", "Document"])
def test_the_input_document_is_not_mutated(kind):
    tree = card()
    document = tree if kind == "dict" else Document.from_dict(tree)
    held = document if kind == "dict" else document.data
    before = Document(copy.deepcopy(held)).canonical_json()
    for path in LEAVES:
        point = sweep_point(document, path, "7 um", check=False)
        assert Document(held).canonical_json() == before and held == card()
        assert not mutable_ids(point) & mutable_ids(held), "the point shares an object with its input"
        assert differences(held, point) == [LEAVES[path][0]]


@pytest.mark.parametrize("path, value", [(T_OX, "5 um"), (VIA_W, "30 um"), (T_Z0, "350 K"), (Q_TOP, "2e12 W/m^3")])
def test_exactly_one_leaf_changes(path, value):
    tree = card()
    point = sweep_point(tree, path, value)
    assert differences(tree, point) == [LEAVES[path][0]]
    assert point == hand_edited(tree, path, value)
    assert json.dumps(point) == json.dumps(hand_edited(tree, path, value)), "key order is the document's"


@pytest.mark.parametrize("path", list(LEAVES))
def test_the_point_at_the_authored_value_is_the_base_document(path):
    tree = card()
    point = sweep_point(tree, path, LEAVES[path][1])
    assert Document.from_dict(point).canonical_json() == Document.from_dict(tree).canonical_json()


#: per path: in range; another unit of the same dimension; a bare number (int, Decimal, float); a
#: unit of the wrong dimension; zero; negative; a huge value; and what the geometry makes of a value
ROWS = {
    T_OX: ["5 um", "0.005 mm", 5, Decimal("5.0"), 5.5, "5 K", "0 um", "-5 um", "1e30 um", "1e300 um", "600 um"],
    VIA_W: ["30 um", "0.03 mm", 30, Decimal("30"), 0.5, "30 K", "0 um", "-20 um", "1e30 um", "200 um", "400 um"],
    T_Z0: ["350 K", "77 degC", 350, Decimal("350.0"), 350.5, "300 um", "0 K", "-5 K", "1e30 K", "1e300 K"],
    Q_TOP: ["2e12 W/m^3", "2 W/mm^3", 5, Decimal("5e11"), 1e12, "5 K", "0 W/m^3", "-1e12 W/m^3", "1e300 W/m^3"],
}


@pytest.mark.parametrize("path, value", [(p, v) for p, values in ROWS.items() for v in values],
                         ids=lambda x: repr(x) if not isinstance(x, str) else x)
def test_a_point_is_accepted_or_refused_as_the_hand_edited_document(path, value):
    tree = card()
    by_hand = read(hand_edited(tree, path, value))
    try:
        point = sweep_point(tree, path, value)
    except DocumentError as exc:
        first = [d for d in exc.diagnostics if d.severity == "error"][0]
        assert by_hand == ("refused", first.code, first.path, first.message)
        assert differences(sweep_point(tree, path, value, check=False), hand_edited(tree, path, value)) == []
    else:
        assert by_hand == ("accepted", Document.from_dict(point).canonical_json())
        assert differences(point, hand_edited(tree, path, value)) == []


def test_the_rows_hold_both_outcomes_and_the_expected_codes():
    """The rows above are not all of one kind: what the reader says of each kind of value today.
    The codes are the reader's; ``sweep_point`` holds none of these rules."""
    tree = card()
    seen = {path: [read(hand_edited(tree, path, v))[:2] for v in values] for path, values in ROWS.items()}
    for path, outcomes in seen.items():
        assert outcomes[0] == outcomes[1] or outcomes[0][0] == outcomes[1][0] == "accepted", path
        assert [o[1] for o in outcomes[2:6]] == ["E-UNIT-MISSING"] * 3 + ["E-UNIT-DIMENSION"], path
    assert [o[1] for o in seen[T_OX][6:10]] == ["E-DOMAIN"] * 4           # a thickness of 0, below 0; off the grid
    assert [o[1] for o in seen[VIA_W][6:9]] == ["E-CONTRACT", "E-CONTRACT", "E-DOMAIN"]      # an inverted via box
    assert seen[T_OX][10][0] == seen[VIA_W][9][0] == seen[VIA_W][10][0] == "accepted"
    assert [o[1] for o in seen[T_Z0][6:8]] == ["E-DOMAIN"] * 2
    assert all(o[0] == "accepted" for o in seen[Q_TOP][6:])                # zero, a sink and a huge source are read


def test_a_value_outside_the_range_is_the_readers_refusal():
    tree = card()
    tree["geometry"]["parameters"]["t_ox"]["range"] = ["5 um", "20 um"]
    assert sweep_point(tree, T_OX, "20 um")["geometry"]["parameters"]["t_ox"] == {"value": "20 um",
                                                                                   "range": ["5 um", "20 um"]}
    by_hand = read(hand_edited(tree, T_OX, "30 um"))
    assert by_hand[:3] == ("refused", "E-DOMAIN", T_OX)
    with pytest.raises(DocumentError) as caught:
        sweep_point(tree, T_OX, "30 um")
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    assert ("refused", first.code, first.path, first.message) == by_hand


NAMES = "; a sweep names geometry.parameters.<name>.value or one quantity of a physics entry"
FEEDS = " is not a value that can be swept; sweep the parameter that feeds it (geometry.parameters.<name>.value)"
@pytest.mark.parametrize("parameter, words", [
    # parameter is not a string, or names nothing in the document
    (5, "a parameter is a path written as a text, not a number" + NAMES),
    (None, "a parameter is a path written as a text, not null" + NAMES),
    ("", "'' names no value of this document" + NAMES),
    ("geometry.parameters.t.value", "'geometry.parameters.t.value' names no value of this document" + NAMES),
    ("physics.heat.nope", "'physics.heat.nope' names no value of this document" + NAMES),
    ("physics.cold.heat_source_density.Si (top)",
     "'physics.cold.heat_source_density.Si (top)' names no value of this document" + NAMES),
    ("physics.heat.heat_source_density.Si", "'physics.heat.heat_source_density.Si' names no value of this document"
     + NAMES),
    ("physics.heat.prescribed_temperature.z0.x",
     "'physics.heat.prescribed_temperature.z0.x' names no value of this document" + NAMES),
    ("physics.heat.type.x", "'physics.heat.type.x' names no value of this document" + NAMES),
    # a geometry path that is not a parameter's value
    ("geometry.parameters.t_ox.range", "'geometry.parameters.t_ox.range'" + FEEDS),
    ("geometry.parameters.t_ox.kind", "'geometry.parameters.t_ox.kind'" + FEEDS),
    ("geometry.parameters.t_ox", "'geometry.parameters.t_ox'" + FEEDS),
    ("geometry.version", "'geometry.version'" + FEEDS),
    # a geometry path that is not in the document names nothing: a typo is not sent to a parameter
    ("geometry.parameters.t_ox.value ", "'geometry.parameters.t_ox.value ' names no value of this document" + NAMES),
    ("geometry.parameters.t_ox.Value", "'geometry.parameters.t_ox.Value' names no value of this document" + NAMES),
    ("geometry.nope", "'geometry.nope' names no value of this document" + NAMES),
    ("geometry.components.stack3d.features[7].xmin",
     "'geometry.components.stack3d.features[7].xmin' names no value of this document" + NAMES),
    ("geometry.components.stack3d.domain.zmax.x",
     "'geometry.components.stack3d.domain.zmax.x' names no value of this document" + NAMES),
    ("geometry", "'geometry'" + FEEDS),
    ("geometry.components.stack3d.features[1].xmin", "'geometry.components.stack3d.features[1].xmin'" + FEEDS),
    ("geometry.components.stack3d.domain.zmax", "'geometry.components.stack3d.domain.zmax'" + FEEDS),
    # another block
    ("mesh.element_size", "only a geometry parameter or a physics quantity can be swept; 'mesh.element_size' is "
                          "neither"),
    # a material property is swept since the uncertainty driver (post hoc: this case refused
    # materials.Si.thermal_conductivity before); the record itself is not a property
    ("materials.Si", "'materials.Si' is not a property of a material record; a sweep names "
                     "materials.<material>.<property>"),
    ("name", "only a geometry parameter or a physics quantity can be swept; 'name' is neither"),
    ("study.values", "only a geometry parameter or a physics quantity can be swept; 'study.values' is neither"),
    # a physics leaf that is an object, a list or an enum
    ("physics.heat.prescribed_temperature", "'physics.heat.prescribed_temperature' is not a single quantity"),
    ("physics.heat", "'physics.heat' is not a single quantity"),
    ("physics.heat.type", "'physics.heat.type' is not a single quantity"),
    ("physics.heat.heat_source_density.listed", "'physics.heat.heat_source_density.listed' is not a single quantity"),
])
def test_request_refusals_of_the_parameter(parameter, words):
    tree = card()
    tree["physics"]["heat"]["heat_source_density"]["listed"] = ["1 W/m^3", "2 W/m^3"]     # a vector, never read
    tree["geometry"]["parameters"]["t_ox"].update(range=["5 um", "20 um"], kind="length")
    kept = copy.deepcopy(tree)
    for check in (True, False):
        assert refusal(lambda: sweep_point(tree, parameter, "5 um", check=check)) == ("E-CONTRACT", "parameter", words)
    assert tree == kept


def is_expression(text) -> str:
    return f"{text!r} is an expression; a sweep value is one quantity such as \"5 um\" (or a number for a ratio)"


def is_text(text) -> str:
    return f"{text!r} is text; pass the number {text} for a ratio"


def not_a_quantity(text) -> str:
    return f"{text!r} is not a quantity string (a number, one space and a unit, such as \"5 um\")"


def what(value) -> str:
    """A value's kind in a document's words: null, true, false, a text, a number, an object, a list."""
    if value is None:
        return "null"
    if value is True or value is False:
        return "true" if value else "false"
    for kinds, said in ((str, "a text"), ((numbers.Number, Decimal), "a number"), (dict, "an object"),
                        ((list, tuple), "a list")):
        if isinstance(value, kinds) and not isinstance(value, bool):
            return said
    return "a value that is not one of a document's"


def not_a_value(value) -> str:
    return f"a sweep value is a quantity string such as \"5 um\" or a number, not {what(value)}"


NOT_FINITE = "the sweep value is not a finite number"
#: values that are not one quantity: expressions, names, numbers as text, unknown units, other types
ODD_VALUES = ["2 * via_w", "via_w", "t_ox + 1", "t_ox", "5", "0.25", "", "350 furlong", "5 um + 2", "5um",
              None, [5], {"value": "5 um"}, True, float("nan"), float("inf"), Decimal("NaN"), {5}, object]


def own_words(value, check: bool):
    """What ``sweep_point`` itself says of a value that is not one quantity, when it is the one to speak."""
    if isinstance(value, str):
        if units_is_quantity(value):
            return None
        if NUMBER.fullmatch(value):
            return is_text(value)
        return is_expression(value) if check else not_a_quantity(value)
    if isinstance(value, bool) or not isinstance(value, (numbers.Real, Decimal)):
        return not_a_value(value)
    if isinstance(value, Decimal):
        return None if value.is_finite() else NOT_FINITE
    return None if isinstance(value, (int, Fraction)) or math.isfinite(value) else NOT_FINITE


@pytest.mark.parametrize("value", ODD_VALUES, ids=repr)
def test_without_a_check_the_value_is_judged_by_sweep_point_alone(value):
    tree = with_ratio()
    for path in (*LEAVES, RATIO):
        assert refusal(lambda: sweep_point(tree, path, value, check=False)) == (
            "E-VALUE-FORM", "value", own_words(value, False))
    assert tree == with_ratio()


@pytest.mark.parametrize("value", ODD_VALUES + ["5 um", "5  um", "0.005 mm", "350 K", 5, 0.25, Decimal("0.5"), "5 K",
                                                Fraction(1, 2)], ids=repr)
def test_with_a_check_the_reader_speaks_first(value):
    """The hand-edited document is read. If the reader refuses it, that refusal is the answer, whatever
    the value is (an unknown unit, a missing unit, null, a list). ``sweep_point``'s own refusal is left
    for what the reader accepts but a sweep does not take: an expression, or a number written as text."""
    tree = with_ratio()
    spoke = {"reader": 0, "sweep_point": 0, "taken": 0}
    for path, keys in ((RATIO, ("geometry", "parameters", "ratio", "value")), *((p, k) for p, (k, _) in LEAVES.items())):
        by_hand = copy.deepcopy(tree)
        node = by_hand
        for key in keys[:-1]:
            node = node[key]
        node[keys[-1]] = value
        try:
            outcome = read(by_hand)
        except Exception as exc:                       # the reader does not refuse it with a code
            outcome = ("raised", type(exc).__name__)
        try:
            point = sweep_point(tree, path, value)
        except DocumentError as exc:
            first = [d for d in exc.diagnostics if d.severity == "error"][0]
            if outcome[0] == "refused":
                assert (first.code, first.path, first.message) == outcome[1:], path
                spoke["reader"] += 1
            else:
                assert outcome[0] == "accepted", (path, outcome)
                assert (first.code, first.path, first.message) == ("E-VALUE-FORM", "value", own_words(value, True)), path
                spoke["sweep_point"] += 1
        else:
            assert outcome[0] == "accepted" and own_words(value, True) is None, path
            assert differences(point, by_hand) == []
            spoke["taken"] += 1
    assert sum(spoke.values()) == 5 and tree == with_ratio()
    expected = EXPECTED_SPEAKER.get(repr(value))
    if expected is not None:
        assert spoke == dict(zip(("reader", "sweep_point", "taken"), expected)), spoke


#: (reader refuses, sweep_point refuses, taken) over the ratio, the two lengths and the two physics leaves
EXPECTED_SPEAKER = {
    "'2 * via_w'": (4, 1, 0),          # read on t_ox alone: a length on the ratio, a cycle on via_w, no unit on a leaf
    "'via_w'": (4, 1, 0),
    "'0.25'": (4, 1, 0),               # read on the ratio only: text where the number is meant
    "'350 furlong'": (5, 0, 0),        # the reader names the unknown unit
    "None": (5, 0, 0),
    "'5 um'": (3, 0, 2),
    "0.25": (4, 0, 1),
    "'350 K'": (4, 0, 1),
}


def test_the_words_of_sweep_point_s_own_refusals():
    tree = with_ratio()
    assert refusal(lambda: sweep_point(tree, T_OX, "2 * via_w")) == ("E-VALUE-FORM", "value", is_expression("2 * via_w"))
    assert is_expression("2 * via_w") == ("'2 * via_w' is an expression; a sweep value is one quantity such as "
                                          '"5 um" (or a number for a ratio)')
    assert refusal(lambda: sweep_point(tree, RATIO, "0.25")) == (
        "E-VALUE-FORM", "value", "'0.25' is text; pass the number 0.25 for a ratio")
    assert refusal(lambda: sweep_point(tree, T_Z0, "350 furlong", check=False)) == (
        "E-VALUE-FORM", "value", "'350 furlong' is not a quantity string (a number, one space and a unit, such as "
                                 '"5 um")')
    assert refusal(lambda: sweep_point(tree, T_Z0, None, check=False)) == (
        "E-VALUE-FORM", "value", 'a sweep value is a quantity string such as "5 um" or a number, not null')
    assert refusal(lambda: sweep_point(tree, T_Z0, "x" * 500, check=False)) == (
        "E-VALUE-FORM", "value", "a text of 500 characters is not a quantity string (a number, one space and a unit, "
                                 'such as "5 um")')
    # with a check, the reader's own words for the unknown unit
    code, path, words = refusal(lambda: sweep_point(tree, T_Z0, "350 furlong"))
    assert (code, path) == ("E-UNIT-UNKNOWN", T_Z0) and "furlong" in words and "K mK degC" in words


def test_a_number_of_another_library_is_written_as_given():
    """What the reader takes as a number is a sweep value: numpy integers and floats included."""
    np = pytest.importorskip("numpy")
    tree = with_ratio()
    for value in (np.float64(0.25), np.float32(0.25), np.int64(2), np.int32(-1), np.float64(1e300)):
        by_hand = hand_edited_ratio(tree, value)
        point = sweep_point(tree, RATIO, value, check=False)
        assert type(point["geometry"]["parameters"]["ratio"]["value"]) is type(value)
        assert read(point) == read(by_hand)
        try:
            checked = sweep_point(tree, RATIO, value)
        except DocumentError as exc:
            first = [d for d in exc.diagnostics if d.severity == "error"][0]
            assert read(by_hand) == ("refused", first.code, first.path, first.message)
        else:
            assert read(by_hand)[0] == "accepted" and checked["geometry"]["parameters"]["ratio"]["value"] == value
    assert read(hand_edited_ratio(tree, np.float64(0.25)))[0] == "accepted"
    assert refusal(lambda: sweep_point(tree, RATIO, np.float64("nan"), check=False)) == ("E-VALUE-FORM", "value", NOT_FINITE)
    assert refusal(lambda: sweep_point(tree, RATIO, np.bool_(True), check=False))[2] == not_a_value(np.bool_(True))


def hand_edited_ratio(tree, value):
    out = copy.deepcopy(tree)
    out["geometry"]["parameters"]["ratio"]["value"] = value
    return out


def test_a_boundary_name_with_a_dot_is_one_name():
    tree = card()
    tree["physics"]["heat"]["prescribed_temperature"]["domain.z1"] = "310 K"     # the stack's top face
    assert read(tree)[0] == "accepted"
    point = sweep_point(tree, "physics.heat.prescribed_temperature.domain.z1", "320 K")
    assert differences(tree, point) == [("physics", "heat", "prescribed_temperature", "domain.z1")]
    assert point["physics"]["heat"]["prescribed_temperature"] == {"z0": "300 K", "domain.z1": "320 K"}
    # an inner face is the kind's refusal, in its words, as in the hand-edited document
    inner = card()
    inner["physics"]["heat"]["prescribed_temperature"]["via.z1"] = "310 K"
    assert read(inner)[0] == "refused"
    edited = copy.deepcopy(inner)
    edited["physics"]["heat"]["prescribed_temperature"]["via.z1"] = "320 K"
    with pytest.raises(DocumentError) as caught:
        sweep_point(inner, "physics.heat.prescribed_temperature.via.z1", "320 K")
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    assert ("refused", first.code, first.path, first.message) == read(edited)
    assert sweep_point(inner, "physics.heat.prescribed_temperature.via.z1", "320 K", check=False)[
        "physics"]["heat"]["prescribed_temperature"]["via.z1"] == "320 K"


def test_a_value_of_a_convection_is_swept_and_the_object_is_not():
    tree = simcase.examples.EXAMPLES["thermal_boundary"]
    tree = tree() if callable(tree) else tree
    tree = copy.deepcopy(tree.data if isinstance(tree, Document) else tree)
    assert tree["physics"]["heat1"]["convection"]["right"]["heat_transfer_coefficient"] == "4 W/(m^2 K)"
    nested = "physics.heat1.convection.right.heat_transfer_coefficient"
    point = sweep_point(tree, nested, "5 W/(m^2 K)")
    assert differences(tree, point) == [("physics", "heat1", "convection", "right", "heat_transfer_coefficient")]
    other = "physics.heat1.convection.right.emissivity"
    assert refusal(lambda: sweep_point(tree, other, "5 W/(m^2 K)")) == (
        "E-CONTRACT", "parameter", f"'{other}' names no value of this document" + NAMES)
    assert refusal(lambda: sweep_point(tree, "physics.heat1.convection.right", "5 W/(m^2 K)")) == (
        "E-CONTRACT", "parameter", "'physics.heat1.convection.right' is not a single quantity")
    # the same entry's single quantities are swept
    point = sweep_point(tree, "physics.heat1.prescribed_temperature.left", "310 K")
    assert differences(tree, point) == [("physics", "heat1", "prescribed_temperature", "left")]
    point = sweep_point(tree, "physics.heat1.thermal_conductivity", "3 W/(m K)")
    assert differences(tree, point) == [("physics", "heat1", "thermal_conductivity")]


def test_an_unused_parameter_and_an_expression_parameter_are_taken():
    tree = card()
    tree["geometry"]["parameters"]["spare"] = {"value": "1 um"}                  # nothing uses it
    point = sweep_point(tree, "geometry.parameters.spare.value", "2 um")
    assert differences(tree, point) == [("geometry", "parameters", "spare", "value")]
    tree = card()
    tree["geometry"]["parameters"]["t_ox"]["value"] = "via_w / 2"                # 10 um, as an expression
    assert read(tree)[0] == "accepted"
    point = sweep_point(tree, T_OX, "7 um")
    assert point["geometry"]["parameters"]["t_ox"] == {"value": "7 um"}
    assert read(point) == read(hand_edited(card(), T_OX, "7 um"))


def test_check_false_returns_a_point_the_reader_refuses():
    tree = card()
    with pytest.raises(DocumentError):
        sweep_point(tree, T_OX, "0 um")
    point = sweep_point(tree, T_OX, "0 um", check=False)
    assert differences(point, hand_edited(tree, T_OX, "0 um")) == []
    with pytest.raises(DocumentError):
        Document.from_dict(point)
    assert read(point) == read(hand_edited(tree, T_OX, "0 um"))


def example(name) -> dict:
    tree = simcase.examples.EXAMPLES[name]
    tree = tree() if callable(tree) else tree
    return copy.deepcopy(tree.data if isinstance(tree, Document) else tree)


def multiphysics_template() -> dict:
    return json.loads((CARD.parent / "multiphysics-template.json").read_text(encoding="utf-8"))


def test_a_leaf_is_judged_by_its_own_entry_s_kind_in_a_multiphysics_document():
    """The slot table asked is the entry's own kind's: an enum of an entry of a multiphysics document
    is refused as it is in a single-physics document, under both ``check`` values."""
    tree = multiphysics_template()
    assert tree["physics"]["modes1"]["formulation"] in ("scalar", "vector") and "heat1" in tree["physics"]
    for check in (True, False):
        for path in ("physics.modes1.formulation", "physics.modes1.type", "physics.heat1.type", "physics.modes1"):
            assert refusal(lambda: sweep_point(tree, path, "5 um", check=check)) == (
                "E-CONTRACT", "parameter", f"'{path}' is not a single quantity")
    point = sweep_point(tree, "physics.modes1.vacuum_wavelength", "1.31 um")
    assert differences(tree, point) == [("physics", "modes1", "vacuum_wavelength")]
    assert read(point)[0] == "accepted"
    single = example("soi_strip")
    (entry,) = single["physics"]
    assert refusal(lambda: sweep_point(single, f"physics.{entry}.formulation", "5 um", check=False)) == (
        "E-CONTRACT", "parameter", f"'physics.{entry}.formulation' is not a single quantity")
    assert tree == multiphysics_template()


def test_every_leaf_of_a_kind_with_a_slot_table_is_a_quantity_or_refused():
    """Not by fall-through: an enum that is not ``type``, a count that is a quantity, a key the kind
    does not know, and the value of an annotated value."""
    tree = example("vector_slab_sweep")
    del tree["study"]
    em = tree["physics"]["em1"]
    assert em["formulation"] == "vector" and em["mode_count"] == 1
    for check in (True, False):
        assert refusal(lambda: sweep_point(tree, "physics.em1.formulation", "5 um", check=check)) == (
            "E-CONTRACT", "parameter", "'physics.em1.formulation' is not a single quantity")
        assert refusal(lambda: sweep_point(tree, "physics.em1.boundary.left", "5 um", check=check)) == (
            "E-CONTRACT", "parameter", "'physics.em1.boundary.left' is not a single quantity")
    assert differences(tree, sweep_point(tree, "physics.em1.mode_count", 2)) == [("physics", "em1", "mode_count")]
    assert differences(tree, sweep_point(tree, "physics.em1.effective_index_threshold", Decimal("1.5"))) == [
        ("physics", "em1", "effective_index_threshold")]
    unknown = copy.deepcopy(tree)
    unknown["physics"]["em1"]["wavelenght"] = "1.55 um"                         # a key the kind does not know
    for check in (True, False):
        assert refusal(lambda: sweep_point(unknown, "physics.em1.wavelenght", "1.5 um", check=check)) == (
            "E-CONTRACT", "parameter", "'physics.em1.wavelenght' is not a single quantity")
    # the value of an annotated value {"value", "accept"} is the quantity itself
    annotated = copy.deepcopy(tree)
    annotated["physics"]["em1"]["vacuum_wavelength"] = {"value": "1.55 um", "accept": {"W-MAGNITUDE": "checked"}}
    assert read(annotated)[0] == "accepted"
    point = sweep_point(annotated, "physics.em1.vacuum_wavelength.value", "1.31 um")
    assert point["physics"]["em1"]["vacuum_wavelength"] == {"value": "1.31 um", "accept": {"W-MAGNITUDE": "checked"}}
    for check in (True, False):
        assert refusal(lambda: sweep_point(annotated, "physics.em1.vacuum_wavelength.accept", "5 um", check=check)) == (
            "E-CONTRACT", "parameter", "'physics.em1.vacuum_wavelength.accept' is not a single quantity")
        assert refusal(lambda: sweep_point(annotated, "physics.em1.vacuum_wavelength", "5 um", check=check)) == (
            "E-CONTRACT", "parameter", "'physics.em1.vacuum_wavelength' is not a single quantity")


def test_a_leaf_of_an_entry_no_kind_claims_is_left_to_the_reader():
    """The only fall-through: a type no registered kind claims has no slot table to ask. (Every
    registered kind has one, so the case is made here.)"""
    tree = card()
    tree["physics"]["heat"]["type"] = "thermal.of_no_kind"
    by_hand = read(hand_edited(tree, T_Z0, "350 K"))
    assert by_hand[0] == "refused"
    with pytest.raises(DocumentError) as caught:
        sweep_point(tree, T_Z0, "350 K")
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    assert ("refused", first.code, first.path, first.message) == by_hand
    assert differences(sweep_point(tree, T_Z0, "350 K", check=False), hand_edited(tree, T_Z0, "350 K")) == []


def physics_inputs(tree) -> list[str]:
    return [p for p in Document.from_dict(tree).resolved_inputs() if p.startswith("physics.")]


@pytest.mark.parametrize("name", ["card", "soi_strip", "vector_slab_sweep", "thermal_boundary", "thermal_regions",
                                  "joule_rectangle", "elastic_plate", "cavity_box"])
def test_the_reader_s_own_spelling_of_a_path_is_taken(name):
    """``resolved_inputs()`` and a refusal's path quote a name that is not a plain word
    (``physics.heat.heat_source_density["Si (top)"]``). Every physics path the reader names is
    answered as the same path in dotted form is."""
    tree = card() if name == "card" else example(name)
    tree.pop("study", None)
    paths = physics_inputs(tree)
    assert paths
    taken = 0
    for path in paths:
        keys = simcase.reader.split_path(path)
        dotted = ".".join(str(k) for k in keys)
        node = tree
        for key in keys:
            node = node[key]
        answers = []
        for spelling in (path, dotted):
            try:
                answers.append(sweep_point(tree, spelling, node, check=False))
            except DocumentError as exc:
                answers.append((exc.code, exc.path, str(exc).replace(spelling, "<path>")))
        if all(isinstance(k, str) for k in keys):
            assert answers[0] == answers[1], path
        taken += isinstance(answers[0], dict)
    assert taken, "no physics path of the document is sweepable"
    if name == "card":
        assert 'physics.heat.heat_source_density["Si (top)"]' in paths
        point = sweep_point(tree, 'physics.heat.heat_source_density["Si (top)"]', "2e12 W/m^3")
        assert differences(tree, point) == [LEAVES[Q_TOP][0]]
        assert sweep_point(tree, 'geometry.parameters["t_ox"].value', "5 um") == sweep_point(tree, T_OX, "5 um")
        assert refusal(lambda: sweep_point(tree, 'physics.heat.heat_source_density["Si"]', "1 W/m^3")) == (
            "E-CONTRACT", "parameter", "'physics.heat.heat_source_density[\"Si\"]' names no value of this document"
            + NAMES)


def test_a_value_the_document_s_own_study_sweeps_is_refused():
    """A document whose ``study`` sweeps a value runs the study's values: a point of that value would
    be accepted and then ignored."""
    tree = example("vector_slab_sweep")
    assert tree["study"]["type"] == "sweep" and tree["study"]["parameter"] == "physics.em1.vacuum_wavelength"
    words = ("'physics.em1.vacuum_wavelength' is already swept by this document's study (study.parameter); "
             "a run would use the study's values, not the point's")
    for check in (True, False):
        assert refusal(lambda: sweep_point(tree, "physics.em1.vacuum_wavelength", "1.31 um", check=check)) == (
            "E-CONTRACT", "parameter", words)
    # another value of the same document is taken, and the study stays as it is
    point = sweep_point(tree, "physics.em1.effective_index_threshold", Decimal("1.5"))
    assert differences(tree, point) == [("physics", "em1", "effective_index_threshold")]
    single = copy.deepcopy(tree)
    single["study"] = {"type": "single"}
    assert differences(single, sweep_point(single, "physics.em1.vacuum_wavelength", "1.31 um")) == [
        ("physics", "em1", "vacuum_wavelength")]


def test_a_document_that_is_not_an_object_is_the_readers_refusal():
    for check in (True, False):
        with pytest.raises(DocumentError, match="document: expected an object"):
            sweep_point([1, 2], T_OX, "5 um", check=check)


# -- sweep_values: one canonical text per number --------------------------------------------------

NUMBER_TEXT = [
    # zero is 0, without a sign
    (0, "0"), (0.0, "0"), (-0.0, "0"), ("-0.0", "0"), ("0e5", "0"), (Decimal("-0E-9"), "0"),
    # trailing zeros of the fraction go, and a bare point with them
    (2, "2"), ("2.50", "2.5"), ("10.0", "10"), ("5.00", "5"), (0.1, "0.1"), (Decimal("1.50"), "1.5"),
    ("100", "100"), ("0100.0", "100"),
    # a leading "-" for a negative number, never a "+"
    ("-2.50", "-2.5"), (-3, "-3"), ("+7", "7"), ("+1e-9", "1e-9"),
    # positional while the decimal exponent of the leading digit is from -7 to 15
    (1e12, "1000000000000"), ("1e12", "1000000000000"), ("123456.789e3", "123456789"), (Decimal("1E+3"), "1000"),
    ("1e15", "1000000000000000"), (9999999999999999, "9999999999999999"), ("1.5e15", "1500000000000000"),
    ("1e-7", "0.0000001"), ("1.25e-7", "0.000000125"), ("12.5e-8", "0.000000125"),
    # otherwise one digit, the rest, "e" and the exponent: no "+", no leading zeros
    ("1e16", "1e16"), (1e16, "1e16"), ("1.5E+16", "1.5e16"), (10 ** 16, "1e16"), ("12345e12", "1.2345e16"),
    ("2.5e16", "2.5e16"), ("1e-8", "1e-8"), (1e-08, "1e-8"), ("1.250e-08", "1.25e-8"), ("-0.00000001", "-1e-8"),
    ("0.99e-7", "9.9e-8"), (1e300, "1e300"), ("-4.20e-21", "-4.2e-21"),
]


@pytest.mark.parametrize("entry, text", NUMBER_TEXT, ids=lambda x: repr(x))
def test_number_text(entry, text):
    assert sweep_values({"unit": "um", "values": [entry]}) == [f"{text} um"]
    (plain,) = sweep_values([entry])
    assert type(plain) is Decimal and plain == Decimal(text)
    assert sweep_values([str(plain)]) == [plain] and sweep_values({"unit": "um", "values": [plain]}) == [f"{text} um"]


def test_a_tagged_array_gives_quantity_strings_with_one_space():
    assert sweep_values({"unit": "um", "values": [2, 5, "10.0"]}) == ["2 um", "5 um", "10 um"]
    assert sweep_values({"unit": "um", "values": (2, 5)}) == ["2 um", "5 um"]


def test_a_plain_list_gives_decimals():
    for values in ([1, 0.5, "2.50"], {"values": [1, 0.5, "2.50"]}, {"unit": None, "values": [1, 0.5, "2.50"]}):
        out = sweep_values(values)
        assert all(type(v) is Decimal for v in out)
        assert [str(v) for v in out] == ["1", "0.5", "2.5"]


def test_the_unit_is_normalised_and_never_converted():
    assert sweep_values({"unit": "µm", "values": [1000]}) == ["1000 um"]        # micro sign: the alias map
    assert sweep_values({"unit": " W/m³ ", "values": [1]}) == ["1 W/m^3"]
    assert sweep_values({"unit": "mm", "values": ["0.010"]}) == ["0.01 mm"]          # not "10 um"
    assert sweep_values({"unit": "furlong", "values": [1]}) == ["1 furlong"]         # the reader judges the unit


# -- sweep_values: a range ------------------------------------------------------------------------

@pytest.mark.parametrize("spec, expected", [
    ({"unit": "um", "from": 2, "to": 10, "count": 5}, ["2 um", "4 um", "6 um", "8 um", "10 um"]),
    ({"unit": "um", "from": 0, "to": 1, "count": 4}, ["0 um", "0.333333333333 um", "0.666666666667 um", "1 um"]),
    # a descending range, in the order given
    ({"unit": "um", "from": 10, "to": 2, "count": 5}, ["10 um", "8 um", "6 um", "4 um", "2 um"]),
    ({"unit": "K", "from": "400", "to": "300", "count": 2}, ["400 K", "300 K"]),
    # exact in the decimal texts: 0.1 + (0.3 - 0.1) / 2 is 0.2, not the 0.20000000000000004 of doubles
    ({"unit": "um", "from": 0.1, "to": 0.3, "count": 3}, ["0.1 um", "0.2 um", "0.3 um"]),
    # an interior point that is a terminating decimal of at most 34 significant digits is written exactly,
    # however close the ends are: the four ranges that the 12-digit rule of before moved or merged
    ({"unit": "um", "from": "1.0000000000001", "to": "1.0000000000002", "count": 3},
     ["1.0000000000001 um", "1.00000000000015 um", "1.0000000000002 um"]),
    ({"unit": "nm", "from": "1550.0000000001", "to": "1550.0000000003", "count": 3},
     ["1550.0000000001 nm", "1550.0000000002 nm", "1550.0000000003 nm"]),
    ({"unit": "Hz", "from": 193414489032258, "to": 193414489033258, "count": 3},
     ["193414489032258 Hz", "193414489032758 Hz", "193414489033258 Hz"]),
    ({"from": 10 ** 15, "to": 10 ** 15 + 4, "count": 3},
     [Decimal("1000000000000000"), Decimal("1000000000000002"), Decimal("1000000000000004")]),
    ({"unit": "um", "from": "1.00000000001", "to": "1.00000000004", "count": 3},
     ["1.00000000001 um", "1.000000000025 um", "1.00000000004 um"]),
    ({"unit": "um", "from": "1", "to": "1.000000000001", "count": 4},
     ["1 um", "1.000000000000333333333333 um", "1.000000000000666666666667 um", "1.000000000001 um"]),
    ({"unit": "um", "from": "0.00000000001", "to": "0.00000000002", "count": 3},
     ["1e-11 um", "1.5e-11 um", "2e-11 um"]),
    ({"unit": "W/m^3", "from": "1e12", "to": "1e16", "count": 3},
     ["1000000000000 W/m^3", "5000500000000000 W/m^3", "1e16 W/m^3"]),
    # the two ends are as given, and so is the terminating interior 2.11728394506172835 (18 digits)
    ({"unit": "um", "from": "1.2345678901234567", "to": "3.00", "count": 3},
     ["1.2345678901234567 um", "2.11728394506172835 um", "3 um"]),
    # a float is the decimal of its shortest repr: 0.1 + (0.7 - 0.1) / 3 is 0.3, not 0.30000000000000004
    ({"unit": "um", "from": 0.1, "to": 0.7, "count": 4}, ["0.1 um", "0.3 um", "0.5 um", "0.7 um"]),
    # a point that does not terminate is rounded at 12 significant digits of the STEP: thirds of a
    # step of 1e-13 beside 1, and of 1 beside 1e15
    ({"unit": "um", "from": "1", "to": "1.0000000000001", "count": 4},
     ["1 um", "1.0000000000000333333333333 um", "1.0000000000000666666666667 um", "1.0000000000001 um"]),
    ({"from": 10 ** 15, "to": 10 ** 15 + 1, "count": 4},
     [Decimal("1000000000000000"), Decimal("1000000000000000.333333333333"),
      Decimal("1000000000000000.666666666667"), Decimal("1000000000000001")]),
    # a terminating point of more than 34 digits is rounded by the same rule, half to even: these
    # two are exactly half way at the place (10^-11 for a step of about 1), 38 digits each; half up
    # would give ...1.00000000001 for the first and half down ...1.00000000001 for the second
    ({"from": "1e25", "to": "10000000000000000000000002.00000000001", "count": 3},
     [Decimal("1E+25"), Decimal("10000000000000000000000001"), Decimal("10000000000000000000000002.00000000001")]),
    ({"from": "1e25", "to": "10000000000000000000000002.00000000003", "count": 3},
     [Decimal("1E+25"), Decimal("10000000000000000000000001.00000000002"),
      Decimal("10000000000000000000000002.00000000003")]),
    # without a unit: a ratio
    ({"from": 0, "to": "0.5", "count": 3}, [Decimal("0"), Decimal("0.25"), Decimal("0.5")]),
    ({"from": -1, "to": 1, "count": 7}, [Decimal(t) for t in ("-1", "-0.666666666667", "-0.333333333333", "0",
                                                              "0.333333333333", "0.666666666667", "1")]),
])
def test_a_range_is_expanded_exactly(spec, expected):
    out = sweep_values(spec)
    assert out == expected and [str(v) for v in out] == [str(v) for v in expected]


def exact_points(spec) -> list[Fraction]:
    lo, hi = (Fraction(Decimal(repr(v)) if isinstance(v, float) else Decimal(v)) for v in (spec["from"], spec["to"]))
    return [lo + (hi - lo) * Fraction(i, spec["count"] - 1) for i in range(spec["count"])]


@pytest.mark.parametrize("spec", [
    {"from": 0, "to": 1, "count": 4}, {"from": 1, "to": 0, "count": 7}, {"from": "1", "to": "1.0000000000001", "count": 4},
    {"from": 10 ** 15, "to": 10 ** 15 + 1, "count": 8}, {"from": "-1e-30", "to": "1e-30", "count": 12},
    {"from": "1e25", "to": "10000000000000000000000002.00000000001", "count": 3},
    {"from": "123456789.123456789", "to": "123456789.123456790", "count": 101},
    {"from": 193414489032258, "to": 193414489033258, "count": 1000}, {"from": "1e1000", "to": "-1e1000", "count": 7},
    {"from": "9.99e-1000", "to": "1e-999", "count": 4}, {"from": 0.1, "to": 0.3, "count": 100},
], ids=lambda s: f"{s['from']}..{s['to']}x{s['count']}"[:40])
def test_a_range_stays_inside_its_ends_in_order_and_close_to_the_exact_points(spec):
    """Whatever the ends: the points are strictly ordered from ``from`` to ``to``, no two are one
    number, and each is within 5e-12 of a step of the exact point. A point that is a decimal of at
    most 34 digits is exact."""
    out = [Fraction(v) for v in sweep_values(spec)]
    exact = exact_points(spec)
    step = abs(exact[1] - exact[0])
    assert out[0] == exact[0] and out[-1] == exact[-1] and len(out) == spec["count"]
    rising = exact[-1] > exact[0]
    assert all((b > a) == rising and a != b for a, b in zip(out, out[1:]))
    assert all(abs(p - e) <= Fraction(5, 10 ** 12) * step for p, e in zip(out, exact))
    for p, e in zip(out, exact):
        reduced = e.denominator
        while reduced % 2 == 0:
            reduced //= 2
        while reduced % 5 == 0:
            reduced //= 5
        if reduced == 1 and len(str(abs(e.numerator * 10 ** 2000 // e.denominator)).strip("0")) <= 34:
            assert p == e


def test_no_tie_exists_for_a_point_that_does_not_terminate():
    """Half to even can only decide a terminating point (a tie is a decimal): the two 38-digit rows
    above are the evidence. A point that does not terminate is rounded to the nearer side."""
    assert [str(v) for v in sweep_values({"from": 0, "to": 2, "count": 4})[1:3]] == ["0.666666666667", "1.333333333333"]
    assert [str(v) for v in sweep_values({"from": 0, "to": -2, "count": 4})[1:3]] == ["-0.666666666667",
                                                                                     "-1.333333333333"]


M = "≠"
RANGE = f"a range needs from {M} to and a count of at least 2"


@pytest.mark.parametrize("values, path, words", [
    ([], "values", "sweep values need at least one value"),
    ({"unit": "um", "values": []}, "values", "sweep values need at least one value"),
    # an entry that is not a number or a decimal literal
    ({"unit": "um", "values": [1, 2, "2 * w"]}, "values[2]",
     'values[2]: a number such as 2.5; the unit is written once, in "unit"'),
    ({"unit": "um", "values": ["5 um"]}, "values[0]",
     'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    ([1, None], "values[1]", 'values[1]: a number such as 2.5; the unit is written once, in "unit"'),
    ([True], "values[0]", 'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    ([" 5"], "values[0]", 'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    (["5."], "values[0]", 'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    (["NaN"], "values[0]", 'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    ([[5]], "values[0]", 'values[0]: a number such as 2.5; the unit is written once, in "unit"'),
    # two entries that are the same number: the later one
    ({"unit": "um", "values": [1, 5, 2, "5.0"]}, "values[3]", "values[1] and values[3] are the same value (5 um)"),
    ([0.5, Decimal("0.50")], "values[1]", "values[0] and values[1] are the same value (0.5)"),
    ({"unit": "um", "values": [0, "-0.0"]}, "values[1]", "values[0] and values[1] are the same value (0 um)"),
    ({"unit": "um", "values": ["1e16", 10 ** 16]}, "values[1]", "values[0] and values[1] are the same value (1e16 um)"),
    # a bad range
    ({"unit": "um", "from": 2, "to": 10, "count": 1}, "values", RANGE),
    ({"unit": "um", "from": 2, "to": 10, "count": 0}, "values", RANGE),
    ({"unit": "um", "from": 2, "to": 10, "count": 2.5}, "values", RANGE),
    ({"unit": "um", "from": 2, "to": 10, "count": 3.0}, "values", RANGE),
    ({"unit": "um", "from": 2, "to": 10, "count": True}, "values", RANGE),
    ({"unit": "um", "from": 2, "to": "2.0", "count": 3}, "values", RANGE),
    # both a list and a range
    ({"unit": "um", "values": [1, 2], "from": 1, "to": 2, "count": 2}, "values",
     "give a list of values or a range, not both"),
    ({"unit": "um", "values": [1, 2], "to": 2}, "values", "give a list of values or a range, not both"),
    # a number that is not finite
    ([float("nan")], "values[0]", "values[0] is not a finite number"),
    ({"unit": "um", "values": [1, float("inf")]}, "values[1]", "values[1] is not a finite number"),
    ([Decimal("-Infinity")], "values[0]", "values[0] is not a finite number"),
    ([Decimal("NaN")], "values[0]", "values[0] is not a finite number"),
])
def test_values_refusals(values, path, words):
    for base in (None, "5 um", 5):
        assert refusal(lambda: sweep_values(values, base=base)) == ("E-VALUE-FORM", path, words)


def test_the_ends_of_a_range_are_numbers_too():
    """Not rows of the table above: an end of a range that is not a finite decimal is
    refused at ``values`` in the entry's words, with ``from`` or ``to`` where an entry has its index."""
    assert refusal(lambda: sweep_values({"unit": "um", "from": "a", "to": 2, "count": 3})) == (
        "E-VALUE-FORM", "values", 'from: a number such as 2.5; the unit is written once, in "unit"')
    assert refusal(lambda: sweep_values({"unit": "um", "from": 1, "to": float("inf"), "count": 3})) == (
        "E-VALUE-FORM", "values", "to is not a finite number")


BEYOND = "has a decimal exponent beyond 1000, which no document number has"
TOO_LARGE = ["1e1001", "-1e1001", "1e-1001", "1e999999999", "1e-999999999", "1e99999999999999999999999",
             Decimal("1e1001"), Decimal("1E-999999999"), 10 ** 1001, 10 ** 5000, -10 ** 5000,
             Decimal("1" + "0" * 5000), "1" + "0" * 1001]


@pytest.mark.parametrize("number", TOO_LARGE, ids=lambda n: str(type(n).__name__) + str(n)[:14] if not isinstance(
    n, int) else f"int{n.bit_length()}bits")
def test_a_number_no_document_holds_is_refused_in_a_list_and_in_a_range(number):
    """One rule for a list entry and an end of a range, the reader's own bound on the exponent, in
    words that are true of a finite number."""
    assert refusal(lambda: sweep_values({"unit": "um", "values": [1, number]})) == (
        "E-VALUE-FORM", "values[1]", "values[1] " + BEYOND)
    assert refusal(lambda: sweep_values([number])) == ("E-VALUE-FORM", "values[0]", "values[0] " + BEYOND)
    assert refusal(lambda: sweep_values({"unit": "um", "from": 1, "to": number, "count": 3})) == (
        "E-VALUE-FORM", "values", "to " + BEYOND)
    assert refusal(lambda: sweep_values({"unit": "um", "from": number, "to": 1, "count": 3})) == (
        "E-VALUE-FORM", "values", "from " + BEYOND)


def test_the_largest_numbers_a_document_holds_are_written():
    assert sweep_values({"unit": "um", "values": ["1e1000", "-9.5e-1000", "0e99999"]}) == [
        "1e1000 um", "-9.5e-1000 um", "0 um"]
    assert sweep_values({"unit": "um", "from": "1e1000", "to": "3e1000", "count": 3})[1] == "2e1000 um"
    assert sweep_values([Decimal("0E+999999999"), 1]) == [Decimal("0"), Decimal("1")]


@pytest.mark.parametrize("number", [n for n in TOO_LARGE if not isinstance(n, str)],
                         ids=lambda n: str(n)[:14] if not isinstance(n, int) else f"int{n.bit_length()}bits")
def test_a_number_no_document_holds_is_the_readers_to_refuse_under_a_check(number):
    """With ``check=False`` nothing is read, and ``sweep_point`` refuses it itself, on every kind
    of leaf. With ``check=True`` the reader speaks first: the answer is its refusal of the same
    document edited by hand. Nothing but ``DocumentError`` leaves the function."""
    tree = with_ratio()
    for path in (RATIO, T_OX, T_Z0, Q_TOP):
        assert refusal(lambda: sweep_point(tree, path, number, check=False)) == (
            "E-VALUE-FORM", "value", "the sweep value " + BEYOND)
        by_hand = hand_edited(tree, path, number) if path != RATIO else hand_edited_ratio(tree, number)
        outcome = read(by_hand)
        assert outcome[0] == "refused"
        with pytest.raises(DocumentError) as caught:
            sweep_point(tree, path, number)
        first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
        assert outcome == ("refused", first.code, first.path, first.message)
    assert tree == with_ratio()


def test_a_number_beyond_the_bound_the_reader_takes_is_refused_after_it_is_read():
    """A Fraction of 10**-5000 is read through its double, 0.0, and taken: sweep_point then says
    what it is, so no point holds it."""
    for check in (True, False):
        assert refusal(lambda: sweep_point(with_ratio(), RATIO, Fraction(1, 10 ** 5000), check=check)) == (
            "E-VALUE-FORM", "value", "the sweep value " + BEYOND)


@pytest.mark.parametrize("number", [10 ** 400, -10 ** 999, Decimal("1e400"), Decimal("1E+1000"), Decimal("1e-1000"),
                                    10 ** 308, 2 ** 1024],
                         ids=lambda n: str(n)[:12] if not isinstance(n, int) else f"int{n.bit_length()}bits")
def test_a_huge_number_within_the_bound_is_the_readers_to_judge(number):
    """An int of 2**1024 or more is a number like any other: the point is the hand-edited document's
    (a ratio that fits no double, a length without a unit), never a Python error."""
    tree = with_ratio()
    for path, keys in ((RATIO, ("geometry", "parameters", "ratio", "value")), (T_OX, LEAVES[T_OX][0]),
                       (Q_TOP, LEAVES[Q_TOP][0])):
        by_hand = copy.deepcopy(tree)
        node = by_hand
        for key in keys[:-1]:
            node = node[key]
        node[keys[-1]] = number
        assert differences(sweep_point(tree, path, number, check=False), by_hand) == []
        outcome = read(by_hand)
        try:
            point = sweep_point(tree, path, number)
        except DocumentError as exc:
            first = [d for d in exc.diagnostics if d.severity == "error"][0]
            assert outcome == ("refused", first.code, first.path, first.message)
        else:
            assert outcome[0] == "accepted" and differences(point, by_hand) == []
    assert read(hand_edited(card(), T_OX, 10 ** 400))[1] == "E-UNIT-MISSING"


@pytest.mark.parametrize("bad", [["thermal.steady3d"], {"is": "thermal.steady3d"}, 5, None])
@pytest.mark.parametrize("where", ["heat", "other"])
def test_a_physics_type_that_is_not_a_name_is_the_readers_refusal(bad, where):
    """No kind can be asked about such a document. With ``check=True`` the reader refuses it as it
    refuses the hand-edited document; with ``check=False`` nothing is read and the point comes back."""
    tree = card()
    if where == "heat":
        tree["physics"]["heat"]["type"] = bad
    else:
        tree["physics"]["other"] = {"type": bad}
    for path in (T_Z0, Q_TOP, T_OX):
        by_hand = read(hand_edited(tree, path, LEAVES[path][1].replace("1", "2")))
        assert by_hand[0] == "refused"
        with pytest.raises(DocumentError) as caught:
            sweep_point(tree, path, LEAVES[path][1].replace("1", "2"))
        first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
        assert ("refused", first.code, first.path, first.message) == by_hand
        point = sweep_point(tree, path, LEAVES[path][1].replace("1", "2"), check=False)
        assert differences(point, hand_edited(tree, path, LEAVES[path][1].replace("1", "2"))) == []


KEYS = 'they take "unit" with "values", or "unit" with "from", "to" and "count"'


@pytest.mark.parametrize("values, key", [
    ({"units": "um", "values": [1, 2]}, "units"),                 # a misspelled "unit" must not make a ratio
    ({"unit": "um", "value": [1, 2]}, "value"),
    ({"unit": "um", "from": 1, "to": 2, "count": 2, "step": 1}, "step"),
    ({"start": 1, "stop": 2, "num": 3}, "start"),
    ({"unit": "um", "values": [1], "base": "1 um"}, "base"),
    ({"unit": "um", "values": [1], 5: 1}, 5),
])
def test_an_unknown_key_of_the_values_is_refused_by_name(values, key):
    named = f"'{key}' is not a key of sweep values" if isinstance(key, str) else "a key of sweep values is a text, not a number"
    assert refusal(lambda: sweep_values(values)) == ("E-KEY-UNKNOWN", "values", f"{named}; {KEYS}")


@pytest.mark.parametrize("values, words", [
    ({"unit": "um"}, 'sweep values need "values", or "from", "to" and "count"'),
    ({}, 'sweep values need "values", or "from", "to" and "count"'),
    ({"unit": "um", "from": 2, "to": 10}, 'a range needs "count" beside "from" and "to"'),
    ({"unit": "um", "from": 2, "count": 3}, 'a range needs "to" beside "from" and "count"'),
    ({"count": 3}, 'a range needs "from" and "to" beside "count"'),
])
def test_a_spec_without_its_keys_says_which_are_missing(values, words):
    assert refusal(lambda: sweep_values(values)) == ("E-KEY-MISSING", "values", words)


@pytest.mark.parametrize("values, words", [
    (5, 'sweep values are a list, {"unit", "values"} or {"unit", "from", "to", "count"}, not a number'),
    ("1 2 3", 'sweep values are a list, {"unit", "values"} or {"unit", "from", "to", "count"}, not a text'),
    (None, 'sweep values are a list, {"unit", "values"} or {"unit", "from", "to", "count"}, not null'),
    ({"unit": "um", "values": 5}, 'the "values" of sweep values are a list, not a number'),
    ({"unit": "um", "values": "1 2"}, 'the "values" of sweep values are a list, not a text'),
    ({"unit": 5, "values": [1]}, 'the "unit" of sweep values is a unit text such as "um", not a number'),
    ({"unit": " ", "values": [1]}, 'the "unit" of sweep values is a unit text such as "um", not an empty text'),
])
def test_a_shape_that_is_not_sweep_values_is_one_kind_of_error(values, words):
    """A caller wraps a sweep in one ``except DocumentError``: a content mistake is never a TypeError."""
    assert refusal(lambda: sweep_values(values)) == ("E-VALUE-FORM", "values", words)


def test_the_number_of_points_is_limited_before_anything_is_built():
    from simcase import sweep
    assert sweep.MAX_POINTS == 100_000
    assert len(sweep_values({"from": 0, "to": 1, "count": 100_000})) == 100_000
    built = []
    original = sweep._Grid.point
    sweep._Grid.point = lambda *a: built.append(a) or original(*a)
    try:
        for count in (100_001, 10 ** 7, 10 ** 400, 10 ** 5000):
            assert refusal(lambda: sweep_values({"unit": "um", "from": 0, "to": 1, "count": count})) == (
                "E-VALUE-FORM", "values", "a range has at most 100,000 points; its count is larger")
    finally:
        sweep._Grid.point = original
    assert built == []
    assert refusal(lambda: sweep_values(range(100_001)))[2].startswith("sweep values are a list")
    assert refusal(lambda: sweep_values(list(range(100_001)))) == (
        "E-VALUE-FORM", "values", "sweep values hold at most 100,000 values; 100,001 were given")
    assert len(sweep_values(list(range(100_000)))) == 100_000


def test_numbers_of_another_library_are_values_a_count_and_a_base():
    np = pytest.importorskip("numpy")
    assert sweep_values({"unit": "um", "values": np.array([2, 5]).tolist() + [np.int64(7), np.float64(0.5)]}) == [
        "2 um", "5 um", "7 um", "0.5 um"]
    assert sweep_values({"unit": "um", "from": np.float64(2), "to": np.int32(10), "count": np.int64(5)}) == [
        "2 um", "4 um", "6 um", "8 um", "10 um"]
    base = np.int64(2)
    out = sweep_values([2, 3], base=base)
    assert out[0] is base and out[1] == 3 and type(out[1]) is Decimal
    assert sweep_values([np.float32(0.5), 1]) == [Decimal("0.5"), Decimal("1")]
    assert refusal(lambda: sweep_values([np.bool_(True)]))[1] == "values[0]"
    assert refusal(lambda: sweep_values({"from": 0, "to": 1, "count": np.float64(3)})) == (
        "E-VALUE-FORM", "values", RANGE)


# -- the values and the points together -----------------------------------------------------------

def test_the_same_values_give_the_same_documents():
    """One list typed three ways gives byte-equal point documents. The expected SHA-256 values are
    computed here, from the documents a person would write, not pinned from a run."""
    typed = [[5, 20, 0.5], [5.0, 20.0, "0.5"], ["5.00", "2e1", Decimal("0.50")], ["0.05e2", 2e1, "5e-1"]]
    def sha256(tree):
        return hashlib.sha256(Document.from_dict(tree).canonical_json().encode()).hexdigest()

    expected = [sha256(hand_edited(card(), T_OX, text)) for text in ("5 um", "20 um", "0.5 um")]
    assert len(set(expected)) == 3
    for entries in typed:
        values = sweep_values({"unit": "um", "values": entries})
        assert values == ["5 um", "20 um", "0.5 um"]
        points = [sweep_point(card(), T_OX, v) for v in values]
        assert [sha256(p) for p in points] == expected
        assert [json.dumps(p, sort_keys=True) for p in points] == \
            [json.dumps(hand_edited(card(), T_OX, t), sort_keys=True) for t in ("5 um", "20 um", "0.5 um")]


Q_TOP_PATH = 'physics.heat.heat_source_density["Si (top)"]'       # the reader's spelling of the same path


def exact_at_the_leaf(values) -> list[Fraction]:
    """The exact value the reader holds at the card's heat source for each value (W/m^3 is the SI unit)."""
    return [Document.from_dict(sweep_point(card(), Q_TOP, v)).exact(Q_TOP_PATH) for v in values]


@pytest.mark.parametrize("entry, text", NUMBER_TEXT, ids=lambda x: repr(x))
def test_every_written_number_is_read_back_as_the_same_decimal(entry, text):
    decimal = Decimal(entry) if isinstance(entry, (str, int, Decimal)) else Decimal(repr(entry))
    assert exact_at_the_leaf(sweep_values({"unit": "W/m^3", "values": [entry]})) == [Fraction(decimal)]


def test_every_point_of_a_range_is_read_back_as_the_same_decimal():
    out = sweep_values({"unit": "W/m^3", "from": "0.1", "to": "0.3", "count": 3})
    assert exact_at_the_leaf(out) == [Fraction(1, 10), Fraction(1, 5), Fraction(3, 10)]
    out = sweep_values({"unit": "W/m^3", "from": 0, "to": 1, "count": 4})
    assert exact_at_the_leaf(out) == [0, Fraction(333333333333, 10 ** 12), Fraction(666666666667, 10 ** 12), 1]
    out = sweep_values({"unit": "W/m^3", "from": "1e16", "to": "1e12", "count": 3})
    assert exact_at_the_leaf(out) == [10 ** 16, 5000500000000000, 10 ** 12]


@pytest.mark.parametrize("values, base, expected", [
    ({"unit": "W/m^3", "values": [1e12, 2e12]}, "1e12 W/m^3", ["1e12 W/m^3", "2000000000000 W/m^3"]),
    ({"unit": "um", "values": [10.0, "5.00"]}, "10 um", ["10 um", "5 um"]),
    ({"unit": "um", "values": ["10", 5]}, "10.0 um", ["10.0 um", "5 um"]),
    ({"unit": "um", "from": 5, "to": 15, "count": 3}, "10.0 um", ["5 um", "10.0 um", "15 um"]),
    ({"unit": "um", "values": [10, 5]}, "10 µm", ["10 µm", "5 um"]),          # the same unit after normalisation
    ({"unit": "µm", "values": [10, 5]}, "1e1 um", ["1e1 um", "5 um"]),
    # an expression base matches nothing
    ({"unit": "um", "values": [2, 4]}, "2 * w", ["2 um", "4 um"]),
    ({"unit": "um", "values": [2, 4]}, "w", ["2 um", "4 um"]),
    ([2, 4], "2 * w", [Decimal("2"), Decimal("4")]),
    ([2, 4], "2", [Decimal("2"), Decimal("4")]),                                      # a string without a unit is one
    # a base in another unit matches nothing
    ({"unit": "um", "values": [10, "0.01"]}, "0.01 mm", ["10 um", "0.01 um"]),
    ({"unit": "um", "values": [10]}, 10, ["10 um"]),                                  # a bare base has no unit
    ([10], "10 um", [Decimal("10")]),
    # no base
    ({"unit": "um", "values": [10.0]}, None, ["10 um"]),
])
def test_the_base_text_is_kept(values, base, expected):
    out = sweep_values(values, base=base)
    assert out == expected and [str(v) for v in out] == [str(v) for v in expected]


def test_a_bare_base_is_kept_as_the_number_it_is():
    """A ratio's authored value is a number: the entry that equals it is that number, as authored."""
    for base in (Decimal("0.50"), 0.5, Decimal("5E-1")):
        out = sweep_values([0.25, "0.5"], base=base)
        assert out[0] == Decimal("0.25") and type(out[0]) is Decimal
        assert out[1] is base
    out = sweep_values([2, 3], base=2)
    assert out[0] == 2 and type(out[0]) is int and type(out[1]) is Decimal
    assert [str(v) for v in sweep_values([1, 2], base=True)] == ["1", "2"]            # true is not a number


def test_the_base_s_text_never_makes_a_second_copy_of_a_value():
    # "10.0" and 10 are one number, whatever the base is written as
    for base in (None, "10.0 um", "10 um", "1e1 um", "2 * w"):
        assert refusal(lambda: sweep_values({"unit": "um", "values": ["10.0", 10]}, base=base)) == (
            "E-VALUE-FORM", "values[1]", "values[0] and values[1] are the same value (10 um)")


@pytest.mark.parametrize("path", list(LEAVES))
@pytest.mark.parametrize("form", ["float", "text", "padded", "range"])
def test_the_base_value_point_is_the_base_document_through_both_functions(path, form):
    tree = card()
    authored = LEAVES[path][1]
    number, unit = authored.split(" ", 1)
    x = Decimal(number)
    values = {"float": {"unit": unit, "values": [float(x) * 2, float(x)]},
              "text": {"unit": unit, "values": [str(x * 2), str(x)]},
              "padded": {"unit": unit, "values": [f"{x * 2:.3f}",
                                                  f"{x:.3f}"]},
              "range": {"unit": unit, "from": str(x * 2), "to": str(x), "count": 2}}[form]
    out = sweep_values(values, base=authored)
    assert out[1] == authored and out[0] != authored
    point = sweep_point(tree, path, out[1])
    assert differences(point, tree) == []
    assert Document.from_dict(point).canonical_json() == Document.from_dict(tree).canonical_json()
    assert Document(point).canonical_json() == Document(tree).canonical_json()
    # without the base the same value is the canonical text: the same number, another document for 1e12
    plain = sweep_values(values)[1]
    assert (plain == authored) == (path != Q_TOP)
    assert differences(sweep_point(tree, path, sweep_values(values)[0]), tree) == [LEAVES[path][0]]


def test_the_exponent_bound_is_the_readers():
    """sweep.MAX_EXPONENT copies the bound physmat.units.exact_number reads a decimal literal with.
    physmat keeps it private (_MAX_EXPONENT) and exports no public name for it, so this test reads
    the private name: it is the one place that holds the two equal, so they cannot drift apart."""
    from physmat import units
    from simcase import sweep
    assert sweep.MAX_EXPONENT == units._MAX_EXPONENT


# -- the page and what it says --------------------------------------------------------------------

DOCS = Path(__file__).resolve().parents[2] / "docs"
PAGES = [DOCS / "packages" / "simcase" / "sweep_point.md",
         DOCS / "locales" / "ko" / "pages" / "packages" / "simcase" / "sweep_point.md"]


@pytest.mark.parametrize("page", PAGES, ids=["en", "ko"])
def test_the_code_blocks_of_the_page_run_as_written(page):
    """Each block is run in a fresh namespace, alone: it holds its own imports and document."""
    if not page.is_file():
        pytest.skip("the documentation tree is not beside the tests")
    blocks = re.findall(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), flags=re.S)
    assert len(blocks) == 3
    first, second = {}, {"sweep_values": sweep_values}
    exec(blocks[0], first)
    assert first["values"] == ["1 W/(m K)", "2 W/(m K)", "4 W/(m K)"] and first["base"] == "2 W/(m K)"
    assert first["point"]["physics"]["heat1"]["thermal_conductivity"] == "4 W/(m K)"
    assert first["tree"]["physics"]["heat1"]["thermal_conductivity"] == "2 W/(m K)"
    assert differences(first["tree"], first["point"]) == [("physics", "heat1", "thermal_conductivity")]
    assert "from simcase import" not in blocks[1]              # one line: the function of the block above
    assert eval(blocks[1].split("\n#")[0], second) == ["1e12 W/m^3", "2000000000000 W/m^3"]
    third = {"__name__": "__main__"}                           # run_points with workers, as a guarded script
    exec(blocks[2], third)
    assert [r["status"] for r in third["results"]] == ["ok"] * 4
    assert [r["index"] for r in third["results"]] == [0, 1, 2, 3]
    for block in blocks[:2]:                                   # every commented result is the value above it
        for call, shown in re.findall(r"^([^#\n][^\n]*)\n# (\[.*\])$", block, flags=re.M):
            assert json.loads(shown) == eval(call.split("=", 1)[1] if call.startswith("values") else call,
                                             dict(first, **second))


def test_the_pages_quote_every_message_as_the_functions_say_it():
    """Each message in the pages' tables is one the tests above assert, word for word."""
    said = [
        refusal(lambda: sweep_point(card(), "geometry.parameters.t.value", "5 um"))[2].replace(
            "geometry.parameters.t.value", "<path>"),
        refusal(lambda: sweep_point(card(), "geometry.components.stack3d.domain.zmax", "5 um"))[2].replace(
            "geometry.components.stack3d.domain.zmax", "<path>"),
        refusal(lambda: sweep_point(card(), "mesh.element_size", "5 um"))[2].replace("mesh.element_size", "<path>"),
        refusal(lambda: sweep_point(card(), "physics.heat.type", "5 um"))[2].replace("physics.heat.type", "<path>"),
        refusal(lambda: sweep_point(example("vector_slab_sweep"), "physics.em1.vacuum_wavelength", "1 um"))[2].replace(
            "physics.em1.vacuum_wavelength", "<path>"),
        refusal(lambda: sweep_point(card(), T_OX, Decimal("1e2000"), check=False))[2],
        refusal(lambda: sweep_point(card(), T_OX, "2 * via_w"))[2],
        refusal(lambda: sweep_point(with_ratio(), RATIO, "0.25"))[2],
        refusal(lambda: sweep_point(card(), T_Z0, "350 furlong", check=False))[2],
        refusal(lambda: sweep_point(card(), T_Z0, None, check=False))[2],
        refusal(lambda: sweep_point(card(), T_Z0, float("nan"), check=False))[2],
        refusal(lambda: sweep_point(with_ratio(), RATIO, Fraction(10 ** 400)))[2],
        refusal(lambda: sweep_values(["0." + "1" * 4301]))[2],
        refusal(lambda: sweep_values([Fraction(10 ** 400)]))[2],
        refusal(lambda: sweep_values({"from": "-1e-1000", "to": "2e-1000", "count": 3}))[2],
        refusal(lambda: sweep_values([]))[2],
        refusal(lambda: sweep_values({"unit": "um", "values": [1, 2, "x"]}))[2],
        refusal(lambda: sweep_values({"unit": "um", "values": [1, 5, 2, 5]}))[2],
        refusal(lambda: sweep_values([float("inf")]))[2],
        refusal(lambda: sweep_values([1, "1e2000"]))[2],
        refusal(lambda: sweep_values({"from": 1, "to": 1, "count": 3}))[2],
        refusal(lambda: sweep_values({"from": 0, "to": 1, "count": 10 ** 6}))[2],
        refusal(lambda: sweep_values({"values": [1], "from": 1}))[2],
        refusal(lambda: sweep_values({"units": "um", "values": [1]}))[2],
        refusal(lambda: sweep_values({"unit": "um", "from": 2, "count": 3}))[2],
        refusal(lambda: sweep_values({"unit": 5, "values": [1]}))[2],
    ]
    for page in PAGES:
        if not page.is_file():
            pytest.skip("the documentation tree is not beside the tests")
        text = " ".join(page.read_text(encoding="utf-8").split())
        for message in said:
            assert f"`{message}`" in text, (page.name, message)


def test_a_point_is_written_by_the_package_s_writer_and_not_by_json():
    point = sweep_point(with_ratio(), RATIO, sweep_values([0.25])[0])
    with pytest.raises(TypeError):
        json.dumps(point)
    text = simcase.reader.dumps(point)
    assert '"value": 0.25' in text and Document.loads(text).canonical_json() == Document.from_dict(point).canonical_json()


def test_a_count_takes_the_canonical_decimal_where_a_hand_written_float_is_refused():
    """The page's note on a list without a unit: ``sweep_values([2.0])`` is ``Decimal("2")``."""
    tree = example("vector_slab_sweep")
    del tree["study"]
    (two,) = sweep_values([2.0])
    assert type(two) is Decimal and str(two) == "2"
    assert sweep_point(tree, "physics.em1.mode_count", two)["physics"]["em1"]["mode_count"] == two
    by_hand = copy.deepcopy(tree)
    by_hand["physics"]["em1"]["mode_count"] = 2.0
    assert read(by_hand)[0] == "refused"
    (kept,) = sweep_values([5.0], base=5.0)
    assert type(kept) is float and simcase.reader.dumps([kept, sweep_values([5.0])[0]]) == "[5.0, 5]"


def test_a_document_read_from_text_is_a_document_to_sweep():
    """The input may be a ``Document``, read from a dict or from text: its authored tree is used,
    with the numbers as written, and it is not changed."""
    original = CARD.read_text(encoding="utf-8")
    text = original.replace('"zmin": 500,', '"zmin": 5.0e2,')
    assert text != original
    document = Document.loads(text)
    before = document.canonical_json()
    written = document.data["geometry"]["components"]["stack3d"]["features"][1]["zmin"]
    assert type(written) is Decimal and str(written) == "5.0E+2"       # the number as written, not 500
    for path, (keys, authored) in LEAVES.items():
        point = sweep_point(document, path, authored)
        assert point is not document.data and not mutable_ids(point) & mutable_ids(document.data)
        assert Document.from_dict(point).canonical_json() == before
        moved = sweep_point(document, path, sweep_values({"unit": authored.split(" ", 1)[1], "values": [7]})[0],
                            check=False)
        assert differences(document.data, moved) == [keys]
    assert document.canonical_json() == before


@pytest.mark.parametrize("path", list(LEAVES))
def test_the_point_at_the_current_value_is_a_new_tree(path):
    """A point is a copy even when nothing differs: the input is never handed back."""
    tree = card()
    keys, authored = LEAVES[path]
    for check in (True, False):
        point = sweep_point(tree, path, authored, check=check)
        assert point == tree and point is not tree and not mutable_ids(point) & mutable_ids(tree)
        node = point
        for key in keys[:-1]:
            node = node[key]
        node[keys[-1]] = "changed"
        assert tree == card(), "writing into the point reached the input"



# ---- nothing but DocumentError, for a number of any size --------------------------------------------

LARGEST = f"{sys.float_info.max:.1e}".replace("e+", "e")
NO_DOUBLE = (f"the sweep value is beyond the largest double (about {LARGEST}); a number that is not an integer or a "
             "decimal is read through its double")


@pytest.mark.parametrize("number", [Fraction(10 ** 5000), Fraction(1, 10 ** 5000), -Fraction(10 ** 5000, 3),
                                    Fraction(10 ** 5000 + 1, 10 ** 5000 * 7)],
                         ids=["huge", "tiny", "huge negative", "long digits near 1/7"])
def test_a_fraction_of_any_size_gives_a_point_or_a_document_error(number):
    """A Fraction is a number the reader takes. Its size is judged on its integers' lengths, never by
    writing them out (Python writes no integer of more than 4300 digits)."""
    tree = with_ratio()
    for path in (RATIO, T_OX, Q_TOP):
        for check in (True, False):
            try:
                sweep_point(tree, path, number, check=check)
            except DocumentError:
                pass
    huge = refusal(lambda: sweep_point(tree, RATIO, Fraction(10 ** 5000), check=False))
    assert huge == ("E-VALUE-FORM", "value", "the sweep value " + BEYOND)
    assert refusal(lambda: sweep_point(tree, RATIO, Fraction(1, 10 ** 5000), check=False)) == huge
    near_one = sweep_point(tree, RATIO, Fraction(10 ** 5000 + 1, 10 ** 5000 * 7), check=False)
    assert near_one["geometry"]["parameters"]["ratio"]["value"] == Fraction(10 ** 5000 + 1, 10 ** 5000 * 7)


@pytest.mark.parametrize("path", [RATIO, T_OX, Q_TOP])
@pytest.mark.parametrize("check", [True, False])
def test_a_fraction_the_reader_cannot_read_through_its_double_is_refused_before_it_is_written(path, check):
    """The reader reads a number that is not an integer or a decimal through its double, and a
    Fraction of 10**400 has none: the reader raises for it (a defect of the reader, not refused
    there). So sweep_point says it, under both check values, before reading."""
    for number in (Fraction(10 ** 400), Fraction(-(10 ** 310), 7)):
        assert refusal(lambda: sweep_point(with_ratio(), path, number, check=check)) == (
            "E-VALUE-FORM", "value", NO_DOUBLE)
    assert sweep_point(with_ratio(), RATIO, Fraction(10 ** 308), check=False)        # it has a double


def test_a_range_end_at_the_digit_bound_is_expanded_and_one_past_it_is_refused():
    """A number text holds at most 4,300 digits on a side of its point, as the reader reads one."""
    long = "1." + "3" * 4300
    points = sweep_values({"from": long, "to": "2", "count": 3})
    assert points[0] == Decimal(long) and points[2] == Decimal("2") and Decimal(long) < points[1] < 2
    assert refusal(lambda: sweep_values({"from": long + "3", "to": "2", "count": 3})) == (
        "E-VALUE-FORM", "values", "from is a number with 4,301 digits after its point; at most 4,300 are read on "
                                  "each side")
    assert refusal(lambda: sweep_values(["1" * 4301])) == (
        "E-VALUE-FORM", "values[0]", "values[0] is a number with 4,301 digits before its point; at most 4,300 are "
                                     "read on each side")
    assert refusal(lambda: sweep_values({"unit": "um", "values": [Decimal("0." + "1" * 4301)]})) == (
        "E-VALUE-FORM", "values[0]", "values[0] is a number with 4,301 digits after its point; at most 4,300 are "
                                     "read on each side")


def test_a_base_of_any_size_matches_nothing_and_raises_nothing():
    for base in (Fraction(10 ** 5000), Fraction(1, 10 ** 5000), 10 ** 5000, Decimal("1e999999999")):
        assert sweep_values([0.5, 2], base=base) == [Decimal("0.5"), Decimal("2")]


def test_a_fraction_in_a_list_is_read_through_its_double_and_a_tiny_one_is_refused():
    assert sweep_values([Fraction(1, 4), Fraction(1, 3)]) == [Decimal("0.25"), Decimal("0.3333333333333333")]
    assert refusal(lambda: sweep_values([Fraction(1, 10 ** 5000)])) == ("E-VALUE-FORM", "values[0]",
                                                                       "values[0] " + BEYOND)
    assert refusal(lambda: sweep_values([Fraction(10 ** 400)])) == (
        "E-VALUE-FORM", "values[0]", f"values[0] is beyond the largest double (about {LARGEST}); a number that is "
                                     "not an integer or a decimal is read through its double")


# ---- the work of a range: bounded per point, counted, never timed ----------------------------------

def _counted(calls, name, function, limit):
    """``function``, counting its calls and raising past ``limit``: a guard that fails when the work
    grows, instead of waiting for it."""
    def wrapper(*args):
        calls[name] += 1
        if calls[name] > limit:
            raise AssertionError(f"{name} was called more than {limit} times")
        return function(*args)
    return wrapper


class _TextType(type):
    def __instancecheck__(cls, value):
        return isinstance(value, str)


class _GuardedStr(metaclass=_TextType):
    """``str`` for the module under test: the same type to ``isinstance``, and a call that refuses
    to write out an integer of more than 256 bits."""

    def __new__(cls, value=""):
        if isinstance(value, int) and value.bit_length() > 256:
            raise AssertionError("an integer of more than 256 bits was written out")
        return str(value)


SLOW_RANGES = [({"from": "1e-1000", "to": "1e1000", "count": 100_000}, "about 400 s by extrapolation"),
               ({"from": "1e-1000", "to": "1e-999", "count": 100_000}, "no answer in 120 s"),
               ({"from": "1." + "7" * 1000, "to": "3." + "1" * 1000, "count": 100_000}, "no answer in 120 s"),
               ({"from": "1." + "3" * 4300, "to": "2", "count": 10_000}, "43 s for 1,000 points of 4,200 digits"),
               ({"from": 0, "to": 1, "count": 100_000}, "7.6 s")]


@pytest.mark.parametrize("spec, before", SLOW_RANGES, ids=["1e-1000..1e1000", "1e-1000..1e-999", "1000 digits",
                                                           "4300 digits", "0..1"])
def test_a_range_is_expanded_with_a_bounded_work_per_point(spec, before, monkeypatch):
    """The size of a range's numbers is found once, not for each point, and no integer is written
    out: the floor of a log10 and the digit count of an integer are asked a fixed number of times
    whatever the count, and ``str`` is never given an integer of more than 256 bits."""
    from simcase import sweep
    calls = {"floor": 0, "digits": 0, "str": 0}
    monkeypatch.setattr(sweep, "_floor_log10", _counted(calls, "floor", sweep._floor_log10, 4))
    monkeypatch.setattr(sweep, "_digits", _counted(calls, "digits", sweep._digits, 16))

    monkeypatch.setattr(sweep, "str", _GuardedStr, raising=False)
    points = sweep_values(spec)
    assert len(points) == spec["count"] and points[0] < points[1] < points[-1]


def test_the_points_of_a_range_are_the_exact_rule_s_on_a_long_range():
    spec = {"from": "1e-1000", "to": "1e1000", "count": 100_000}
    points = sweep_values(spec)
    step = (Fraction(10) ** 1000 - Fraction(1, 10 ** 1000)) / 99_999
    for i in (1, 2, 3, 50_000, 99_998):
        exact = Fraction(1, 10 ** 1000) + i * step
        assert abs(Fraction(points[i]) - exact) <= Fraction(5, 10 ** 12) * step


# ---- writing a point, as the page says -------------------------------------------------------------

@pytest.mark.parametrize("number", [Fraction(1, 4), "numpy.float32", "numpy.int64", 0.25, Decimal("0.25")],
                         ids=["Fraction", "float32", "int64", "float", "Decimal"])
def test_a_point_is_written_by_reading_and_saving_it_as_the_page_says(number, tmp_path):
    """``Document.from_dict(point).save(path)`` writes every point the reader takes;
    ``reader.dumps(point)`` writes an int, float or Decimal point and raises for the others."""
    if isinstance(number, str):
        numpy = pytest.importorskip("numpy")
        number = getattr(numpy, number.split(".")[1])(0.25 if "float" in number else 2)
    point = sweep_point(with_ratio(), RATIO, number)
    path = tmp_path / "point.json"
    Document.from_dict(point).save(path)
    assert Document.load(path).canonical_json() == Document.from_dict(point).canonical_json()
    if isinstance(number, (int, float, Decimal)) and type(number).__module__ in ("builtins", "decimal"):
        assert Document.loads(simcase.reader.dumps(point)).canonical_json() == Document.from_dict(point).canonical_json()
    else:
        with pytest.raises(TypeError):
            simcase.reader.dumps(point)


def test_the_pages_say_how_a_point_is_written():
    for page in PAGES:
        if not page.is_file():
            pytest.skip("the documentation tree is not beside the tests")
        text = " ".join(page.read_text(encoding="utf-8").split())
        assert "`simcase.Document.from_dict(point).save(path)`" in text
        assert "`simcase.reader.dumps(point)`" in text and "`TypeError`" in text
        assert "Write a point with `simcase.reader.dumps`" not in text


def test_the_docstring_of_sweep_values_names_every_code_it_raises():
    codes = {refusal(call)[0] for call in (
        lambda: sweep_values([]), lambda: sweep_values({"units": "um", "values": [1]}),
        lambda: sweep_values({"unit": "um"}), lambda: sweep_values({"unit": "um", "from": 1, "count": 3}))}
    assert codes == {"E-VALUE-FORM", "E-KEY-UNKNOWN", "E-KEY-MISSING"}
    doc = " ".join(sweep_values.__doc__.split())
    for code in codes:
        assert f"``{code}``" in doc, code


@pytest.mark.parametrize("spec, point", [({"from": "-1e-1000", "to": "1e-1000", "count": 4}, 1),
                                         ({"unit": "um", "from": "-1e-1000", "to": "2e-1000", "count": 3}, 1)],
                         ids=["symmetric", "with a unit"])
def test_a_range_whose_interior_point_no_document_holds_is_refused_at_values(spec, point):
    """Both ends are inside the bound and an interior point is not (about 3.3e-1001 here). The
    caller wrote no ``values[i]``; the refusal is at ``values``, in the range's words."""
    assert refusal(lambda: sweep_values(spec)) == (
        "E-VALUE-FORM", "values", f"point {point} of the range " + BEYOND
        + "; choose ends or a count that keep every point within it")


def test_a_range_that_passes_zero_or_nears_the_bound_is_expanded():
    assert [str(x) for x in sweep_values({"from": "-1e1000", "to": "1e1000", "count": 3})] == ["-1E+1000", "0",
                                                                                              "1E+1000"]
    assert [str(x) for x in sweep_values({"from": "1e-1000", "to": "3e-1000", "count": 5})][1] == "1.5E-1000"


def test_a_number_of_another_library_in_a_list_is_the_decimal_of_its_double():
    np = pytest.importorskip("numpy")
    assert sweep_values([np.float32(0.1), np.float16(0.1), np.float64(0.1)]) == [
        Decimal("0.10000000149011612"), Decimal("0.0999755859375"), Decimal("0.1")]


# ----------------------------------------------------------------------------- material properties

def _slab():
    from test_optimize import SLAB
    return copy.deepcopy(SLAB)


def test_a_scalar_material_property_is_swept_and_read():
    tree = _slab()
    point = sweep_point(tree, "materials.steel.thermal_conductivity", "40 W/(m K)")
    assert point["materials"]["steel"]["thermal_conductivity"] == "40 W/(m K)"
    assert tree["materials"]["steel"]["thermal_conductivity"] == "50 W/(m K)"
    assert refusal(lambda: sweep_point(tree, "materials.steel.thermal_conductivity", "-1 W/(m K)"))[0] == "E-DOMAIN"


MATERIAL_REFUSALS = {
    "library reference": ({"steel": {"thermal_conductivity": "physmat:Si"}},
                          "'materials.steel.thermal_conductivity' is a library reference (physmat:Si); only a value "
                          "written in the document can be swept"),
    "annotated value": ({"steel": {"thermal_conductivity": {"value": "50 W/(m K)", "accept": "rounded"}}},
                        "'materials.steel.thermal_conductivity' is an annotated value, not one scalar property; only "
                        "a quantity text or a number can be swept"),
    "model": ({"steel": {"thermal_conductivity": {"model": "table"}}},
              "'materials.steel.thermal_conductivity' is a model, not one scalar property; only a quantity text or a "
              "number can be swept"),
    "not a record": ({"steel": "physmat:Si"},
                     "'materials.steel.thermal_conductivity' names no value of this document; a sweep names "
                     "geometry.parameters.<name>.value or one quantity of a physics entry"),
    "a key no kind knows": ({"steel": {"thermal_conductivity": "50 W/(m K)", "frobnication": "2 W/(m K)"}},
                            "'materials.steel.frobnication' is not a scalar property that this document's physics "
                            "reads"),
}


@pytest.mark.parametrize("case", list(MATERIAL_REFUSALS))
def test_material_refusals_are_named(case):
    materials, words = MATERIAL_REFUSALS[case]
    tree = _slab()
    tree["materials"] = materials
    key = "frobnication" if case == "a key no kind knows" else "thermal_conductivity"
    assert refusal(lambda: sweep_point(tree, f"materials.steel.{key}", "40 W/(m K)", check=False)) == (
        "E-CONTRACT", "parameter", words)
