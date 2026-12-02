# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A Python integer is read as its JSON text is: at most ``reader.MAX_NUMBER_CHARS`` characters.

The JSON reader refuses a number literal of more than 1000 characters before any arithmetic.
``reader.read`` and ``Document.from_dict`` took a Python integer of any size; one of more than
4,300 digits then raised a bare ``ValueError`` when the document's canonical text was written
(Python does not convert such an integer to text), at whatever position it stood. It is ``E-DOMAIN``
at its path here, in the JSON reader's sentence, and its digits are counted without writing them.
"""
import json
import sys
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, reader

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
POSITIONS = [("geometry", "parameters", "t_ox", "value"), ("geometry", "components", "stack3d", "domain", "xmax"),
             ("mesh", "element_count_limit"), ("name",), ("not_a_key",)]
LONG = "a number of {} characters is longer than the 1000 this reader takes"


def card() -> dict:
    return json.loads(CARD.read_text(encoding="utf-8"))


def edited(keys, value) -> dict:
    tree = card()
    node = tree
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = value
    return tree


def errors(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]


def test_the_bound_is_the_json_readers():
    assert reader.MAX_NUMBER_CHARS == 1000 and sys.get_int_max_str_digits() == 4300


TOO_LONG = [(10 ** 1000, 1001), (-(10 ** 999), 1001), (10 ** 1000 + 7, 1001), (10 ** 4299, 4300), (10 ** 4300, 4301),
            (-(10 ** 4300), 4302), (10 ** 4301 - 1, 4301), (10 ** 100000, 100001)]
IDS = ["1001 digits", "1000 digits and a sign", "1001 digits, not a power of ten", "4300 digits", "4301 digits",
       "4301 digits and a sign", "4301 nines", "100001 digits"]


@pytest.mark.parametrize("keys", POSITIONS, ids=lambda keys: keys[-1])
@pytest.mark.parametrize("number, characters", TOO_LONG, ids=IDS)
def test_an_integer_longer_than_the_reader_takes_is_refused_at_its_path(keys, number, characters):
    path = reader.display_path(keys)
    assert errors(edited(keys, number)) == [("E-DOMAIN", path, LONG.format(characters))]
    with pytest.raises(DocumentError) as caught:
        reader.read(edited(keys, number))
    assert [(d.code, d.path, d.message) for d in caught.value.diagnostics] == [("E-DOMAIN", path, LONG.format(characters))]
    tree, found = reader.read_with_diagnostics(edited(keys, number))
    assert tree is None and [(d.code, d.path) for d in found] == [("E-DOMAIN", path)]


@pytest.mark.parametrize("keys", POSITIONS, ids=lambda keys: keys[-1])
@pytest.mark.parametrize("digits", [1001, 1500])
def test_the_object_and_its_json_text_are_refused_alike(keys, digits):
    """Where Python can write the integer, the text of the same document gets the same diagnostics."""
    number = 10 ** (digits - 1)
    text = reader.dumps(edited(keys, "@")).replace('"@"', str(number))
    with pytest.raises(DocumentError) as caught:
        Document.loads(text)
    of_text = [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]
    assert of_text == errors(edited(keys, number)) == [("E-DOMAIN", reader.display_path(keys), LONG.format(digits))]


def test_two_long_integers_are_each_reported_and_a_list_member_by_its_index():
    tree = card()
    tree["a"] = 10 ** 5000
    tree["b"] = [1, -(10 ** 5000)]
    assert errors(tree) == [("E-DOMAIN", "a", LONG.format(5001)), ("E-DOMAIN", "b[1]", LONG.format(5002))]


@pytest.mark.parametrize("number", [10 ** 999, -(10 ** 998), 10 ** 1000 - 1, 0, -1, 2 ** 63],
                         ids=["1000 digits", "999 digits and a sign", "1000 nines", "zero", "minus one", "2**63"])
def test_the_integers_the_reader_takes_are_read_as_they_were(number):
    assert reader.read({"n": number}) == {"n": number}
    assert reader.read([number, {"k": (number,)}]) == [number, {"k": [number]}]
    assert json.loads(reader.dumps(reader.read({"n": number}))) == {"n": number}


def test_what_a_document_says_of_the_longest_integer_it_takes_is_unchanged():
    where = "geometry.components.stack3d.domain.xmax"
    assert errors(edited(POSITIONS[1], 10 ** 999)) == [
        ("E-DOMAIN", where, f"{where}: an integer of 3319 bits is far outside the pm grid")]
    assert errors(edited(POSITIONS[2], 10 ** 999))[0][:2] == ("E-DOMAIN", "mesh.element_count_limit")
    assert errors(edited(POSITIONS[3], 10 ** 999))[0][:2] == ("E-VALUE-FORM", "name")


def test_true_and_false_are_not_integers_here():
    assert reader.read({"flag": True, "other": False}) == {"flag": True, "other": False}
