# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A quantity text is held to the digit bound a bare number text has.

``exact_number`` refuses a literal text with more than ``MAX_LITERAL_DIGITS`` digits before or after
its point before any conversion. The quantity grammar built the exact fraction of the number part
of ``"<number> <unit>"`` with no such bound, so a text of 320,000 digits was converted in full
(seconds here, minutes where the value is used again) and a refusal repeated all of it. The bound
is applied to the number part first; the refusal names the counts only.
"""
from fractions import Fraction

import pytest

from physmat import units
from physmat.units import MAX_LITERAL_DIGITS, convert, length_to_pm

LIMIT = MAX_LITERAL_DIGITS


def said(digits: int, side: str) -> str:
    return f"a number with {digits:,} digits {side} its point; at most {LIMIT:,} are read on each side"


def test_the_bound_is_the_bare_literals():
    assert LIMIT == 4300
    with pytest.raises(units.LiteralTooLong) as caught:
        units.exact_number("0." + "1" * (LIMIT + 1))
    assert str(caught.value) == said(LIMIT + 1, "after")


OVER = [("0." + "1" * (LIMIT + 1) + " um", LIMIT + 1, "after"), ("1" * (LIMIT + 1) + " um", LIMIT + 1, "before"),
        ("-" + "1" * (LIMIT + 1) + ".5 um", LIMIT + 1, "before"), ("1." + "0" * 5000 + "e300 um", 5000, "after"),
        ("0." + "1" * 320000 + " um", 320000, "after"), ("0." + "1" * (LIMIT + 1) + " parsec", LIMIT + 1, "after")]
IDS = ["after", "before", "signed", "exponent", "320000", "unknown unit"]


@pytest.mark.parametrize("text, digits, side", OVER, ids=IDS)
def test_a_quantity_text_over_the_bound_is_refused_by_its_counts(text, digits, side, monkeypatch):
    built = []
    monkeypatch.setattr(units, "_decimal_fraction", lambda t: built.append(t) or Fraction(0))
    for quantity in ("length", "element_size"):
        result = convert(text, quantity, path="here")
        assert (result.error.code, result.error.path, result.error.message) == ("E-DOMAIN", "here", said(digits, side))
    grid = length_to_pm(text, path="there")
    assert (grid.error.code, grid.error.path, grid.error.message) == ("E-DOMAIN", "there", said(digits, side))
    assert built == [], "the number was converted"


def test_a_bare_number_text_in_a_quantity_slot_is_held_to_the_bound_too():
    result = convert("0." + "1" * (LIMIT + 1), "length", path="here")
    assert (result.error.code, result.error.message) == ("E-DOMAIN", said(LIMIT + 1, "after"))


def test_a_text_without_its_space_is_refused_by_its_counts_with_the_note_on_the_space():
    result = convert("0." + "1" * (LIMIT + 1) + "um", "length", path="here")
    assert (result.error.code, result.error.path) == ("E-DOMAIN", "here")
    assert result.error.message == said(LIMIT + 1, "after") + "\nA space is also needed between the number and the unit."


def test_an_integer_at_the_bound_keeps_the_refusal_it_had():
    text = "1" * LIMIT + " pm"
    result = convert(text, "length")
    assert result.error.code == "E-DOMAIN"
    assert result.error.message == f'"{text}" is far outside the range of a double; no value can be stored.'


AT = ["0." + "1" * LIMIT + " um", "1." + "0" * 4000 + "e300 um", "0.5 um", "1e-3 um"]


@pytest.mark.parametrize("text", AT, ids=["4300 after", "4000 zeros", "plain", "exponent"])
def test_a_quantity_text_at_the_bound_is_converted_as_it_was(text):
    number = text.split(" ")[0]
    result = convert(text, "element_size")
    assert result.error is None and result.exact == units.exact_number(number) * convert("1 " + text.split(" ")[1],
                                                                                         "element_size").exact


def test_a_member_of_an_array_over_the_bound_is_refused():
    with pytest.raises(units.UnitError) as caught:
        units.q_array(["1 um", "0." + "1" * (LIMIT + 1) + " um"], "length")
    assert said(LIMIT + 1, "after") in str(caught.value) and len(str(caught.value)) < 400
