# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A number no double can hold is refused by the reader before any exact arithmetic.

A quantity string such as ``"1e999999999 um"`` has always been refused on its digits and exponent
(``physmat.units``). A bare number or an expression on a geometry parameter or a shape number was
converted to an exact fraction first, which does not return for ``1e999999999``, and a ratio
between the largest double and that bound overflowed in ``float``. A Python integer of more than
4300 digits could not even be shown. Each of them is a coded refusal here, and the checks count
conversions instead of timing them.
"""
import copy
import json
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, geometry_document, reader
from physmat import units

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
FAR = "is far outside the range of a double; no value can be stored."
LARGEST = f"is beyond the largest double (about {sys.float_info.max:.1e})".replace("e+", "e")

RATIO = ("geometry", "parameters", "ratio")
T_OX = ("geometry", "parameters", "t_ox", "value")
XMAX = ("geometry", "components", "stack3d", "domain", "xmax")
Q_TOP = ("physics", "heat", "heat_source_density", "Si (top)")


def card() -> dict:
    return json.loads(CARD.read_text(encoding="utf-8"))


def edited(keys, value) -> dict:
    tree = card()
    node = tree
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = value
    return tree


def ratio(value, **more) -> dict:
    return edited(RATIO, {"value": value, "kind": "ratio", **more})


def first_error(tree):
    """``(code, path, message)`` of the first error-severity diagnostic of the reader's refusal."""
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    return first.code, first.path, first.message


class Counting:
    """``fractions.Fraction`` that records what it is asked to convert."""

    def __init__(self):
        self.seen = []

    def __call__(self, *args):
        self.seen.append(args)
        return Fraction(*args)


@pytest.fixture
def conversions(monkeypatch):
    counting = Counting()
    monkeypatch.setattr(geometry_document, "Fraction", counting)
    return counting


def test_the_bound_is_the_one_quantity_strings_are_read_with():
    assert geometry_document.MAX_EXPONENT == units._MAX_EXPONENT == 1000
    assert first_error(edited(T_OX, "1e1001 um"))[0] == "E-DOMAIN"            # as it always was


HUGE = [Decimal("1e1001"), Decimal("-1e1001"), Decimal("1e-1001"), Decimal("1e999999999"), Decimal("1e-999999999"),
        Decimal("1.5E+123456")]


@pytest.mark.parametrize("number", HUGE, ids=str)
def test_a_bare_number_beyond_the_bound_is_refused_without_an_exact_conversion(number, conversions):
    shown = str(number)
    where = "geometry.parameters.ratio.value"
    assert first_error(ratio(number)) == ("E-DOMAIN", where, f"{where}: {shown} {FAR}")
    where = "geometry.parameters.t_ox.value"
    assert first_error(edited(T_OX, number)) == ("E-DOMAIN", where, f"{where}: {shown} {FAR}")
    where = "geometry.components.stack3d.domain.xmax"
    assert first_error(edited(XMAX, number)) == ("E-DOMAIN", where, f"{where}: {shown} {FAR}")
    where = "geometry.parameters.ratio.range[1]"
    assert first_error(ratio(0.5, range=[0, number])) == ("E-DOMAIN", where, f"{where}: {shown} {FAR}")
    assert not [args for args in conversions.seen if number in args], "the number was converted exactly"


@pytest.mark.parametrize("text, literal", [("1e999999999", "1e999999999"), ("2 * 1e999999999", "1e999999999"),
                                           ("via_w / 1e-999999999", "1e-999999999"), ("1e1001", "1e1001"),
                                           ("(1.5E+123456)", "1.5E+123456")])
def test_a_literal_beyond_the_bound_in_an_expression_is_refused_without_an_exact_conversion(text, literal, conversions):
    where = "geometry.parameters.t_ox.value"
    assert first_error(edited(T_OX, text)) == ("E-DOMAIN", where, f"{where}: {literal} {FAR}")
    where = "geometry.components.stack3d.domain.xmax"
    assert first_error(edited(XMAX, text)) == ("E-DOMAIN", where, f"{where}: {literal} {FAR}")
    assert not [args for args in conversions.seen if literal in args], "the literal was converted exactly"


def test_the_numbers_at_the_bound_are_still_converted(conversions):
    """The bound refuses nothing that is read today: 1e1000 is converted exactly, and what the
    reader then says of it is what it said before."""
    assert first_error(edited(T_OX, Decimal("1e1000")))[0] == "E-UNIT-MISSING"
    assert [args for args in conversions.seen if Decimal("1e1000") in args]
    assert first_error(edited(T_OX, "1e1000"))[0] == "E-UNIT-MISSING"
    assert Document.from_dict(ratio(Decimal("1e308"))).exact("geometry.parameters.ratio.value") == Fraction(10) ** 308
    assert Document.from_dict(ratio(Decimal("1e-1000"))).si["geometry"]["parameters"]["ratio"]["value"] == 0.
    assert Document.from_dict(ratio("2 * 1e300")).exact("geometry.parameters.ratio.value") == 2 * Fraction(10) ** 300


@pytest.mark.parametrize("value", [10 ** 400, Decimal("1e400"), Decimal("-1e309"), "1e300 * 1e300", 10 ** 999],
                         ids=lambda v: str(v)[:12])
def test_a_ratio_that_fits_no_double_is_refused(value):
    where = "geometry.parameters.ratio.value"
    assert first_error(ratio(value)) == ("E-DOMAIN", where, f"{geometry_document.shown_number(value)} {LARGEST}.")
    assert "1.8e308" in LARGEST


def test_a_ratio_range_that_fits_no_double_is_refused():
    where = "geometry.parameters.ratio.range[1]"
    assert first_error(ratio(0.5, range=[0, 10 ** 400])) == (
        "E-DOMAIN", where, f"an integer of {(10 ** 400).bit_length()} bits {LARGEST}.")
    # a value outside its range is still that refusal, whatever its size
    where = "geometry.parameters.ratio.value"
    code, path, message = first_error(ratio(Decimal("1e400"), range=[0, 1]))
    assert (code, path) == ("E-DOMAIN", where) and "is outside its range [0.0, 1.0]" in message


LONG = "a number of {} characters is longer than the 1000 this reader takes"


@pytest.mark.parametrize("keys", [T_OX, XMAX, Q_TOP, ("mesh", "element_size"), ("name",)], ids=lambda k: k[-1])
@pytest.mark.parametrize("number, characters", [(10 ** 5000, 5001), (-10 ** 5000, 5002), (10 ** 1000, 1001),
                                                (Decimal("1" + "0" * 5000), 5001), (Decimal("0." + "1" * 1000), 1002)],
                         ids=["int5001", "negative", "int1001", "decimal5001", "fraction1002"])
def test_a_python_number_longer_than_the_reader_takes_is_refused_as_its_text_is(keys, number, characters):
    """``Document.from_dict`` reads an object the way its JSON text is read: a number literal of
    more than 1000 characters is ``E-DOMAIN`` at its path, and Python's limit on showing an
    integer of more than 4300 digits is never reached."""
    tree = edited(keys, number)
    path = reader.display_path(keys)
    assert first_error(tree) == ("E-DOMAIN", path, LONG.format(characters))
    text = reader.dumps(edited(keys, "@")).replace('"@"', ("-" if number < 0 else "") + _digits(number))
    with pytest.raises(DocumentError) as caught:
        Document.loads(text)
    assert [(d.code, d.path, d.message) for d in caught.value.diagnostics] == [("E-DOMAIN", path, LONG.format(characters))]


def _digits(number) -> str:
    if isinstance(number, Decimal):
        return format(number.copy_abs(), "f")
    sys.set_int_max_str_digits(0)
    try:
        return str(abs(number))
    finally:
        sys.set_int_max_str_digits(4300)


def test_the_longest_numbers_the_reader_takes_are_read():
    assert reader.read({"n": 10 ** 999})["n"] == 10 ** 999
    assert reader.read({"n": -(10 ** 998)})["n"] == -(10 ** 998)
    assert reader.read({"n": Decimal("1e999999999")})["n"] == Decimal("1e999999999")       # twelve characters
    with pytest.raises(DocumentError):
        reader.read({"n": -(10 ** 999)})                                                    # 1001 with its sign
    assert first_error(edited(Q_TOP, 10 ** 999))[0] == "E-UNIT-MISSING"
    assert first_error(edited(Q_TOP, Decimal("1e999999999")))[0] == "E-UNIT-MISSING"
    assert copy.deepcopy(card()) == card()
