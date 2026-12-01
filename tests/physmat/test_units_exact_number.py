# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat.units.exact_number: the quantity reader's exact literal value, made public.

A reader of another module (simcase's version-1 geometry evaluator) needs the exact value of a bare
number or a literal without building a Fraction of any exponent first. exact_number is the value
the quantity reader computes (``_decimal_fraction`` for text, ``_bare_number`` for numbers), read on
the text before any arithmetic: None when far outside a double (a power of ten beyond +-1000, or an
integer over 1100 bits), ValueError for text that is not a decimal literal, TypeError for a bool or
another type.
"""
from decimal import Decimal
from fractions import Fraction

import pytest

from physmat import units

VALUE, NONE, ERROR = "value", "None", "ValueError"
# (literal, outcome, exact value when a value)
TEXT = [
    ("1.5", VALUE, Fraction(3, 2)), ("0.1", VALUE, Fraction(1, 10)), ("-2.25e-3", VALUE, Fraction(-9, 4000)),
    ("+1", VALUE, Fraction(1)), ("1e300", VALUE, Fraction(10) ** 300), ("1e999", VALUE, Fraction(10) ** 999),
    ("1e1000", VALUE, Fraction(10) ** 1000), ("1e1001", NONE, None), ("1e-1000", VALUE, Fraction(1, 10 ** 1000)),
    ("1e-1001", NONE, None), ("1e999999999", NONE, None), ("1e-999999999", NONE, None), ("0e999999999", VALUE, Fraction(0)),
    ("1e", ERROR, None), ("0x10", ERROR, None), ("", ERROR, None), (".", ERROR, None), ("e5", ERROR, None),
    (" 1 ", ERROR, None), ("1_000", ERROR, None), ("١٢", ERROR, None), ("１２", ERROR, None), ("²", ERROR, None),
    ("NaN", ERROR, None), ("Infinity", ERROR, None), ("inf", ERROR, None),
]
NUMBERS = [
    (2 ** 1099, VALUE), (2 ** 1100 - 1, VALUE), (2 ** 1100, NONE), (-(2 ** 1100), NONE), (12, VALUE),
    (Decimal("1E+1000"), VALUE), (Decimal("1E+1001"), NONE), (Decimal("NaN"), NONE), (Decimal("Infinity"), NONE),
    (0.1, VALUE), (1e308, VALUE), (float("inf"), NONE), (float("nan"), NONE), (Fraction(1, 3), VALUE),
]


def outcome(read, value):
    try:
        got = read(value)
    except ValueError:
        return ERROR, None
    return (NONE, None) if got is None else (VALUE, got)


@pytest.mark.parametrize("text,expected,exact", TEXT)
def test_text_literals_and_the_quantity_reader_agree(text, expected, exact):
    kind, got = outcome(units.exact_number, text)
    assert kind == expected, (text, kind)
    if expected == VALUE:
        assert got == exact
    # the same code: the quantity reader's literal value agrees on every row
    assert outcome(units._decimal_fraction, text) == (kind, got)


@pytest.mark.parametrize("number,expected", NUMBERS)
def test_numbers_and_the_quantity_reader_agree(number, expected):
    kind, got = outcome(units.exact_number, number)
    assert kind == expected, (number, kind)
    assert units._bare_number(number)[0] == got
    if isinstance(number, float) and expected == VALUE:
        assert got == Fraction(repr(number))          # a float is its shortest repr, as the JSON text is


@pytest.mark.parametrize("bad", [True, False, None, [1], {"value": 1}, b"1", complex(1, 0)])
def test_other_types_are_a_type_error(bad):
    with pytest.raises(TypeError):
        units.exact_number(bad)


def test_the_bound_is_read_on_the_text_before_any_fraction(monkeypatch):
    # an oversized literal builds no Fraction and no Decimal: both are replaced by functions that raise
    def refuse(*args, **kwargs):
        raise AssertionError(f"built for {args!r}")
    monkeypatch.setattr(units, "Fraction", refuse)
    monkeypatch.setattr(units, "Decimal", refuse)
    for text in ("1e999999999", "-1e999999999", "1e-999999999", "9.99e1001"):
        assert units.exact_number(text) is None


def test_exact_number_is_public():
    assert "exact_number" in units.__all__


def test_the_digit_bound_is_counted_on_the_text_before_any_conversion(monkeypatch):
    # Python's int() string limit: Fraction(text) read at most this many digits on each side of the point
    limit = units.MAX_LITERAL_DIGITS
    assert limit == 4300 and {"LiteralTooLong", "MAX_LITERAL_DIGITS"} <= set(units.__all__)
    inside = ["0." + "1" * limit, "1" * 100 + "." + "1" * limit]
    assert [units.exact_number(t) for t in inside] == [Fraction(Decimal(t)) for t in inside]
    def refuse(*args, **kwargs):
        raise AssertionError("built for a literal over the digit bound")
    monkeypatch.setattr(units, "Fraction", refuse)
    monkeypatch.setattr(units, "Decimal", refuse)
    for text, digits, side in [("0." + "1" * (limit + 1), limit + 1, "after"), ("1" * (limit + 1), limit + 1, "before"),
                               ("-" + "1" * (limit + 1) + ".5e3", limit + 1, "before"), ("0." + "1" * 320000, 320000, "after")]:
        with pytest.raises(units.LiteralTooLong) as e:
            units.exact_number(text)
        assert (e.value.digits, e.value.side, e.value.limit) == (digits, side, limit)
        assert str(e.value) == f"a number with {digits:,} digits {side} its point; at most {limit:,} are read on each side"
        assert isinstance(e.value, ValueError) and "111" not in str(e.value)
