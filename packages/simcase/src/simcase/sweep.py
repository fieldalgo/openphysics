# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""One point of a parametric sweep: the authored document with one leaf replaced.

    from simcase import sweep_point, sweep_values
    values = sweep_values({"unit": "um", "values": [5, 10, 20]}, base="10 um")   # ["5 um", "10 um", "20 um"]
    point = sweep_point(tree, "geometry.parameters.t_ox.value", values[0])       # a new authored tree

``sweep_point`` copies the authored tree, writes ``value`` as given at the one leaf ``parameter``
names and, with ``check=True``, reads the point with the public reader
(``simcase.Document.from_dict``), whose refusal comes out unchanged: a point is accepted or refused
exactly as the same document edited by hand. ``sweep_values`` writes the values of a sweep as the
quantity strings (or unitless ``Decimal`` numbers) a point takes, one canonical text per number,
and writes the entry that equals the swept leaf's authored value as that authored text, so the
point at the base value is the base document.

docs/packages/simcase/sweep_point.md has the rules. Nothing here runs a sweep, changes the reader
or knows a physics kind; only the standard library, ``physmat.units`` and the reader are imported.
"""

from __future__ import annotations

import copy
import math
import numbers
import re
from decimal import Context, Decimal
from fractions import Fraction

from physmat import units

from .diagnostics import DocumentError

#: The reader's bound on a decimal literal: a number whose decimal exponent is beyond it is refused
#: before any exact conversion (physmat.units.exact_number, whose private _MAX_EXPONENT this equals;
#: tests/simcase/test_sweep_point.py holds the two equal).
MAX_EXPONENT = 1000


def shown_number(raw) -> str:
    """A document number as a message shows it: a text quoted, a number as written, and a number
    of more than 64 characters by its length (an integer of more than 4300 digits has no text)."""
    if isinstance(raw, str):
        return repr(raw) if len(raw) <= 64 else f"a text of {len(raw)} characters"
    if isinstance(raw, int) and not isinstance(raw, bool) and abs(raw) >= 10 ** 64:
        return f"an integer of {raw.bit_length()} bits"
    text = str(raw)
    return text if len(text) <= 64 else f"a number of {len(text)} characters"

__all__ = ["sweep_point", "sweep_values"]

#: an interior point of a range that is a decimal of at most this many significant digits is
#: written exactly (the length of a decimal128)
EXACT_DIGITS = 34
#: any other interior point is rounded at this many significant digits of the range's step
STEP_DIGITS = 12
#: positional notation while the decimal exponent of the leading digit is in this closed interval
POSITIONAL = (-7, 15)

_LITERAL = re.compile(r"[+-]?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_QUANTITY = re.compile(rf"({_LITERAL.pattern}) (\S(?:.*\S)?)")


def number_text(d: Decimal) -> str:
    """The one text of a finite decimal: ``0`` for zero, no trailing zeros of the fraction,
    positional while the leading digit's exponent is from -7 to 15, else ``d.ddde±N`` without
    ``+`` and without leading zeros in the exponent."""
    if not d:
        return "0"
    sign, digits, exponent = d.as_tuple()
    text = "".join(map(str, digits)).lstrip("0")
    stripped = text.rstrip("0")
    exponent += len(text) - len(stripped)
    adjusted = exponent + len(stripped) - 1
    if POSITIONAL[0] <= adjusted <= POSITIONAL[1]:
        if exponent >= 0:
            body = stripped + "0" * exponent
        elif adjusted >= 0:
            body = stripped[:adjusted + 1] + "." + stripped[adjusted + 1:]
        else:
            body = "0." + "0" * (-adjusted - 1) + stripped
    else:
        body = stripped[0] + ("." + stripped[1:] if len(stripped) > 1 else "") + f"e{adjusted}"
    return ("-" if sign else "") + body


def _refuse(code: str, path: str, message: str):
    raise DocumentError(message, path=path, code=code)


# -- sweep_point ----------------------------------------------------------------------------------

_PARAMETER_VALUE = re.compile(r"geometry\.parameters\.([A-Za-z_][A-Za-z0-9_]*)\.value")
_MISSING = object()


def _shown(parameter) -> str:
    return f"'{parameter}'" if isinstance(parameter, str) else repr(parameter)


def _names_nothing(parameter):
    _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} names no value of this document; a sweep names "
                                       "geometry.parameters.<name>.value or one quantity of a physics entry")


def _not_single(parameter):
    _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a single quantity")


def _child(node, key):
    return node.get(key, _MISSING) if isinstance(node, dict) else _MISSING


def _leaf(tree: dict, parameter) -> tuple[dict, str]:
    """``(the object that holds the swept leaf, its key)``, or the request's refusal."""
    if not isinstance(parameter, str) or not parameter:
        _names_nothing(parameter)
    block = parameter.split(".", 1)[0]
    if block == "geometry":
        m = _PARAMETER_VALUE.fullmatch(parameter)
        if m is None:
            _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a value that can be swept; sweep the "
                                               "parameter that feeds it (geometry.parameters.<name>.value)")
        spec = _child(_child(_child(tree, "geometry"), "parameters"), m.group(1))
        if _child(spec, "value") is _MISSING:
            _names_nothing(parameter)
        return spec, "value"
    if block != "physics":
        _refuse("E-CONTRACT", "parameter", "only a geometry parameter or a physics quantity can be swept; "
                                           f"{_shown(parameter)} is neither")
    # physics.<entry>.<key>, or physics.<entry>.<key>.<name>: when <key> holds an object, the whole
    # remainder is one name, dots included (a boundary name such as via.z1)
    segments = parameter.split(".", 3)
    holder, held, keys = tree, _child(tree, "physics"), ["physics"]
    for segment in segments[1:3]:
        holder, held = held, _child(held, segment)
        keys.append(segment)
        if held is _MISSING:
            _names_nothing(parameter)
    if len(segments) == 4:
        if not isinstance(held, dict):
            _names_nothing(parameter)                 # the key holds a leaf: the path ends there
        holder, held = held, _child(held, segments[3])
        keys.append(segments[3])
        if held is _MISSING:
            _names_nothing(parameter)
    if len(segments) < 3 or isinstance(held, bool) or not isinstance(held, (str, int, float, Decimal)) \
            or not _is_quantity_slot(tree, keys):
        _not_single(parameter)
    return holder, keys[-1]


def _is_quantity_slot(tree: dict, keys: list) -> bool:
    """True when the document's slot table reads the leaf as one quantity (a quantity or a material
    property written in the physics entry), not as an enum such as ``type`` or a structural key.
    The table is the reader's own, as its document sweep asks it (``resolve.study_values``); a leaf
    the table does not know is left to the reader, which refuses it in its own words."""
    from .registry import kind_of
    from .slots import table_for
    if len(keys) == 3 and keys[-1] == "type":
        return False
    physics = tree.get("physics")
    if not all(isinstance(entry.get("type"), str) for entry in physics.values() if isinstance(entry, dict)):
        return True                                   # no kind can be asked: the reader refuses the document
    found = table_for(kind_of(tree)).match(keys, tree)
    return not found or (len(found) == 1 and found[0]["kind"] in ("quantity", "material_property"))


#: said of a finite number whose decimal exponent is beyond the reader's bound
_BEYOND = f"has a decimal exponent beyond {MAX_EXPONENT}, which no document number has"


def _is_number(value) -> bool:
    """What the reader takes as a number (``reader.read``): an integer, a real or a ``Decimal``, of
    Python or of another library, and never a ``bool``."""
    return not isinstance(value, bool) and isinstance(value, (numbers.Integral, numbers.Real, Decimal))


def _finite(number) -> bool:
    if isinstance(number, Decimal):
        return number.is_finite()
    if isinstance(number, numbers.Rational):
        return True
    return math.isfinite(number)


def _beyond(number) -> bool:
    """True for a finite number beyond the reader's bound on a decimal exponent, which it applies
    before any exact arithmetic (``MAX_EXPONENT``, physmat's bound); decided the same way here."""
    if isinstance(number, Decimal):
        return bool(number) and abs(number.adjusted()) > MAX_EXPONENT
    if isinstance(number, numbers.Integral):
        return abs(int(number)) >= 10 ** (MAX_EXPONENT + 1)
    if isinstance(number, numbers.Rational):
        return number != 0 and abs(_floor_log10(Fraction(number.numerator, number.denominator))) > MAX_EXPONENT
    return False


def _own_refusal(value, read: bool) -> str | None:
    """What ``sweep_point`` itself says of a value that is not one quantity, or None for a value it
    takes. ``read`` says that the reader has accepted the point, so a text that is no quantity
    string can only be something the reader takes and a sweep does not: an expression, or a number
    written as text."""
    if isinstance(value, str):
        if units.is_quantity_text(value):
            return None
        if _LITERAL.fullmatch(value):
            return f"{shown_number(value)} is text; pass the number {value} for a ratio"
        if read:
            return (f"{shown_number(value)} is an expression; a sweep value is one quantity such as \"5 um\" "
                    "(or a number for a ratio)")
        return f"{shown_number(value)} is not a quantity string (a number, one space and a unit, such as \"5 um\")"
    if not _is_number(value):
        return f"a sweep value is a quantity string such as \"5 um\" or a number, not {type(value).__name__}"
    if not _finite(value):
        return "the sweep value is not a finite number"
    return None


def sweep_point(document, parameter, value, *, check: bool = True) -> dict:
    """The authored tree of one sweep point: ``document`` with the leaf ``parameter`` set to ``value``.

    ``document`` is the authored tree (a dict) or a ``simcase.Document``; it is not changed. The
    result is a deep copy with exactly one leaf replaced, and ``value`` is written as given: a
    string stays that string and a number that number.

    ``parameter`` is ``geometry.parameters.<name>.value``, ``physics.<entry>.<key>`` or
    ``physics.<entry>.<key>.<name>``, where everything after ``<key>`` is one name, dots included.
    ``value`` is a quantity string (``"5 um"``) or a finite number; an expression is refused, because
    a point is one number.

    With ``check=True`` the point is read with ``simcase.Document.from_dict`` and the reader speaks
    first: its ``DocumentError`` comes out unchanged, as for the same document edited by hand, and
    this function's own refusal of a value is left for what the reader accepts and a sweep does not
    take. ``check=False`` reads nothing and returns the point; the value is then judged here alone.
    A request this function cannot take (a path that is not one sweepable leaf, a value that is not
    one number) is a ``DocumentError`` at ``parameter`` or ``value``; nothing else is raised."""
    from .schema import Document
    tree = document.data if isinstance(document, Document) else document
    if not isinstance(tree, dict):
        raise DocumentError("document: expected an object")
    try:
        point = copy.deepcopy(tree)
    except Exception:                                 # a tree that holds what cannot be copied is no document
        Document.from_dict(tree)
        raise DocumentError("document: expected an object of JSON values") from None
    holder, key = _leaf(point, parameter)
    if _is_number(value) and _finite(value) and _beyond(value):
        _refuse("E-VALUE-FORM", "value", f"the sweep value {_BEYOND}")
    holder[key] = value
    if check:
        Document.from_dict(point)                     # the reader builds its own tree; the point is not kept
    words = _own_refusal(value, check)
    if words is not None:
        _refuse("E-VALUE-FORM", "value", words)
    return point


# -- sweep_values ---------------------------------------------------------------------------------

def _decimal(entry, where: str, path: str) -> Decimal:
    """An entry as the decimal it is written as, or its refusal."""
    d, beyond = None, False
    if isinstance(entry, str):
        if _LITERAL.fullmatch(entry):
            try:
                d = Decimal(entry)
            except ArithmeticError:                   # an exponent beyond what Decimal itself holds
                d, beyond = Decimal(0), True
    elif isinstance(entry, Decimal):
        d = entry
    elif isinstance(entry, float):
        d = Decimal(float.__repr__(entry)) if math.isfinite(entry) else Decimal("Infinity")
    elif isinstance(entry, numbers.Integral) and not isinstance(entry, bool):
        if _beyond(int(entry)):
            d, beyond = Decimal(0), True              # before a decimal of thousands of digits is built
        else:
            d = Decimal(int(entry))
    if d is None:
        _refuse("E-VALUE-FORM", path, f'{where}: a number such as 2.5; the unit is written once, in "unit"')
    if beyond or (d.is_finite() and _beyond(d)):
        _refuse("E-VALUE-FORM", path, f"{where} {_BEYOND}")
    if not d.is_finite():
        _refuse("E-VALUE-FORM", path, f"{where} is not a finite number")
    return d


def _floor_log10(value: Fraction) -> int:
    """floor(log10 |value|) of a nonzero rational, exactly."""
    size = abs(value)
    exponent = len(str(size.numerator)) - len(str(size.denominator))
    if size < Fraction(10) ** exponent:
        exponent -= 1
    return exponent


def _terminating(value: Fraction) -> Decimal | None:
    """The exact decimal of a rational, when it has one of at most ``EXACT_DIGITS`` significant digits."""
    denominator, twos, fives = value.denominator, 0, 0
    while denominator % 2 == 0:
        denominator, twos = denominator // 2, twos + 1
    while denominator % 5 == 0:
        denominator, fives = denominator // 5, fives + 1
    if denominator != 1:
        return None
    places = max(twos, fives)
    scaled = value.numerator * 10 ** places // value.denominator
    if len(str(abs(scaled)).rstrip("0")) > EXACT_DIGITS:
        return None
    return Decimal(scaled).scaleb(-places, Context(prec=len(str(abs(scaled))) + 2))


def _interior(point: Fraction, step: Fraction) -> Decimal:
    """An interior point of a range as it is written: exactly when it is a decimal of at most
    ``EXACT_DIGITS`` digits, otherwise half to even at ``STEP_DIGITS`` significant digits of the
    step, so the error is at most 5e-12 of a step and the points keep their order."""
    exact = _terminating(point)
    if exact is not None:
        return exact
    place = _floor_log10(step) - (STEP_DIGITS - 1)
    count = round(point / Fraction(10) ** place)
    return Decimal(count).scaleb(place, Context(prec=len(str(abs(count))) + 2))


_RANGE = "a range needs from ≠ to and a count of at least 2"
def _range(spec: dict) -> list[Decimal]:
    ends = []
    for name in ("from", "to"):
        if name not in spec:
            _refuse("E-VALUE-FORM", "values", _RANGE)
        ends.append(_decimal(spec[name], name, "values"))
    count = spec.get("count")
    if isinstance(count, bool) or not isinstance(count, int) or count < 2 or ends[0] == ends[1]:
        _refuse("E-VALUE-FORM", "values", _RANGE)
    lo, hi = (Fraction(e) for e in ends)
    step = (hi - lo) / (count - 1)
    return [ends[0], *(_interior(lo + i * step, step) for i in range(1, count - 1)), ends[1]]


def _base(base, unit: str | None):
    """``(the base's number, the base as authored)`` when the base can match an entry written in
    ``unit``, else ``(None, None)``: an expression, or a base in another unit, matches nothing."""
    if unit is None:
        if isinstance(base, bool) or not isinstance(base, (int, float, Decimal)):
            return None, None
        if isinstance(base, float):
            return (Decimal(float.__repr__(base)), base) if math.isfinite(base) else (None, None)
        d = Decimal(base)
        return (d, base) if d.is_finite() else (None, None)
    if not isinstance(base, str):
        return None, None
    m = _QUANTITY.fullmatch(units.normalize(base))
    if m is None or m.group(2) != unit:
        return None, None
    try:
        return Decimal(m.group(1)), base
    except ArithmeticError:
        return None, None


def sweep_values(values, base=None) -> list:
    """The values of a sweep as ``sweep_point`` takes them: quantity strings ``"<number> <unit>"``
    with a unit, ``Decimal`` numbers without.

    ``values`` is a tagged array ``{"unit": "um", "values": [2, 5, "10.0"]}``, a plain list (a ratio
    or a dimensionless quantity) or a range ``{"unit": "um", "from": 2, "to": 10, "count": 5}``.
    Each entry is read as a decimal (a string as its literal, an ``int`` exactly, a ``float`` through
    its shortest ``repr``) and written as its one canonical text (``number_text``); the unit is
    written as given after ``physmat.units.normalize`` and never converted. A range's points are
    ``from + (to - from) * i / (count - 1)`` in exact rational arithmetic; the ends are as given. An
    interior point that is a decimal of at most 34 significant digits is written exactly; any other
    is rounded, half to even, at 12 significant digits of the step, so every point is within 5e-12
    of a step of its exact value and the points are strictly ordered between the ends.

    ``base`` is the swept leaf's authored value. The entry that equals it as a number, with the same
    unit after normalisation, is written as the base's authored text, so the point at the base value
    is the base document; an expression, or a base in another unit, matches nothing.

    Refusals are ``DocumentError`` with ``E-VALUE-FORM`` at ``values`` or ``values[i]``."""
    unit = None
    if isinstance(values, dict):
        ranged = any(k in values for k in ("from", "to", "count"))
        if "values" in values and ranged:
            _refuse("E-VALUE-FORM", "values", "give a list of values or a range, not both")
        if values.get("unit") is not None:
            if not isinstance(values["unit"], str) or not units.normalize(values["unit"]):
                raise TypeError('the "unit" of sweep values is a unit text such as "um"')
            unit = units.normalize(values["unit"])
        entries = _range(values) if ranged else values.get("values", [])
    else:
        entries = values
    if not isinstance(entries, (list, tuple)):
        raise TypeError("sweep values are a list, {unit, values} or {unit, from, to, count}")
    if not entries:
        _refuse("E-VALUE-FORM", "values", "sweep values need at least one value")
    decimals = [_decimal(e, f"values[{i}]", f"values[{i}]") for i, e in enumerate(entries)]
    suffix = "" if unit is None else f" {unit}"
    seen: dict[Decimal, int] = {}
    for i, d in enumerate(decimals):
        if d in seen:
            _refuse("E-VALUE-FORM", f"values[{i}]",
                    f"values[{seen[d]}] and values[{i}] are the same value ({number_text(d)}{suffix})")
        seen[d] = i
    base_number, authored = _base(base, unit)
    out = []
    for d in decimals:
        if base_number is not None and d == base_number:
            out.append(authored)
        elif unit is None:
            out.append(Decimal(number_text(d)))
        else:
            out.append(number_text(d) + suffix)
    return out
