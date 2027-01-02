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

docs/packages/simcase/sweep_point.md has the rules. Nothing here runs a sweep or changes the
reader. Which leaf of a physics entry is one quantity is asked of the slot table of the entry's
own kind, the reader's own table; no kind is named here.
"""

from __future__ import annotations

import copy
import functools
import math
import numbers
import re
import sys
from decimal import Context, Decimal
from fractions import Fraction

from physmat import units

from .diagnostics import DocumentError

#: The reader's bound on a decimal literal: a number whose decimal exponent is beyond it is refused
#: before any exact conversion (physmat.units.exact_number, whose private _MAX_EXPONENT this equals;
#: tests/simcase/test_sweep_point.py holds the two equal).
MAX_EXPONENT = 1000

__all__ = ["sweep_point", "sweep_values"]

#: an interior point of a range that is a decimal of at most this many significant digits is
#: written exactly (the length of a decimal128)
EXACT_DIGITS = 34
#: any other interior point is rounded at this many significant digits of the range's step
STEP_DIGITS = 12
#: the most points one call writes; a larger count or list is refused before anything is built
MAX_POINTS = 100_000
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


#: characters of a text a refusal repeats whole; a longer one is named by its length
SHOWN_TEXT = 64


def shown_number(raw: str) -> str:
    """A text as a refusal shows it: in single quotes as written, or by its length when it is longer
    than ``SHOWN_TEXT`` characters. Only texts reach a refusal here; a number is the reader's."""
    return f"'{raw}'" if len(raw) <= SHOWN_TEXT else f"a text of {len(raw):,} characters"


def _what(value) -> str:
    """What a value is, in the words of a JSON document, for a refusal of its kind."""
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return "a text"
    if isinstance(value, (numbers.Number, Decimal)):
        return "a number"
    if isinstance(value, dict):
        return "an object"
    if isinstance(value, (list, tuple)):
        return "a list"
    return "a value that is not one of a document's"


def _refuse(code: str, path: str, message: str):
    raise DocumentError(message, path=path, code=code)


# -- sweep_point ----------------------------------------------------------------------------------

_MISSING = object()


def _shown(parameter) -> str:
    return f"'{parameter}'" if isinstance(parameter, str) else repr(parameter)


def _names_nothing(parameter):
    named = (f"{_shown(parameter)} names no value of this document" if isinstance(parameter, str)
             else f"a parameter is a path written as a text, not {_what(parameter)}")
    _refuse("E-CONTRACT", "parameter", f"{named}; a sweep names geometry.parameters.<name>.value or one quantity of "
                                       "a physics entry")


def _not_single(parameter):
    _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a single quantity")


def _lookup(tree, keys):
    """The value at ``keys`` (names and list indices), or ``_MISSING``."""
    node = tree
    for key in keys:
        if isinstance(node, dict) and isinstance(key, str) and key in node:
            node = node[key]
        elif isinstance(node, list) and isinstance(key, int) and not isinstance(key, bool) and key < len(node):
            node = node[key]
        else:
            return _MISSING
    return node


def _spellings(tree, parameter: str) -> list[list]:
    """The readings of a path that name something in the document, the dotted one first.

    Dotted: ``physics.<entry>.<key>``, and when ``<key>`` holds an object the whole remainder is one
    name, dots included (a boundary name such as ``via.z1``). The reader's own spelling, as its
    diagnostics and ``resolved_inputs()`` write a path: a name that is not a plain word quoted in
    brackets (``physics.heat.heat_source_density["Si (top)"]``), an index in brackets. Last, a component of the
    dotted reading: ``physics.<entry>.<key>.<name>[<n>]`` and ``physics.<entry>.<key>.<name>.<x>``, dots in the name
    included; ``<x>`` is also a value of a convection or a radiation at the face ``<name>``."""
    from .reader import split_path
    found = []
    head = parameter.split(".", 3)
    if head[0] == "physics" and len(head) == 4 and isinstance(_lookup(tree, head[:3]), dict):
        found.append(head)
    else:
        found.append(parameter.split("."))
    try:
        found.append(split_path(parameter))
    except ValueError:
        pass
    component = re.fullmatch(r"(.+)\[([0-9]{1,9})\]|(.+)\.([^.]+)", parameter)
    if component is not None:
        whole, last = (component[1], int(component[2])) if component[1] else (component[3], component[4])
        head = whole.split(".", 3)
        if head[0] == "physics" and len(head) == 4 and isinstance(_lookup(tree, head), (list, dict)):
            found.append([*head, last])
    return [keys for i, keys in enumerate(found) if keys not in found[:i] and _lookup(tree, keys) is not _MISSING]


def _leaf(tree: dict, parameter) -> tuple[dict, str]:
    """``(the object that holds the swept leaf, its key)``, or the request's refusal."""
    if not isinstance(parameter, str) or not parameter:
        _names_nothing(parameter)
    block = re.match(r"[^.\[]*", parameter).group(0)
    readings = _spellings(tree, parameter)
    if block == "materials":
        return _material_leaf(tree, parameter, readings)
    if block not in ("geometry", "physics"):
        _refuse("E-CONTRACT", "parameter", "only a geometry parameter or a physics quantity can be swept; "
                                           f"{_shown(parameter)} is neither")
    if not readings:
        _no_component(tree, parameter)
        _names_nothing(parameter)
    keys = readings[0]
    if block == "geometry":
        if len(keys) != 4 or keys[1] != "parameters" or keys[3] != "value" or not isinstance(keys[2], str):
            _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a value that can be swept; sweep the "
                                               "parameter that feeds it (geometry.parameters.<name>.value)")
        return _lookup(tree, keys[:3]), "value"
    component = leaf_slot(tree, keys) is not None
    if not component and (len(keys) > 4 or not all(isinstance(key, str) for key in keys)):
        _no_component(tree, parameter)
        _names_nothing(parameter)                     # deeper than a name under a key: not a leaf of this slice
    leaf = _lookup(tree, keys)
    if component:
        pass                                          # one number or quantity text of a vector, or of an exchange
    elif len(keys) < 3 or isinstance(leaf, bool) or not (isinstance(leaf, str) or _is_number(leaf)) \
            or not _single_quantity(tree, keys):
        _no_component(tree, parameter)
        _not_single(parameter)
    study = tree.get("study")
    if isinstance(study, dict) and isinstance(study.get("parameter"), str) and "values" in study \
            and keys in _spellings(tree, study["parameter"]):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is already swept by this document's study "
                                           "(study.parameter); a run would use the study's values, not the point's")
    return _lookup(tree, keys[:-1]), keys[-1]


# -- a value of a convection or a radiation --------------------------------------------------------

#: the blocks of an entry that hold one object of values per face, and the values of it that can be swept
EXCHANGE = {"convection": ("heat_transfer_coefficient", "ambient_temperature"),
            "radiation": ("emissivity", "ambient_temperature")}


def exchange_slot(tree: dict, keys: list) -> dict | None:
    """The slot of ``physics.<entry>.convection.<face>.heat_transfer_coefficient`` and the other values of ``EXCHANGE``,
    written as one text or number, where the entry's own kind reads it; else None."""
    if len(keys) != 5 or not all(isinstance(key, str) for key in keys) or keys[4] not in EXCHANGE.get(keys[2], ()):
        return None
    leaf = _lookup(tree, keys)
    return _quantity_slot(tree, keys) if isinstance(leaf, str) or _is_number(leaf) else None


def leaf_slot(tree: dict, keys: list) -> dict | None:
    """The slot of a leaf that lies deeper than a name under a key: a component of a vector or a value of ``EXCHANGE``."""
    return component_slot(tree, keys) or exchange_slot(tree, keys)


# -- one component of a vector ------------------------------------------------------------------

def _quantity_slot(tree: dict, keys: list) -> dict | None:
    """The quantity slot with which the entry's own kind reads ``physics.<entry>...`` at ``keys``, or None."""
    from .registry import kind_of_type
    from .slots import table_for
    entry = _lookup(tree, keys[:2]) if len(keys) > 2 and keys[0] == "physics" else None
    kind_name = entry.get("type") if isinstance(entry, dict) else None
    kind = kind_of_type(kind_name) if isinstance(kind_name, str) else None
    if kind is None or kind.slots is None:
        return None
    found = table_for(kind).match(keys, tree)
    return found[0] if len(found) == 1 and found[0]["kind"] == "quantity" else None


def _vector_slot(tree: dict, keys: list) -> dict | None:
    """``_quantity_slot`` of a value that can be written with components: a short list (``["1 Pa", "0 Pa"]``) or an
    object of named ones (``{"x": "0 mm"}``). A range ``[lower, upper]`` has bounds, not components."""
    slot = _quantity_slot(tree, keys)
    forms = set(slot.get("forms", ())) if slot is not None and not slot.get("range") else ()
    return slot if "SL" in forms or "CO" in forms else None


def component_slot(tree: dict, keys: list) -> dict | None:
    """The slot of the vector whose one component ``keys`` names: ``[..., 0]`` of a short list, or ``[..., "x"]`` of an
    object with that component, where the component is a text or a number; else None."""
    slot = _vector_slot(tree, keys[:-1])
    if slot is None:
        return None
    holder, leaf = _lookup(tree, keys[:-1]), _lookup(tree, keys)
    written = isinstance(holder, list) and "SL" in slot["forms"] or (
        isinstance(holder, dict) and "CO" in slot["forms"] and keys[-1] in slot.get("components", ()))
    return slot if written and (isinstance(leaf, str) or _is_number(leaf)) else None


def _widely(tree: dict, parameter: str) -> list | None:
    """The keys a path names when each object may take the whole remainder as one name, at any depth: what a path
    with an unquoted name under a nested key meant. For a refusal's words only."""
    from .reader import split_path
    try:
        keys = split_path(parameter)
        if _lookup(tree, keys) is not _MISSING:
            return keys
    except ValueError:
        pass
    keys, rest = [], parameter
    while rest:
        node = _lookup(tree, keys)
        name = rest if isinstance(node, dict) and rest in node else rest.split(".", 1)[0]
        if not isinstance(node, dict) or name not in node:
            return None
        keys, rest = [*keys, name], rest[len(name) + 1:]
    return keys


def about_a_vector(tree: dict, parameter: str) -> bool:
    """Whether ``parameter`` names a vector, one of its components or a component it does not have: for the callers of
    ``sweep_point`` that take values of one number only."""
    whole = re.sub(r"(?:\[[^\[\]\"]*\]|\.[^.\[\]]+)$", "", parameter)
    return any(keys is not None and isinstance(_lookup(tree, keys), (list, dict)) and _vector_slot(tree, keys) is not None
               for keys in (_widely(tree, parameter), _widely(tree, whole)))


def _no_component(tree: dict, parameter: str) -> None:
    """Refuse a path that has to do with a vector in the words of ``component_words``."""
    words = component_words(tree, parameter)
    if words is not None:
        _refuse("E-CONTRACT", "parameter", words)


def component_words(tree: dict, parameter: str) -> str | None:
    """Why ``parameter``, which names a vector or asks for a component, is not one component that can be swept, and
    the path to write instead; None when it has nothing to do with a vector."""
    from .reader import display_path
    shown = _shown(parameter)
    asked = re.fullmatch(r"(.+)\[([^\[\]\"]*)\]", parameter) or re.fullmatch(r"(.+)()\.([^.\[\]]+)", parameter)
    keys = _widely(tree, parameter)
    if keys is None and asked is None:
        return None
    whole = keys is not None and _vector_slot(tree, keys) is not None
    if not whole:                                     # a component of something: look at what it is asked of
        number = asked[2] if asked is not None and asked.lastindex == 2 else None
        name = asked[3] if asked is not None and asked.lastindex == 3 else None
        keys = None if asked is None else _widely(tree, asked[1])
        if keys is None:
            return None
        if keys[-1] in ("value", "values") and _vector_slot(tree, keys[:-1]) is not None:
            keys = keys[:-1]                          # of a vector written with its accept, or as {"unit", "values"}
        slot = _quantity_slot(tree, keys)
        if slot is not None and number is not None and isinstance(_lookup(tree, keys), str):
            return f"{shown}: {display_path(keys)} is one value and has no components; sweep {display_path(keys)}"
        if slot is not None and slot.get("range"):
            return f"{shown}: {display_path(keys)} is a range [lower, upper], not a vector with components"
        if _vector_slot(tree, keys) is None:
            return None
    vector, path = _lookup(tree, keys), display_path(keys)
    if isinstance(vector, dict) and ("accept" in vector or "values" in vector):
        how = (f"with its accept; write the vector alone there and its accept in {display_path(keys[:2])}.accept"
               if "accept" in vector else
               'as {"unit": ..., "values": [...]}; write it as a list of texts, each with its unit, such as '
               '["1 Pa", "0 Pa"]')
        return f"{shown}: {path} is written {how}. Then one component can be swept, such as {path}[0]"
    if isinstance(vector, list):
        given = [f"{path}[{i}]" for i in range(len(vector))]
    elif isinstance(vector, dict) and "CO" in _vector_slot(tree, keys)["forms"]:
        given = [display_path([*keys, k]) for k in vector if component_slot(tree, [*keys, k])]
    elif isinstance(vector, dict):                    # an object of other keys, such as a profile with its mean velocity
        inner = [f"{display_path([*keys, k])}[0]" for k in vector if component_slot(tree, [*keys, k, 0])]
        return f"{shown}: {path} is written as an object; a component in it is swept as {', '.join(inner)}" if inner else None
    else:
        return None
    if isinstance(vector, list):
        these = f"its components are numbered from 0: {given[0]} to [{len(given) - 1}]" if given else "it is empty"
    else:
        these = f"the components given there are {', '.join(given) or 'none'}"
    if whole:
        return f"{shown} is a vector, and a sweep varies one component; {these}"
    wanted = f"{path}[{number}]" if number is not None else display_path([*keys, name])
    if wanted in given and wanted != parameter:                               # the component is there and the path was not read: its name
        return f"{shown}: a name with dots under a nested key is written in quotes: {wanted}"
    return f"{shown} names no component of {path}; {these}"


_QUANTITY_SLOTS = ("quantity", "material_property")
#: the value forms of a material property slot that are one scalar: a quantity string, a bare number
_SCALAR_FORMS = ("QS", "BD")


def _material_slot(tree: dict, keys: list) -> dict | None:
    """The slot a physics entry's own kind reads ``materials.<m>.<key>`` with, or None: the first physics
    entry whose kind's table matches it as one material property (the reader's tables; no kind named)."""
    from .registry import kind_of_type
    from .slots import table_for
    physics = tree.get("physics")
    for entry in physics.values() if isinstance(physics, dict) else ():
        kind_name = entry.get("type") if isinstance(entry, dict) else None
        kind = kind_of_type(kind_name) if isinstance(kind_name, str) else None
        if kind is None or kind.slots is None:
            continue
        found = table_for(kind).match(keys, tree)
        if len(found) == 1 and found[0]["kind"] == "material_property":
            return found[0]
    return None


def _material_leaf(tree: dict, parameter: str, readings: list) -> tuple[dict, str]:
    """``materials.<m>.<key>``: a scalar property (a quantity text or a number) of a local material
    record, as a physics kind of the document reads it. A library reference, a table, a model, an
    annotated value and a key no kind reads are refused by name."""
    if not readings:
        _names_nothing(parameter)
    keys = readings[0]
    if len(keys) != 3 or not all(isinstance(k, str) for k in keys):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a property of a material record; a sweep "
                                           "names materials.<material>.<property>")
    record = tree["materials"][keys[1]]
    if not isinstance(record, dict):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)}: material {keys[1]!r} is not a local record of "
                                           "this document")
    leaf = record[keys[2]]
    if isinstance(leaf, str) and leaf.startswith("physmat:"):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is a library reference ({leaf}); only a value "
                                           "written in the document can be swept")
    if isinstance(leaf, dict):
        what = ("an annotated value" if "value" in leaf else "a model" if "model" in leaf
                else "a table" if any(k in leaf for k in ("table", "values", "temperature", "points")) else "an object")
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is {what}, not one scalar property; only a "
                                           "quantity text or a number can be swept")
    if isinstance(leaf, bool) or not (isinstance(leaf, str) or _is_number(leaf)):
        _not_single(parameter)
    slot = _material_slot(tree, keys)
    if slot is None or not set(slot.get("forms", ())) & set(_SCALAR_FORMS):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a scalar property that this document's "
                                           "physics reads")
    return record, keys[2]


def material_quantity(tree: dict, parameter: str) -> str:
    """The registry quantity a sweepable ``materials.<m>.<key>`` leaf is read as."""
    slot = _material_slot(tree, parameter.split("."))
    if slot is None or not slot.get("quantity"):
        _refuse("E-CONTRACT", "parameter", f"{_shown(parameter)} is not a scalar property that this document's "
                                           "physics reads")
    return slot["quantity"]


def _single_quantity(tree: dict, keys: list) -> bool:
    """True when the entry's own kind reads the leaf as one quantity: its slot is a quantity or a
    material property written in the entry (the reader's rule for ``study.parameter``), or the leaf
    is the ``value`` of an annotated value ``{"value", "accept"}`` of such a slot. An enum, a name
    and a key the kind does not know are not. Only an entry whose ``type`` no registered kind
    claims has no table to ask; its leaf is left to the reader, which refuses the document."""
    from .registry import kind_of_type
    from .slots import table_for
    entry = tree["physics"][keys[1]]
    kind_name = entry.get("type") if isinstance(entry, dict) else None
    kind = kind_of_type(kind_name) if isinstance(kind_name, str) else None
    if kind is None or kind.slots is None:
        return True
    table = table_for(kind)

    def quantity(path, form=None) -> bool:
        found = table.match(path, tree)
        return len(found) == 1 and found[0]["kind"] in _QUANTITY_SLOTS and (form is None or form in found[0].get(
            "forms", ()))

    if quantity(keys):
        return True
    holder = _lookup(tree, keys[:-1])
    return (keys[-1] == "value" and len(keys) == 4 and "accept" in holder and set(holder) <= {"value", "accept"}
            and quantity(keys[:-1], "AV"))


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


def _digits(n: int) -> int:
    """The number of decimal digits of ``|n|``, found from its bit length: Python writes no integer
    of more than 4300 digits, and none is written here."""
    n = abs(n)
    digits = max(1, n.bit_length() * 30103 // 100000)
    while n >= 10 ** digits:
        digits += 1
    while digits > 1 and n < 10 ** (digits - 1):
        digits -= 1
    return digits


#: bits of an integer beyond which every decimal exponent passes the reader's bound
_BEYOND_BITS = (MAX_EXPONENT + 2) * 3322 // 1000 + 1


def _beyond(number) -> bool:
    """True for a finite number beyond the reader's bound on a decimal exponent, which it applies
    before any exact arithmetic (``MAX_EXPONENT``); decided the same way here, on the
    lengths of the integers, before any of them is converted."""
    if isinstance(number, Decimal):
        return bool(number) and abs(number.adjusted()) > MAX_EXPONENT
    if isinstance(number, numbers.Integral):
        return abs(int(number)) >= 10 ** (MAX_EXPONENT + 1)
    if isinstance(number, numbers.Rational):
        if number == 0:
            return False
        p, q = abs(int(number.numerator)), int(number.denominator)
        if abs(p.bit_length() - q.bit_length()) > _BEYOND_BITS:
            return True
        return abs(_floor_log10(Fraction(p, q))) > MAX_EXPONENT
    return False


#: said of a number the reader reads through its double where it has none
_NO_DOUBLE = (f"is beyond the largest double (about {f'{sys.float_info.max:.1e}'.replace('e+', 'e')}); a number that "
              "is not an integer or a decimal is read through its double")


def _reader_raises(number, beyond: bool) -> bool:
    """True for a finite number the reader cannot read and has no refusal for: one it reads through
    ``float`` (neither an integer nor a ``Decimal``) that is too large for a double. A number
    beyond the bound is too large when its exponent is positive; a tiny one reads as 0.0."""
    if isinstance(number, (numbers.Integral, Decimal)):
        return False
    if beyond:
        return isinstance(number, numbers.Rational) and abs(number) > 1
    return _no_double(number)


def _no_double(number) -> bool:
    """True for a finite number within the bound that the reader reads through ``float`` (neither an
    integer nor a ``Decimal``) and that has no double. Called after ``_beyond``, so the conversion
    is of a number of at most a few thousand bits."""
    if isinstance(number, (numbers.Integral, Decimal)):
        return False
    try:
        float(number)
    except OverflowError:
        return True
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
        return f"a sweep value is a quantity string such as \"5 um\" or a number, not {_what(value)}"
    if not _finite(value):
        return "the sweep value is not a finite number"
    return None


def sweep_point(document, parameter, value, *, check: bool = True) -> dict:
    """The authored tree of one sweep point: ``document`` with the leaf ``parameter`` set to ``value``.

    ``document`` is the authored tree (a dict) or a ``simcase.Document``; it is not changed. The
    result is a deep copy with exactly one leaf replaced, and ``value`` is written as given: a
    string stays that string and a number that number.

    ``parameter`` is ``geometry.parameters.<name>.value``, ``physics.<entry>.<key>`` or
    ``physics.<entry>.<key>.<name>``, where everything after ``<key>`` is one name, dots included. One component of
    a vector is named by its number from 0 (``physics.s.traction.x1[0]``) or, in an object of named components,
    by its name (``physics.s.prescribed_displacement.x1.y``). The values of a convection and a radiation are named under
    their face (``physics.heat.convection.top.heat_transfer_coefficient``).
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
    beyond = _is_number(value) and _finite(value) and _beyond(value)
    raises = _is_number(value) and _finite(value) and _reader_raises(value, beyond)
    if beyond and (raises or not check):              # nothing will be read, or the reader would raise
        _refuse("E-VALUE-FORM", "value", f"the sweep value {_BEYOND}")
    if raises:
        _refuse("E-VALUE-FORM", "value", f"the sweep value {_NO_DOUBLE}")
    holder[key] = value
    if check:
        Document.from_dict(point, base_directory=getattr(document, "base_directory", None))   # the reader builds its own tree; the point is not kept
    if beyond:                                        # the reader took it (a tiny Fraction reads as 0.0)
        _refuse("E-VALUE-FORM", "value", f"the sweep value {_BEYOND}")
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
                units.exact_number(entry)               # the reader's bounds on a number text, before converting
            except units.LiteralTooLong as exc:
                _refuse("E-VALUE-FORM", path, f"{where} is a number with {exc.digits:,} digits {exc.side} its point; "
                                              f"at most {exc.limit:,} are read on each side")
            except ValueError:
                pass
            try:
                d = Decimal(entry)
            except ArithmeticError:                   # an exponent beyond what Decimal itself holds
                d, beyond = Decimal(0), True
    elif isinstance(entry, Decimal):
        d = entry
    elif isinstance(entry, numbers.Integral) and not isinstance(entry, bool):
        if _beyond(int(entry)):
            d, beyond = Decimal(0), True              # before a decimal of thousands of digits is built
        else:
            d = Decimal(int(entry))
    elif isinstance(entry, numbers.Rational) and not isinstance(entry, bool):
        if _beyond(entry):                            # before a double of it is asked for
            d, beyond = Decimal(0), True
        elif _no_double(entry):
            _refuse("E-VALUE-FORM", path, f"{where} {_NO_DOUBLE}")
        else:
            d = Decimal(float.__repr__(float(entry)))
    elif _is_number(entry):                           # a float, of Python or of another library: its shortest repr
        try:
            x = float(entry)
        except OverflowError:
            x = math.inf
        d = Decimal(float.__repr__(x)) if math.isfinite(x) else Decimal("Infinity")
    if d is None:
        _refuse("E-VALUE-FORM", path, f'{where}: a number such as 2.5; the unit is written once, in "unit"')
    if beyond or (d.is_finite() and _beyond(d)):
        _refuse("E-VALUE-FORM", path, f"{where} {_BEYOND}")
    if not d.is_finite():
        _refuse("E-VALUE-FORM", path, f"{where} is not a finite number")
    sign, digits, exponent = d.as_tuple()                # the digits written, as a number text counts them
    before = max(0, min(len(digits), len(digits) + exponent)) if d else 0
    after = max(0, min(len(digits), -exponent)) if d else 0
    for count, side in ((before, "before"), (after, "after")):
        if count > units.MAX_LITERAL_DIGITS:
            _refuse("E-VALUE-FORM", path, f"{where} is a number with {count:,} digits {side} its point; at most "
                                          f"{units.MAX_LITERAL_DIGITS:,} are read on each side")
    return d


def _floor_log10(value: Fraction) -> int:
    """floor(log10 |value|) of a nonzero rational, exactly."""
    size = abs(value)
    exponent = _digits(size.numerator) - _digits(size.denominator)
    if size < Fraction(10) ** exponent:
        exponent -= 1
    return exponent


@functools.lru_cache(maxsize=None)
def _ten(power: int) -> int:
    return 10 ** power


class _Grid:
    """The points ``lo + i h`` of a range, ``h = (hi - lo) / (count - 1)``, as they are written.

    Everything a point's integers depend on is found once, here: the common denominator ``D`` of
    ``lo`` and ``h`` (so a point is ``N_i / D`` with ``N_i = A + i B``), the part ``R`` of ``D``
    prime to 10 (``N_i / D`` is a terminating decimal exactly when ``R`` divides ``N_i``), and
    the decimal place a point that does not terminate is rounded at. A point then costs a product,
    a remainder and one division of integers no longer than ``D``; nothing is written out."""

    def __init__(self, lo: Fraction, step: Fraction):
        denominator = math.lcm(lo.denominator, step.denominator)
        self.start = lo.numerator * (denominator // lo.denominator)
        self.stride = step.numerator * (denominator // step.denominator)
        twos = (denominator & -denominator).bit_length() - 1
        rest, fives = denominator >> twos, 0
        while rest % 5 == 0:
            rest, fives = rest // 5, fives + 1
        self.coprime = rest                                   # R
        self.places = max(twos, fives)                        # N/R * 2^(p-x) 5^(p-y) / 10^p
        self.widen = 2 ** (self.places - twos) * 5 ** (self.places - fives)
        self.place = _floor_log10(step) - (STEP_DIGITS - 1)  # the rounding place, 12 digits of the step
        if self.place >= 0:
            self.scale, self.divisor = 1, denominator * _ten(self.place)
        else:
            self.scale, self.divisor = _ten(-self.place), denominator

    def point(self, i: int) -> Decimal:
        numerator = self.start + i * self.stride
        if numerator % self.coprime == 0:
            exact = self._exact(numerator // self.coprime * self.widen)
            if exact is not None:
                return exact
        count, rest = divmod(numerator * self.scale, self.divisor)       # floor, then half to even
        if 2 * rest > self.divisor or (2 * rest == self.divisor and count % 2):
            count += 1
        return Decimal(count).scaleb(self.place, Context(prec=count.bit_length() * 30103 // 100000 + 3))

    def _exact(self, scaled: int) -> Decimal | None:
        """``scaled / 10**places`` when ``scaled`` has at most ``EXACT_DIGITS`` significant digits."""
        size = abs(scaled)
        if size == 0:
            return Decimal(0)
        digits = size.bit_length() * 30103 // 100000 + 1        # the digits of size, or one more
        if size < _ten(digits - 1):
            digits -= 1
        drop = max(0, digits - EXACT_DIGITS)                   # the zeros it must end in
        if drop and ((size & -size).bit_length() - 1 < drop or size % _ten(drop)):
            return None
        kept = size // _ten(drop) if drop else size
        return Decimal(-kept if scaled < 0 else kept).scaleb(drop - self.places, Context(prec=EXACT_DIGITS + 2))


_KEYS = ("unit", "values", "from", "to", "count")
_RANGE = "a range needs from ≠ to and a count of at least 2"
def _range(spec: dict) -> list[Decimal]:
    missing = [name for name in ("from", "to", "count") if name not in spec]
    if missing:
        given = [name for name in ("from", "to", "count") if name in spec]
        quoted = lambda names: " and ".join(f'"{name}"' for name in names)       # noqa: E731
        _refuse("E-KEY-MISSING", "values", f"a range needs {quoted(missing)} beside {quoted(given)}")
    ends = [_decimal(spec[name], name, "values") for name in ("from", "to")]
    count = spec["count"]
    if isinstance(count, bool) or not isinstance(count, numbers.Integral) or count < 2 or ends[0] == ends[1]:
        _refuse("E-VALUE-FORM", "values", _RANGE)
    if count > MAX_POINTS:
        _refuse("E-VALUE-FORM", "values", f"a range has at most {MAX_POINTS:,} points; its count is larger")
    count = int(count)
    lo, hi = (Fraction(e) for e in ends)
    grid = _Grid(lo, (hi - lo) / (count - 1))
    points = [ends[0], *(grid.point(i) for i in range(1, count - 1)), ends[1]]
    for i, point in enumerate(points[1:-1], 1):          # the ends are inside the bound; a point near zero may not be
        if _beyond(point):
            _refuse("E-VALUE-FORM", "values", f"point {i} of the range {_BEYOND}; choose ends or a count that keep "
                                              "every point within it")
    return points


def _base(base, unit: str | None):
    """``(the base's number, the base as authored)`` when the base can match an entry written in
    ``unit``, else ``(None, None)``: an expression, or a base in another unit, matches nothing."""
    if unit is None:
        if not _is_number(base) or not _finite(base) or _beyond(base):
            return None, None
        if isinstance(base, Decimal):
            return base, base
        if isinstance(base, numbers.Integral):
            return Decimal(int(base)), base
        return Decimal(float.__repr__(float(base))), base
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

    Refusals are ``DocumentError`` and nothing else: ``E-VALUE-FORM`` at ``values`` or ``values[i]``
    for a value or a shape it does not take, ``E-KEY-UNKNOWN`` at ``values`` for a key it does not
    know, and ``E-KEY-MISSING`` at ``values`` for a key a list or a range needs."""
    unit = None
    shape = 'sweep values are a list, {"unit", "values"} or {"unit", "from", "to", "count"}'
    if isinstance(values, dict):
        unknown = [key for key in values if key not in _KEYS]
        if unknown:
            named = (f"'{unknown[0]}' is not a key of sweep values" if isinstance(unknown[0], str)
                     else f"a key of sweep values is a text, not {_what(unknown[0])}")
            _refuse("E-KEY-UNKNOWN", "values", f'{named}; they take "unit" with "values", or "unit" with "from", '
                                               '"to" and "count"')
        ranged = any(key in values for key in ("from", "to", "count"))
        if "values" in values and ranged:
            _refuse("E-VALUE-FORM", "values", "give a list of values or a range, not both")
        if "values" not in values and not ranged:
            _refuse("E-KEY-MISSING", "values", 'sweep values need "values", or "from", "to" and "count"')
        if values.get("unit") is not None:
            given = values["unit"]
            if not isinstance(given, str) or not units.normalize(given):
                what = "an empty text" if isinstance(given, str) else _what(given)
                _refuse("E-VALUE-FORM", "values", f'the "unit" of sweep values is a unit text such as "um", not {what}')
            unit = units.normalize(given)
        if ranged:
            entries = _range(values)
        else:
            entries = values["values"]
            if not isinstance(entries, (list, tuple)):
                _refuse("E-VALUE-FORM", "values", f'the "values" of sweep values are a list, not {_what(entries)}')
    elif isinstance(values, (list, tuple)):
        entries = values
    else:
        _refuse("E-VALUE-FORM", "values", f"{shape}, not {_what(values)}")
    if not entries:
        _refuse("E-VALUE-FORM", "values", "sweep values need at least one value")
    if len(entries) > MAX_POINTS:
        _refuse("E-VALUE-FORM", "values", f"sweep values hold at most {MAX_POINTS:,} values; {len(entries):,} were given")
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
