# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The exact JSON reader and writer of model documents.

    tree = reader.loads(text)          # bytes or str; numbers as written, refusals coded
    tree = reader.load(path)
    tree = reader.read(obj)            # a Python object, read the way its JSON text would be
    text = reader.dumps(tree)          # decimal preserving
    doc, diagnostics = reader.check(text)   # resolve a document without raising

Reading keeps every number exact: a JSON number with a fraction or an exponent becomes a
``decimal.Decimal`` of its text, an integer an ``int``. ``NaN``, ``Infinity``, a duplicate
key at any depth, an undecodable byte and a UTF-16 or UTF-32 text are refused with
``E-JSON`` or ``E-KEY-DUPLICATE``; a leading UTF-8 byte order mark is accepted and dropped. A
number literal longer than ``MAX_NUMBER_CHARS`` characters is ``E-DOMAIN`` at its path
before any arithmetic, so a huge literal costs nothing; ``read`` refuses a Python integer whose
text would be that long in the same words. A Python float is read through its
shortest ``repr``, so ``0.1`` means the decimal 0.1 as the JSON text ``0.1`` does.

``dumps`` writes what ``json.dumps`` writes, with the same arguments and defaults, and writes
a ``Decimal`` as its own digits, with the exponent where and as ``json.dumps`` writes a
float's (below 1e-4 and from 1e16: ``2e-05``); a tree without ``Decimal`` gives byte-identical
output, and a float read through its ``repr`` is written back as ``json.dumps`` writes it.

Only the standard library is imported here.
"""

from __future__ import annotations

import json
import math
import numbers
import re
import sys
from decimal import Decimal
from pathlib import Path
from typing import Any

from physmat.units import Diagnostic

from .diagnostics import DocumentError

__all__ = ["loads", "load", "read", "dumps", "parse", "check", "display_path", "split_path", "json_pointer",
           "listed_times", "MAX_NUMBER_CHARS"]

#: the longest number literal read; a double needs 17 significant digits, and an exact
#: decimal expansion of any double fits in this length
MAX_NUMBER_CHARS = 1000
#: the deepest JSON nesting the reader takes (the outermost object or array is level 1); the deepest shipped
#: document or session is 12, and the interpreter's recursion limit is 1000
MAX_DEPTH = 64
_TOO_DEEP = "the JSON nesting is too deep"

_BOMS = ((b"\x00\x00\xfe\xff", "UTF-32"), (b"\xff\xfe\x00\x00", "UTF-32"), (b"\xfe\xff", "UTF-16"),
         (b"\xff\xfe", "UTF-16"))
_PLAIN_KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*")


# -- paths ----------------------------------------------------------------------------------------

def display_path(segments) -> str:
    """``materials["n3.40"].refractive_index``: keys that are not plain names (letters, digits,
    ``_`` and ``-``, not starting with a digit or ``-``) are quoted."""
    out = ""
    for s in segments:
        if isinstance(s, int):
            out += f"[{s}]"
        elif _PLAIN_KEY.fullmatch(s):
            out += f".{s}" if out else s
        else:
            out += "[" + json.dumps(s, ensure_ascii=False) + "]"
    return out


_PATH_TOKEN = re.compile(r'\.?([A-Za-z_][A-Za-z0-9_-]*)|\[(\d+)\]|\[("(?:[^"\\]|\\.)*")\]')


def split_path(path: str) -> list:
    """The segments of a display path (``display_path`` inverted)."""
    segments, pos = [], 0
    while pos < len(path):
        m = _PATH_TOKEN.match(path, pos)
        if m is None or m.end() == pos:
            raise ValueError(f"not a document path: {path!r}")
        name, index, quoted = m.groups()
        segments.append(name if name is not None else int(index) if index is not None else json.loads(quoted))
        pos = m.end()
    return segments


def json_pointer(segments) -> str:
    """The RFC 6901 JSON Pointer of a path (``/materials/n3.40/refractive_index``)."""
    return "".join("/" + str(s).replace("~", "~0").replace("/", "~1") for s in segments)


# -- reading --------------------------------------------------------------------------------------

class _Oversized:
    """A number literal too long to read; reported at its path after the parse."""

    __slots__ = ("text",)

    def __init__(self, text: str):
        self.text = text


class _Duplicated(dict):
    """An object that had a duplicate key; the first value of each key is kept."""

    duplicates: list


class _Constant(Exception):
    pass


def _number(kind):
    def parse(text: str):
        if len(text) > MAX_NUMBER_CHARS:
            return _Oversized(text)
        return kind(text)
    return parse


def _constant(name: str):
    raise _Constant(name)


def _pairs(pairs):
    out, duplicates = {}, []
    for key, value in pairs:
        if key in out:
            duplicates.append(key)
            continue
        out[key] = value
    if duplicates:
        out = _Duplicated(out)
        out.duplicates = duplicates
    return out


def _decode(raw) -> tuple[str | None, Diagnostic | None]:
    if isinstance(raw, str):
        return (raw[1:] if raw.startswith("﻿") else raw), None
    if not isinstance(raw, (bytes, bytearray, memoryview)):
        raise TypeError("a document text is str or bytes")
    raw = bytes(raw)
    for bom, name in _BOMS:
        if raw.startswith(bom):
            return None, Diagnostic("E-JSON", "", f"the document is {name} text; save it as UTF-8")
    if raw.startswith(b"\xef\xbb\xbf"):
        raw = raw[3:]
    try:
        return raw.decode("utf-8"), None
    except UnicodeDecodeError as exc:
        return None, Diagnostic("E-JSON", "", f"byte 0x{raw[exc.start]:02x} at offset {exc.start} is not UTF-8; "
                                              "save the document as UTF-8")


def parse(raw) -> tuple[Any, list[Diagnostic]]:
    """``(tree, diagnostics)`` of a document text (bytes or str); the tree is None on a JSON error."""
    text, problem = _decode(raw)
    if problem is not None:
        return None, [problem]
    try:
        tree = json.loads(text, parse_float=_number(Decimal), parse_int=_number(int), parse_constant=_constant,
                          object_pairs_hook=_pairs)
    except _Constant as exc:
        return None, [Diagnostic("E-JSON", "", f"{exc.args[0]} is not JSON; a document holds finite numbers only")]
    except json.JSONDecodeError as exc:
        return None, [Diagnostic("E-JSON", "", f"not valid JSON: {exc.msg} at line {exc.lineno} column {exc.colno}")]
    except RecursionError:
        return None, [Diagnostic("E-JSON", "", _TOO_DEEP)]
    found: list[Diagnostic] = []
    try:
        tree = _clean(tree, [], found)
    except _TooDeep:
        return None, [Diagnostic("E-JSON", "", _TOO_DEEP)]
    broken = _unpaired_surrogates(tree)
    if broken:
        return None, broken
    return tree, found


#: an escaped unpaired surrogate (``"\\ud800"``) is valid JSON syntax but not Unicode text: no
#: UTF-8 writer can carry it back (``simcase validate`` printing a summary, Studio's replies)
_SURROGATE = ("holds an escaped unpaired surrogate (\\ud800 to \\udfff without its pair), which is not "
              "Unicode text; write the character itself or its complete pair")


def _is_text(value: str) -> bool:
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return True


def _unpaired_surrogates(tree) -> list[Diagnostic]:
    """``E-JSON`` at each string of the tree that holds an escaped unpaired surrogate; a key that
    holds one is reported at its object (its own path could not be written either)."""
    found, pending = [], [(tree, [])]
    while pending:
        node, segments = pending.pop()
        if isinstance(node, dict):
            for key, value in node.items():
                if _is_text(key):
                    pending.append((value, [*segments, key]))
                else:
                    found.append(Diagnostic("E-JSON", display_path(segments), f"a key of this object {_SURROGATE}"))
        elif isinstance(node, list):
            pending.extend((value, [*segments, i]) for i, value in enumerate(node))
        elif isinstance(node, str) and not _is_text(node):
            found.append(Diagnostic("E-JSON", display_path(segments), f"the string {_SURROGATE}"))
    return sorted(found, key=lambda d: d.path)


class _TooDeep(Exception):
    """A tree nested deeper than ``MAX_DEPTH`` (raised by ``_clean`` before it recurses further)."""


def _clean(node, segments, found):
    """Replace the parse markers by values and report them at their paths. A container at a depth beyond
    ``MAX_DEPTH`` raises ``_TooDeep``, so the recursion never goes deeper than the limit."""
    if isinstance(node, (dict, list)) and len(segments) >= MAX_DEPTH:
        raise _TooDeep
    if isinstance(node, dict):
        if isinstance(node, _Duplicated):
            where = display_path(segments) or "<document>"
            for key in node.duplicates:
                found.append(Diagnostic("E-KEY-DUPLICATE", display_path(segments),
                                        f'"{key}" appears more than once in {where}; JSON readers disagree on '
                                        "which one counts, so a document gives each key once"))
        return {k: _clean(v, segments + [k], found) for k, v in node.items()}
    if isinstance(node, list):
        return [_clean(v, segments + [i], found) for i, v in enumerate(node)]
    if isinstance(node, _Oversized):
        found.append(Diagnostic("E-DOMAIN", display_path(segments),
                                f"a number of {len(node.text)} characters is longer than the {MAX_NUMBER_CHARS} "
                                "this reader takes"))
        return None
    return node


def loads(raw):
    """The authored tree of a document text; raises ``DocumentError`` on a refusal."""
    tree, found = parse(raw)
    if found:
        raise DocumentError("the document is not readable JSON", diagnostics=found)
    return tree


def load(path):
    return loads(Path(path).read_bytes())


#: the smallest integer whose digits alone are longer than a number literal may be
_LONGEST = 10 ** MAX_NUMBER_CHARS
_LOG10_2 = math.log10(2)


def _characters(n: int) -> int:
    """The length of an integer's JSON text (its digits and its sign), by arithmetic: Python does
    not write an integer of more than 4300 digits."""
    a = abs(n)
    digits = max(1, int(a.bit_length() * _LOG10_2))
    while a >= 10 ** digits:
        digits += 1
    while digits > 1 and a < 10 ** (digits - 1):
        digits -= 1
    return digits + (n < 0)


def read(obj) -> Any:
    """A Python object as the authored tree its JSON text would give; raises ``DocumentError``.
    Containers nested deeper than ``MAX_DEPTH`` are refused as a JSON text's are (``E-JSON``)."""
    tree, found = read_with_diagnostics(obj)
    if found:
        raise DocumentError("the document is not a JSON value", diagnostics=found)
    return tree


def read_with_diagnostics(obj) -> tuple[Any, list[Diagnostic]]:
    found: list[Diagnostic] = []
    try:
        tree = _read(obj, [], found, set())
    except _TooDeep:
        return None, [Diagnostic("E-JSON", "", _TOO_DEEP)]
    return (None if found else tree), found


def too_deep() -> DocumentError:
    """The refusal of a JSON text or object nested too deep to read: ``E-JSON`` "the JSON nesting is too
    deep", as ``parse`` and ``read`` give it (for a reader that parses plain JSON itself and overflows)."""
    return DocumentError("the document is not readable JSON", diagnostics=[Diagnostic("E-JSON", "", _TOO_DEEP)])


def _read(node, segments, found, active):
    if isinstance(node, (dict, list, tuple)) and len(segments) >= MAX_DEPTH:
        raise _TooDeep                  # the recursion never goes deeper than the limit
    if isinstance(node, str) and not _is_text(node):
        found.append(Diagnostic("E-JSON", display_path(segments), f"the string {_SURROGATE}"))
        return None
    if node is None or isinstance(node, (bool, str)):
        return node
    if isinstance(node, numbers.Integral):
        node = int(node)
        if node >= _LONGEST or node <= -(_LONGEST // 10):                   # its JSON text is over the bound
            found.append(Diagnostic("E-DOMAIN", display_path(segments), f"a number of {_characters(node)} characters is longer than "
                                    f"the {MAX_NUMBER_CHARS} this reader takes"))
            return None
        return node
    if isinstance(node, Decimal):
        if not node.is_finite():
            found.append(Diagnostic("E-JSON", display_path(segments), f"{node} is not JSON; a document holds finite numbers only"))
            return None
        return node
    if isinstance(node, numbers.Real):
        try:
            x = float(node)
        except OverflowError:
            largest = f"{sys.float_info.max:.1e}".replace("e+", "e")
            found.append(Diagnostic("E-DOMAIN", display_path(segments), f"the value is beyond the largest double (about {largest})"))
            return None
        if not math.isfinite(x):
            found.append(Diagnostic("E-JSON", display_path(segments), f"{x!r} is not JSON; a document holds finite numbers only"))
            return None
        return Decimal(float.__repr__(x))
    if isinstance(node, (dict, list, tuple)):
        if id(node) in active:
            found.append(Diagnostic("E-JSON", display_path(segments), "the object contains itself"))
            return None
        active.add(id(node))
        try:
            if isinstance(node, dict):
                out = {}
                for k, v in node.items():
                    if not isinstance(k, str):
                        found.append(Diagnostic("E-JSON", display_path(segments), f"key {k!r} is not a string; JSON keys are strings"))
                        continue
                    if not _is_text(k):
                        found.append(Diagnostic("E-JSON", display_path(segments), f"a key of this object {_SURROGATE}"))
                        continue
                    out[k] = _read(v, segments + [k], found, active)
                return out
            return [_read(v, segments + [i], found, active) for i, v in enumerate(node)]
        finally:
            active.discard(id(node))
    found.append(Diagnostic("E-JSON", display_path(segments), f"a {type(node).__name__} is not a JSON value"))
    return None


# -- writing --------------------------------------------------------------------------------------

def dumps(obj, *, indent=None, separators=None, sort_keys: bool = False, ensure_ascii: bool = True,
          allow_nan: bool = True) -> str:
    """``json.dumps`` with the same arguments, that also writes a ``Decimal`` as its text."""
    parts: list[str] = []
    _write(obj, parts.append, indent=indent, separators=separators, sort_keys=sort_keys, ensure_ascii=ensure_ascii,
           allow_nan=allow_nan)
    return "".join(parts)


def dumps_utf8(obj, *, indent=None, separators=None, sort_keys: bool = False, ensure_ascii: bool = True,
               allow_nan: bool = True) -> bytearray:
    """``dumps(...).encode("utf-8")``, the same bytes, written piece by piece: no text of the whole reply and no list
    of its pieces is held beside it, which halves the memory of a reply of large strings (a model's display)."""
    out = bytearray()

    def put(piece: str) -> None:
        out.extend(piece.encode("utf-8"))

    _write(obj, put, indent=indent, separators=separators, sort_keys=sort_keys, ensure_ascii=ensure_ascii,
           allow_nan=allow_nan)
    return out


def _write(obj, put, *, indent, separators, sort_keys: bool, ensure_ascii: bool, allow_nan: bool) -> None:
    """``dumps``'s writer: each piece of the text goes to ``put`` in order."""
    if separators is None:
        separators = (",", ": ") if indent is not None else (", ", ": ")
    item_sep, key_sep = separators
    if isinstance(indent, int):
        indent = " " * indent

    def string(s: str) -> str:
        return json.dumps(s, ensure_ascii=ensure_ascii)

    def number(text: str, value) -> str:
        if not allow_nan:
            raise ValueError("Out of range float values are not JSON compliant: " + repr(value))
        return text

    def floating(x: float) -> str:
        if x != x:
            return number("NaN", x)
        if x == math.inf:
            return number("Infinity", x)
        if x == -math.inf:
            return number("-Infinity", x)
        return float.__repr__(x)

    def decimal(d: Decimal) -> str:
        if d.is_nan():
            return number("NaN", d)
        if d.is_infinite():
            return number("Infinity" if d > 0 else "-Infinity", d)
        # the exponent where and as json.dumps writes a float's (repr: below 1e-4 and from 1e16):
        # 2e-05, 1e-10 and 1.5e+16, not Decimal's 0.00002, 1E-10 and 15000000000000000
        if d and not -4 <= d.adjusted() < 16:
            sign, digits, _ = d.as_tuple()
            text = "".join(map(str, digits))
            mantissa = text[0] + ("." + text[1:] if len(text) > 1 else "")
            return f"{'-' if sign else ''}{mantissa}e{'-' if d.adjusted() < 0 else '+'}{abs(d.adjusted()):02d}"
        return str(d).replace("E", "e")

    def key(k) -> str | None:
        if isinstance(k, str):
            return k
        if isinstance(k, float):
            return floating(k)
        if k is True:
            return "true"
        if k is False:
            return "false"
        if k is None:
            return "null"
        if isinstance(k, int):
            return int.__repr__(k)
        raise TypeError(f"keys must be str, int, float, bool or None, not {type(k).__name__}")

    markers: set[int] = set()

    def encode(o, level: int) -> None:
        if isinstance(o, str):
            put(string(o))
        elif o is None:
            put("null")
        elif o is True:
            put("true")
        elif o is False:
            put("false")
        elif isinstance(o, int):
            put(int.__repr__(o))
        elif isinstance(o, float):
            put(floating(o))
        elif isinstance(o, Decimal):
            put(decimal(o))
        elif isinstance(o, (list, tuple)):
            if not o:
                put("[]")
                return
            if id(o) in markers:
                raise ValueError("Circular reference detected")
            markers.add(id(o))
            inner = "" if indent is None else "\n" + indent * (level + 1)
            sep = item_sep if indent is None else item_sep + inner
            put("[" + inner)
            for i, v in enumerate(o):
                if i:
                    put(sep)
                encode(v, level + 1)
            put("" if indent is None else "\n" + indent * level)
            put("]")
            markers.discard(id(o))
        elif isinstance(o, dict):
            if not o:
                put("{}")
                return
            if id(o) in markers:
                raise ValueError("Circular reference detected")
            markers.add(id(o))
            inner = "" if indent is None else "\n" + indent * (level + 1)
            sep = item_sep if indent is None else item_sep + inner
            put("{" + inner)
            items = sorted(o.items()) if sort_keys else o.items()
            first = True
            for k, v in items:
                if not first:
                    put(sep)
                first = False
                put(string(key(k)))
                put(key_sep)
                encode(v, level + 1)
            put("" if indent is None else "\n" + indent * level)
            put("}")
            markers.discard(id(o))
        else:
            raise TypeError(f"Object of type {type(o).__name__} is not JSON serializable")

    encode(obj, 0)


# -- documents ------------------------------------------------------------------------------------

def check(raw):
    """``(document or None, diagnostics)`` of a document text, a path or a Python object,
    without raising for a refused document (``simcase validate``, ``explain``, ``fix``)."""
    from .resolve import resolve_text, resolve_tree
    if isinstance(raw, Path):
        result = resolve_text(raw.read_bytes(), base_directory=raw.resolve().parent)
    elif isinstance(raw, (str, bytes, bytearray, memoryview)):
        result = resolve_text(raw)
    else:
        result = resolve_tree(raw, from_python=True)
    return result.document(), list(result.diagnostics)


def listed_times(time):
    """The values of an authored ``study.time`` in its own unit, listed or by ``start``, ``stop`` and ``steps``: ``resolve.listed_times``."""
    from .resolve import listed_times as listed
    return listed(time)
