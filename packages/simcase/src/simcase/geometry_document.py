# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Geometry document version 1: parse, validate and quantize (stage 1).

This module reads the ``geometry`` block defined in
``docs/packages/simcase/geometry_document.md``. It checks names, ids, kinds and
reserved keywords, evaluates parameter expressions in exact rational arithmetic,
and moves every defining value onto the fixed 1 pm integer grid, rounding at most
once per value and reporting each rounding.

Stage 1 does not resolve booleans itself: the exact 2D engine (``simcase.geometry_engine``)
does. ``to_flat`` compiles a 2D component (or a box-only 3D component) to the flat
``geometry`` block of format 0.3, which the reader keeps for the kinds that read flat blocks
(``Document.geometry_flat``); ``from_flat`` writes a flat block as version 1. ``layer_stack``
compiles a ``layers`` feature to the levels and material table that ``meshine.extrude`` takes.

The block is read in format 0.3 (``"openphysics": "0.3"``). Each component declares its own
``length_unit`` (and ``depth`` when it is ``2d``); its bare shape numbers and the literals of
its expressions are read in that unit. Geometry parameters stay outside every component and
carry their unit (``"value": "0.5 um"``); their values are exact picometres (length) or exact
rationals (ratio). Element sizes are quantity strings (``"element_size": "0.25 um"``), never
expressions. Refusals carry a diagnostic code and a JSON path (``GeometryError.code``,
``.path``).

Only the standard library is imported here, apart from ``physmat.units``.
"""

from __future__ import annotations

import json
import re
import sys
from dataclasses import dataclass, field
from fractions import Fraction
from decimal import Decimal
from typing import Any

from physmat import units as qty
from physmat.units import Diagnostic

from .diagnostics import CodedError

#: Grid points per metre: the grid step is 1 pm.
PM_PER_M = 10 ** 12
#: Coordinates must satisfy |k| < GRID_LIMIT pm.
GRID_LIMIT = 2 ** 63
#: A refusal shows at most this many characters of an element size.
SHOWN = 40
#: The relative snapping tolerance of meshine (``meshine.geometry.SNAP_EPS``).
#: A feature smaller than this fraction of its component's bounding-box diagonal is
#: refused at the hand-off instead of disappearing inside the mesher.
MESHER_RELATIVE_TOLERANCE = 3e-8

ID_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_-]{0,63}\Z")
PART_RE = re.compile(r"^[A-Za-z0-9_-]+\Z")
PARAM_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*\Z")
RESERVED_IDS = frozenset(
    ["background", "domain", "exterior", "outer", "void", "axis", "left", "right", "bottom", "top"]
    + [f"{a}{b}" for a in "xyz" for b in "01"]
    + [f"{a}{b}" for a in "xyz" for b in ("min", "max")])

_COMMON = {"id", "name", "region", "type", "material", "element_size"}
_FIELDS_2D = {
    "rect": ({"x", "y", "w", "h"}, set()),
    "circle": ({"cx", "cy", "r"}, set()),
    "polygon": ({"points"}, {"edges"}),
    "trapezoid": ({"cx", "y", "w", "h"}, {"w_top"}),
    "segment": ({"points"}, set()),
    "path": ({"start", "segments"}, set()),
}
_FIELDS_3D = {
    "box": ({"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}, set()),
    "cylinder": ({"cx", "cy", "r", "zmin", "zmax"}, {"axis"}),
    "sphere": ({"cx", "cy", "cz", "r"}, set()),
    "extrude": ({"profile", "zmin", "zmax"}, {"axis"}),
    "layers": ({"z0", "layers"}, set()),
}
_RESERVED_TYPES = {"ellipse"}
_CAP_PARTS = ("bottom", "top")                  # an extrude's cap parts: no profile edge of an extrude takes them
_RESERVED_FEATURE_KEYS = {"rotation", "offset", "surface"}
_SELECTOR_KEYS = {"feature", "provenance", "material", "between", "of", "any"}
_RESERVED_SELECTOR_KEYS = {"inside", "kind", "all", "except", "covered_by"}
_DOMAIN_KEYS = {"2d": ("xmin", "xmax", "ymin", "ymax"),
                "axisymmetric": ("xmin", "xmax", "ymin", "ymax"),
                "3d": ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")}

_MISSING = object()


class GeometryError(CodedError):
    """A geometry document that version 1 does not accept. The message names the path.

    ``GeometryError(message, *, path=None, code="E-CONTRACT", diagnostics=())``: a format 0.3
    refusal carries its diagnostic code and path; ``str()`` is the message."""


def as_double(value, path: str, what: str = "value") -> float:
    """``float(value)`` of an exact integer or fraction, or ``E-DOMAIN`` at ``path`` where it
    rounds to no double. The exact value is kept beside the double, so one that cannot be stored
    is refused instead of raising ``OverflowError``."""
    try:
        return float(value)
    except OverflowError:
        largest = f"{sys.float_info.max:.1e}".replace("e+", "e")
        raise GeometryError(f"{path}: the {what} is beyond the largest double (about {largest})",
                            path=path, code="E-DOMAIN") from None


@dataclass(frozen=True)
class Rounding:
    """One value moved onto the 1 pm grid: where, what was written, and by how much."""

    path: str
    written: str
    displacement_pm: Fraction


@dataclass
class Feature:
    id: str
    name: str
    region: str
    type: str
    material: Any                     # a name, None for void, or _MISSING
    mesh_size: int | None             # pm
    data: dict                        # quantized fields (pm integers, point lists, layers)


@dataclass
class Component:
    name: str
    dimension: str
    domain: dict                      # pm integers
    background: dict                  # {"material": ...} (may be absent), "mesh_size": pm
    features: list[Feature]
    finalize: str
    selections: dict
    boundary_tags: list
    #: the unit its bare numbers are written in (its ``length_unit`` symbol), and grid points
    #: per that unit, exactly
    length_unit: Any = None
    pm_per_unit: Fraction | None = None
    #: format 0.3: the ``depth`` of a 2d component in metres (None: per metre of depth), as written
    depth: float | None = None
    depth_written: Any = None
    #: the 2d components its footprint layers name, by name (set by the parser; stage 5, slice 5b)
    footprints: dict = field(default_factory=dict, repr=False, compare=False)
    #: ``{side: thickness pm}`` of an em.driven3d document's perfectly matched layer (``matched_layer``), or None
    matched_layer: dict | None = None

    def to_unit(self, k) -> float:
        """An integer pm count in this component's length unit, rounded once to a double."""
        return float(Fraction(k) / self.pm_per_unit)

    @property
    def region_names(self) -> list[str]:
        names = []
        for f in self.features:
            if f.type not in ("segment", "layers") and f.region not in names:
                names.append(f.region)
        return names


@dataclass
class GeometryModel:
    """A parsed version 1 geometry block, with all lengths in integer pm.

    Each component has its own length unit (``Component.length_unit``, ``.pm_per_unit``);
    parameter values are exact pm (length) or exact rationals (ratio). The model keeps the pm
    count of every shape number by JSON path (``pm_values``) and the rounding diagnostics
    (``diagnostics``)."""

    parameters: dict                  # name -> (value: exact pm for a length, kind)
    components: dict
    roundings: list[Rounding] = field(default_factory=list)
    format: str = "0.3"
    pm_values: dict = field(default_factory=dict)
    diagnostics: list = field(default_factory=list)

    def to_um(self, k: int) -> float:
        """An integer pm count in micrometres, rounded once (the meshine hand-off)."""
        return float(Fraction(k, 10 ** 6))


# --------------------------------------------------------------------------- units

def pm_per_length_unit(unit, path: str) -> tuple[str, Fraction]:
    """``(symbol, grid points per unit)`` of a format 0.3 ``length_unit``; raises ``GeometryError``."""
    if isinstance(unit, dict):
        raise GeometryError(f"{path}: a length_unit is one of {' '.join(qty.LENGTH_UNITS)}; a numeric unit "
                            "such as {\"in_m\": ...} is not read", path=path, code="E-VALUE-FORM")
    if not isinstance(unit, str):
        raise GeometryError(f"{path}: a length_unit is one of {' '.join(qty.LENGTH_UNITS)}", path=path,
                            code="E-VALUE-FORM")
    grid = qty.length_to_pm(1, unit, path=path)
    if grid.error is not None:
        raise GeometryError(f"{path}: {grid.error.message}", path=path, code=grid.error.code)
    return grid.unit, Fraction(grid.picometres)


def _number(value, path: str) -> Fraction:
    """A JSON number, read as the shortest decimal that round-trips its double (a ``Decimal``
    of the exact reader, exactly), bounded on its text by the quantity reader (qty.exact_number)."""
    if isinstance(value, Decimal):
        if not value.is_finite():
            raise GeometryError(f"{path}: {value} is not finite", path=path, code="E-JSON")
        return _bounded(_exact(value, path), value, path)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise GeometryError(f"{path}: expected a number, got {_shown(value)}", path=path, code="E-VALUE-FORM")
    if isinstance(value, int):
        if path.split(".")[:2] == ["geometry", "parameters"]:
            # a parameter's integer reaches the resolver as it is: as_double refuses one beyond a double
            return Fraction(value)
        return _bounded(_exact(value, path), value, path)
    if value != value or value in (float("inf"), float("-inf")):
        raise GeometryError(f"{path}: {value!r} is not finite", path=path, code="E-JSON")
    return _bounded(_exact(value, path), value, path)


def _exact(value, path: str):
    """qty.exact_number of a literal, with its digit bound refused E-DOMAIN at ``path``."""
    try:
        return qty.exact_number(value)
    except qty.LiteralTooLong as exc:
        raise GeometryError(f"{path}: {exc}", path=path, code="E-DOMAIN") from None


def _bounded(exact, raw, path: str) -> Fraction:
    """A literal's exact value, or E-DOMAIN when the quantity reader's bound leaves it far outside. A number
    is shown by the quantity reader's display text (an oversized int by its size: its digits may be more
    than Python converts to text); an expression text by its repr."""
    if exact is None:
        # a parameter's bare number is a ratio (a length parameter carries its unit): not on the pm grid
        where = ("is far outside the range of a double; no value can be stored." if path.split(".")[:2] == ["geometry", "parameters"]
                 else "is far outside the pm grid")
        raise GeometryError(f"{path}: {_shown(raw)} {where}", path=path, code="E-DOMAIN")
    return exact


def _double(x: Fraction, name: str, where: str) -> float:
    """An exact parameter value as the double a range refusal prints. One beyond a double (an expression can
    build 1e1000000 from bounded literals) is refused in the quantity reader's words: float() raises at once,
    and no other form of the value is built (a Decimal of it cost seconds and overflowed past 1e999999)."""
    try:
        return float(x)
    except OverflowError:
        raise GeometryError(f"{name}: {where} is far outside the range of a double; no value can be stored.",
                            path=f"{name}.{where}", code="E-DOMAIN") from None


def _range_text(raw, value: Fraction, grid: qty.GridLength | None, kind: str, name: str, where: str) -> str:
    """Show a length literal in its written unit, including any rounding used in the comparison."""
    if grid is not None:
        shown = raw.strip() if len(raw) <= SHOWN else _shown(raw)
        if grid.exact != grid.picometres:
            shown += f" (rounded to {grid.picometres} pm)"
        return shown
    if kind == "length":
        return f"{_double(value / PM_PER_M, name, where)} m"
    return str(_double(value, name, where))


#: spellings physmat refuses with advice that stay free as parameter names: ``d`` (the day; write ``day``) is a common
#: name for a thickness, and no quantity can be written with it, so an expression that uses it stays unambiguous
_FREE_NAMES = frozenset({"d"})


def is_unit_symbol(name: str) -> bool:
    """True for a name that is an accepted or known-refused unit spelling (``nm``, ``m``, ``bar``), except ``d``."""
    return name not in _FREE_NAMES and qty.is_quantity_text(f"1 {name}")


# --------------------------------------------------------------------------- expressions

_TOKEN = re.compile(r"\s*(?:(?P<num>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|(?P<name>[A-Za-z_][A-Za-z0-9_]*)|(?P<op>[-+*/()]))")

#: A decimal literal in an expression has no kind of its own: in + and - it takes the
#: other operand's kind, and in * and / it is a ratio.
_LITERAL = "literal"


#: levels of parentheses and prefix signs one expression may hold open at once
MAX_NESTING = 64

#: bits the numerator or the denominator of a result of + - * / may have. Above every literal the
#: quantity reader takes (4,300 digits on each side of the point, a power of ten within +-1000: under
#: 28,569 bits on top and 31,890 below), so adding 0 to any literal is read; squaring a ratio again and
#: again is refused when it passes this, not after minutes.
MAX_EXACT_BITS = 1 << 15

#: bits of operands (numerator and denominator of both, summed over every + - * /) the expressions of
#: one geometry may use. It bounds the work of many operations on numbers near MAX_EXACT_BITS; small
#: numbers cost their few bits, so a long sum of small ones is read as before.
MAX_EXACT_WORK = 1 << 25


def _bits(x) -> int:
    """Bits of an exact operand: numerator and denominator (both parts of a derivative pair)."""
    parts = (x.v, x.d) if hasattr(x, "d") else (x,)
    return sum(f.numerator.bit_length() + f.denominator.bit_length() for f in parts)


def _widest(x) -> int:
    """The larger of the numerator's and the denominator's bits (of either part of a derivative pair)."""
    parts = (x.v, x.d) if hasattr(x, "d") else (x,)
    return max(max(f.numerator.bit_length(), f.denominator.bit_length()) for f in parts)


class _Unread(Exception):
    """A parameter that has to be read before the one that names it can be."""

    def __init__(self, name: str):
        super().__init__(name)
        self.name = name


def _nesting(toks, path: str) -> None:
    """Refuse an expression that holds more than ``MAX_NESTING`` levels open at once.

    The parser descends once per open parenthesis and once per prefix sign, so this is its depth,
    counted on the tokens before it starts: an open parenthesis is a level until it is closed, and
    a sign that stands where a value is expected is one until that value ends."""
    held, signs, opened, value_before = 0, 0, [], False
    for kind, tok in toks:
        if tok == "(" and kind == "op":
            opened.append(signs + 1)
            held, signs, value_before = held + signs + 1, 0, False
        elif tok == ")" and kind == "op":
            held, signs, value_before = held - (opened.pop() if opened else 0), 0, True
        elif kind == "op" and tok in "+-" and not value_before:
            signs += 1
        elif kind == "op":                              # a binary operator: the signs before its left side are done
            signs, value_before = 0, False
        else:
            signs, value_before = 0, True               # a number or a name ends its own run of signs
            continue
        if held + signs > MAX_NESTING:
            raise GeometryError(f"{path}: the expression nests more than {MAX_NESTING} levels of parentheses and "
                                "signs", path=path, code="E-DOMAIN")


def _tokens(text: str, path: str):
    pos, out = 0, []
    text = text.rstrip()
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m:
            raise GeometryError(f"{path}: cannot read {_shown(text[pos:].strip())} in expression {_shown(text)}; "
                                "allowed are decimal numbers, parameter names, + - * / and parentheses")
        pos = m.end()
        kind = m.lastgroup
        out.append((kind, m.group(kind)))
    return out


class _Evaluator:
    """Evaluates parameter expressions exactly.

    Length values are exact picometres. A length parameter's value is a quantity string (on the
    pm grid) or an expression of other parameters; a literal that is added to a length is read
    in the component's length unit (``ppu``, grid points per unit), and has no unit at geometry
    level, outside every component."""

    def __init__(self, parameters: dict):
        self.raw = parameters
        self.values: dict[str, tuple[Fraction, str]] = {}
        self.active: list[str] = []
        self.ppu = None
        self.diagnostics: list = []
        self.work = 0                                   # bits of operands so far (MAX_EXACT_WORK)

    def parameter(self, name: str, path: str) -> tuple[Fraction, str]:
        """The value and kind of parameter ``name``, read if it has not been.

        A parameter another one names is not read by descending into its expression: the reading
        under way is left (``_Unread``) and a loop reads the named one first, then starts the
        waiting one again. So the depth of the parser is that of one expression, whatever the
        length of a chain of parameters and whatever the order of their keys.

        When a waiting parameter is first left, the loop also reads, on trial, the parameters its
        expressions name after the one it waits for, so that one naming thousands of others is
        started again once, not once for each. A trial reading that fails is dropped: that name is
        read again, and its refusal raised, only when the evaluation reaches it. So which refusal
        is reported, and the order in which values and notes are recorded, are those of reading
        each name when the evaluation reaches it."""
        if self._ready(name):
            return self.values[name]
        if name not in self.raw:
            if is_unit_symbol(name):
                raise _unit_in_expression(path, name)
            raise GeometryError(f"{path}: unknown parameter {name!r}", path=path, code="E-KEY-UNKNOWN")
        if self.active:
            raise _Unread(name)                         # named by the parameter being read: its loop reads it
        # a frame is [name, index of the frame waiting for it, notes recorded before a trial reading or None,
        # started]. A frame that has started (its reading was left for a name) waits for every frame above
        # it, and the frames not yet started are trial readings queued beside the one it waits for: so the
        # started frames are the chain of names waiting for the top one.
        frames = [[name, -1, None, False]]
        waiting: set[str] = set()                       # names of the started frames
        self.active.append(name)
        fetched, failed = set(), set()

        def drop(i):
            for frame in frames[i:]:
                if frame[3]:
                    waiting.discard(frame[0])
            del frames[i:]

        try:
            while frames:
                top = frames[-1][0]
                if self._ready(top):                    # a trial frame read since, by another path
                    drop(len(frames) - 1)
                    continue
                noted = len(self.diagnostics)
                try:
                    try:
                        self._read(top)
                    except _Unread as wanted:
                        del self.diagnostics[noted:]    # the waiting parameter is read again from its start
                        if wanted.name in waiting or wanted.name == top:
                            self._cycle(self._chain(frames), wanted.name)
                        frames[-1][3] = True
                        waiting.add(top)
                        below = len(frames) - 1
                        if top not in fetched:
                            fetched.add(top)
                            later = list(dict.fromkeys(n for n in self._names(top) if n != wanted.name))
                            for n in reversed(later):
                                if n not in failed and n not in waiting and not self._ready(n):
                                    frames.append([n, below, len(self.diagnostics), False])
                        frames.append([wanted.name, below, None, False])
                    else:
                        drop(len(frames) - 1)
                except GeometryError:
                    trial = next((i for i in range(len(frames) - 1, -1, -1) if frames[i][2] is not None), None)
                    if trial is None:
                        raise
                    failed.add(frames[trial][0])
                    del self.diagnostics[frames[trial][2]:]
                    drop(trial)
        finally:
            self.active.clear()
        return self.values[name]

    def _ready(self, name: str) -> bool:
        """True when ``name`` has its value."""
        return name in self.values

    @staticmethod
    def _chain(frames) -> list[str]:
        """The names waiting for the top frame, from the first parameter asked for to the top."""
        out, i = [], len(frames) - 1
        while i >= 0:
            out.append(frames[i][0])
            i = frames[i][1]
        return out[::-1]

    @staticmethod
    def _cycle(chain: list[str], name: str):
        cycle = " -> ".join(chain[chain.index(name):] + [name])
        raise GeometryError(f"geometry.parameters.{name}: cycle {cycle}", path=f"geometry.parameters.{name}")

    def _names(self, name: str):
        """The parameters ``name``'s value and range name, in the order they are evaluated, up to the
        first name that is not a parameter."""
        spec = self.raw[name]
        if not isinstance(spec, dict):
            return
        rng = spec.get("range")
        for raw in [spec.get("value")] + (list(rng) if isinstance(rng, list) else []):
            if not isinstance(raw, str) or qty.is_quantity_text(raw):
                continue
            for m in _TOKEN.finditer(raw):
                if m.lastgroup == "name":
                    if m.group("name") not in self.raw:
                        return
                    yield m.group("name")

    def _charge(self, left, right):
        """Count an operation's operands against MAX_EXACT_WORK, before it is done."""
        self.work += _bits(left) + _bits(right)
        if self.work > MAX_EXACT_WORK:
            raise GeometryError(f"{self._path}: the geometry's expressions need more exact arithmetic than this reader "
                                f"does for one document ({MAX_EXACT_WORK:,} bits of operands)", path=self._path,
                                code="E-DOMAIN")

    def _sized(self, result):
        """An operation's result, or E-DOMAIN when it is wider than MAX_EXACT_BITS."""
        if _widest(result) > MAX_EXACT_BITS:
            raise GeometryError(f"{self._path}: a value inside {_shown(self._text)} needs more than {MAX_EXACT_BITS:,} "
                                "bits in its numerator or denominator; the reader computes exactly and stops there",
                                path=self._path, code="E-DOMAIN")
        return result

    def _read(self, name: str) -> None:
        spec = self.raw[name]
        kind = spec.get("kind", "length")
        saved, self.ppu = self.ppu, None                 # parameters are read outside every component
        try:
            path = f"geometry.parameters.{name}"
            value, vkind, grid = self.parameter_value(spec["value"], f"{path}.value", kind)
            if vkind not in (_LITERAL, kind):
                raise GeometryError(f"{path}: value is a {vkind}, the parameter is a {kind}",
                                    path=f"{path}.value", code="E-EXPRESSION-KIND")
            lo_hi = spec.get("range")
            if lo_hi is not None:
                lower, _, lower_grid = self.parameter_value(lo_hi[0], f"{path}.range[0]", kind)
                upper, _, upper_grid = self.parameter_value(lo_hi[1], f"{path}.range[1]", kind)
                if not lower <= value <= upper:
                    shown = _range_text(spec["value"], value, grid, kind, path, "value")
                    lo = _range_text(lo_hi[0], lower, lower_grid, kind, path, "range[0]")
                    hi = _range_text(lo_hi[1], upper, upper_grid, kind, path, "range[1]")
                    raise GeometryError(f"{path}.value: value {shown} is outside its range [{lo}, {hi}]",
                                        path=f"{path}.value", code="E-DOMAIN")
        finally:
            self.ppu = saved
        self.values[name] = (value, kind)

    def parameter_value(self, raw, path: str, kind: str) -> tuple[Fraction, str, qty.GridLength | None]:
        """Read a parameter value or range bound, keeping a literal length's grid reading for diagnostics."""
        if isinstance(raw, str) and qty.is_quantity_text(raw):
            if kind != "length":
                raise GeometryError(f"{path}: a {kind} parameter is a bare number or an expression, not "
                                    f"{_shown(raw)}", path=path, code="E-VALUE-FORM")
            grid = qty.length_to_pm(raw, path=path)
            if grid.error is not None:
                raise GeometryError(f"{path}: {grid.error.message}", path=path, code=grid.error.code)
            self.diagnostics.extend(grid.diagnostics)
            return Fraction(grid.picometres), "length", grid
        value, vkind = self.value(raw, path)
        if kind == "length" and vkind == _LITERAL:
            raise GeometryError(f"{path}: a length parameter carries its unit, such as \"0.5 um\"; "
                                f"{_shown(raw)} has none", path=path, code="E-UNIT-MISSING")
        return value, vkind, None

    def value(self, raw, path: str) -> tuple[Fraction, str]:
        if isinstance(raw, str):
            if qty.is_quantity_text(raw):
                raise GeometryError(f"{path}: {_shown(raw)}: a shape number is bare, read in its component's "
                                    "length_unit; give a tagged length to a parameter and use its name",
                                    path=path, code="E-VALUE-FORM")
            return self.expression(raw, path)
        return _number(raw, path), _LITERAL

    def expression(self, text: str, path: str) -> tuple[Fraction, str]:
        toks = _tokens(text, path)
        if not toks:
            raise GeometryError(f"{path}: empty expression")
        for kind, tok in toks:
            if kind == "name" and tok not in self.raw and is_unit_symbol(tok):
                raise _unit_in_expression(path, tok)
        _nesting(toks, path)
        self._toks, self._i, self._path, self._text = toks, 0, path, text
        result = self._sum()
        if self._i != len(toks):
            raise GeometryError(f"{path}: unexpected {_shown(toks[self._i][1])} in expression {_shown(text)}")
        return result

    def _peek(self):
        return self._toks[self._i] if self._i < len(self._toks) else (None, None)

    def _sum(self):
        left = self._product()
        while self._peek()[1] in ("+", "-"):
            op = self._toks[self._i][1]
            self._i += 1
            right = self._product()
            kind = _add_kind(left[1], right[1], self._path, op)
            if kind == "length" and _LITERAL in (left[1], right[1]):
                left, right = (self._scaled(x) for x in (left, right))
            self._charge(left[0], right[0])
            left = (self._sized(left[0] + right[0] if op == "+" else left[0] - right[0]), kind)
        return left

    def _scaled(self, operand):
        """A literal added to a length, read in the component's unit."""
        value, kind = operand
        if kind != _LITERAL:
            return operand
        if self.ppu is None:
            raise GeometryError(f"{self._path}: a bare number added to a length has no unit outside a component; "
                                "write it as a parameter with its unit", path=self._path, code="E-UNIT-MISSING")
        self._charge(value, self.ppu)
        return self._sized(value * self.ppu), "length"

    def _product(self):
        left = self._unary()
        while self._peek()[1] in ("*", "/"):
            op = self._toks[self._i][1]
            self._i += 1
            right = self._unary()
            if op == "*":
                kind = _mul_kind(left[1], right[1], self._path)
                self._charge(left[0], right[0])
                left = (self._sized(left[0] * right[0]), kind)
            else:
                if right[0] == 0:
                    raise GeometryError(f"{self._path}: division by zero in {_shown(self._text)}")
                kind = _div_kind(left[1], right[1], self._path)
                self._charge(left[0], right[0])
                left = (self._sized(left[0] / right[0]), kind)
        return left

    def _unary(self):
        if self._peek()[1] == "-":
            self._i += 1
            value, kind = self._unary()
            return -value, kind
        if self._peek()[1] == "+":
            self._i += 1
            return self._unary()
        return self._atom()

    def _atom(self):
        kind, tok = self._peek()
        if kind is None:
            raise GeometryError(f"{self._path}: expression {_shown(self._text)} ends early")
        self._i += 1
        if kind == "num":
            # _TOKEN's \d takes any decimal digit (Fraction read "١٢٠" as 120): the same digits in ASCII
            ascii_tok = "".join(str(int(c)) if c.isdecimal() else c for c in tok)
            return _bounded(_exact(ascii_tok, self._path), self._text, self._path), _LITERAL
        if kind == "name":
            saved = (self._toks, self._i, self._path, self._text)
            value = self.parameter(tok, self._path)
            self._toks, self._i, self._path, self._text = saved
            return value
        if tok == "(":
            value = self._sum()
            if self._peek()[1] != ")":
                raise GeometryError(f"{self._path}: missing ')' in {_shown(self._text)}")
            self._i += 1
            return value
        raise GeometryError(f"{self._path}: unexpected {_shown(tok)} in expression {_shown(self._text)}")


#: characters of request text a refusal repeats
SHOWN = 40


def _shown(raw) -> str:
    """Request text or a number as a refusal shows it, never a Python repr: text in double quotes, a number
    by the quantity reader's display text (an oversized int by its size). Longer than SHOWN characters, its
    first SHOWN then the length: ``"0.1111…" (320,002 characters)``."""
    if isinstance(raw, str):
        text = raw
    else:
        try:
            text = qty._bare_number(raw)[1]
        except TypeError:
            text = str(raw)
    if len(text) <= SHOWN:
        return f'"{text}"' if isinstance(raw, str) else text
    cut = f'"{text[:SHOWN]}…"' if isinstance(raw, str) else f"{text[:SHOWN]}…"
    return f"{cut} ({len(text):,} characters)"


def _unit_in_expression(path: str, name: str) -> GeometryError:
    return GeometryError(f"{path}: {name!r} is a unit; an expression holds bare numbers in the component's "
                         "length_unit and parameter names: declare a parameter with the tagged value",
                         path=path, code="E-EXPRESSION-KIND")


def _add_kind(a: str, b: str, path: str, op: str) -> str:
    if a == _LITERAL:
        return b
    if b == _LITERAL or a == b:
        return a
    raise GeometryError(f"{path}: {a} {op} {b} mixes kinds")


def _mul_kind(a: str, b: str, path: str) -> str:
    kinds = {a, b} - {_LITERAL, "ratio"}
    if a == b == "length":
        raise GeometryError(f"{path}: length * length is not a length")
    return "length" if kinds else ("ratio" if "ratio" in (a, b) else _LITERAL)


def _div_kind(a: str, b: str, path: str) -> str:
    if b == "length":
        if a == "length":
            return "ratio"
        raise GeometryError(f"{path}: dividing by a length gives an inverse length")
    if a == "length":
        return "length"
    return "ratio" if "ratio" in (a, b) else _LITERAL


# --------------------------------------------------------------------------- parsing

class _Reader:
    """Reads lengths of one format 0.3 document; ``evaluator`` evaluates its parameters (the
    design velocity pass, ``simcase.geometry_velocity``, passes one that also carries
    derivatives). ``ppu`` is set per component as each is read."""

    def __init__(self, doc: dict, evaluator=None):
        g = doc.get("geometry")
        if not isinstance(g, dict):
            raise GeometryError("geometry: expected an object", path="geometry", code="E-VALUE-FORM")
        if g.get("version") != 1:
            raise GeometryError("geometry.version: this reader takes version 1; a block without "
                                "version is the flat form (see from_flat)", path="geometry.version")
        self.pm_values: dict[str, int] = {}
        self.diagnostics: list = []
        for key in ("length_unit", "depth"):
            if key in g:
                raise GeometryError(f"geometry.{key}: a version 1 block gives {key} on each component "
                                    f"(geometry.components.<c>.{key})", path=f"geometry.{key}",
                                    code="E-KEY-UNKNOWN")
        _keys(g, {"version", "components"}, {"parameters"}, "geometry")
        self.ppu, self.unit = None, None
        params = g.get("parameters", {})
        if not isinstance(params, dict):
            raise GeometryError("geometry.parameters: expected an object", path="geometry.parameters",
                                code="E-VALUE-FORM")
        for name, spec in params.items():
            path = f"geometry.parameters.{name}"
            if not PARAM_RE.match(name):
                raise GeometryError(f"{path}: a parameter name matches [A-Za-z_][A-Za-z0-9_]*", path=path,
                                    code="E-ID-CLASH")
            if is_unit_symbol(name):
                raise GeometryError(f"{path}: {name!r} is a unit symbol; a parameter name that reads as a unit "
                                    "would make expressions ambiguous, so rename it", path=path, code="E-ID-CLASH")
            if not isinstance(spec, dict):
                raise GeometryError(f"{path}: expected {{\"value\": ..., \"kind\": ..., \"range\": ...}}")
            _keys(spec, {"value"}, {"kind", "range"}, path)
            kind = spec.get("kind", "length")
            if kind in ("angle", "count"):
                raise GeometryError(f"{path}.kind: {kind!r} is reserved for a later version")
            if kind not in ("length", "ratio"):
                raise GeometryError(f"{path}.kind: expected 'length' or 'ratio'")
            if "range" in spec and (not isinstance(spec["range"], list) or len(spec["range"]) != 2):
                raise GeometryError(f"{path}.range: expected [lo, hi]")
        self.ev = (evaluator or _Evaluator)(params)
        for name in params:
            self.ev.parameter(name, f"geometry.parameters.{name}")
        self.roundings: list[Rounding] = []

    def set_component(self, unit, ppu) -> None:
        """Read the next component's numbers in ``unit`` (``ppu`` grid points each)."""
        self.unit, self.ppu = unit, ppu
        self.ev.ppu = ppu

    def exact_pm(self, value, kind: str, path: str):
        """The exact pm value of an evaluated length field."""
        if kind == "ratio":
            raise GeometryError(f"{path}: expected a length, the expression is a ratio", path=path,
                                code="E-EXPRESSION-KIND")
        if kind == "length":
            return value                       # parameters and their expressions are pm already
        return value * self.ppu

    def length(self, raw, path: str) -> int:
        """A length field as an integer pm count, rounded at most once with a report."""
        value, kind = self.ev.value(raw, path)
        exact = self.exact_pm(value, kind, path)
        return self.on_grid(exact, raw, path)

    def on_grid(self, exact, raw, path: str) -> int:
        k = round(exact)                       # Fraction rounds half to even
        if k != exact:
            self.roundings.append(Rounding(path, raw if isinstance(raw, str) else repr(raw), Fraction(k) - exact))
            self.diagnostics.append(_rounding(path, raw, self.unit, exact, k))
        if abs(k) >= GRID_LIMIT:
            raise GeometryError(f"{path}: {_shown(raw)} is outside the grid range |k| < 2^63 pm", path=path,
                                code="E-DOMAIN")
        self.pm_values[path] = k
        return k

    def element_size(self, raw, path: str, quantity: str = "element_size") -> int:
        """An element size, a quantity string (or an annotated one), on the pm grid. ``quantity`` names
        another positive length of the registry (``refinement_distance``)."""
        accept = {}
        if isinstance(raw, dict) and "value" in raw:
            accept = raw.get("accept") or {}
            path, raw = f"{path}.value", raw["value"]
        if not isinstance(raw, (str, int, float, Decimal)) or isinstance(raw, bool):
            raise GeometryError(f"{path}: an element size is a quantity string such as \"0.5 um\"", path=path,
                                code="E-VALUE-FORM")
        c = qty.convert(raw, quantity, path=path)
        if c.error is not None:
            raise GeometryError(f"{path}: {c.error.message}", path=path, code=c.error.code)
        for d in c.diagnostics:
            self.diagnostics.append(d if d.code not in accept else
                                    Diagnostic(d.code, d.path, d.message, d.fix, d.suggestions, str(accept[d.code])))
        grid = qty.length_to_pm(raw, path=path)
        if grid.error is not None:               # beyond the int64 grid: convert() takes any finite length
            raise GeometryError(f"{path}: {_cut(raw, grid.error.message)}", path=path, code=grid.error.code)
        self.diagnostics.extend(grid.diagnostics)
        if abs(grid.picometres) >= GRID_LIMIT:
            raise GeometryError(f"{path}: {_shown(raw)} is outside the grid range |k| < 2^63 pm", path=path,
                                code="E-DOMAIN")
        self.pm_values[path] = grid.picometres
        return grid.picometres

    def point(self, raw, path: str) -> tuple[int, int]:
        if not isinstance(raw, list) or len(raw) != 2:
            raise GeometryError(f"{path}: expected [x, y]", path=path, code="E-VALUE-FORM")
        return self.length(raw[0], f"{path}[0]"), self.length(raw[1], f"{path}[1]")


def size_on_grid(start, size, terms=0) -> int:
    """The pm count of a width or height whose near side is at ``start`` (both exact, in pm): the far side is ``start + size``, rounded
    once. Each rounded on its own, two shapes that end at the same place could end 1 pm apart, and a mesher then
    fills a strip of 1 pm. With both on the grid it is ``size``."""
    start, size = Fraction(start), Fraction(size)
    return round_once(start + size, max(terms, abs(start) + abs(size))) - round_once(start, terms)


def round_once(exact, terms=0) -> int:
    """The pm count of a flat block's number, half to even. ``terms``: the size (pm) of the numbers it may be computed from.
    A wall that lies just between two counts goes to the even one, but a ``w`` computed as ``b - a`` in doubles ends beside the
    wall by the rounding of doubles, and may go to the other. So a number that misses a half by no more than that is a half."""
    exact = Fraction(exact)
    half = exact.__floor__() + Fraction(1, 2)
    # 8 roundings of a double (``geometry.WELD``), and well short of a number on the grid, which is 1/2 away and has a rounding of its own
    within = min(Fraction(8, 2 ** 52) * max(abs(exact), Fraction(terms)), Fraction(1, 32))
    return round(half if abs(exact - half) <= within else exact)


def _cut(raw, message: str) -> str:
    """``message``, physmat's words that open with the quoted input, with an input of more than
    ``SHOWN`` characters cut to its first ``SHOWN`` and its length."""
    shown = f'"{raw}"'
    if not isinstance(raw, str) or len(raw) <= SHOWN or not message.startswith(shown):
        return message
    return f'"{raw[:SHOWN]}"… ({len(raw)} characters)' + message[len(shown):]


def _rounding(path: str, raw, unit, exact, k) -> Diagnostic:
    """I-PM-ROUNDING (below 1e-3 pm) or W-PM-ROUNDING for a format 0.3 shape number."""
    shift = Fraction(k) - Fraction(exact)
    code = "I-PM-ROUNDING" if abs(shift) < Fraction(1, 1000) else "W-PM-ROUNDING"
    written = raw if isinstance(raw, str) else str(raw)
    return Diagnostic(code, path, f"{written} ({unit}) is {float(exact):.17g} pm; it is stored as {k} pm, a shift of "
                                  f"{float(shift):.3g} pm.")


def _keys(obj: dict, required: set, optional: set, path: str, reserved: set = frozenset()) -> None:
    missing = required - set(obj)
    if missing:
        first = sorted(missing)[0]
        raise GeometryError(f"{path}: missing {sorted(missing)}", path=f"{path}.{first}", code="E-KEY-MISSING")
    for k in obj:
        if k in reserved:
            raise GeometryError(f"{path}.{k}: reserved for a later version", path=f"{path}.{k}")
        if k not in required and k not in optional:
            raise GeometryError(f"{path}: unknown key {_shown(k)}", path=f"{path}.{k}", code="E-KEY-UNKNOWN")


def parse(doc: dict) -> GeometryModel:
    """Read the version 1 ``geometry`` block of a format 0.3 document, or of a multiphysics
    document (whose physics share that block). A document of another format is refused by name
    (``E-FORMAT`` at ``openphysics``, as ``Document.from_dict`` refuses it; units batch C11a)."""
    from .multiphysics import ENVELOPE
    from .resolve import format_refusal
    multi = isinstance(doc, dict) and doc.get("openphysics") == ENVELOPE
    refusal = format_refusal(doc) if isinstance(doc, dict) and not multi else None
    if refusal is not None:
        raise GeometryError(refusal.message, path=refusal.path, code=refusal.code)
    return _parse(_Reader(doc), doc)


def _parse(r: _Reader, doc: dict) -> GeometryModel:
    comps = doc["geometry"]["components"]
    if not isinstance(comps, dict) or not comps:
        raise GeometryError("geometry.components: expected a non-empty object", path="geometry.components",
                            code="E-VALUE-FORM")
    components = {}
    for cname, c in comps.items():
        components[cname] = _component(r, cname, c)
    for cname, comp in components.items():
        for f in comp.features:
            if f.type == "layers":
                _check_footprints(cname, f, comp, components)
                for lay in f.data["layers"]:
                    if "footprint" in lay:
                        comp.footprints[lay["footprint"]] = components[lay["footprint"]]
    if "physics" in doc:
        from . import matched_layer
        matched_layer.attach(r, doc, components)
    return GeometryModel(dict(r.ev.values), components, r.roundings, "0.3", dict(r.pm_values),
                         list(r.ev.diagnostics) + list(r.diagnostics))


def _component(r: _Reader, cname: str, c: dict) -> Component:
    path = f"geometry.components.{cname}"
    if not ID_RE.match(cname):
        raise GeometryError(f"{path}: a component name matches [A-Za-z_][A-Za-z0-9_-]{{0,63}}", path=path,
                            code="E-ID-CLASH")
    if not isinstance(c, dict):
        raise GeometryError(f"{path}: expected an object", path=path, code="E-VALUE-FORM")
    _keys(c, {"dimension", "domain", "length_unit"}, {"background", "features", "finalize", "selections",
                                                      "boundary_tags", "depth", "accept"}, path,
          reserved={"periodic"})
    dim = c["dimension"]
    if not isinstance(dim, str) or dim not in _DOMAIN_KEYS:
        raise GeometryError(f"{path}.dimension: expected '2d', 'axisymmetric' or '3d'", path=f"{path}.dimension",
                            code="E-VALUE-FORM")
    depth = depth_written = None
    r.set_component(*pm_per_length_unit(c["length_unit"], f"{path}.length_unit"))
    if dim == "2d" and "depth" not in c:
        raise GeometryError(f"{path}.depth: a 2d component gives its depth, a length or null (per metre of "
                            "depth)", path=f"{path}.depth", code="E-KEY-MISSING")
    if dim != "2d" and "depth" in c:
        raise GeometryError(f"{path}.depth: an {dim} component has no depth", path=f"{path}.depth",
                            code="E-KEY-UNKNOWN")
    if dim == "2d":
        depth_written = c["depth"]
        depth = _depth(depth_written, f"{path}.depth")
    dkeys = _DOMAIN_KEYS[dim]
    if not isinstance(c["domain"], dict):
        raise GeometryError(f"{path}.domain: expected an object")
    _keys(c["domain"], set(dkeys), set(), f"{path}.domain")
    domain = {k: r.length(c["domain"][k], f"{path}.domain.{k}") for k in dkeys}
    for a in "xyz"[: len(dkeys) // 2]:
        if not domain[f"{a}min"] < domain[f"{a}max"]:
            raise GeometryError(f"{path}.domain: {a}min must be below {a}max")
    if dim == "axisymmetric" and domain["xmin"] < 0:
        raise GeometryError(f"{path}.domain.xmin: an axisymmetric component needs r = x >= 0")
    finalize = c.get("finalize", "later_wins")
    if finalize not in ("later_wins", "imprint"):
        raise GeometryError(f"{path}.finalize: expected 'later_wins' or 'imprint'")
    if finalize == "imprint" and dim == "3d":
        raise GeometryError(f"{path}.finalize: 3D imprint is reserved for a later version")
    bg_raw = c.get("background", {})
    if not isinstance(bg_raw, dict):
        raise GeometryError(f"{path}.background: expected an object", path=f"{path}.background",
                            code="E-VALUE-FORM")
    _keys(bg_raw, set(), {"material", "element_size"}, f"{path}.background")
    background = {}
    if "material" in bg_raw:
        _material(bg_raw["material"], f"{path}.background.material")
        background["material"] = bg_raw["material"]
    if "element_size" in bg_raw:
        background["mesh_size"] = _positive(r.element_size(bg_raw["element_size"], f"{path}.background.element_size"),
                                            f"{path}.background.element_size")
    raw_features = c.get("features", [])
    if not isinstance(raw_features, list):
        raise GeometryError(f"{path}.features: expected a list")
    if raw_features and "material" not in background:
        raise GeometryError(f"{path}.background: a component with features needs a background material "
                            "(a name, or null for void)")
    features = [_feature(r, dim, f, f"{path}.features[{i}]", i) for i, f in enumerate(raw_features)]
    _check_names(features, path)
    comp = Component(cname, dim, domain, background, features, finalize, {}, [], r.unit, r.ppu, depth, depth_written)
    comp.selections = _selections(c.get("selections", {}), comp, f"{path}.selections")
    comp.boundary_tags = _boundary_tags(c.get("boundary_tags", []), comp, f"{path}.boundary_tags")
    for name in set(comp.selections) & {e["tag"] for e in comp.boundary_tags}:
        raise GeometryError(f"{path}.selections.{name}: a selection may not share a mesh tag's name")
    _check_small_features(comp, path)
    if dim == "3d" and len(features) == 1 and features[0].type == "layers":
        r.diagnostics.extend(_clipped_notes(comp, path))
    elif dim == "3d":
        r.diagnostics.extend(_clipped_boxes(comp, path))
    return comp


def _clipped_boxes(comp: "Component", path: str) -> list:
    """I-SHAPE-CLIPPED: each box of a 3d component that reaches outside the domain, which cuts it or leaves it out."""
    out, d = [], comp.domain
    for i, f in enumerate(comp.features):
        if f.type != "box" or f.material is None:                 # a void may well be drawn larger than the body
            continue
        beyond = [a for a in "xyz" if f.data[a + "min"] < d[a + "min"] or f.data[a + "max"] > d[a + "max"]]
        if beyond:
            gone = any(f.data[a + "min"] >= d[a + "max"] or f.data[a + "max"] <= d[a + "min"] for a in beyond)
            where = " and ".join(f"{a} = {_in_unit(comp, f.data[a + 'min'], f.data[a + 'max'])}, the domain {a} = "
                                 f"{_in_unit(comp, d[a + 'min'], d[a + 'max'])}" for a in beyond)
            out.append(Diagnostic("I-SHAPE-CLIPPED", f"{path}.features[{i}]",
                                  f"box {f.name!r} reaches outside the domain, which {'leaves it out' if gone else 'cuts it'}: it has "
                                  f"{where}. Make the domain as large as the body" + _held_behind(f, d)))
    return out


def _clipped_notes(comp: "Component", path: str) -> list:
    """I-LAYER-CLIPPED: each layer of a lone stack that the domain cuts or leaves out."""
    f, d = comp.features[0], comp.domain
    kept = {id(lay): b - a for a, b, lay in clipped_layers(comp)[0]}
    out, z = [], f.data["z0"]
    for i, lay in enumerate(f.data["layers"]):
        top, left = z + lay["thickness"], kept.get(id(lay), 0)
        if left < lay["thickness"]:
            did = f"is cut to {_in_unit(comp, left)}" if left else "is left out"
            out.append(Diagnostic("I-LAYER-CLIPPED", f"{path}.features[0].layers[{i}]",
                                  f"layer {lay.get('name') or i!r} (z = {_in_unit(comp, z, top)}) {did}: the domain is z = "
                                  f"{_in_unit(comp, d['zmin'], d['zmax'])}."))
        z = top
    return out


def _held_behind(f, d) -> str:
    """What becomes of a condition on a face of box ``f`` that lies on a side of the domain ``d`` with the box outside of it."""
    faces = [f"{a}{side}" for a in "xyz" for side, at, own in (("0", "max", "min"), ("1", "min", "max")) if f.data[a + own] == d[a + at]]
    flush = all(f.data[a + "min"] < d[a + "max"] and f.data[a + "max"] > d[a + "min"] for a in "xyz" if a not in {n[0] for n in faces})
    if len(faces) != 1 or not flush:                       # on two sides only a line of the domain is touched
        return ""
    return f". A condition on {f.name + '.' + faces[0]!r} holds the body behind it, on the domain's side, not the box"


def _in_unit(comp: "Component", *lengths) -> str:
    """Lengths in pm as a sentence shows them, in the component's unit, to the pm: ``0 to 4.999997 mm``."""
    return " to ".join(f"{comp.to_unit(k):.15g}" for k in lengths) + f" {comp.length_unit}"


def _depth(raw, path: str):
    """Format 0.3: a 2d component's depth in metres, or None (per metre of depth)."""
    if raw is None:
        return None
    if isinstance(raw, dict) and "value" in raw:
        raw, path = raw["value"], f"{path}.value"
    if not isinstance(raw, (str, int, float, Decimal)) or isinstance(raw, bool):
        raise GeometryError(f"{path}: a depth is a quantity string such as \"40 mm\", or null", path=path,
                            code="E-VALUE-FORM")
    c = qty.convert(raw, "depth", path=path)
    if c.error is not None:
        raise GeometryError(f"{path}: {c.error.message}", path=path, code=c.error.code)
    return c.value


def _material(value, path: str) -> None:
    if value is not None and (not isinstance(value, str) or not value):
        raise GeometryError(f"{path}: expected a material name or null", path=path, code="E-VALUE-FORM")


def _positive(k: int, path: str) -> int:
    if k <= 0:
        raise GeometryError(f"{path}: must be positive", path=path, code="E-DOMAIN")
    return k


def written(value) -> str:
    """A document value as the document writes it (its JSON text), for a refusal's words.

    Never raises: a value only the Python API can hold and that has no JSON text (a key that is not a
    string, a value that holds itself, one nested too deep) is shown as Python prints it."""
    try:
        return json.dumps(value, ensure_ascii=False, default=repr)
    except Exception:                   # no JSON text, or a member whose own repr fails
        try:
            return repr(value)
        except Exception:               # a repr that itself fails must not replace the refusal
            return f"<{type(value).__name__}>"



def _feature(r: _Reader, dim: str, f: dict, path: str, index: int) -> Feature:
    if not isinstance(f, dict):
        raise GeometryError(f"{path}: expected an object")
    t = f.get("type")
    if isinstance(t, str) and t in _RESERVED_TYPES:
        raise GeometryError(f"{path}.type: {t!r} is reserved for a later version")
    table = _FIELDS_3D if dim == "3d" else _FIELDS_2D
    if not isinstance(t, str) or t not in table:
        shown = written(t) if t is not None and not isinstance(t, str) else repr(t)    # a list or object as written
        raise GeometryError(f"{path}.type: {shown} is not a {dim} feature; expected one of {sorted(table)}")
    required, optional = table[t]
    common = _COMMON - ({"material"} if t in ("segment", "layers") else set())
    _keys(f, required | {"name", "type"}, optional | common, path, reserved=_RESERVED_FEATURE_KEYS)
    if f.get("axis", "z") != "z":
        raise GeometryError(f"{path}.axis: only 'z' is defined; other axes are reserved")
    name = f["name"]
    if not isinstance(name, str) or not name:
        raise GeometryError(f"{path}.name: expected a non-empty string")
    if name == "background":
        raise GeometryError(f"{path}.name: 'background' is reserved")
    fid = f.get("id")
    if fid is None:
        if not ID_RE.match(name) or name.lower() in RESERVED_IDS:
            raise GeometryError(f"{path}: name {name!r} cannot serve as an id; give the feature an 'id'")
        fid = name
    elif not isinstance(fid, str) or not ID_RE.match(fid):
        raise GeometryError(f"{path}.id: an id matches [A-Za-z_][A-Za-z0-9_-]{{0,63}}")
    elif fid.lower() in RESERVED_IDS:
        raise GeometryError(f"{path}.id: {fid!r} is reserved")
    region = f.get("region", name)
    if not isinstance(region, str) or not region or region == "background":
        raise GeometryError(f"{path}.region: expected a region name other than 'background'")
    material = f.get("material", _MISSING)
    if t not in ("segment", "layers"):
        if material is _MISSING:
            raise GeometryError(f"{path}: needs 'material' (a name, or null for void)")
        _material(material, f"{path}.material")
    mesh_size = None
    if "element_size" in f:
        mesh_size = _positive(r.element_size(f["element_size"], f"{path}.element_size"), f"{path}.element_size")
    data = _feature_data(r, t, f, path)
    return Feature(fid, name, region, t, material, mesh_size, data)


def _feature_data(r: _Reader, t: str, f: dict, path: str) -> dict:
    L = lambda k: r.length(f[k], f"{path}.{k}")          # noqa: E731
    if t == "rect":
        d = {k: L(k) for k in ("x", "y", "w", "h")}
        _positive(d["w"], f"{path}.w"), _positive(d["h"], f"{path}.h")
        return d
    if t == "circle":
        d = {k: L(k) for k in ("cx", "cy", "r")}
        _positive(d["r"], f"{path}.r")
        return d
    if t == "trapezoid":
        d = {k: L(k) for k in ("cx", "y", "w", "h")}
        d["w_top"] = r.length(f["w_top"], f"{path}.w_top") if "w_top" in f else d["w"]
        for k in ("w", "h", "w_top"):
            _positive(d[k], f"{path}.{k}")
        return d
    if t in ("polygon", "segment"):
        pts = f["points"]
        need = 3 if t == "polygon" else 2
        if not isinstance(pts, list) or len(pts) < need:
            raise GeometryError(f"{path}.points: a {t} needs at least {need} points")
        points = [r.point(p, f"{path}.points[{i}]") for i, p in enumerate(pts)]
        if t == "polygon":
            _check_simple(points, f"{path}.points")
            edges = f.get("edges")
            if edges is not None:
                if (not isinstance(edges, list) or len(edges) != len(points)
                        or not all(isinstance(e, str) and PART_RE.match(e) for e in edges)
                        or len(set(edges)) != len(edges)):
                    raise GeometryError(f"{path}.edges: one distinct part name [A-Za-z0-9_-]+ per edge")
            return {"points": points, "edges": edges or [f"e{i + 1}" for i in range(len(points))]}
        return {"points": points}
    if t == "path":
        start = r.point(f["start"], f"{path}.start")
        segs = f["segments"]
        if not isinstance(segs, list) or not segs:
            raise GeometryError(f"{path}.segments: expected a non-empty list")
        out = []
        for i, s in enumerate(segs):
            sp = f"{path}.segments[{i}]"
            if not isinstance(s, dict):
                raise GeometryError(f"{sp}: expected {{\"line\": ...}} or {{\"arc\": ...}}")
            _keys(s, set(), {"line", "arc", "name"}, sp)
            if ("line" in s) == ("arc" in s):
                raise GeometryError(f"{sp}: give exactly one of 'line' and 'arc'")
            if "line" in s:
                out.append({"line": r.point(s["line"], f"{sp}.line"), "name": s.get("name")})
            else:
                a = s["arc"]
                if not isinstance(a, dict):
                    raise GeometryError(f"{sp}.arc: expected an object")
                _keys(a, {"center", "to", "ccw"}, set(), f"{sp}.arc")
                if not isinstance(a["ccw"], bool):
                    raise GeometryError(f"{sp}.arc.ccw: expected true or false")
                out.append({"arc": {"center": r.point(a["center"], f"{sp}.arc.center"),
                                    "to": r.point(a["to"], f"{sp}.arc.to"), "ccw": a["ccw"]},
                            "name": s.get("name")})
        return {"start": start, "segments": out}
    if t == "box":
        d = {k: L(k) for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")}
        for a in "xyz":
            if not d[f"{a}min"] < d[f"{a}max"]:
                raise GeometryError(f"{path}: {a}min must be below {a}max")
        return d
    if t == "cylinder":
        d = {k: L(k) for k in ("cx", "cy", "r", "zmin", "zmax")}
        _positive(d["r"], f"{path}.r")
        if not d["zmin"] < d["zmax"]:
            raise GeometryError(f"{path}: zmin must be below zmax")
        return d
    if t == "sphere":
        d = {k: L(k) for k in ("cx", "cy", "cz", "r")}
        _positive(d["r"], f"{path}.r")
        return d
    if t == "extrude":
        prof = f["profile"]
        if not isinstance(prof, dict) or prof.get("type") not in ("rect", "circle", "polygon", "trapezoid"):
            raise GeometryError(f"{path}.profile: expected one inline rect, circle, polygon or trapezoid")
        req, opt = _FIELDS_2D[prof["type"]]
        _keys(prof, req | {"type"}, opt, f"{path}.profile")
        d = {"profile": {"type": prof["type"], **_feature_data(r, prof["type"], prof, f"{path}.profile")},
             "zmin": L("zmin"), "zmax": L("zmax")}
        for i, e in enumerate(prof.get("edges") or []):            # a side must not be named like a cap (A4)
            if e in _CAP_PARTS:
                raise GeometryError(f"extrude {f.get('name')!r}: profile edge {i + 1} is named {e!r}, which is this "
                                    "extrude's cap name; choose another name", path=f"{path}.profile.edges[{i}]",
                                    code="E-VALUE-FORM")
        if not d["zmin"] < d["zmax"]:
            raise GeometryError(f"{path}: zmin must be below zmax")
        return d
    if t == "layers":
        layers = f["layers"]
        if not isinstance(layers, list) or not layers:
            raise GeometryError(f"{path}.layers: expected a non-empty list")
        out, seen = [], set()
        for i, lay in enumerate(layers):
            lp = f"{path}.layers[{i}]"
            if not isinstance(lay, dict):
                raise GeometryError(f"{lp}: expected an object")
            _keys(lay, {"name", "thickness"}, {"material", "footprint", "map", "region"}, lp,
                  reserved={"below", "above"})
            if not isinstance(lay["name"], str) or not PART_RE.match(lay["name"]) or lay["name"] in seen:
                raise GeometryError(f"{lp}.name: a distinct layer name [A-Za-z0-9_-]+")
            seen.add(lay["name"])
            if ("material" in lay) == ("footprint" in lay):
                raise GeometryError(f"{lp}: give exactly one of 'material' (a slab) and 'footprint'")
            if "map" in lay and "footprint" not in lay:
                raise GeometryError(f"{lp}.map: only a footprint layer has a map")
            entry = {"name": lay["name"], "thickness": _positive(r.length(lay["thickness"], f"{lp}.thickness"),
                                                                    f"{lp}.thickness")}
            if "material" in lay:
                _material(lay["material"], f"{lp}.material")
                entry["material"] = lay["material"]
                entry["region"] = lay.get("region")
            else:
                entry["footprint"] = lay["footprint"]
                entry["map"] = _layer_map(lay.get("map"), f"{lp}.map")
            out.append(entry)
        return {"z0": L("z0"), "layers": out}
    raise AssertionError(t)


def _layer_map(raw, path: str):
    if raw is None:
        return None
    if not isinstance(raw, dict):
        raise GeometryError(f"{path}: expected an object of footprint region -> material")
    out = {}
    for k, v in raw.items():
        if isinstance(v, dict):
            _keys(v, {"material"}, {"region"}, f"{path}.{k}")
            _material(v["material"], f"{path}.{k}.material")
            out[k] = (v["material"], v.get("region"))
        else:
            _material(v, f"{path}.{k}")
            out[k] = (v, None)
    return out


def _check_names(features: list[Feature], path: str) -> None:
    ids, names, region_material, name_of = set(), set(), {}, {}
    for f in features:
        if f.id.lower() in ids:
            raise GeometryError(f"{path}: id {f.id!r} is used twice (ids compare case-insensitively)")
        ids.add(f.id.lower())
        if f.name in names:
            raise GeometryError(f"{path}: feature name {f.name!r} is used twice")
        names.add(f.name)
        name_of[f.name] = f
    for f in features:
        if f.type in ("segment", "layers"):
            continue
        if f.region in region_material and region_material[f.region] != f.material:
            raise GeometryError(f"{path}: region {f.region!r} merges features with different materials")
        region_material[f.region] = f.material
        other = name_of.get(f.region)
        if other is not None and other.region != f.region:
            raise GeometryError(f"{path}: region {f.region!r} equals the name of feature {other.name!r}, "
                                "which is not in that region")


def _orient(a, b, c) -> int:
    v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (v > 0) - (v < 0)


def _on_segment(a, b, p) -> bool:
    return min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])


def _segments_meet(p, q, r, s) -> bool:
    d1, d2, d3, d4 = _orient(r, s, p), _orient(r, s, q), _orient(p, q, r), _orient(p, q, s)
    if d1 * d2 < 0 and d3 * d4 < 0:
        return True
    return ((d1 == 0 and _on_segment(r, s, p)) or (d2 == 0 and _on_segment(r, s, q))
            or (d3 == 0 and _on_segment(p, q, r)) or (d4 == 0 and _on_segment(p, q, s)))


def _check_simple(points: list, path: str) -> None:
    """Refuse repeated points, zero area and self-intersections, exactly on the grid."""
    n = len(points)
    if len(set(points)) != n:
        raise GeometryError(f"{path}: repeated point")
    area2 = sum(points[i][0] * points[(i + 1) % n][1] - points[(i + 1) % n][0] * points[i][1] for i in range(n))
    if area2 == 0:
        raise GeometryError(f"{path}: the polygon has zero area")
    for i in range(n):
        a, b = points[i], points[(i + 1) % n]
        for j in range(i + 1, n):
            if j == i or (j + 1) % n == i or j == (i + 1) % n:
                continue
            if _segments_meet(a, b, points[j], points[(j + 1) % n]):
                raise GeometryError(f"{path}: edges {i + 1} and {j + 1} intersect; a polygon must be simple")


def any_members(value, where: str):
    """The selections under ``any``: a list (a tuple is how Python writes one). Anything else is
    refused in words that start with ``where``; a string or an object would otherwise be walked
    character by character or key by key and read as selections by accident."""
    if isinstance(value, (list, tuple)):
        return value
    import json
    try:
        shown = json.dumps(value, ensure_ascii=False, default=repr)
    except Exception:                       # a value with no JSON text, or whose repr fails
        shown = f"<{type(value).__name__}>"
    raise GeometryError(f'{where}: under "any" expected a list of selections, got {shown}', code="E-VALUE-FORM")


def empty_members(comp, expr, kind: str, resolve, at: str = ""):
    """The members of every ``any`` of ``expr`` that match nothing, as ``(where it stands, the member)``.
    ``expr`` has been resolved as a ``kind`` ("region" or "boundary") without a refusal, and
    ``resolve(expr, kind)`` gives the set of a part of it. An ``any`` is searched also under ``any``, ``of``
    and ``between``; a member that names a selection is not opened, since that selection answers for its own
    members, and it may be empty when it is marked ``optional``."""
    if isinstance(expr, str):
        return
    (k, v), = expr.items()
    if k == "of":
        yield from empty_members(comp, v, "region", resolve, f"{at}.of")
    elif k == "between":
        for i, e in enumerate(v):
            if e != "exterior":
                yield from empty_members(comp, e, "region", resolve, f"{at}.between[{i}]")
    elif k == "any":
        for i, e in enumerate(v):
            inner = list(empty_members(comp, e, kind, resolve, f"{at}.any[{i}]"))
            yield from inner
            if inner or resolve(e, kind):
                continue
            named = comp.selections.get(e) if isinstance(e, str) else None
            if named is None or kind not in named or not named.get("optional", False):
                yield f"{at}.any[{i}]", e


def refuse_empty(comp, expr, kind: str, chosen, resolve, names, where: str, path: str | None = None,
                 optional: bool | None = False) -> list:
    """Refuse a resolved selector that matches nothing, whole or in one member of an ``any``: a misspelled part
    name is known only by that. ``optional`` is the selection's own flag, which allows both; None for a
    selector without one (``mesh.controls``), whose caller refuses the empty whole itself. ``names`` are the
    boundary names of the evaluated geometry, given by a call, and ``where`` opens the words. Returns what an
    ``optional`` allowed, as ``(path, words)``, for ``I-SELECTION-EMPTY``."""
    found = [(at[len(kind) + 2:], f"{path}{at}", member)
             for at, member in empty_members(comp, expr, kind, resolve, f".{kind}")]
    if optional:
        if not chosen:
            return [(path, f"{where} selects nothing{_known(comp, expr, names)}; \"optional\": true allows it")]
        return [(at, f"{where}: {short}, {written(member)}, selects nothing{_known(comp, member, names)}; "
                 '"optional": true allows it') for short, at, member in found]
    if found:
        short, at, member = found[0]
        raise GeometryError(f"{where}: {short}, {written(member)}, selects nothing{_known(comp, member, names)}. "
                            + _MAY_BE_ABSENT[optional is None], path=path and at, code="E-SELECTION-UNKNOWN")
    if not chosen and optional is not None:
        raise GeometryError(f"{where} selects nothing", path=path)
    return []


def empty_selection_notes(model) -> list:
    """I-SELECTION-EMPTY: each selection, boundary tag or member of an ``any`` that matches nothing and that
    ``"optional": true`` allows. Only a component that uses the flag is evaluated for it; one that is refused
    says so itself."""
    out = []
    for name, comp in model.components.items():
        if not any(sel.get("optional", False) for sel in [*comp.selections.values(),
                                                          *(e["select"] for e in comp.boundary_tags)]):
            continue
        if comp.dimension == "3d":
            from .geometry_engine3d import display_complex3d as evaluated
        else:
            from .geometry_engine import evaluate as evaluated
        try:
            absent = evaluated(model, name).absent
        except GeometryError:
            continue
        out += [Diagnostic("I-SELECTION-EMPTY", path, words) for path, words in absent]
    return out


#: how a document says that a member may match nothing, by whether the selector has no flag of its own
_MAY_BE_ABSENT = {False: 'If it may be absent, give the selection "optional": true',
                  True: 'If it may be absent, name it in the component\'s selections with "optional": true and list '
                        "that name"}


def _known(comp, member, names) -> str:
    """The names a dotted member could have meant, for its refusal."""
    if isinstance(member, dict):
        member = member.get("provenance", "")
    if not isinstance(member, str) or "." not in member:
        return ""
    head = member.split(".", 1)[0]
    own = sorted(n for n in names() if n.split(".", 1)[0] == head)
    if own:
        return f"; the names of {head!r} here are " + ", ".join(own[:12]) + (", ..." if len(own) > 12 else "")
    if head != "domain" and all(f.id != head for f in comp.features):
        return f"; {head!r} is not a feature id of the component"
    return f"; {head!r} has no boundary here"


def _expr_keys(expr, path: str):
    """Validate a selector expression's syntax and return the string names it mentions."""
    if isinstance(expr, str):
        return [expr]
    if not isinstance(expr, dict) or len(expr) != 1:
        raise GeometryError(f"{path}: a selector expression is a string or an object with one key")
    (k, v), = expr.items()
    if k in _RESERVED_SELECTOR_KEYS:
        raise GeometryError(f"{path}.{k}: reserved for a later version")
    if k not in _SELECTOR_KEYS:
        raise GeometryError(f"{path}: unknown selector key {k!r}")
    if k in ("feature", "provenance", "material"):
        if not isinstance(v, str):
            raise GeometryError(f"{path}.{k}: expected a string")
        return []
    if k == "between":
        if not isinstance(v, list) or len(v) != 2:
            raise GeometryError(f"{path}.between: expected [A, B]")
        return [n for i, e in enumerate(v) if e != "exterior" for n in _expr_keys(e, f"{path}.between[{i}]")]
    if k == "of":
        return _expr_keys(v, f"{path}.of")
    if not isinstance(v, list) or not v:
        raise GeometryError(f"{path}.any: expected a non-empty list")
    return [n for i, e in enumerate(v) for n in _expr_keys(e, f"{path}.any[{i}]")]


def _selector(raw, path: str) -> dict:
    if not isinstance(raw, dict):
        raise GeometryError(f"{path}: expected {{\"region\": ...}} or {{\"boundary\": ...}}")
    _keys(raw, set(), {"region", "boundary", "optional"}, path)
    if ("region" in raw) == ("boundary" in raw):
        raise GeometryError(f"{path}: give exactly one of 'region' and 'boundary'")
    if "optional" in raw and not isinstance(raw["optional"], bool):
        raise GeometryError(f"{path}.optional: expected true or false")
    kind = "region" if "region" in raw else "boundary"
    if kind == "region":
        expr = raw["region"]
        if isinstance(expr, dict) and len(expr) == 1 and next(iter(expr)) in ("between", "of"):
            raise GeometryError(f"{path}.region: 'between' and 'of' select boundaries")
    _expr_keys(raw[kind], f"{path}.{kind}")
    return raw


def _selections(raw, comp: Component, path: str) -> dict:
    if not isinstance(raw, dict):
        raise GeometryError(f"{path}: expected an object")
    regions = set(comp.region_names)
    for name, sel in raw.items():
        if not ID_RE.match(name) or name.lower() in RESERVED_IDS:
            raise GeometryError(f"{path}.{name}: a selection name follows the id grammar and is not reserved")
        if name in regions:
            raise GeometryError(f"{path}.{name}: a selection may not share a region's name")
        _selector(sel, f"{path}.{name}")
    return dict(raw)


#: the largest mesh tag, in UTF-8 bytes: what Gmsh 4.15.2 keeps of a physical name, and the limit of
#: meshine ``write_msh`` and gmshio's ``.geo`` names (``MAX_NAME_BYTES``)
MAX_TAG_BYTES = 128
# every character str.splitlines breaks a line at
_LINE_BREAKS = frozenset("\n\r\x0b\x0c\x1c\x1d\x1e\x85\u2028\u2029")


def _mesh_tag(value, path: str) -> str:
    """``value`` when it can be a mesh tag, else ``E-VALUE-FORM`` at ``path``.

    A tag is written as a physical name of a .msh file (galerkin and meshine ``write_msh``, gmshio
    ``.geo``) and must come back from Gmsh 4.15.2 and ``gmshio.read_msh`` unchanged. That is the
    rule of meshine ``write_msh``: a non-empty string without a double quote, NUL, a line break
    (any character ``str.splitlines`` breaks at) or a lone surrogate, of at most ``MAX_TAG_BYTES``
    bytes in UTF-8. Spaces at either end, tabs, backslashes, other control characters and
    non-ASCII text come back unchanged and are kept."""
    if not isinstance(value, str):
        raise GeometryError(f"{path}: a mesh tag must be a string, not {type(value).__name__}; got {value!r}",
                            path=path, code="E-VALUE-FORM")
    problem = "is empty, and Gmsh drops an empty name" if not value else None
    for index, ch in enumerate(value):
        if ch == '"':
            problem = f'contains a double quote (") at index {index}, which ends the name early'
        elif ch == "\x00":
            problem = f"contains NUL at index {index}, at which Gmsh ends the name"
        elif ch in _LINE_BREAKS:
            problem = f"contains the line break {ch!r} at index {index}, which splits the $PhysicalNames line"
        elif "\ud800" <= ch <= "\udfff":
            problem = f"contains the lone surrogate {ch!r} at index {index}, which UTF-8 cannot encode"
        if problem:
            break
    else:
        size = len(value.encode("utf-8"))
        if size > MAX_TAG_BYTES:
            problem = f"is {size} bytes in UTF-8; Gmsh keeps only the first {MAX_TAG_BYTES}"
    if problem:
        raise GeometryError(f"{path}: a mesh tag is written as a .msh physical name and must come back from "
                            f"Gmsh unchanged, but it {problem}; got {value!r}", path=path, code="E-VALUE-FORM")
    return value


def _boundary_tags(raw, comp: Component, path: str) -> list:
    if not isinstance(raw, list):
        raise GeometryError(f"{path}: expected a list")
    regions = set(comp.region_names)
    for i, entry in enumerate(raw):
        ep = f"{path}[{i}]"
        if not isinstance(entry, dict):
            raise GeometryError(f"{ep}: expected {{\"tag\": ..., \"select\": ...}}")
        _keys(entry, {"tag", "select"}, set(), ep)
        tag = _mesh_tag(entry["tag"], f"{ep}.tag")
        if tag in regions:
            raise GeometryError(f"{ep}.tag: {tag!r} is also a region name")
        sel = entry["select"]
        if isinstance(sel, dict) and "region" in sel:
            raise GeometryError(f"{ep}.select: a boundary tag needs a boundary selector")
        _selector(sel, f"{ep}.select")
    return list(raw)


def _feature_extent(f: Feature):
    """The smallest side of a feature's bounding box, in pm, or None if it has no area."""
    d = f.data
    if f.type == "rect":
        return min(d["w"], d["h"])
    if f.type == "circle":
        return 2 * d["r"]
    if f.type == "trapezoid":
        return min(d["h"], d["w"], d["w_top"])
    if f.type == "polygon":
        xs, ys = [p[0] for p in d["points"]], [p[1] for p in d["points"]]
        return min(max(xs) - min(xs), max(ys) - min(ys))
    if f.type == "layers":
        return min(lay["thickness"] for lay in d["layers"])
    if f.type == "box":
        return min(d[f"{a}max"] - d[f"{a}min"] for a in "xyz")
    return None


def _check_small_features(comp: Component, path: str) -> None:
    dom = comp.domain
    diag2 = sum((dom[f"{a}max"] - dom[f"{a}min"]) ** 2 for a in "xyz" if f"{a}min" in dom)
    for f in comp.features:
        size = _feature_extent(f)
        if size is None:
            continue
        ratio = size / diag2 ** 0.5
        if ratio < MESHER_RELATIVE_TOLERANCE:
            raise small_feature_error(path, f.name, size, ratio)


def small_feature_error(path: str, name: str, size, ratio: float, *, located: bool = False) -> GeometryError:
    """The refusal of a feature (or a piece of its arrangement, ``geometry_engine3d``) of ``size`` pm,
    ``ratio`` of its component's diagonal, below ``MESHER_RELATIVE_TOLERANCE``. ``located`` also sets
    the refusal's ``path`` (the parser's refusal names it in the message only)."""
    return GeometryError(f"{path}: feature {name!r} is {size} pm across, {ratio:.2e} of the component's "
                         f"diagonal, below the mesher tolerance {MESHER_RELATIVE_TOLERANCE:g}; it would "
                         "vanish in the mesh. Meshing such multi-scale geometry is not supported yet.",
                         path=path if located else None)


def _check_footprints(cname: str, f: Feature, comp: Component, components: dict) -> None:
    for i, lay in enumerate(f.data["layers"]):
        if "footprint" not in lay:
            continue
        lp = f"geometry.components.{cname}.features[{comp.features.index(f)}].layers[{i}]"
        fp = components.get(lay["footprint"])
        if fp is None or fp.dimension != "2d":
            raise GeometryError(f"{lp}.footprint: {lay['footprint']!r} is not a 2d component")
        if any(fp.domain[k] != comp.domain[k] for k in ("xmin", "xmax", "ymin", "ymax")):
            raise GeometryError(f"{lp}.footprint: the footprint's x-y domain must equal this component's")
        regions = set(fp.region_names) | ({"background"} if fp.background.get("material", _MISSING) is not None
                                          else set())
        for k in (lay["map"] or {}):
            if k not in regions:
                raise GeometryError(f"{lp}.map.{k}: not a region of footprint {lay['footprint']!r}")


# --------------------------------------------------------------------------- flat blocks

def from_flat(geometry: dict) -> dict:
    """The version 1 block that expresses a flat ``geometry`` block exactly.

    Numbers are copied unchanged, and so are the block's ``length_unit`` and ``depth``. A shape
    name that cannot be an id gets the id ``s<i>`` (its list position). A flat block without a
    background is a rectangle document: a component without features whose background has no
    material key.
    """
    if not isinstance(geometry, dict) or "version" in geometry:
        raise GeometryError("geometry: expected a flat block (no 'version')")
    dom = geometry["domain"]
    dim = "3d" if "zmin" in dom else "2d"
    comp: dict = {"dimension": dim, "domain": dict(dom)}
    for key in ("length_unit", "depth"):                 # the flat block's own declarations
        if key in geometry:
            comp[key] = geometry[key]
    if "background" in geometry:
        comp["background"] = dict(geometry["background"])
    features = []
    for i, s in enumerate(geometry.get("shapes", []) or []):
        f = dict(s)
        name = s.get("name")
        if not isinstance(name, str) or not ID_RE.match(name) or name.lower() in RESERVED_IDS:
            f["id"] = f"s{i}"
        features.append(f)
    if features or "background" in geometry:
        comp["features"] = features
    comp["finalize"] = "later_wins"
    return {"version": 1, "components": {"main": comp}}


def to_flat(model: GeometryModel, component: str | None = None, *, validation: bool = False) -> dict:
    """Compile a 2D component, or a box-only 3D component, to a flat ``geometry`` block.

    Values come back in the component's length unit, each rounded once from its pm count,
    beside the component's ``length_unit`` and ``depth``; a trapezoid becomes the polygon of
    its exact corners. Features a flat block cannot express (merged regions, segments, paths,
    2.5D and curved 3D features) are refused with their names.

    With ``validation`` the result is the form the document validators read and the
    results record (``Document.geometry_flat``) while the exact engine (stage 2) does the
    meshing: ``finalize: "imprint"`` is accepted (the shapes are the same, the engine keeps
    the covered boundaries) and ``segment`` features are left out (they have no area and no
    material; the engine imprints them). Without it the result is what the flat block's
    shapely builder meshes, which would drop both silently, so both are refused by name.
    """
    comp = _pick(model, component)
    u = comp.to_unit
    at = f"geometry.components.{comp.name}"         # each refusal names the place of what it refuses
    if comp.finalize == "imprint" and not validation:
        raise GeometryError(f"component {comp.name!r}: finalize 'imprint' needs the stage 2 engine; the flat "
                            "block's builder would remove the covered boundaries", path=f"{at}.finalize")
    if comp.dimension == "axisymmetric":
        raise GeometryError(f"component {comp.name!r}: a flat block has no axisymmetric form", path=f"{at}.dimension")
    out: dict = {"length_unit": comp.length_unit, **({"depth": comp.depth} if comp.dimension == "2d" else {}),
                 "domain": {k: u(v) for k, v in comp.domain.items()}}
    if comp.background.get("material", "") is None or any(f.material is None for f in comp.features):
        void = f"{at}.background.material" if comp.background.get("material", "") is None else next(
            f"{at}.features[{i}].material" for i, f in enumerate(comp.features) if f.material is None)
        raise GeometryError(f"component {comp.name!r}: void (material null) needs the stage 2 engine; the flat "
                            "block's builder meshes every region", path=void)
    if "material" in comp.background:
        out["background"] = {"material": comp.background["material"]}
        if "mesh_size" in comp.background:
            raise GeometryError(f"component {comp.name!r}: a flat block compiled from a component has no background "
                                "element_size", path=f"{at}.background.element_size")
    elif not comp.features:
        return out
    shapes = []
    for i, f in enumerate(comp.features):
        if f.type == "segment" and validation:
            continue
        if f.region != f.name:
            raise GeometryError(f"feature {f.name!r}: merged regions need the stage 2 hand-off",
                                path=f"{at}.features[{i}].region")
        allowed = ("box",) if comp.dimension == "3d" else ("rect", "circle", "polygon", "trapezoid")
        if f.type not in allowed and comp.dimension == "3d" and validation:
            # the reader's flat compile of a 3d component (em.cavity3d reads boxes only)
            where = f"geometry.components.{comp.name}.features[{i}].type"
            raise GeometryError(f"{where}: a 3d component is read as boxes only; feature {f.name!r} is a {f.type}",
                                path=where)
        if f.type not in allowed:
            raise GeometryError(f"feature {f.name!r}: a {f.type} has no flat-block form")
        s: dict = {"name": f.name, "type": f.type, "material": f.material}
        d = f.data
        if f.type in ("rect", "circle", "box"):
            s.update({k: u(v) for k, v in d.items()})
        elif f.type == "polygon":
            s["points"] = [[u(x), u(y)] for x, y in d["points"]]
        else:                                                      # trapezoid: exact corners, one rounding each
            cx, y, w, h, wt = (Fraction(d[k]) for k in ("cx", "y", "w", "h", "w_top"))
            corners = [(cx - w / 2, y), (cx + w / 2, y), (cx + wt / 2, y + h), (cx - wt / 2, y + h)]
            s["type"] = "polygon"
            s["points"] = [[float(px / comp.pm_per_unit), float(py / comp.pm_per_unit)] for px, py in corners]
        if f.mesh_size is not None:
            s["mesh_size"] = u(f.mesh_size)
        shapes.append(s)
    out["shapes"] = shapes
    return out


def _pick(model: GeometryModel, component: str | None) -> Component:
    if component is None:
        if len(model.components) != 1:
            raise GeometryError(f"name a component: {sorted(model.components)}")
        component = next(iter(model.components))
    if component not in model.components:
        raise GeometryError(f"no component {component!r}")
    return model.components[component]


# --------------------------------------------------------------------------- 2.5D

@dataclass
class LayerStack:
    """What ``meshine.extrude`` takes for one ``layers`` feature.

    ``levels`` are the z levels in pm (exact cumulative sums), ``table`` maps each
    footprint region to the cell name of every layer (or None for void), and
    ``materials`` maps each cell name to its material.
    """

    footprint: str | None
    levels: list[int]
    table: dict
    materials: dict

    def table_for(self, region_names) -> dict:
        """The ``extrude`` table for a footprint mesh with these region names.

        A stack of slabs only has one row (key None) that every region takes.
        """
        if None in self.table:
            return {r: list(self.table[None]) for r in region_names}
        missing = [r for r in region_names if r not in self.table]
        if missing:
            raise GeometryError(f"footprint mesh regions {missing} are not regions of {self.footprint!r}")
        return {r: list(self.table[r]) for r in region_names}


def clipped_layers(comp: Component) -> tuple[list, tuple | None, tuple | None]:
    """``([(z0, z1, layer), ...], below, above)`` of a component holding one ``layers`` feature, in pm: the layers
    inside the domain, and the ``(z0, z1)`` that a background with a material fills under and over them (None where
    it fills nothing; with no layer left, ``below`` is the whole height)."""
    f = comp.features[0]
    levels = [f.data["z0"]]
    for lay in f.data["layers"]:
        levels.append(levels[-1] + lay["thickness"])
    lo, hi = comp.domain["zmin"], comp.domain["zmax"]
    slack = (len(levels) + 1) // 2              # half a pm for z0, for each thickness and for the domain's own value
    lo = levels[0] if abs(lo - levels[0]) <= slack else lo
    hi = levels[-1] if abs(hi - levels[-1]) <= slack else hi
    kept = [(max(a, lo), min(b, hi), lay) for a, b, lay in zip(levels, levels[1:], f.data["layers"])
            if min(b, hi) > max(a, lo)]
    if comp.background.get("material") is None:
        return kept, None, None
    if not kept:
        return kept, (lo, hi), None
    return kept, (lo, kept[0][0]) if lo < kept[0][0] else None, (kept[-1][1], hi) if kept[-1][1] < hi else None


def layer_stack(model: GeometryModel, component: str | None = None) -> LayerStack:
    """Compile the one ``layers`` feature of a 3D component.

    A layer cell is named by its explicit ``region``, otherwise by its material, as
    ``meshine.extrude`` names cells. All footprint layers must share one footprint;
    slab layers cover every footprint region.

    As every feature, the stack is clipped to the component's ``domain``: a layer beyond ``zmin`` or ``zmax``
    is cut there or left out. Height the layers leave is the background: a cell ``background`` when it has a
    material, nothing when it is void. A stack that ends on the domain's faces up to the rounding of its
    lengths to whole pm is taken as it is.
    """
    comp = _pick(model, component)
    stacks = [f for f in comp.features if f.type == "layers"]
    if comp.dimension != "3d" or len(stacks) != 1 or len(comp.features) != 1:
        raise GeometryError(f"component {comp.name!r}: stage 1 compiles a 3d component holding one layers feature")
    f = stacks[0]
    layers = f.data["layers"]
    footprints = {lay["footprint"] for lay in layers if "footprint" in lay}
    if len(footprints) > 1:
        raise GeometryError(f"feature {f.name!r}: one extrusion takes one footprint; layers name {sorted(footprints)}")
    fp_name = next(iter(footprints), None)
    if fp_name is not None:
        fp = model.components[fp_name]
        regions = list(fp.region_names)
        if fp.background.get("material", _MISSING) is not None:
            regions.append("background")
        own = {r: next((x.material for x in fp.features if x.region == r), fp.background.get("material"))
               for r in regions}
    else:
        regions, own = [None], {None: None}
    kept, below, above = clipped_layers(comp)
    if not kept and not below:
        top = f.data["z0"] + sum(lay["thickness"] for lay in layers)
        raise GeometryError(f"feature {f.name!r}: every layer lies outside the domain, and the background is void: the layers "
                            f"are z = {_in_unit(comp, f.data['z0'], top)}, the domain is z = "
                            f"{_in_unit(comp, comp.domain['zmin'], comp.domain['zmax'])}")
    levels = [a for a, _b, _lay in kept] + ([kept[-1][1]] if kept else [])
    levels = ([below[0]] if below else []) + levels + ([(above or below)[1]] if above or not kept else [])
    table = {r: [] for r in regions}
    materials: dict = {}

    def cell(material, region, layer):
        if material is None:
            return None
        name = region or material
        if name == "background" and (below or above):
            raise GeometryError(f"{layer}: its cell is named 'background', the region of the background that fills the "
                                "height the layers leave: give the layer another region")
        if materials.setdefault(name, material) != material:
            raise GeometryError(f"{layer}: its cell name {name!r} already has material {materials[name]!r}, not {material!r}")
        return name

    fill = comp.background.get("material")
    for lay in [None] * bool(below) + [lay for _a, _b, lay in kept] + [None] * bool(above):
        layer = lay and f"feature {f.name!r}, layer {lay.get('name') or [x is lay for x in layers].index(True)!r}"
        for r in regions:
            if lay is None:
                materials["background"] = fill
                table[r].append("background")
            elif "material" in lay:
                table[r].append(cell(lay["material"], lay.get("region"), layer))
            else:
                mapped = (lay["map"] or {}).get(r, (own[r], None))
                table[r].append(cell(*mapped, layer))
    return LayerStack(fp_name, levels, table, materials)
