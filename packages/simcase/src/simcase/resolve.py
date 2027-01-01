# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Resolve a format 0.3 document: walk the slot table, convert every value once, check.

    result = resolve_text(raw_bytes)          # or resolve_tree(python_object)
    result.diagnostics                        # the append-only list, in document order
    doc = result.document()                   # the Document, or None when an error exists

The steps (phase-2 spec section 3.2): the envelope (``"openphysics": "0.3"``, else
``E-FORMAT`` and stop); the kind (a kind without slots refuses with ``E-CONTRACT``); the slot
walk, where every authored path matches exactly one slot and the first applicable rule gives
its one error (a refused key, an unknown key with "did you mean", the value form, the value
itself through ``physmat.units``); the requirements and the closed list of defaults, each
echoed in ``defaults_applied``; the geometry (shape numbers on the 1 pm grid, a version 1
block through ``geometry_document``), the material references and the study values; then the
kind's validation on the resolved SI tree, and the cross-checks of ``simcase.checks``.

The resolved SI tree (``si``) has the keys of the authored tree, without ``accept``: a
quantity string becomes its SI float, a tagged array or a short list a list of floats, a
component object a dict, a complex value a ``complex``, a count an ``int``, a shape number
metres (``pm_to_m``), an annotated value its value. The authored tree is never changed.
"""

from __future__ import annotations

import copy
import difflib
import importlib
import json
from collections.abc import Sequence
from dataclasses import replace
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from importlib import resources
from typing import Any, NamedTuple

from physmat import units
from physmat.units import Diagnostic

from . import _old_keys, reader, slots
from .diagnostics import DiagnosticList, acknowledge, engine_accept_problem, from_exception, is_engine_code
from .mesh3d_hexahedra import refuse_other_kinds
from .reader import display_path

__all__ = ["Resolution", "resolve_text", "resolve_tree", "format_refusal", "FORMAT"]

FORMAT = "0.3"
#: the keys of ``study.time`` written by steps, beside its ``unit``
TIME_STEP_KEYS = {"start", "stop", "steps"}
#: the most steps read, refused before the instants are formed
MAX_TIME_STEPS = 1_000_000
#: {physics type: (module, name)} of the most study times a type takes: more steps are refused before the instants are formed
TIME_LIMITS = {
    **dict.fromkeys(("thermal.transient3d", "moisture.transient3d", "mechanics.hygrothermal3d", "mechanics.transient_thermoelastic3d"),
                    ("thermal_transient3d", "MAXIMUM_TIMES")),
    "joule.transient3d": ("joule3d", "MAXIMUM_TIMES"), "thermoelectric.transient3d": ("thermoelectric3d", "MAXIMUM_TIMES"),
    **dict.fromkeys(("em.transient_electroquasistatic2d", "em.transient_electroquasistatic3d"), ("em_electroquasistatic2d", "MAXIMUM_TIMES")),
    "em.rotating_machine2d": ("em_rotating_machine2d", "MAXIMUM_TIMES"), "em.transient_eddy2d": ("em_transient_eddy2d", "MAXIMUM_TIMES"),
    "em.transient_eddy3d": ("em_transient_eddy3d", "MAXIMUM_TIMES"), "fsi.transient2d": ("fsi2d", "MAXIMUM_TIMES"),
    **dict.fromkeys(("flow.transient_navier_stokes2d", "flow.transient_navier_stokes3d"), ("transient_flow", "MAXIMUM_TIMES")),
    **dict.fromkeys(("flow.darcy_transient2d", "mechanics.poroelasticity2d"), ("porous2d", "MAXIMUM_TIMES")),
    "flow.richards2d": ("richards2d", "MAXIMUM_TIMES"), "flow.compressible2d": ("compressible_flow2d", "MAXIMUM_TIMES"),
    "mechanics.transient3d": ("mechanics3d", "MAXIMUM_TRANSIENT_TIMES"),
}
_MISSING = object()
_FORMAT_HELP = ('format 0.2 documents are not read: units now travel with each value ("200 GPa", "300 K") and each '
                'geometry component declares its length_unit. Write "openphysics": "0.3"')


@lru_cache(maxsize=1)
def _registry_words() -> dict[str, set[str]]:
    """Each quantity's symbols and refused aliases, from physmat's shipped registry data."""
    data = json.loads(resources.files("physmat").joinpath("quantities.json").read_text(encoding="utf-8"))
    return {name: set(e.get("symbols", ())) | set(e.get("refused_aliases", ()))
            for name, e in data["quantities"].items()}


def _number(value) -> bool:
    return isinstance(value, (int, Decimal, float)) and not isinstance(value, bool)


class TemperatureList(NamedTuple):
    """A list of absolute temperatures as the reader converted it (``Resolution.temperature_lists``): its quantity
    name, the value as written (a tagged array, a short list or a range ``[lo, hi]``) and, per element written,
    ``(label, Conversion)``; the label is the element's place in the value (``values[2]``, ``[0]``) and the
    conversion keeps the number and the unit as written (a tagged array's ``unit`` for each of its values)."""
    quantity: str
    written: Any
    elements: tuple


def _labels(data, head: str) -> list[str]:
    """The place of every number of ``data`` (nested lists walked in order), each under ``head``."""
    if isinstance(data, (list, tuple)):
        return [label for i, x in enumerate(data) for label in _labels(x, f"{head}[{i}]")]
    return [head]


def _absolute_temperature(qo) -> bool:
    return qo.unit == "K" and qo.kind == "absolute"


class Instants(Sequence):
    """The ``steps`` + 1 instants of ``steps`` equal steps from ``first`` to ``last``, exact fractions formed when asked for."""

    def __init__(self, first, last, steps):
        first, last = (v if isinstance(v, Fraction) else Fraction(str(v)) for v in (first, last))
        self._over = first.denominator * last.denominator * steps
        self._start = first.numerator * last.denominator * steps
        self._step = last.numerator * first.denominator - first.numerator * last.denominator
        self._count = steps + 1

    def __len__(self):
        return self._count

    def __getitem__(self, k):
        if isinstance(k, slice):
            return [self[i] for i in range(*k.indices(self._count))]
        k = range(self._count)[k]
        return Fraction(self._start + self._step * k, self._over)

    def floats(self) -> list[float]:
        """Each instant rounded once: the quotient of two integers is."""
        return [(self._start + self._step * k) / self._over for k in range(self._count)]


def listed_times(time):
    """The values of an authored ``study.time`` in its own unit: its ``values``, or floats of its ``start``, ``stop`` and
    ``steps``; None when it gives neither (the reader has the refusal)."""
    if not isinstance(time, dict) or "values" in time or not TIME_STEP_KEYS <= set(time):
        return time.get("values") if isinstance(time, dict) else None
    ends, steps = (time["start"], time["stop"]), time["steps"]
    if not (all(_number(v) for v in ends) and isinstance(steps, int) and not isinstance(steps, bool)
            and 1 <= steps <= MAX_TIME_STEPS):
        return None
    try:
        return Instants(*ends, steps).floats()
    except (ValueError, OverflowError):                                  # not a finite number
        return None


class Resolution:
    """Everything the reader found about one document, complete or not."""

    def __init__(self, source_bytes: bytes | None = None):
        self.source_bytes = source_bytes
        self.tree: Any = None
        self.kind = None
        self.table = None
        self.diagnostics = DiagnosticList()
        self.si: Any = None
        self.exact: dict[str, Fraction] = {}
        self.pm: dict[str, int] = {}
        self.authored: dict[str, Any] = {}
        self.conversions: dict[str, Any] = {}
        #: every list of absolute temperatures the reader converted, by display path: a tagged array, a short list
        #: or a range of a slot whose quantity is an absolute temperature (``TemperatureList``)
        self.temperature_lists: dict[str, TemperatureList] = {}
        self.inputs: dict[str, dict] = {}
        self.defaults_applied: list[dict] = []
        self.spelling_fixes: list[dict] = []
        self.refs: dict[str, tuple] = {}
        self.accepts: dict[str, dict] = {}
        self.geometry_model = None
        self.geometry_flat = None
        self.extent: list[str] = []
        self.estimates: dict[str, float] = {}
        self._document = None
        self.coupled_inputs = frozenset()
        #: the sweep of a multiphysics document: its values as the points write them, and their unit
        self.sweep_points = None
        #: the materials whose regions this view of a multiphysics document leaves out of its solve (the fluids of a
        #: conjugate heat entry, for the structure its temperature goes to); empty elsewhere
        self.left_out_materials = frozenset()
        #: the views of one multiphysics document share this dict (geometry block as canonical JSON ->
        #: its evaluated region complex), so a block they all read is evaluated once; None elsewhere
        self.geometry_complexes = None
        #: the folder of the document's file, and the mesh file already read for this document (``simcase.mesh_file``)
        self.base_directory = self.mesh_source = None
        #: ``(geometry model, its region complex)`` first evaluated while the document is read, for the cross-checks; None after
        self.evaluated = None

    @property
    def ok(self) -> bool:
        return not self.diagnostics.errors

    def document(self):
        """The resolved ``Document``, or None when any error was found."""
        return self._document if self.ok else None


# -- entry points ---------------------------------------------------------------------------------

def resolve_text(raw, *, base_directory=None) -> Resolution:
    """Read and resolve a document text (bytes or str). ``base_directory``: the folder of its file, for a mesh file beside it."""
    if isinstance(raw, str):
        source = raw.encode("utf-8")
    else:
        source = bytes(raw)
    result = Resolution(source)
    result.base_directory = base_directory
    tree, found = reader.parse(raw)
    if found:
        result.diagnostics.extend(found)
        return result
    return _resolve(tree, result)


def resolve_tree(obj, *, from_python: bool = True, coupled_inputs=frozenset(), left_out_materials=frozenset(),
                 geometry_complexes: dict | None = None, base_directory=None, mesh_source=None) -> Resolution:
    """Resolve a Python object (``Document.from_dict``): floats are read through their ``repr``.
    ``geometry_complexes`` is the region-complex cache the views of one multiphysics document share."""
    result = Resolution()
    result.coupled_inputs, result.left_out_materials = coupled_inputs, left_out_materials
    result.geometry_complexes = geometry_complexes
    result.base_directory, result.mesh_source = base_directory, mesh_source
    tree, found = reader.read_with_diagnostics(obj) if from_python else (obj, [])
    if found:
        result.diagnostics.extend(found)
        return result
    return _resolve(tree, result)


def _resolve(tree, result: Resolution) -> Resolution:
    from .registry import kind_of
    result.tree = tree
    diags = result.diagnostics
    if not isinstance(tree, dict):
        diags.append(Diagnostic("E-VALUE-FORM", "", "a document is a JSON object"))
        return result
    from . import multiphysics
    if tree.get("openphysics") == multiphysics.ENVELOPE:
        return multiphysics.resolve_envelope(tree, result)
    refusal = format_refusal(tree)
    if refusal is not None:
        diags.append(refusal)
        return result
    refusal = multiphysics.envelope_refusal(tree)
    if refusal is not None:
        diags.append(refusal)
        return result
    unknown = _unknown_type(tree)
    if unknown is not None:
        diags.append(unknown)
        return result
    kind = kind_of(tree)
    result.kind = kind
    if kind.slots is None:
        diags.append(_unread_kind(tree, kind))
        return result
    form = slots.geometry_form(tree.get("geometry"))
    if form == "mesh_file":
        from .mesh_file import refusal as file_refusal
        bad = _bad_physics(tree)
        said = None if bad else file_refusal(tree)
        if bad or said:
            diags.append(bad or Diagnostic("E-CONTRACT", *said))
            return result
    if form in ("frame", "contact") and (kind.forms_03 is None or form not in kind.forms_03):
        # a frame block is read by the frame types only, a contact block by the lubricated contact
        diags.append(_bad_physics(tree) or _own_block_refusal(tree, kind, form))
        return result
    if kind.forms_03 is not None and form not in (None, "mesh_file") and form not in kind.forms_03:
        diags.append(_bad_physics(tree) or _unread_form(tree, kind, form))
        return result
    # the kind's words describe components, which a mesh file has none of
    refusal = kind.refuse_03(tree) if kind.refuse_03 is not None and form != "mesh_file" else None
    if refusal is not None:
        path, message, *code = refusal
        diags.append(Diagnostic(code[0] if code else "E-CONTRACT", path, message))
        return result
    result.table = slots.table_for(kind)
    walker = _Walker(result)
    result.si = walker.walk()
    walker.finish()
    _build(result)
    return result


def format_refusal(tree: dict) -> Diagnostic | None:
    """``E-FORMAT`` at ``openphysics`` for a document object whose envelope is not the format 0.3
    string, with the conversion hint; None for a format 0.3 envelope. Every surface that reads a
    document refuses another format with it (``Document.from_dict``, ``parse_geometry``)."""
    if "openphysics" not in tree:
        return Diagnostic("E-FORMAT", "openphysics", f"the document has no format key; {_FORMAT_HELP}")
    fmt = tree["openphysics"]
    from .multiphysics import ENVELOPE
    if fmt == ENVELOPE:
        return Diagnostic("E-FORMAT", "openphysics", f'openphysics is "{ENVELOPE}", a multiphysics document; this '
                                                     'reads single-physics "0.3" documents only. Read it with '
                                                     "simcase validate or simcase run, or Document.load")
    if fmt != FORMAT or not isinstance(fmt, str):
        shown = f'the number {fmt}' if _number(fmt) else json.dumps(fmt, default=str)
        hint = (' The format is the JSON string "0.3", not a number.' if _number(fmt) and str(fmt) == "0.3"
                else f" {_FORMAT_HELP}.")
        return Diagnostic("E-FORMAT", "openphysics", f"openphysics is {shown}; this reader reads the format "
                                                     f'"0.3".{hint}')
    return None


def _unknown_type(tree) -> Diagnostic | None:
    """The refusal of a ``physics`` object no kind can claim, before a kind is chosen (the
    registry would hand it to its fallback kind): ``E-KEY-MISSING`` at ``physics`` for an object
    without an entry, ``E-KEY-MISSING`` at ``physics.<name>.type`` for an entry without a type and
    ``E-VALUE-FORM`` there for a type no kind claims, both naming the types this release reads.
    Without it the slot walk would report every key of the entry as unknown."""
    from .registry import physics_types
    physics = tree.get("physics")
    if not isinstance(physics, dict):
        return None
    if not physics:
        # as an absent physics is refused; the one-physics rule spoke of "more than one" here
        return Diagnostic("E-KEY-MISSING", "physics", "the document needs physics")
    types = sorted(physics_types())
    read = ", ".join(f'"{t}"' for t in types) + "."
    for name, entry in physics.items():
        if isinstance(entry, dict) and "type" not in entry:
            where = display_path(["physics", name])
            return Diagnostic("E-KEY-MISSING", display_path(["physics", name, "type"]),
                              f"{where} needs type, one of the physics types this release reads: {read}")
        if isinstance(entry, dict) and entry["type"] not in types:
            value = entry["type"]
            shown = json.dumps(value) if isinstance(value, str) else str(value)
            return Diagnostic("E-VALUE-FORM", display_path(["physics", name, "type"]),
                              f"{shown} is not one of the physics types this release reads: {read}")
    return None


def _unread_kind(tree, kind) -> Diagnostic:
    physics = tree.get("physics")
    if isinstance(physics, dict):
        for name, entry in physics.items():
            if isinstance(entry, dict) and entry.get("type") in kind.types:
                path = display_path(["physics", name, "type"])
                return Diagnostic("E-CONTRACT", path, f"{path}: {entry['type']!r} documents are not read in format "
                                                      f"0.3 yet: the type is registered without the slots that describe "
                                                      f"them, and no other format is read")
    return Diagnostic("E-CONTRACT", "physics", "physics: no entry has a type this release reads in format 0.3")


_FORM_WORDS = {"rect": "a flat rectangle", "regions": "flat regions (background and shapes)",
               "v1": "a version 1 geometry block", "machine": "a machine geometry block (geometry.machine)",
               "frame": "a frame geometry block (geometry.frame)",
               "contact": "a contact geometry block (geometry.contact)", "mesh_file": "a mesh file (geometry.mesh_file)"}


def _bad_physics(tree) -> Diagnostic | None:
    """The refusal of a ``physics`` that is absent, not an object or holds an entry that is not an object, in
    the walk's words: said before a refusal of the geometry block, which has to name the entry's type."""
    if "physics" not in tree:
        return Diagnostic("E-KEY-MISSING", "physics", "the document needs physics")
    physics = tree["physics"]
    if not isinstance(physics, dict):
        return Diagnostic("E-VALUE-FORM", "physics", "expected an object")
    for name, entry in physics.items():
        if not isinstance(entry, dict):
            return Diagnostic("E-VALUE-FORM", display_path(["physics", name]), "expected an object")
    return None


def _unread_form(tree, kind, form) -> Diagnostic:
    """A geometry block of a form that the kind does not read, with the forms it does."""
    read = " or ".join(_FORM_WORDS[f] for f in sorted(kind.forms_03))
    words = _FORM_WORDS[form]
    version = tree["geometry"]["version"] if form == "v1" else 1
    if not isinstance(version, (int, Decimal)) or isinstance(version, bool) or version != 1:
        words = f'a geometry block with "version": {json.dumps(version, default=str)}'
    for name, entry in tree["physics"].items():
        if isinstance(entry, dict) and entry.get("type") in kind.types:
            path = display_path(["physics", name, "type"])
            return Diagnostic("E-CONTRACT", "geometry", f"geometry: {entry['type']!r} documents on {words} "
                                                        f"are not read; this type reads {read} ({path})")
    return Diagnostic("E-CONTRACT", "geometry", f"geometry: {words} is not read by this type")


def _own_block_refusal(tree, kind, form) -> Diagnostic:
    """``E-CONTRACT`` at ``geometry.frame`` or ``geometry.contact`` under a physics type that does not read the block."""
    read = ", ".join(slots.FRAME_BLOCK_TYPES if form == "frame" else slots.CONTACT_TYPES)
    what = "named nodes and members" if form == "frame" else "two bodies by their radii"
    for name, entry in tree["physics"].items():
        if isinstance(entry, dict) and entry.get("type") in kind.types:
            return Diagnostic("E-CONTRACT", f"geometry.{form}",
                              f"geometry.{form}: a {form} block ({what}) is read by {read} only; "
                              f"{entry['type']!r} documents describe regions ({display_path(['physics', name, 'type'])})")
    return Diagnostic("E-CONTRACT", f"geometry.{form}", f"geometry.{form}: a {form} block is read by {read} only")


# -- the walk -------------------------------------------------------------------------------------

class _Walker:
    def __init__(self, result: Resolution):
        self.r = result
        self.tree = result.tree
        self.table = result.table
        self.form = slots.geometry_form(self.tree.get("geometry"))
        geometry = self.tree.get("geometry")
        if self.form in ("machine", "frame"):   # the block's shape numbers are read in its own length_unit
            block = geometry.get(self.form)
            unit = block.get("length_unit") if isinstance(block, dict) else None
        else:
            unit = geometry.get("length_unit") if isinstance(geometry, dict) and self.form != "v1" else None
        grid = units.length_to_pm(1, unit) if isinstance(unit, str) else None
        self.flat_unit = grid.unit if grid is not None and grid.error is None else None
        domain = geometry.get("domain") if isinstance(geometry, dict) and self.flat_unit is not None else None
        sides = [units.length_to_pm(v, self.flat_unit).exact for v in domain.values() if _number(v)] if isinstance(domain, dict) else []
        self.flat_size = max((abs(v) for v in sides if v is not None), default=0)       # pm, of the largest number of the domain
        self.refs: list[tuple[list, Any]] = []
        self.v1_shapes: set[str] = set()
        self.beside: dict[str, Any] = {}          # a slot's ``array_keys``, for the object that holds the array
        self.v1_parameters: list[list] = []
        self.geometry_errors = False
        #: a frame block's W-PM-ROUNDING findings, (|shift| pm, path, message), reported as one (``_frame_rounding``)
        self.frame_rounding: list[tuple[Fraction, str, str]] = []
        self.recording = True

    # diagnostics
    def add(self, d: Diagnostic, path=None) -> None:
        self.r.diagnostics.append(d)
        if d.severity == "error" and (path or [None])[0] == "geometry":
            self.geometry_errors = True

    def error(self, code: str, path, message: str, **extra) -> None:
        where = display_path(path)
        if code == "E-CONTRACT" and where:
            message = f"{where}: {message}"
        self.add(Diagnostic(code, where, message, **extra), path)

    def extend(self, found, path, accept=None) -> None:
        for d in found:
            if accept and d.code in accept and d.severity != "error":
                d = acknowledge(d, accept[d.code])
            self.add(d, path)

    # walking
    def walk(self):
        return self.obj(None, self.tree, [])

    def node(self, value, path):
        found = self.table.match(path, self.tree)
        if not found:
            self.unknown(path)
            return _MISSING
        if len(found) > 1:
            found = _most_literal(found)
        if len(found) > 1:
            raise AssertionError(f"slot table: {display_path(path)} matches {[e['pattern'] for e in found]}")
        return self.slot(found[0], value, path)

    def slot(self, slot, value, path):
        kind = slot["kind"]
        if kind == "refused":
            self.error(slot["code"], path, slot["message"])
            return _MISSING
        needs = slot.get("coupled_input")
        if needs is not None and needs["port"] not in self.r.coupled_inputs:
            self.error(needs["code"], path, needs["message"])            # taken only beside a coupled input
            return _MISSING
        if kind == "structural":
            if slot.get("read_types") is not None and not self._physics_types() & set(slot["read_types"]):
                self.error("E-CONTRACT", path, slot["unread_message"])     # an object no physics of this run reads
                return _MISSING
            if "LIST" in slot["forms"] and (isinstance(value, list) or "OBJECT" not in slot["forms"]):
                if not isinstance(value, list):          # a slot of both forms reads an object as one
                    self.error("E-VALUE-FORM", path, "expected a list")
                    return None
                return [self.node(v, path + [i]) for i, v in enumerate(value)]
            return self.obj(slot, value, path)
        if kind in ("bool", "enum") and slot.get("read_types") is not None \
                and not self._physics_types() & set(slot["read_types"]):
            self.error("E-CONTRACT", path, slot["unread_message"])   # a flag or choice no physics of this run reads
            return _MISSING
        handler = getattr(self, f"leaf_{kind}")
        return handler(slot, value, path)

    def obj(self, slot, value, path):
        if not isinstance(value, dict):
            self.error("E-VALUE-FORM", path, "expected an object" + self.library_name_hint(value, path))
            return None
        out = {}
        keys = slot.get("keys") if slot else None
        for k, v in value.items():
            child = path + [k]
            if keys == "material":
                from .materials import check_local_name
                problem = check_local_name(k, display_path(child))
                if problem is not None:
                    self.add(problem, child)
            foreign = self.foreign_model_key(path, k, value)
            if foreign is not None:
                self.error("E-KEY-UNKNOWN", child, foreign)
                continue
            result = self.node(v, child)
            if result is not _MISSING and not (k == "accept" and result is None):
                out[k] = result
            if self.beside:
                out.update(self.beside)
                self.beside = {}
        self.requirements(path, value)
        self.defaults(path, value, out)
        return out

    def library_name_hint(self, value, path) -> str:
        """What to write for a library name in place of a record (``"materials": {"wall": "physmat:copper"}``): where the
        name goes when this physics reads that library material, and otherwise that it needs a record."""
        from .materials import LIBRARY_PREFIX, _gives, library_names, resolve_reference
        if len(path) != 2 or path[0] != "materials" or not isinstance(value, str):
            return ""
        if value.removeprefix(LIBRARY_PREFIX) not in library_names():
            return (f" of this material's values; the library has no material {value.removeprefix(LIBRARY_PREFIX)!r}"
                    if value.startswith(LIBRARY_PREFIX) else "")
        name = LIBRARY_PREFIX + value.removeprefix(LIBRARY_PREFIX)
        policy = self.table.policy()
        keys = policy.get("library_properties") or ()
        target, _found = resolve_reference(name, {}, "materials", policy.get("library", "none"), keys)
        values = ': a record of values, such as {"thermal_conductivity": "1 W/(m K)"}. '
        if target is None or not _gives(value.removeprefix(LIBRARY_PREFIX), keys):
            return f'{values}This physics does not read "{name}" from the library; write the values it needs'
        reads = policy.get("reads") or {}
        types = self._physics_types()
        one = len(types) == 1 and self.r.geometry_complexes is None          # a multiphysics document's view has a cache
        if not one or "dynamic_viscosity" in reads.get(next(iter(types)), ()) or name == LIBRARY_PREFIX + "vacuum":
            # whether the library will do depends on the part (a fluid, one of several physics): no promise
            return f'{values}Write the values this physics needs'
        return f'{values}A library material needs no record: write "{name}" where the geometry says "{path[1]}"'

    def foreign_model_key(self, path, key, value) -> str | None:
        """The refusal of a key that belongs to another ``model`` than this object's (``models`` slots)."""
        for e in self.table.children(path, self.tree):
            if (e.get("models") and e["kind"] != "refused" and isinstance(value.get("model"), str)
                    and slots.compile_pattern(e["pattern"])[-1].name == key and value["model"] not in e["models"]):
                return f'"{key}" is a key of {" and ".join(e["models"])}, not of the model {value["model"]}'
        return None

    def requirements(self, path, value) -> None:
        for e in self.table.children(path, self.tree):
            name = slots.compile_pattern(e["pattern"])[-1].name
            if e.get("models") and value.get("model") not in e["models"]:
                continue
            if e.get("required") and name not in value and "default" not in e:
                self.error("E-KEY-MISSING", path + [name], f"{display_path(path) or 'the document'} needs "
                                                           f"{name}")

    def defaults(self, path, value, out) -> None:
        for e in self.table.children(path, self.tree):
            name = slots.compile_pattern(e["pattern"])[-1].name
            if "default" not in e or name in value:
                continue
            condition = e.get("default_if")
            if condition is not None and condition not in value:
                continue
            default = copy.deepcopy(e["default"])
            where = path + [name]
            self.r.defaults_applied.append({"path": display_path(where), "value": default,
                                            "reason": e.get("default_reason", "default")})
            if default is None:
                continue                  # an absence (no source, no body force): nothing to resolve
            saved, self.recording = self.recording, False      # a default is no authored input
            try:
                resolved = self.slot(e, reader.read(default), where)
            finally:
                self.recording = saved
            if resolved is not _MISSING:
                out[name] = resolved

    def unknown(self, path) -> None:
        key, parent = path[-1], path[:-1]
        where = display_path(parent) or "the document"
        if isinstance(key, int):
            self.error("E-VALUE-FORM", parent, f"{where} is not a list")
            return
        siblings = self.table.sibling_names(parent, self.tree)
        hints = difflib.get_close_matches(key, siblings, n=3, cutoff=0.7)
        words = _registry_words()
        for e in self.table.children(parent, self.tree):
            q = e.get("quantity")
            name = slots.compile_pattern(e["pattern"])[-1].name
            if q and key in words.get(units.quantity(q).base, ()) and name not in hints:
                hints.append(name)
        message = f'unknown key "{key}" in {where}.'
        old = _old_keys.suggest(key, display_path(parent))
        if old is not None and old[0] not in hints:
            new, note = old
            message += f' "{key}" is the format 0.2 name; write {new}' + (f" ({note})" if note else "") + "."
        if hints:
            message += " Did you mean " + " or ".join(hints) + "?"
        elif siblings and old is None:
            message += " Keys here: " + ", ".join(siblings) + "."
        self.error("E-KEY-UNKNOWN", path, message)

    # leaves
    def leaf_format(self, slot, value, path):
        return value

    def leaf_string(self, slot, value, path):
        if not isinstance(value, str):
            self.error("E-VALUE-FORM", path, "expected a string")
            return None
        return value

    def leaf_id(self, slot, value, path):
        if not isinstance(value, str) or not value:
            self.error("E-VALUE-FORM", path, "expected a non-empty name")
            return None
        return value

    def leaf_bool(self, slot, value, path):
        if not isinstance(value, bool):
            self.error("E-VALUE-FORM", path, "expected true or false")
            return None
        return value

    def leaf_index(self, slot, value, path):
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            self.error("E-VALUE-FORM", path, "expected an index: an integer 0, 1, 2, ...")
            return None
        return value

    def leaf_selector(self, slot, value, path):
        if not isinstance(value, (str, dict)):
            self.error("E-VALUE-FORM", path, "a selection is a name or a selector object")
            return None
        return copy.deepcopy(value)

    def leaf_path(self, slot, value, path):
        if not isinstance(value, str):
            self.error("E-VALUE-FORM", path, "expected a dotted path such as physics.em1.vacuum_wavelength")
            return None
        return value

    def leaf_study_values(self, slot, value, path):
        return value                      # read after the walk, against study.parameter

    def leaf_enum(self, slot, value, path):
        refused = slot.get("refused_values", {})
        if isinstance(value, str) and value in refused:
            self.error("E-CONTRACT", path, refused[value])
            return None
        if isinstance(value, dict) and "OBJECT" in slot.get("forms", ()):
            return self.obj(slot, value, path)        # an enum or an object (a cavity boundary)
        allowed = slot["values"]
        if isinstance(value, dict) and slot.get("object_message"):
            self.error("E-CONTRACT", path, slot["object_message"])
            return None
        if value in allowed and type(value) is type(allowed[allowed.index(value)]):
            return value
        text = ", ".join(json.dumps(v) for v in allowed)
        message = f"{json.dumps(value, default=str, ensure_ascii=False)} is not one of {text}."
        if isinstance(value, str):
            close = difflib.get_close_matches(value, [v for v in allowed if isinstance(v, str)], n=1, cutoff=0.6)
            if close:
                message += f' Did you mean "{close[0]}"?'
        self.error("E-VALUE-FORM", path, message)
        return None

    def leaf_ref(self, slot, value, path):
        if value is None and slot.get("nullable"):
            return None
        if isinstance(value, dict) and "OBJECT" in slot.get("forms", ()):
            return self.obj(slot, value, path)
        if not isinstance(value, str) or not value:
            self.error("E-VALUE-FORM", path, 'a material reference is a local name or "physmat:<Name>"'
                       + (", or null for void" if slot.get("nullable") else ""))
            return None
        self.refs.append((path, value))
        return value

    def leaf_accept(self, slot, value, path):
        if not isinstance(value, dict) or not value:
            self.error("E-VALUE-FORM", path, 'accept is an object {"<W-CODE>": "<reason>"}')
            return None
        good = {}
        for code, reason in value.items():
            if code not in units.DIAGNOSTIC_CODES:
                self.error("E-KEY-UNKNOWN", path + [code], f'"{code}" is not a diagnostic code')
            elif units.DIAGNOSTIC_CODES[code]["severity"] == "error":
                self.error("E-VALUE-FORM", path + [code], f"{code} is an error; errors cannot be acknowledged")
            elif is_engine_code(code):               # any warning of an engine: each is accepted by its name
                problem = engine_accept_problem(reason, code)
                if problem is not None:
                    self.error("E-VALUE-FORM", path + [code], problem)
                else:
                    good[code] = reason
            elif not isinstance(reason, str) or not reason.strip():
                self.error("E-VALUE-FORM", path + [code], "an acknowledgement gives its reason as a string")
            else:
                good[code] = reason
        self.r.accepts[display_path(path[:-1])] = good
        return None

    def leaf_display_unit(self, slot, value, path):
        name = path[-1]
        groups = units.display_groups()
        if name in groups:
            menu = groups[name]["menu"]
            grid = units.length_to_pm(1, value) if isinstance(value, str) and name == "length" else None
            if grid is None or grid.error is not None or grid.unit not in menu:
                self.error("E-UNIT-NOT-ACCEPTED", path, f"{json.dumps(value, default=str)} is not on the {name} "
                                                        f"display menu: {' '.join(menu)}")
                return None
            return grid.unit
        if name not in units.names():
            close = list(dict.fromkeys(difflib.get_close_matches(name, list(groups) + units.names(), n=3,
                                                                 cutoff=0.75)))[:2]
            self.error("E-KEY-UNKNOWN", path, f'display_units takes a quantity name or a display group '
                                              f'({", ".join(groups)}), not "{name}".'
                                              + (" Did you mean " + " or ".join(close) + "?" if close else ""))
            return None
        if not isinstance(value, str):
            self.error("E-VALUE-FORM", path, "a display unit is a unit string")
            return None
        c = units.convert(f"1 {value}", name, path=display_path(path))
        if c.error is not None:
            self.add(Diagnostic(c.error.code, c.error.path, f'display unit "{value}" for {name}: {c.error.message}'),
                     path)
            return None
        return c.text.split(" ", 1)[1]

    def leaf_length_unit(self, slot, value, path):
        if not isinstance(value, str):
            self.error("E-VALUE-FORM", path, f"a length_unit is one of {' '.join(units.LENGTH_UNITS)}"
                       + ('; a numeric unit such as {"in_m": ...} is not read' if isinstance(value, dict) else ""))
            return None
        grid = units.length_to_pm(1, value, path=display_path(path))
        if grid.error is not None:
            self.add(grid.error, path)
            return None
        if grid.unit != value:
            self.spelling_fix(path, value, grid.unit)
        return grid.unit

    def leaf_depth(self, slot, value, path):
        if value is None:
            self.record(path, None, {"authored": None, "value": None, "unit": "m"})
            return None
        return self.leaf_quantity({**slot, "quantity": "depth", "forms": ["QS", "AV"]}, value, path)

    def leaf_count_list(self, slot, value, path):
        if not isinstance(value, list) or not 2 <= len(value) <= 3:
            self.error("E-VALUE-FORM", path, "subdivision_count is a list of 2 or 3 integer counts")
            return None
        c = units.convert_array(value, slot["quantity"], path=display_path(path))
        self.extend(c.diagnostics, path)
        if not c.ok:
            return None
        out = [int(e.exact) for e in c.entries]
        self.record(path, None, {"authored": copy.deepcopy(value), "value": out, "unit": "1"})
        return out

    def leaf_parameter(self, slot, value, path):
        ok = isinstance(value, str) or _number(value)
        if path[-1] == "range":
            ok = isinstance(value, list) and len(value) == 2 and all(isinstance(v, str) or _number(v) for v in value)
            if not ok:
                self.error("E-VALUE-FORM", path, "a parameter range is [lo, hi]")
                return None
        elif not ok:
            self.error("E-VALUE-FORM", path, "a parameter value is a quantity string, a number or an expression")
            return None
        self.v1_parameters.append(path)
        return copy.deepcopy(value)

    def leaf_shape(self, slot, value, path):
        where = display_path(path)
        if self.form == "v1":
            if not (isinstance(value, str) or _number(value)):
                self.error("E-VALUE-FORM", path, "a shape number is a bare number in the component's length_unit "
                                                 "or an expression")
                return None
            self.v1_shapes.add(where)
            return copy.deepcopy(value)
        if not _number(value):
            self.error("E-VALUE-FORM", path, "a shape number is a bare number, read in geometry.length_unit")
            return None
        if self.flat_unit is None:
            return None                   # the length_unit refusal is reported at its own path
        grid = units.length_to_pm(value, self.flat_unit, path=where)
        if self.form != "frame" and grid.error is None:
            grid = self.flat_grid(grid, value, path, where)
        if self.form == "frame":                  # one W-PM-ROUNDING per frame document (``_frame_rounding``)
            moved = [d for d in grid.diagnostics if d.code == "W-PM-ROUNDING"]
            self.frame_rounding += [(abs(grid.picometres - grid.exact), where, d.message) for d in moved]
            self.extend([d for d in grid.diagnostics if d.code != "W-PM-ROUNDING"], path)
        else:
            self.extend(grid.diagnostics, path)
        if grid.error is not None:
            return None
        self.r.pm[where] = grid.picometres
        metres = units.pm_to_m(grid.picometres)
        self.record(path, Fraction(grid.picometres, 10 ** 12),
                    {"authored": value, "value": metres, "unit": "m", "length_unit": self.flat_unit})
        return metres

    def flat_grid(self, grid, value, path, where):
        """A flat block's number on the grid (``geometry_document.round_once``); the width or height of a ``rect`` so that its
        far side is rounded once (``geometry_document.size_on_grid``). Any of them may be computed from numbers as large as
        the domain's."""
        from .geometry_document import _rounding, round_once, size_on_grid
        shape = _lookup(self.tree, path[:-1]) if path[-1] in ("w", "h") else None
        start = shape.get({"w": "x", "h": "y"}[path[-1]]) if isinstance(shape, dict) and shape.get("type") == "rect" else None
        near = units.length_to_pm(start, self.flat_unit) if _number(start) else None
        k = round_once(grid.exact, self.flat_size) if near is None or near.error is not None else size_on_grid(
            near.exact, grid.exact, self.flat_size)
        if k == grid.picometres:
            return grid
        return replace(grid, picometres=k, diagnostics=(_rounding(where, value, self.flat_unit, grid.exact, k),))

    # quantities
    def leaf_material_property(self, slot, value, path):
        if slot.get("read_types") is not None and not self._physics_types() & set(slot["read_types"]):
            self.error("E-CONTRACT", path, slot["unread_message"])     # a property no physics of this run reads
            return None
        if isinstance(value, str) and value.startswith("physmat:"):
            return self.property_reference(slot, value, path)
        return self.leaf_quantity(slot, value, path)

    def property_reference(self, slot, value, path):
        """A local record's property written as ``"physmat:<record>"``: the record's temperature table, read
        where the run's physics reads a table of that property (``materials.property_reference``)."""
        from .materials import PROPERTY_REFERENCE_KEYS, property_reference
        name, where = slot["quantity"], display_path(path)
        if name not in PROPERTY_REFERENCE_KEYS:
            self.error("E-CONTRACT", path, f'"{value}": a physmat reference is taken by '
                                           + ", ".join(PROPERTY_REFERENCE_KEYS[:-1]) + f" and {PROPERTY_REFERENCE_KEYS[-1]} only (a temperature table); "
                                           f"{name} takes a value")
            return None
        if slot.get("model_types") is None:                            # a physics entry's own property
            self.error("E-CONTRACT", path, f'"{value}" names a temperature table, and {name} takes a value here. A table is read from a '
                                           f"material of the document (materials.<m>.{name}), by the types that take one")
            return None
        if not self._reads_models(slot):
            self.error("E-CONTRACT", path, f'"{value}" names a temperature table; ' + slot["model_message"])
            return None
        if name == "electrical_conductivity":
            from .materials import SECOND_DEFINITION_KEYS
            record = _lookup(self.tree, path[:-1])
            second = [k for k in SECOND_DEFINITION_KEYS if isinstance(record, dict) and k in record]
            if second:
                self.error("E-CONTRACT", path, f'"{value}" defines sigma(T) by its table, and '
                                               f"{', '.join(second)} beside it would define it a second time (a "
                                               "linear_resistivity model); give one: the table reference or the "
                                               "model")
                return None
        table, found = property_reference(value, name, where)
        self.extend(found, path)
        if table is None:
            return None
        self.record(path, None, {"authored": value, "value": copy.deepcopy(table), "unit": units.quantity(name).unit})
        return table

    def _reads_models(self, slot) -> bool:
        """Whether a physics of this run reads a model of the slot: one of its ``model_types``, or one of its
        ``coupled_model_types`` whose input port a coupling feeds."""
        types, coupled = self._physics_types(), slot.get("coupled_model_types") or {}
        return bool(types & set(slot["model_types"])) or any(
            port in self.r.coupled_inputs for name, port in coupled.items() if name in types)

    def _physics_types(self) -> set:
        physics = self.tree.get("physics") if isinstance(self.tree.get("physics"), dict) else {}
        return {p.get("type") for p in physics.values() if isinstance(p, dict)}

    def leaf_quantity(self, slot, value, path, *, record: bool = True, accept: dict | None = None):
        forms = set(slot.get("forms", ()))
        name = slot["quantity"]
        qo = units.quantity(name)
        authored = value
        if isinstance(value, str) and value in slot.get("words", ()):      # a word in place of a number, such as "flat"
            self.record(path, None, {"authored": value, "value": value, "unit": qo.unit}, record)
            return value
        if slot.get("array_keys") and isinstance(value, dict):
            for key, quantity in slot["array_keys"].items():
                if key in value:
                    got = self.leaf_quantity({"quantity": quantity, "forms": ["QS"]}, value[key], path + [key])
                    if got is not None:
                        self.beside[key] = got
            value = {k: v for k, v in value.items() if k not in slot["array_keys"]}
        if isinstance(value, dict) and "AV" in forms and "accept" in value:
            extra = sorted(set(value) - {"value", "accept"})
            if extra:
                self.error("E-KEY-UNKNOWN", path + [extra[0]], 'an annotated value holds "value" and "accept"')
                return None
            if "value" not in value:
                self.error("E-KEY-MISSING", path + ["value"], 'an annotated value needs "value"')
                return None
            self.leaf_accept(slot, value["accept"], path + ["accept"])
            accept = self.r.accepts.get(display_path(path), {})
            value, path = value["value"], path + ["value"]
            forms = forms - {"AV", "MODEL"}
        where = display_path(path)
        if value is None:
            if "NULL" in forms:
                return None
            self.error("E-VALUE-FORM", path, f"{name} takes a value here, not null")
            return None
        if qo.complex and forms & {"CX", "NK"} and not (isinstance(value, dict) and (
                "model" in value or ("values" in value and "TA" in forms))):
            if isinstance(value, bool) or not isinstance(value, (str, int, Decimal, dict, list)):
                self.error("E-VALUE-FORM", path, f"{name} takes a number or {self._complex_form(qo)}")
                return None
            c = units.convert_complex(value, name, path=where)
            self.extend(c.diagnostics, path, accept)
            if not c.ok:
                return None
            self.spelling_check(path, value, c)
            out = c.value
            self.record(path, c.exact, {"authored": copy.deepcopy(authored), "value": {"re": out.real,
                                                                                        "im": out.imag},
                                        "unit": qo.unit}, record)
            return out
        if isinstance(value, bool):
            self.error("E-VALUE-FORM", path, f"{name} takes {self._forms_text(forms, qo)}, not true or false")
            return None
        if isinstance(value, (str, int, Decimal)):
            if not forms & {"QS", "BD", "BC"}:
                self.error("E-VALUE-FORM", path, f"{name} takes {self._forms_text(forms, qo)} here")
                return None
            c = units.convert(value, name, path=where)
            found = c.diagnostics
            if slot.get("domain_hint"):
                found = [replace(d, message=f"{d.message} {slot['domain_hint']}") if d.code == "E-DOMAIN" else d
                         for d in found]
            self.extend(found, path, accept)
            if not c.ok:
                return None
            if isinstance(value, str) and units.normalize(value) != value:
                self.spelling_fix(path, value, units.normalize(value))
            limit = slot.get("maximum")
            if limit is not None and c.exact > units.convert(limit, name).exact:
                self.error("E-DOMAIN", path, f"{value} is above {limit}, the largest {name} this reader takes")
                return None
            self.r.conversions[where] = c
            out = int(c.exact) if qo.kind == "count" else c.value
            self.record(path, c.exact, {"authored": copy.deepcopy(authored), "value": out, "unit": qo.unit}, record)
            return out
        if isinstance(value, list):
            if "SL" not in forms:
                unit = "" if qo.bare else f'"unit": "{qo.unit}", '
                how = f': {{{unit}"values": [..]}}' if "TA" in forms else ""
                self.error("E-VALUE-FORM", path, f"{name} takes {self._forms_text(forms, qo)} here, not a list{how}")
                return None
            if slot.get("list_types") is not None and not self._physics_types() & set(slot["list_types"]):
                self.error("E-VALUE-FORM", path, slot["list_message"])         # a list this run does not read
                return None
            if slot.get("range"):
                return self.range(slot, value, path, authored, accept, record)
            return self.array(name, value, path, authored, accept, record)
        if isinstance(value, dict):
            if "model" in value and "MODEL" not in forms and slot.get("model_message"):
                self.error("E-CONTRACT", path, slot["model_message"])          # a model refused by name
                return None
            if "model" in value and "MODEL" in forms and slot.get("model_types") is not None \
                    and not self._reads_models(slot):
                self.error("E-CONTRACT", path, slot["model_message"])          # a model this run does not read
                return None
            reader_ = (slot.get("model_readers") or {}).get(value["model"]) \
                if "MODEL" in forms and isinstance(value.get("model"), str) else None
            if reader_ is not None and not self._physics_types() & set(reader_["types"]):
                self.error("E-CONTRACT", path, reader_["message"])             # one model this run does not read
                return None
            if "model" in value and "MODEL" in forms:
                out = self.obj(slot, value, path)
                from .materials import check_record_model
                self.extend(check_record_model(value, where), path)
                return out
            if "TA" in forms and TIME_STEP_KEYS & set(value) and slot["pattern"] == "study.time":
                return self.time_steps(name, value, path, authored, accept, record)
            if "values" in value and "TA" in forms and not set(slot.get("object_keys", ())) & set(value):
                if slot.get("array_types") is not None and not self._physics_types() & set(slot["array_types"]):
                    self.error("E-VALUE-FORM", path, slot["array_message"])      # a tensor this run does not read
                    return None
                return self.array(name, value, path, authored, accept, record)
            if "CO" in forms:
                return self.components(slot, value, path, accept, record)
            if "OBJECT" in forms and not (slot.get("object_only") and not set(slot["object_keys"]) & set(value)):
                return self.obj(slot, value, path)          # a typed object whose keys are slots
            self.error("E-VALUE-FORM", path, f"{name} takes {self._forms_text(forms, qo)} here, not this object")
            return None
        self.error("E-VALUE-FORM", path, f"{name} takes {self._forms_text(forms, qo)} here")
        return None

    def array(self, name, value, path, authored, accept, record=True):
        c = units.convert_array(value, name, path=display_path(path))
        self.extend(c.diagnostics, path, accept)
        if not c.ok:
            return None
        unit = value.get("unit") if isinstance(value, dict) else None
        if isinstance(unit, str) and units.normalize(unit) != unit:
            self.spelling_fix(path + ["unit"], unit, units.normalize(unit))
        if isinstance(value, list):
            for i, v in enumerate(value):
                if isinstance(v, str) and units.normalize(v) != v:
                    self.spelling_fix(path + [i], v, units.normalize(v))
        exact = [e.exact for e in c.entries]
        qo = units.quantity(name)
        if _absolute_temperature(qo):
            labels = _labels(value["values"], "values") if isinstance(value, dict) else _labels(value, "")
            if len(labels) != len(c.entries):
                labels = [f"[{i}]" for i in range(len(c.entries))]
            self.r.temperature_lists[display_path(path)] = TemperatureList(qo.name, value,
                                                                           tuple(zip(labels, c.entries)))
        out = [int(e) for e in exact] if qo.kind == "count" else list(c.values)
        self.record(path, exact, {"authored": copy.deepcopy(authored), "value": out, "unit": qo.unit}, record)
        return out

    def time_steps(self, name, value, path, authored, accept, record=True):
        """The instants of ``{"unit", "start", "stop", "steps"}``: ``steps`` equal steps, so ``steps`` + 1 instants with
        both ends. Each is start + (stop - start) k / steps in exact fractions, rounded once, as the same decimal
        instants written out in ``values`` are."""
        before = len(self.r.diagnostics)
        for key in sorted(set(value) - TIME_STEP_KEYS - {"unit"}):
            if key == "values":
                self.error("E-CONTRACT", path + [key], 'the times are either "values" or "start", "stop" and "steps", not both')
            else:
                self.error("E-KEY-UNKNOWN", path + [key], 'times by steps hold "unit", "start", "stop" and "steps"')
        for key in ("start", "stop", "steps"):
            if key not in value:
                self.error("E-KEY-MISSING", path + [key], f'times by steps need "{key}"')
            elif not _number(value[key]):
                self.error("E-VALUE-FORM", path + [key], f'"{key}" is a bare number' + (
                    "" if key == "steps" else ', in the "unit" beside it'))
        if len(self.r.diagnostics) > before:
            return None
        steps = value["steps"]
        if not isinstance(steps, int):
            self.error("E-VALUE-FORM", path + ["steps"], '"steps" is an integer: the number of equal steps')
            return None
        if not 1 <= steps <= MAX_TIME_STEPS:
            self.error("E-DOMAIN", path + ["steps"], f'"steps" is from 1 to {MAX_TIME_STEPS}, not {steps}')
            return None
        kind = next(iter(self._physics_types() & set(TIME_LIMITS)), None)
        if kind is not None:
            module, constant = TIME_LIMITS[kind]
            most = getattr(importlib.import_module(f"{__package__}.{module}"), constant)
            if steps + 1 > most:
                self.error("E-DOMAIN", path + ["steps"], f"{steps:,} steps are {steps + 1:,} times; {kind} takes at most {most:,} times")
                return None
        if "unit" not in value:
            self.error("E-UNIT-MISSING", path + ["unit"], 'times by steps need the key "unit" beside "start" and "stop", such as '
                                                          '"unit": "s"')
            return None
        ends = {"unit": value["unit"], "values": [value["start"], value["stop"]]}
        c = units.convert_array(ends, name, path=display_path(path))
        at = display_path(path)
        named = {f"{at}.values[0]": f"{at}.start", f"{at}.values[1]": f"{at}.stop"}
        self.extend([replace(d, path=named.get(d.path, d.path)) for d in c.diagnostics], path, accept)
        if not c.ok:
            return None
        unit = value["unit"]
        if isinstance(unit, str) and units.normalize(unit) != unit:
            self.spelling_fix(path + ["unit"], unit, units.normalize(unit))
        first, last = (e.exact for e in c.entries)
        if not last > first:
            self.error("E-DOMAIN", path + ["stop"], f'"stop" is later than "start" ({value["start"]} {unit}), not {value["stop"]}')
            return None
        exact = Instants(first, last, steps)
        out = exact.floats()
        if any(b <= a for a, b in zip(out, out[1:])):
            self.error("E-DOMAIN", path + ["steps"], f"{steps:,} steps from {value['start']} to {value['stop']} {unit} are shorter than "
                                                     "double precision can tell apart: two times are the same number")
            return None
        self.record(path, exact, {"authored": copy.deepcopy(authored), "value": out, "unit": units.quantity(name).unit}, record)
        return out

    def range(self, slot, value, path, authored, accept, record=True):
        name = slot["quantity"]
        if len(value) != 2:
            self.error("E-VALUE-FORM", path, f"a range is [lo, hi]: two quantity strings, lo may be null")
            return None
        lo_raw, hi_raw = value
        out, exact, read = [], [], []
        for i, v in enumerate(value):
            if v is None and i == 0:
                out.append(None)
                exact.append(None)
                continue
            if not isinstance(v, str):
                self.error("E-VALUE-FORM", path + [i], f"a range bound is a quantity string such as \"1.2 um\"")
                return None
            c = units.convert(v, name, path=display_path(path + [i]))
            self.extend(c.diagnostics, path + [i], accept)
            if not c.ok:
                return None
            out.append(c.value)
            exact.append(c.exact)
            read.append((f"[{i}]", c))
        if _absolute_temperature(units.quantity(name)):
            self.r.temperature_lists[display_path(path)] = TemperatureList(units.quantity(name).name, value,
                                                                           tuple(read))
        if exact[0] is not None and not exact[0] < exact[1]:
            self.error("E-DOMAIN", path, f"the range [{lo_raw}, {hi_raw}] needs lo < hi")
            return None
        self.record(path, exact, {"authored": copy.deepcopy(authored), "value": out, "unit": units.quantity(name).unit},
                    record)
        return out

    def components(self, slot, value, path, accept, record=True):
        allowed = slot.get("components", ["x", "y", "z"])
        out = {}
        for k, v in value.items():
            if k not in allowed:
                self.error("E-KEY-UNKNOWN", path + [k], f'a component object takes {", ".join(allowed)}')
                continue
            if not isinstance(v, str) and not _number(v):
                self.error("E-VALUE-FORM", path + [k], "a component is a quantity string")
                continue
            got = self.leaf_quantity({"quantity": slot["quantity"], "forms": ["QS"]}, v, path + [k], record=record,
                                     accept=accept)
            if got is not None:
                out[k] = got
        return out

    @staticmethod
    def _complex_form(qo) -> str:
        return '{"n": .., "k": ..}' if qo.base == "refractive_index" else '{"re": .., "im": ..}'

    @staticmethod
    def _forms_text(forms, qo) -> str:
        words = {"QS": "a quantity string", "TA": "a tagged array", "SL": "a list of at most 3 quantity strings",
                 "CO": "a component object", "BD": "a number", "BC": "an integer", "NULL": "null",
                 "MODEL": "a model object", "CX": '{"re": .., "im": ..}', "NK": '{"n": .., "k": ..}',
                 "OBJECT": "an object"}
        listed = [words[f] for f in ("QS", "BD", "BC", "TA", "SL", "CO", "CX", "NK", "MODEL", "OBJECT", "NULL")
                  if f in forms]
        if "QS" in forms and qo.bare and "BD" not in forms:
            listed[0] = "a number"
        if qo.bare:
            listed = ["a list of at most 3 numbers" if text == words["SL"] else text for text in listed]
        return " or ".join(listed) or "no value"

    # records
    def record(self, path, exact, entry, record=True) -> None:
        where = display_path(path)
        if exact is not None:
            self.r.exact[where] = exact
        if record and self.recording:
            self.r.authored[where] = entry.get("authored")
            self.r.inputs[where] = entry

    def spelling_fix(self, path, written, fixed) -> None:
        self.r.spelling_fixes.append({"path": display_path(path), "written": written, "fix": fixed})

    def spelling_check(self, path, value, conversion) -> None:
        if isinstance(value, str) and units.normalize(value) != value:
            self.spelling_fix(path, value, units.normalize(value))

    # after the walk
    def finish(self) -> None:
        self.depth_rules()
        if self.form == "v1" and not self.geometry_errors and isinstance(self.r.si, dict):
            self.version_1()
        self.materials()
        self.study_values()
        self.controls()
        self._frame_rounding()

    def _frame_rounding(self) -> None:
        """One W-PM-ROUNDING for a frame block's shape numbers that moved onto the pm grid: their count and the
        largest move, at its path (one warning per number buried the others: a 12-chord arch gave 16)."""
        if not self.frame_rounding:
            return
        if len(self.frame_rounding) == 1:
            _shift, where, message = self.frame_rounding[0]
            self.add(Diagnostic("W-PM-ROUNDING", where, message), ["geometry"])
            return
        shift, where, message = max(self.frame_rounding, key=lambda t: t[0])
        self.add(Diagnostic("W-PM-ROUNDING", where, (
            f"{len(self.frame_rounding)} shape numbers of the frame block moved onto the pm grid by 1e-3 pm or more; "
            f"the largest move is at {where}: {message}")), ["geometry"])

    def depth_rules(self) -> None:
        g = self.tree.get("geometry")
        if self.form not in ("rect", "regions") or not isinstance(g, dict):
            return
        dom = g.get("domain")
        three_d = isinstance(dom, dict) and ("zmin" in dom or "zmax" in dom)
        if three_d and "depth" in g:
            self.error("E-KEY-UNKNOWN", ["geometry", "depth"], "a 3D geometry block has no depth")
        elif not three_d and "depth" not in g:
            self.error("E-KEY-MISSING", ["geometry", "depth"], "a planar geometry block gives its depth: a length "
                                                               "such as \"40 mm\", or null for per metre of depth")

    def version_1(self) -> None:
        from .geometry_document import GeometryError, _pick, as_double, parse, to_flat
        try:
            model = parse(self.tree)
        except GeometryError as exc:
            self.extend(from_exception(exc), ["geometry"])
            return
        self.r.geometry_model = model
        self.extend([d for d in model.diagnostics if d.code in ("I-PM-ROUNDING", "W-PM-ROUNDING", "I-LAYER-CLIPPED", "I-SHAPE-CLIPPED")], ["geometry"])
        units_of = {}
        for cname, comp in model.components.items():
            units_of[f"geometry.components.{cname}"] = comp.length_unit
        for where, k in model.pm_values.items():
            if where not in self.v1_shapes:
                continue
            component = ".".join(where.split(".")[:3])
            self.r.pm[where] = k
            self.r.exact[where] = Fraction(k, 10 ** 12)
            self.r.authored[where] = _lookup(self.tree, reader.split_path(where))
            self.r.inputs[where] = {"authored": copy.deepcopy(self.r.authored[where]), "value": units.pm_to_m(k),
                                    "unit": "m", "length_unit": units_of.get(component)}
            _assign(self.r.si, reader.split_path(where), units.pm_to_m(k))
        for path in self.v1_parameters:
            name = path[2]
            value, kind = model.parameters[name]
            where = display_path(path)
            if path[-1] == "range":
                ends = _lookup(self.tree, path)
                try:
                    bounds = [units.convert(v, "length").value if isinstance(v, str) and units.is_quantity_text(v)
                              else as_double(v, f"{where}[{i}]", "range end") if isinstance(v, int) and _number(v)
                              else float(v) if _number(v) else v for i, v in enumerate(ends)]
                except GeometryError as exc:
                    self.error(exc.code, reader.split_path(exc.path), str(exc))
                    continue
                _assign(self.r.si, path, bounds)
                continue
            try:                                 # the exact value is kept; its double is what is stored beside it
                si = as_double(Fraction(value) / 10 ** 12 if kind == "length" else value, where)
            except GeometryError as exc:
                self.error(exc.code, path, str(exc))
                continue
            self.r.exact[where] = Fraction(value) / 10 ** 12 if kind == "length" else Fraction(value)
            self.r.authored[where] = copy.deepcopy(_lookup(self.tree, path))
            self.r.inputs[where] = {"authored": self.r.authored[where], "value": si,
                                    "unit": "m" if kind == "length" else "1"}
            _assign(self.r.si, path, si)
        if len(model.components) == 1:
            comp = _pick(model, None)
            homogeneous = not comp.features and "material" not in comp.background
            reads_3d = self.r.kind is not None and _reads_3d(self.r.kind, self.tree)
            if (comp.dimension == "3d" and not reads_3d) or homogeneous:
                try:
                    self.r.geometry_flat = to_flat(model, validation=True)
                except GeometryError as exc:
                    self.extend(from_exception(exc), ["geometry"])

    def materials(self) -> None:
        from .materials import datum_diagnostic, is_thermomechanical, resolve_reference
        policy = self.table.policy()
        local = self.tree.get("materials") if isinstance(self.tree.get("materials"), dict) else {}
        frame_context = None
        for path, value in self.refs:
            where = display_path(path)
            keys = policy.get("library_properties") or ()
            if keys and self.form == "frame":           # a member needs fewer properties than the kind reads
                from .mechanics_frame import library_context, library_needs
                if frame_context is None:               # the loads are read once per document, not per member
                    frame_context = library_context(self.tree)
                keys = library_needs(self.tree, path, frame_context)
            target, found = resolve_reference(value, local, where, policy.get("library", "none"), keys)
            self.extend(found, path)
            if target is None:
                continue
            if target[0] == "library" and is_thermomechanical(target[1]) and not policy.get("library_properties"):
                self.add(Diagnostic("E-CONTRACT", where, f'{where}: "physmat:{target[1]}" is a thermal and '
                                    "mechanical record without an optical model, and this physics reads no "
                                    "library property; write a local record in materials"), path)
                continue
            self.r.refs[where] = target
            if target[0] == "library":
                datum = datum_diagnostic(target[1], where)
                if datum is not None:
                    self.add(datum, path)
                self.library_properties(target[1], policy.get("library_properties") or ())
        reads = policy.get("reads")
        if reads is None:
            return
        physics = self.tree.get("physics") if isinstance(self.tree.get("physics"), dict) else {}
        types = {p.get("type") for p in physics.values() if isinstance(p, dict)}
        wanted = set().union(*(set(reads.get(t, ())) for t in types)) if types else set()
        for mname, record in local.items():
            if not isinstance(record, dict):
                continue
            for key in record:
                if key in slots.MATERIAL_PROPERTIES and key not in wanted:
                    path = ["materials", mname, key]
                    self.add(Diagnostic("I-UNUSED-PROPERTY", display_path(path),
                                        f"no physics of this run reads {key}; it is checked and not used"), path)

    def library_properties(self, name: str, keys) -> None:
        """The resolved record of a library material under its reference (``materials["physmat:Si"]``),
        for a kind that reads ``keys`` from the library: each property physmat gives as one constant
        number, or as a temperature table (``physmat.temperature_table_names()``), which becomes the
        ``temperature_table`` record a local material would give. A property physmat gives as another
        model, or not at all, is left out; the kind refuses the material by name (``E-PROPERTY-MISSING``)."""
        from .materials import library_constant, library_table
        if not keys or not isinstance(self.r.si, dict):
            return
        record = {}
        for key in keys:
            value = library_constant(name, key)
            if value is None:
                value = library_table(name, key)
            if value is not None:
                record[key] = value
        materials = self.r.si.setdefault("materials", {})
        materials.setdefault(f"physmat:{name}", {}).update(record)

    def study_values(self) -> None:
        study = self.tree.get("study")
        if not isinstance(study, dict) or "values" not in study:
            return
        where = ["study", "values"]
        parameter = study.get("parameter")
        if not isinstance(parameter, str):
            self.error("E-KEY-MISSING", ["study", "parameter"], "study.values needs study.parameter, the dotted path "
                                                                 "of the swept value")
            return
        segments = parameter.split(".")
        slot = None
        if segments[0] == "physics" and _lookup(self.tree, segments) is not _MISSING:
            found = self.table.match(segments, self.tree)
            slot = found[0] if len(found) == 1 else None
        if slot is None:
            self.error("E-CONTRACT", ["study", "parameter"], f"{parameter!r} names no value under physics. of this "
                                                             "document; only a physics value can be swept")
            return
        values = study["values"]
        if slot["kind"] == "enum":
            if not isinstance(values, list) or not all(v in slot["values"] for v in values):
                self.error("E-VALUE-FORM", where, f"study.values of {parameter} are a list of {slot['values']}")
                return
            _assign(self.r.si, where, list(values))
            return
        if slot["kind"] not in ("quantity", "material_property"):
            self.error("E-CONTRACT", ["study", "parameter"], f"{parameter!r} is not a value that can be swept")
            return
        qo = units.quantity(slot["quantity"])
        if not qo.bare and (isinstance(values, list) or (isinstance(values, dict) and "unit" not in values)):
            self.error("E-UNIT-MISSING", where, f"study.values of {parameter} ({qo.name}) carry their unit: write a "
                                                f'tagged array such as {{"unit": "{qo.menu[0]}", "values": [...]}}')
            return
        if not isinstance(values, (list, dict)):
            self.error("E-VALUE-FORM", where, "study.values is a tagged array or a list")
            return
        data = values if isinstance(values, dict) else {"values": values}
        if isinstance(values, list) and len(values) > 0 and not all(_number(v) for v in values):
            self.error("E-VALUE-FORM", where, "study.values is a list of numbers here")
            return
        c = units.convert_array(data, qo.name, path=display_path(where))
        self.extend(c.diagnostics, where)
        if not c.ok:
            return
        if not c.entries:
            self.error("E-VALUE-FORM", where, "study.values needs at least one value")
            return
        out = [int(e.exact) if qo.kind == "count" else e.value for e in c.entries]
        raw = values["values"] if isinstance(values, dict) else values
        for i, e in enumerate(c.entries):
            point = display_path(where + [i])
            self.r.exact[point] = e.exact
            self.r.inputs[point] = {"authored": copy.deepcopy(raw[i]), "value": out[i], "unit": qo.unit}
        _assign(self.r.si, where, out)

    def controls(self) -> None:
        mesh = self.tree.get("mesh")
        controls = mesh.get("controls") if isinstance(mesh, dict) else None
        if not isinstance(controls, list) or not controls:
            return
        if self.form != "v1":
            self.error("E-CONTRACT", ["mesh", "controls"], "mesh.controls needs a version 1 geometry block with a 2D "
                                                           "region component; a flat geometry block has no selections "
                                                           "to control")
            return
        grading = {"near", "far", "refinement_distance"}
        for i, entry in enumerate(controls):
            if not isinstance(entry, dict):
                continue
            keys = set(entry) - {"select"}
            path = ["mesh", "controls", i]
            if keys & grading and keys != grading:
                self.error("E-CONTRACT", path, f"a distance grading needs near, far and refinement_distance together, "
                                               f"got {sorted(keys)}")
            elif not keys & grading and (len(keys) != 1 or not keys <= {"circle_segment_count", "element_size"}):
                self.error("E-CONTRACT", path, f"expected circle_segment_count, element_size, or near+far+"
                                               f"refinement_distance, got {sorted(keys)}")
            n = entry.get("circle_segment_count")
            if isinstance(n, int) and not isinstance(n, bool) and n < 8:
                self.error("E-DOMAIN", path + ["circle_segment_count"], f"{n} is below 8, meshine's floor")


def _lookup(tree, segments):
    node = tree
    for s in segments:
        if isinstance(node, dict) and isinstance(s, str) and s in node:
            node = node[s]
        elif isinstance(node, list) and isinstance(s, int) and 0 <= s < len(node):
            node = node[s]
        else:
            return _MISSING
    return node


def _assign(tree, segments, value) -> None:
    node = tree
    for s in segments[:-1]:
        if isinstance(node, dict) and s in node and node[s] is not None:
            node = node[s]
        elif isinstance(node, list) and isinstance(s, int) and s < len(node) and node[s] is not None:
            node = node[s]
        else:
            return
    if isinstance(node, (dict, list)):
        try:
            node[segments[-1]] = value
        except (IndexError, TypeError):
            pass


# -- the document ---------------------------------------------------------------------------------

def _build(result: Resolution) -> None:
    """Build the Document, run the kind's validation and the cross-checks."""
    from .checks import cross_checks
    from .diagnostics import CodedError, note_unused_accepts
    from .schema import Document
    errors_before = bool(result.diagnostics.errors)
    doc = Document._from_resolution(result)
    result._document = doc
    if errors_before:
        return
    # the entry's accept covers what the kind finds from here on; the reader's value warnings and the
    # cross-checks of the geometry are acknowledged beside their own value or block
    accepts = _entry_accepts(result)
    result.diagnostics.accepts = accepts
    try:
        _needs_study(doc)
        refuse_other_kinds(result.tree)             # by name, before a kind says that it does not know the key
        result.kind.validate(doc)
    except CodedError as exc:
        result.diagnostics.extend(from_exception(exc))
    result.diagnostics.accepts = {}
    cross_checks(result, doc)
    result.evaluated = False                  # no later evaluation is kept here
    result.diagnostics.accepts = accepts
    note_unused_accepts(doc)


def _entry_accepts(result: Resolution) -> dict:
    """``{code: reason}`` of ``physics.<name>.accept`` (a document a kind solves has one entry)."""
    out = {}
    for name in result.tree.get("physics") or {}:
        out.update(result.accepts.get(display_path(["physics", name])) or {})
    return out


def _needs_study(doc) -> None:
    """Refuse a document without ``study`` whose type has no default study (the transient types): here, before the
    kind's own checks read the key, so a new kind needs no check of its own."""
    if "study" in doc.si:
        return
    from .diagnostics import DocumentError
    kinds = sorted({p.get("type") for p in doc.si["physics"].values()})
    raise DocumentError(f"study: {' and '.join(map(str, kinds))} has no default study; give one, "
                        '{"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}} for a transient type or '
                        '{"type": "single"} for a steady one', path="study", code="E-KEY-MISSING")


def _reads_3d(kind, tree) -> bool:
    """Whether ``kind`` meshes this document's ``3d`` component itself: its ``geometry_3d``, called
    with the tree when it is a callable (an error it raises is not caught)."""
    flag = getattr(kind, "geometry_3d", False)
    return bool(flag(tree)) if callable(flag) else bool(flag)


def _most_literal(found):
    """Of several slots that match one path, those naming the most of its keys literally: a literal key wins over
    ``*`` at the same place (``initial_temperature.type`` over ``initial_temperature.*``, where one entry takes an
    object of named keys or one value per region)."""
    from .slots import compile_pattern
    counts = [sum(seg.kind == "key" for seg in compile_pattern(e["pattern"])) for e in found]
    return [e for e, n in zip(found, counts) if n == max(counts)]
