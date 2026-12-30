# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The layer stack and material values of a format 0.3 document, for programs that read the same document.

    from simcase.stack import read_stack
    stack = read_stack("column.json")                 # a path, JSON text, a dict or a simcase.Document
    stack.layers                                      # (StackLayer(name, material, z0, z1, thickness), ...) in m
    stack.footprint                                   # ((xmin, xmax), (ymin, ymax)) in m
    stack.value("plane", "electrical_conductivity", temperature=316.5)

The document is read by simcase's own reader first, so it is accepted or refused exactly as ``simcase.run``
would accept or refuse it (``DocumentError`` with its diagnostics). The stack adds no second conversion of a
value: lengths come from the document's 1 pm grid (``geometry_model``), each rounded once to metres as
``float(Fraction(pm, 10**12))``, the same doubles the extruded mesh places its layer interfaces at; a local
material's values are the SI values the reader stored (``Document.si``); a ``physmat:<name>`` record's values
are physmat's own. A temperature table (a local ``temperature_table`` or a physmat ``*_vs_temperature``
record) is evaluated at a temperature by ``physmat``'s table rule and is refused outside its range: nothing is
extrapolated or clamped.

Scope: one ``3d`` component holding exactly one ``layers`` feature whose layers are slabs (each names a
``material``); the footprint is the component's domain rectangle, and the
layers are clipped to its height as the mesh is. Footprint layers, other features, ``2d``
components and void layers are refused (``E-CONTRACT``). Refusals are ``StackError`` (a ``CodedError``: ``code``,
``path``): ``E-KEY-UNKNOWN`` (layer or property name), ``E-PROPERTY-MISSING``, ``E-KEY-MISSING`` (a table read
without a temperature), ``E-DOMAIN`` (a temperature outside a table, NaN or not above 0 K),
``E-UNIT-DIMENSION`` / ``E-UNIT-UNKNOWN`` (a temperature not in kelvin form), ``E-CONTRACT``.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
import physmat
from physmat import units
from physmat.dispersion import OutOfRange
from physmat.kernels import told_apart

from .diagnostics import CodedError
from .materials import LIBRARY_PREFIX

__all__ = ["read_stack", "Stack", "StackLayer", "StackError"]

#: grid points per metre of a version 1 geometry block
_PM_PER_M = 10 ** 12


class _LocalTable:
    """A local ``temperature_table`` as read into SI: linear between its points, refused outside them (the rule of
    physmat's tables and of the heat engine's k(T) model). The table of a ``"physmat:<record>"`` property whose
    record is ``reciprocal_of_linear`` (sigma(T)) is linear in 1/value between its points, as physmat evaluates
    the record."""

    def __init__(self, name: str, key: str, temperature, values, interpolation: str = "linear"):
        self.name, self.key = name, key
        self.temperature = np.asarray(temperature, dtype=float)
        self.values = np.asarray(values, dtype=float)
        self.interpolation = interpolation
        self.range_k = (float(self.temperature[0]), float(self.temperature[-1]))

    def __call__(self, t: float) -> float:
        lo, hi = self.range_k
        if not lo <= t <= hi:
            told = told_apart(t, lo, hi)
            raise OutOfRange(f"{self.name}.{self.key}: temperature {told[0]} K outside the table [{told[1]}, {told[2]}] K; "
                             "a temperature table is not extrapolated")
        if self.interpolation == "reciprocal_of_linear":
            return float(1.0 / np.interp(t, self.temperature, 1.0 / self.values))
        return float(np.interp(t, self.temperature, self.values))


def _is_table(value) -> bool:
    """A physmat temperature table (``physmat.material(name).properties[key].value`` of a ``*_vs_temperature``
    record): callable of a temperature, with a ``range_k``."""
    return callable(value) and isinstance(getattr(value, "range_k", None), tuple)


class StackError(CodedError):
    """A refusal of the stack reader, with a diagnostic code and a path."""


def _metres(k: int) -> float:
    """An integer pm count in metres, rounded once."""
    return float(Fraction(k, _PM_PER_M))


@dataclass(frozen=True)
class StackLayer:
    """One slab layer: its name, its material reference as written, and its extent in metres."""
    name: str
    material: str
    z0: float
    z1: float
    thickness: float


def _document(document):
    from .schema import Document
    if isinstance(document, Document):
        if document.si is None:
            raise StackError("the stack reads a format 0.3 document (\"openphysics\": \"0.3\")",
                             path="openphysics", code="E-CONTRACT")
        return document
    if isinstance(document, dict):
        return Document.from_dict(document)
    if isinstance(document, (bytes, bytearray)) or (isinstance(document, str) and document.lstrip().startswith("{")):
        return Document.loads(document)
    if isinstance(document, (str, Path)):
        return Document.load(document)
    raise TypeError("document: a simcase.Document, a dict, JSON text or a path")


def _temperature(value, path: str) -> float:
    """A temperature in kelvin: a number (K) or a quantity text such as ``"300 K"``."""
    if isinstance(value, bool):
        raise StackError("a temperature is a number in K or a text such as \"300 K\"", path=path, code="E-VALUE-FORM")
    if isinstance(value, (int, float)):
        t = float(value)
        if math.isnan(t):
            raise StackError("the temperature is NaN", path=path, code="E-DOMAIN")
        if not t > 0:
            raise StackError(f"temperature {t:g} K: a temperature is above 0 K", path=path, code="E-DOMAIN")
        return t
    if isinstance(value, str):
        c = units.convert(value, "temperature", path=path)
        if c.error is not None:
            raise StackError(c.error.message, path=path, code=c.error.code)
        return float(c.value)
    raise StackError("a temperature is a number in K or a text such as \"300 K\"", path=path, code="E-VALUE-FORM")


def _table_value(name: str, key: str, temperature, path: str, table) -> float:
    if temperature is None:
        lo, hi = table.range_k
        raise StackError(f"{name}.{key} is a temperature table ({lo:g} K to {hi:g} K); give the temperature",
                         path=path, code="E-KEY-MISSING")
    t = _temperature(temperature, path + ".temperature")
    try:
        return float(table(t))
    except OutOfRange as exc:
        raise StackError(str(exc), path=path, code="E-DOMAIN") from None


class Stack:
    """The slab layers, the footprint and the material values of one document (``read_stack``)."""

    def __init__(self, document, component: str, layers: tuple[StackLayer, ...], footprint):
        self.document = document
        self.component = component
        self.layers = layers
        self.footprint = footprint

    @property
    def levels(self) -> tuple[float, ...]:
        """The layer interfaces in metres, bottom up (``len(layers) + 1`` values)."""
        return (self.layers[0].z0,) + tuple(lay.z1 for lay in self.layers)

    def layer(self, name: str) -> StackLayer:
        for lay in self.layers:
            if lay.name == name:
                return lay
        raise StackError(f"no layer {name!r}; layers: {', '.join(lay.name for lay in self.layers)}",
                         path=f"layers.{name}", code="E-KEY-UNKNOWN")

    def material_of(self, layer_or_material: str) -> str:
        """The material reference of a layer name, or the reference itself when it is one the stack uses."""
        names = {lay.name: lay.material for lay in self.layers}
        if layer_or_material in names:
            return names[layer_or_material]
        if layer_or_material in names.values():
            return layer_or_material
        raise StackError(f"{layer_or_material!r} names no layer and no material of the stack; layers: "
                         f"{', '.join(names)}", path=f"layers.{layer_or_material}", code="E-KEY-UNKNOWN")

    def value(self, layer_or_material: str, key: str, temperature=None):
        """The SI value of property ``key`` (a registry quantity name such as ``electrical_conductivity``) of a
        layer's material, or of a material reference. A constant is returned as stored (a complex value stays
        complex); a temperature table is evaluated at ``temperature`` (K, or a text such as ``"300 K"``) and
        refused outside its range; a given temperature is checked even for a constant."""
        material = self.material_of(layer_or_material)
        path = f"materials.{material}.{key}"
        try:
            quantity = units.quantity(key)
        except units.UnitError:
            raise StackError(f"{key!r} is not a registry quantity name", path=path, code="E-KEY-UNKNOWN") from None
        if temperature is not None:
            _temperature(temperature, path + ".temperature")
        if material.startswith(LIBRARY_PREFIX):
            return self._library_value(material[len(LIBRARY_PREFIX):], key, quantity, temperature, path)
        record = self.document.si["materials"][material]
        if key not in record:
            raise StackError(f"material {material!r} gives no {key}; it gives {', '.join(record) or 'nothing'}",
                             path=path, code="E-PROPERTY-MISSING")
        value = record[key]
        if isinstance(value, dict) and value.get("model") == "temperature_table":
            how = value.get("interpolation", "linear")
            if how not in ("linear", "reciprocal_of_linear"):
                raise StackError(f"material {material!r}: {key} is a table read {how!r}, which the stack does not "
                                 "evaluate", path=path, code="E-CONTRACT")
            table = _LocalTable(material, key, value["temperature"], value["values"], how)
            return _table_value(material, key, temperature, path, table)
        if isinstance(value, dict):
            raise StackError(f"material {material!r}: {key} is a model the stack does not evaluate",
                             path=path, code="E-CONTRACT")
        return value

    def _library_value(self, name: str, key: str, quantity, temperature, path: str):
        prop = physmat.material(name).properties.get(key)
        if prop is None:
            raise StackError(f'"{LIBRARY_PREFIX}{name}" gives no {key}; it gives '
                             f"{', '.join(physmat.material(name).properties)}", path=path, code="E-PROPERTY-MISSING")
        unit = "1" if prop.unit in ("-", "1") else prop.unit
        if unit != quantity.unit:
            raise StackError(f'"{LIBRARY_PREFIX}{name}".{key} is in {prop.unit}, not {quantity.unit}',
                             path=path, code="E-CONTRACT")
        if _is_table(prop.value):
            return _table_value(f"{LIBRARY_PREFIX}{name}", key, temperature, path, prop.value)
        if isinstance(prop.value, (int, float)) and not isinstance(prop.value, bool):
            return float(prop.value)
        raise StackError(f'"{LIBRARY_PREFIX}{name}".{key} is a {type(prop.value).__name__} model, which the stack '
                         "does not evaluate; use a temperature table record", path=path, code="E-CONTRACT")


def read_stack(document, component: str | None = None) -> Stack:
    """The slab layer stack of ``document`` (see the module text): a ``simcase.Document``, a dict, JSON text or a
    path. simcase's reader checks the whole document first and raises ``DocumentError`` when it refuses it."""
    doc = _document(document)
    model = doc.geometry_model
    if model is None:
        raise StackError("the stack reads a version 1 geometry block", path="geometry", code="E-CONTRACT")
    if component is None:
        if len(model.components) != 1:
            raise StackError(f"name a component: {sorted(model.components)}", path="geometry.components",
                             code="E-KEY-MISSING")
        component = next(iter(model.components))
    if component not in model.components:
        raise StackError(f"no component {component!r}; components: {sorted(model.components)}",
                         path=f"geometry.components.{component}", code="E-KEY-UNKNOWN")
    comp = model.components[component]
    where = f"geometry.components.{component}"
    if comp.dimension != "3d":
        raise StackError(f"component {component!r} is {comp.dimension}; the stack reads a 3d component",
                         path=where, code="E-CONTRACT")
    if len(comp.features) != 1 or comp.features[0].type != "layers":
        raise StackError(f"component {component!r}: the stack reads a component holding exactly one layers feature "
                         f"(found {', '.join(f.type for f in comp.features) or 'none'})",
                         path=f"{where}.features", code="E-CONTRACT")
    feature = comp.features[0]
    from .geometry_document import clipped_layers
    kept, below, above = clipped_layers(comp)
    if below or above:
        raise StackError(f"component {component!r}: its background fills height that the layers leave; the stack reads "
                         "the layers alone: end the domain where they end", path=f"{where}.domain", code="E-CONTRACT")
    for i, lay in enumerate(feature.data["layers"]):
        lp = f"{where}.features[0].layers[{i}]"
        if "footprint" in lay:
            raise StackError(f"layer {lay['name']!r} is a footprint layer; the stack reads slab layers only",
                             path=f"{lp}.footprint", code="E-CONTRACT")
        if lay.get("material") is None:
            raise StackError(f"layer {lay['name']!r} is void; the stack reads layers of a material",
                             path=f"{lp}.material", code="E-CONTRACT")
    layers = [StackLayer(lay["name"], lay["material"], _metres(a), _metres(b), _metres(b - a)) for a, b, lay in kept]
    d = comp.domain
    footprint = ((_metres(d["xmin"]), _metres(d["xmax"])), (_metres(d["ymin"]), _metres(d["ymax"])))
    return Stack(doc, component, tuple(layers), footprint)
