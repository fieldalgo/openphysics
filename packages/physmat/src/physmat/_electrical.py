# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Built-in electrical and dielectric records with sourced constants (private module).

The records are read from ``electrical.json`` next to this module and have their own names
(``*_electrical``), so no earlier record gains a property. Each value is one fact at room temperature
with its source, the source's own condition, and an independent second source, under the rule of the
thermal and mechanical constants (``_thermomechanical``): the relative spread between the two sources
against a class tolerance of this file's own, registered before any value was collected; within the
tolerance a value enters, up to twice it enters flagged *wide*, beyond that it does not enter (the file
keeps its numbers under ``not_entered``), and loading refuses a file that breaks this.

- ``electrical_conductivity`` (S/m). A source that prints a resistivity is stored as printed with
  ``"conversion": "reciprocal"`` and the exact scale to ohm metre; the value is
  ``float(1 / (Fraction(printed) * Fraction(scale)))``, one rounding.
- ``relative_permittivity`` and ``loss_tangent`` (dimensionless, ``-``) at a stated frequency. Both sources
  state ``frequency_hz``; loading refuses a pair whose frequencies differ by more than 10 %.
"""

from __future__ import annotations

import json
from fractions import Fraction
from importlib import resources

from ._material import Material, Property

#: the property keys of a record, with the registry quantity each value converts to
QUANTITY = {"electrical_conductivity": "electrical_conductivity", "relative_permittivity": "relative_permittivity",
            "loss_tangent": "loss_tangent"}
#: the unit string of each property key ("-" is dimensionless, as in the constants file)
UNIT = {"electrical_conductivity": "S/m", "relative_permittivity": "-", "loss_tangent": "-"}
#: the largest relative difference between the two sources' stated frequencies
FREQUENCY_MATCH = Fraction(1, 10)
REFERENCE_TEMPERATURE = 293.15


def _data() -> dict:
    text = resources.files(__package__).joinpath("electrical.json").read_text(encoding="utf-8")
    return json.loads(text)


DATA = _data()


def stored_value(entry: dict) -> float:
    """The SI value of a primary or second entry: the number as stored, or the exact reciprocal of a printed
    resistivity times its scale."""
    if entry.get("conversion") == "reciprocal":
        return float(1 / (Fraction(entry["printed"]) * Fraction(entry["scale"])))
    if "printed" in entry:
        return float(Fraction(entry["printed"]) * Fraction(entry.get("scale", "1")))
    return float(entry["value"])


def spread(primary: float, second: float) -> float:
    """The relative spread between two source values (the measure of the class tolerance)."""
    return abs(primary - second) / ((primary + second) / 2)


def _check_frequency(name: str, key: str, entry: dict) -> None:
    if key not in ("relative_permittivity", "loss_tangent"):
        return
    try:
        f1, f2 = Fraction(entry["frequency_hz"]), Fraction(entry["second"]["frequency_hz"])
    except KeyError:
        raise ValueError(f"{name}.{key}: both sources must state frequency_hz") from None
    if f1 <= 0 or f2 <= 0 or abs(f1 - f2) > FREQUENCY_MATCH * max(f1, f2):
        raise ValueError(f"{name}.{key}: the sources' frequencies {float(f1):g} Hz and {float(f2):g} Hz differ by "
                         f"more than 10 %; values at different frequencies are not compared")


def assess(name: str, key: str, klass: str, entry: dict) -> tuple[float, float, bool]:
    """``(spread, relative_uncertainty, wide)``; ValueError beyond twice the tolerance, for a second source that
    is the primary, or for frequencies that do not match."""
    if entry["second"]["source"] == entry["source"]:
        raise ValueError(f"{name}.{key}: the second source is the primary")
    _check_frequency(name, key, entry)
    primary, second = stored_value(entry), stored_value(entry["second"])
    if float(entry["value"]) != primary:
        raise ValueError(f"{name}.{key}: stored value {entry['value']!r} is not the conversion of the printed one "
                         f"({primary!r})")
    tol = float(DATA["tolerances"][klass][key])
    s = spread(primary, second)
    if s > 2 * tol:
        raise ValueError(f"{name}.{key}: spread {s:.4g} exceeds twice the class {klass} tolerance {tol}: not entered")
    stated = entry.get("stated_relative_uncertainty") or 0.0
    return s, max(s, float(stated)), s > tol


def _cross_check(key: str, entry: dict, s: float, wide: bool) -> str:
    second = entry["second"]
    text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
            + f": {stored_value(second):g} {entry['unit']} ({second['condition']}); relative spread {s:.2%}")
    independence = entry.get("independence", "").lower()
    if "not independent" in independence or "aggregator" in independence:
        text += " (possibly not independent of the primary source)"
    return text + (" (wide: beyond the class tolerance)" if wide else "")


def _property(name: str, key: str, klass: str, entry: dict) -> Property:
    if entry["unit"] != UNIT[key]:
        raise ValueError(f"{name}.{key}: unit {entry['unit']!r}, expected {UNIT[key]!r}")
    s, uncertainty, wide = assess(name, key, klass, entry)
    source = entry["source"] + (f" <{entry['url']}>" if entry.get("url") else "")
    return Property(float(entry["value"]), entry["unit"], source, reference_temperature=REFERENCE_TEMPERATURE,
                    condition=entry["condition"], relative_uncertainty=uncertainty,
                    cross_check=_cross_check(key, entry, s, wide),
                    frequency=(float(entry["frequency_hz"]),) * 2 if "frequency_hz" in entry else None)


def _material(record: dict) -> Material:
    unknown = sorted(set(record["properties"]) - set(QUANTITY))
    if unknown:
        raise ValueError(f"{record['name']}: unknown property keys {unknown}")
    if not record["properties"]:
        raise ValueError(f"{record['name']}: a record needs at least one entered property")
    props = {key: _property(record["name"], key, record["class"], entry)
             for key, entry in record["properties"].items()}
    source = ("electrical and dielectric constants at room temperature, each property with its own source and an "
              "independent cross-check")
    description = " ".join(t for t in (record["description"], record.get("remarks", "")) if t)
    return Material(record["name"], None, source, properties=props, description=description)


MATERIALS: list[Material] = [_material(r) for r in DATA["materials"]]
BY_NAME: dict[str, Material] = {m.name: m for m in MATERIALS}


def names() -> list[str]:
    """The names of the electrical records, in file order."""
    return [m.name for m in MATERIALS]
