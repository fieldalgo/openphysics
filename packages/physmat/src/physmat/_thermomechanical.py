# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Built-in thermal and mechanical materials with sourced constants (private module).

The records are read from ``thermomechanical.json`` next to this module. Each value is
one fact at the reference temperature (293.15 K; fluids at 101.325 kPa) with its source,
the source's own condition, and an independent second source. This module derives, from
the two numbers stored for each value and the class tolerance of the data file, the
relative spread between the sources and the value's ``relative_uncertainty``: the larger
of the spread (for Poisson's ratio the absolute difference over the value) and the
primary source's own stated relative uncertainty. A value whose spread exceeds its class
tolerance is flagged as wide in its ``cross_check``; beyond twice the tolerance a value
is not entered at all (the data file keeps it under ``not_entered`` with its numbers),
and loading refuses a file that breaks this.

The records have no optical model; their names are disjoint from the optical library's
(``physmat.names()``), and ``physmat.material`` finds both.
"""

from __future__ import annotations

import json
from dataclasses import replace
from importlib import resources

from ._material import Material, Property

#: the property keys of a record, with the registry quantity each value converts to
QUANTITY = {"density": "mass_density", "thermal_conductivity": "thermal_conductivity",
            "specific_heat": "specific_heat_capacity", "youngs_modulus": "youngs_modulus",
            "poisson_ratio": "poisson_ratio", "thermal_expansion": "linear_expansion_coefficient"}

#: the unit string of each property key (the library's existing unit strings; "-" is dimensionless)
UNIT = {"density": "kg/m^3", "thermal_conductivity": "W/(m K)", "specific_heat": "J/(kg K)",
        "youngs_modulus": "Pa", "poisson_ratio": "-", "thermal_expansion": "1/K"}


def _data() -> dict:
    text = resources.files(__package__).joinpath("thermomechanical.json").read_text(encoding="utf-8")
    return json.loads(text)


DATA = _data()
CONDITIONS = json.loads(resources.files(__package__).joinpath("property_conditions.json").read_text(encoding="utf-8"))
if not {*CONDITIONS["direction"], *CONDITIONS["mean"]} <= {r["name"] for r in DATA["materials"]}:
    raise ValueError("property_conditions.json names a record that thermomechanical.json does not have")
REFERENCE_TEMPERATURE: float = float(DATA["reference_temperature"])


def spread(key: str, primary: float, second: float) -> float:
    """The spread between two source values: relative to their mean, or for Poisson's ratio the absolute
    difference (the measure of the class tolerance)."""
    if key == "poisson_ratio":
        return abs(primary - second)
    return abs(primary - second) / ((primary + second) / 2)


def assess(key: str, klass: str, entry: dict) -> tuple[float, float, bool]:
    """``(spread, relative_uncertainty, wide)`` of one stored value; ValueError beyond twice the tolerance."""
    primary, second = float(entry["value"]), float(entry["second"]["value"])
    tol = float(DATA["tolerances"][klass][key])
    s = spread(key, primary, second)
    if s > 2 * tol:
        raise ValueError(f"spread {s:.4g} of {key} exceeds twice the class {klass} tolerance {tol}: not entered")
    relative = s / abs(primary) if key == "poisson_ratio" else s
    stated = entry.get("stated_relative_uncertainty") or 0.0
    return s, max(relative, float(stated)), s > tol


def _cross_check(key: str, entry: dict, s: float, wide: bool) -> str:
    second = entry["second"]
    measure = f"absolute difference {s:.3g}" if key == "poisson_ratio" else f"relative spread {s:.2%}"
    text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
            + f": {second['value']:g} {entry['unit']} ({second['condition']}); {measure}")
    independence = entry.get("independence", "").lower()
    if "not independent" in independence or "aggregator" in independence:
        text += " (possibly not independent of the primary source)"
    return text + (" (wide: beyond the class tolerance)" if wide else "")


def _property(key: str, klass: str, entry: dict) -> Property:
    if entry["unit"] != UNIT[key]:
        raise ValueError(f"{key}: unit {entry['unit']!r}, expected {UNIT[key]!r}")
    s, uncertainty, wide = assess(key, klass, entry)
    source = entry["source"] + (f" <{entry['url']}>" if entry.get("url") else "")
    return Property(float(entry["value"]), entry["unit"], source, reference_temperature=REFERENCE_TEMPERATURE,
                    condition=entry["condition"], relative_uncertainty=uncertainty,
                    cross_check=_cross_check(key, entry, s, wide))


def _with_conditions(name: str, props: dict[str, Property]) -> dict[str, Property]:
    """The properties with the ``direction`` and ``mean`` that ``property_conditions.json`` gives them."""
    directions, means = CONDITIONS["direction"].get(name, {}), CONDITIONS["mean"].get(name, [])
    unknown = sorted({*directions, *means} - set(props))
    if unknown:
        raise ValueError(f"{name}: property_conditions.json names properties the record does not have: {unknown}")
    return {key: replace(prop, direction=directions.get(key), mean=key in means) for key, prop in props.items()}


def _material(record: dict) -> Material:
    unknown = sorted(set(record["properties"]) - set(QUANTITY))
    if unknown:
        raise ValueError(f"{record['name']}: unknown property keys {unknown}")
    props = {key: _property(key, record["class"], entry) for key, entry in record["properties"].items()}
    source = (f"thermal and mechanical constants at {REFERENCE_TEMPERATURE:g} K, each property with its own "
              "source and an independent cross-check")
    description = " ".join(t for t in (record["description"], record.get("remarks", "")) if t)
    return Material(record["name"], None, source, properties=_with_conditions(record["name"], props),
                    description=description)


MATERIALS: list[Material] = [_material(r) for r in DATA["materials"]]
BY_NAME: dict[str, Material] = {m.name: m for m in MATERIALS}


def names() -> list[str]:
    """The names of the thermal and mechanical records, in file order."""
    return [m.name for m in MATERIALS]
