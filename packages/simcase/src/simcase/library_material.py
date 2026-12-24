# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A material of the physmat library as a ``materials`` entry of a document of one physics type.

``library_entry(name, physics)`` gives the entry with the properties that physics reads, each number with its unit, and a
``source`` that says where every one comes from and where it holds. ``simcase material physmat:<name> --for <type>`` is its
command line. The document then holds the numbers; it names no library record.

- **Which properties**: the reader's own table of the physics type (the ``reads`` of ``slots.table_for(kind).policy()``),
  under physmat's names by the reader's translation (``materials._LIBRARY_PROPERTY``). ``keys`` takes a part of them.
- **A property the record does not give** is named and refused, never filled in. One value is derived, and says so:
  ``volumetric_heat_capacity``, density times specific heat of the same record.
- **A value that depends on something** asks for it: a table or model over temperature for ``temperature``, a refractive
  index for ``wavelength``, a value along one direction of a laminate or film for ``direction``. A constant is not given
  for a temperature more than ``TEMPERATURE_MATCH`` from its own. A permittivity or loss tangent is refused: physmat states
  its frequency in words, so nothing here could check one.
"""
from __future__ import annotations

import physmat
from physmat.dispersion import OutOfRange

from .materials import _LIBRARY_PROPERTY, LIBRARY_PREFIX, library_names

#: how far from its own temperature a constant is still taken as holding, K (the I-LIBRARY-TEMPERATURE note's distance)
TEMPERATURE_MATCH = 1.0
#: the records whose directed properties hold along one direction (a test compares this with the records' own words)
DIRECTIONS = {"fr4_in_plane": "in_plane", "fr4_through_thickness": "through_thickness", "polyimide": "in_plane",
              "pet": "in_plane"}
#: the properties that have no direction
UNDIRECTED = ("mass_density", "specific_heat_capacity", "volumetric_heat_capacity")
HEAT_CAPACITY = "volumetric_heat_capacity"
AT_FREQUENCY = ("relative_permittivity", "loss_tangent")


class LibraryMaterialError(ValueError):
    """A library record that does not give what was asked, or a condition that is missing or not met."""


def records() -> list[str]:
    """The names ``library_entry`` takes: those a document may name, then the electrical constants."""
    return library_names() + physmat.electrical_names()


def keys_read(physics: str) -> list[str]:
    """The material properties the documents of ``physics`` read, in the reader's order."""
    from .registry import kind_of_type, physics_types
    from .slots import table_for
    kind = kind_of_type(physics)
    if kind is None:
        import difflib
        near = difflib.get_close_matches(str(physics), sorted(physics_types()), n=3, cutoff=0.5)
        raise LibraryMaterialError(f"{physics}: no physics type of that name"
                                   + (f"; did you mean {' or '.join(near)}?" if near else ""))
    keys = list(dict.fromkeys((table_for(kind).policy().get("reads") or {}).get(physics) or []))
    if not keys:
        raise LibraryMaterialError(f"{physics}: this physics takes its properties elsewhere than in materials")
    return keys


def library_entry(name: str, physics: str, *, keys=None, temperature: float | None = None,
                  wavelength: float | None = None, direction: str | None = None) -> dict:
    """The ``materials`` entry of the library record ``name`` (with or without ``physmat:``) for ``physics``.
    ``temperature`` in K, ``wavelength`` the vacuum wavelength in m, ``direction`` one of ``DIRECTIONS``' values."""
    name = name.removeprefix(LIBRARY_PREFIX)
    if name not in records():
        raise LibraryMaterialError(_unknown(name))
    read = keys_read(physics)
    if keys is None:
        wanted = [k for k in read if not (k == HEAT_CAPACITY and {"mass_density", "specific_heat_capacity"} <= set(read))]
    else:
        wanted = list(dict.fromkeys(keys))
        if not wanted:
            raise LibraryMaterialError("name at least one property")
        extra = [k for k in wanted if k not in read]
        if extra:
            raise LibraryMaterialError(f"{physics} does not read {', '.join(extra)}; it reads {', '.join(read)}")
    material = physmat.material(name)
    missing = [k for k in wanted if not _gives(material, k)]
    if missing:
        raise LibraryMaterialError(_lacks(name, physics, wanted, missing))
    _check_direction(name, [k for k in wanted if k not in UNDIRECTED], direction)
    entry, notes = {}, []
    for key in wanted:
        entry[key], note = _value(material, key, temperature, wavelength)
        notes.append(f"{key}: {note}")
    along = f", {direction} values used as isotropic" if direction is not None else ""
    entry["source"] = f"{LIBRARY_PREFIX}{name} (physmat {physmat.__version__}){along}. " + "; ".join(notes)
    return entry


def _unknown(name: str) -> str:
    from .materials import _library_hints
    if name in physmat.nonlinear_names():
        return f"{name}: a nonlinear record (a curve or a law) has no constants to copy"
    hints = _library_hints(name) + [n for n in physmat.electrical_names() if name.lower() in n.split("_")]
    return (f"{name}: no library record of that name; names are matched exactly"
            + (f". Did you mean {' or '.join(LIBRARY_PREFIX + h for h in dict.fromkeys(hints))}?" if hints else
               "; the guide docs/modeling/materials.md says how to list them"))


def _gives(material, key: str) -> bool:
    if key == HEAT_CAPACITY:
        return _gives(material, "mass_density") and _gives(material, "specific_heat_capacity")
    if key == "refractive_index":
        return material.optical is not None
    if key in AT_FREQUENCY:
        return key in material.properties
    return key in _LIBRARY_PROPERTY and _LIBRARY_PROPERTY[key][0] in material.properties


def _lacks(name: str, physics: str, wanted, missing) -> str:
    parts = [k for k in ("mass_density", "specific_heat_capacity") if not _gives(physmat.material(name), k)]
    named = [k + (f" (no {' and no '.join(parts)} to make it from)" if k == HEAT_CAPACITY else "") for k in missing]
    text = f"{LIBRARY_PREFIX}{name} gives no {', '.join(named)}, which {physics} reads"
    others = []
    for other in records():
        if other != name and _substance(other) == _substance(name):
            found = [k for k in missing if _gives(physmat.material(other), k)]
            if found:
                others.append(f"{LIBRARY_PREFIX}{other} gives {', '.join(found)}")
    if others:
        text += "; " + "; ".join(others)
    has = [k for k in wanted if k not in missing]
    return text + (f". For the rest alone: --keys {','.join(has)}" if has else "")


def _substance(name: str) -> str:
    """The record's name without what tells records of one substance apart (``copper_electrical``: ``copper``)."""
    return name.removesuffix("_vs_temperature").removesuffix("_electrical")


def _check_direction(name: str, directed, direction) -> None:
    holds = DIRECTIONS.get(name)
    if direction is not None and direction != holds:
        raise LibraryMaterialError(f"{LIBRARY_PREFIX}{name}: "
                                   + (f"its values hold {holds}, not {direction}" if holds else
                                      "its values are not given along one direction; leave --direction out"))
    if holds and directed and direction is None:
        raise LibraryMaterialError(f"{LIBRARY_PREFIX}{name}: the record's values of {', '.join(directed)} hold {holds} "
                                   "only, and a document takes them as the same in every direction; if that is what you "
                                   "want, say "
                                   f"--direction {holds}")


def _value(material, key: str, temperature, wavelength):
    """``(what the document holds, the note of its source)`` of one property."""
    if key == HEAT_CAPACITY:
        rho, how_rho = _number(material, "mass_density", temperature)
        cp, how_cp = _number(material, "specific_heat_capacity", temperature)
        return f"{rho * cp!r} J/(m^3 K)", f"density {rho!r} kg/m^3 times specific heat {cp!r} J/(kg K) ({how_rho}; {how_cp})"
    if key == "refractive_index":
        return _index(material, wavelength)
    if key in AT_FREQUENCY:
        raise LibraryMaterialError(f"{LIBRARY_PREFIX}{material.name}: {key} depends on frequency, and the record states "
                                   f"where it holds in words only ({material.properties[key].condition}); write the "
                                   "value yourself")
    value, how = _number(material, key, temperature)
    unit = _LIBRARY_PROPERTY[key][1]
    return (value if unit == "-" else f"{value!r} {unit}"), how


def _number(material, key: str, temperature):
    prop = material.properties[_LIBRARY_PROPERTY[key][0]]
    where = f"{LIBRARY_PREFIX}{material.name}: {key}"
    how = prop.source + (f"; {prop.condition}" if prop.condition else "")
    if prop.relative_uncertainty is not None:
        how += f"; relative uncertainty {prop.relative_uncertainty:.1%}"
    if isinstance(prop.value, (int, float)):
        at = prop.reference_temperature
        if temperature is not None and (at is None or abs(temperature - at) > TEMPERATURE_MATCH):
            table = f"{_substance(material.name)}_vs_temperature"
            other = (f"; {LIBRARY_PREFIX}{table} gives it over temperature" if table in physmat.temperature_table_names()
                     and callable(getattr(physmat.material(table).properties.get(_LIBRARY_PROPERTY[key][0]), "value", None))
                     else "")
            raise LibraryMaterialError(f"{where} is one constant "
                                       + (f"at {at:g} K" if at is not None else "whose source states no temperature")
                                       + f", not known to hold at {temperature:g} K{other}")
        return float(prop.value), (f"constant at {at:g} K, " if at is not None else "no temperature stated, ") + how
    span = getattr(prop.value, "range_k", None)
    if temperature is None:
        raise LibraryMaterialError(f"{where} depends on temperature"
                                   + (f" ({span[0]:g} to {span[1]:g} K)" if span else "")
                                   + "; say at which with --temperature")
    try:
        value = float(prop(temperature=temperature))
    except (OutOfRange, ValueError) as exc:
        raise LibraryMaterialError(f"{where}: {exc}") from exc
    return value, f"at {temperature!r} K, {how}"


def _index(material, wavelength):
    where = f"{LIBRARY_PREFIX}{material.name}: refractive_index"
    if wavelength is None:
        low, high = material.valid_vacuum_wavelength
        raise LibraryMaterialError(f"{where} depends on the wavelength ({low:g} to {high:g} m in vacuum); say at which "
                                   "with --wavelength")
    try:
        index = complex(material.refractive_index(vacuum_wavelength=wavelength))
    except (OutOfRange, ValueError) as exc:
        raise LibraryMaterialError(f"{where}: {exc}") from exc
    value = index.real if index.imag == 0 else {"n": index.real, "k": index.imag}
    return value, f"at vacuum wavelength {wavelength!r} m, {material.source}"
