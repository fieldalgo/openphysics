# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Materials of the physmat library as a ``materials`` entry of a document of one physics type.

``library_entry(names, physics)`` gives the entry with the properties that physics reads, each number with its unit, and a
``source`` that says where every one comes from and where it holds. ``simcase material physmat:<name> --for <type>`` is its
command line. The document then holds the numbers; it names no library record.

- **Which properties**: the reader's own table of the physics type (the ``reads`` of ``slots.table_for(kind).policy()``),
  under physmat's names by the reader's translation (``materials._LIBRARY_PROPERTY``). ``keys`` takes a part of them.
- **Several records of one material** (constants of copper, and its electrical conductivity) fill one entry. A property two
  of them give is refused: nothing here chooses. So are records of different materials.
- **A property no record gives** is named and refused, never filled in. One value is derived, and says so:
  ``volumetric_heat_capacity``, density times specific heat of one record.
- **A value that depends on something** asks for it: a table or model over temperature for ``temperature``, a refractive
  index for ``wavelength``, a value along one direction of a laminate or film for ``direction``, a permittivity or loss
  tangent for ``frequency``. A constant is not given for a temperature more than ``TEMPERATURE_MATCH`` from its own. A static
  permittivity goes to the static physics only, and a value at a frequency to the others only. A direction or
  frequency that no value uses is refused.
"""
from __future__ import annotations

import physmat
from physmat.dispersion import OutOfRange

from .materials import _LIBRARY_PROPERTY, DIRECTION_WORDS, LIBRARY_PREFIX, library_names, value_direction

#: how far from its own temperature a constant is still taken as holding, K (the I-LIBRARY-TEMPERATURE note's distance)
TEMPERATURE_MATCH = 1.0
#: how far from its one frequency a value is still taken as holding (physmat compares two sources within the same share)
FREQUENCY_MATCH = 0.1
HEAT_CAPACITY = "volumetric_heat_capacity"
AT_FREQUENCY = ("relative_permittivity", "loss_tangent")
#: the physics types that solve for a static electric field (a test compares them with the types that take a frequency)
STATIC_FIELD = ("em.electrostatics2d", "em.electrostatics3d", "em.electrostatic_actuation2d", "em.charged_particles3d",
                "semiconductor.steady2d", "piezoelectric.static3d")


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


def library_entry(names, physics: str, *, keys=None, temperature: float | None = None, wavelength: float | None = None,
                  direction: str | None = None, frequency: float | None = None) -> dict:
    """The ``materials`` entry of one library record or several (each with or without ``physmat:``) for ``physics``.
    ``temperature`` in K, ``wavelength`` the vacuum wavelength in m, ``direction`` physmat's word for the
    direction the values hold along, or several separated by commas, ``frequency`` in Hz."""
    names = [n.removeprefix(LIBRARY_PREFIX) for n in ([names] if isinstance(names, str) else names)]
    if not names or len(set(names)) != len(names):
        raise LibraryMaterialError("name at least one record" if not names else "a record is named twice")
    for name in names:
        if name not in records():
            raise LibraryMaterialError(_unknown(name))
    _check_one_material(names)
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
    materials = {name: physmat.material(name) for name in names}
    givers = {k: [n for n in names if _gives(materials[n], k)] for k in wanted}
    missing = [k for k in wanted if not givers[k]]
    if missing:
        raise LibraryMaterialError(_lacks(names, physics, wanted, missing))
    shared = [f"{k} (in {' and in '.join(LIBRARY_PREFIX + n for n in givers[k])})" for k in wanted if len(givers[k]) > 1]
    if shared:
        raise LibraryMaterialError(f"more than one of the records gives {', '.join(shared)}; name records that do not share "
                                   "a property, or leave it out with --keys")
    _check_direction({k: materials[givers[k][0]] for k in wanted}, names, direction)
    if frequency is not None and not set(wanted) & set(AT_FREQUENCY):
        raise LibraryMaterialError("none of the values taken depends on frequency; leave --frequency out")
    if wavelength is not None and "refractive_index" not in wanted and len(names) > 1:
        raise LibraryMaterialError("none of the values taken depends on the wavelength; leave --wavelength out")
    entry, notes = {}, []
    for key in wanted:
        name = givers[key][0]
        entry[key], note = _value(materials[name], key, physics, temperature, wavelength, frequency)
        held = value_direction(materials[name], key)
        notes.append(f"{key}: " + (f"{LIBRARY_PREFIX}{name}, " if len(names) > 1 else "")
                     + (f"holds along one direction ({DIRECTION_WORDS[held]}), used as isotropic, " if held else "") + note)
    entry["source"] = (f"{' and '.join(LIBRARY_PREFIX + n for n in names)} (physmat {physmat.__version__}). "
                       + "; ".join(notes))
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


def _lacks(names, physics: str, wanted, missing) -> str:
    parts = [k for k in ("mass_density", "specific_heat_capacity") if not _gives(physmat.material(names[0]), k)]
    made = f" (no {' and no '.join(parts)} to make it from)" if len(names) == 1 else " (density and specific heat of one record)"
    named = [k + (made if k == HEAT_CAPACITY else "") for k in missing]
    text = (f"{' and '.join(LIBRARY_PREFIX + n for n in names)} give{'s' if len(names) == 1 else ''} no {', '.join(named)}, "
            f"which {physics} reads")
    others = []
    for other in records():
        if other not in names and _substance(other) in {_substance(n) for n in names}:
            found = [k for k in missing if _gives(physmat.material(other), k)]
            if found:
                others.append(f"{LIBRARY_PREFIX}{other} gives {', '.join(found)}")
    if others:
        text += "; " + "; ".join(others)
    has = [k for k in wanted if k not in missing]
    return text + (f". For the rest alone: --keys {','.join(has)}" if has else "")


#: records of one substance whose names and aliases do not say so: the thermal record and the optical one
SAME_SUBSTANCE = {"liquid_water": "h2o", "fused_silica": "sio2", "dry_air": "standard_air", "si_visible": "si",
                  "silicon": "si"}


def _check_one_material(names) -> None:
    """Refuse records of different materials: one entry stands for one."""
    called = {n: {_substance(n).lower(), *(a.lower() for a in physmat.material(n).aliases)} for n in names}
    for words in called.values():
        words.update([SAME_SUBSTANCE[w] for w in words if w in SAME_SUBSTANCE])
    for n in names[1:]:
        if not called[names[0]] & called[n]:
            raise LibraryMaterialError(f"{LIBRARY_PREFIX}{names[0]} and {LIBRARY_PREFIX}{n} are records of different "
                                       "materials, and one entry stands for one material; take them in two calls and put the "
                                       "properties together yourself if that is what you mean")


def _substance(name: str) -> str:
    """The record's name without what tells records of one substance apart (``copper_electrical``: ``copper``)."""
    for ending in ("_vs_temperature", "_electrical", "_in_plane", "_through_thickness"):
        name = name.removesuffix(ending)
    return name


def _check_direction(taken: dict, names, direction) -> None:
    """Refuse values along one direction unless ``direction`` names exactly the directions they hold along."""
    holds: dict[str, list[str]] = {}
    for key, material in taken.items():
        held = value_direction(material, key)
        if held is not None:
            holds.setdefault(held, []).append(key)
    who = " and ".join(LIBRARY_PREFIX + n for n in names)
    given = [] if direction is None else [d.strip() for d in direction.split(",")]
    said = "; ".join(f"{', '.join(k)}: " + (DIRECTION_WORDS[d]) for d, k in holds.items())
    if given and not holds:
        raise LibraryMaterialError(f"{who}: its values are not given along one direction; leave --direction out")
    if set(given) != set(holds) or len(given) != len(set(given)):
        raise LibraryMaterialError(f"{who}: these values hold along one direction ({said}), and a document takes them as the "
                                   f"same in every direction; if that is what you want, say --direction {','.join(holds)}"
                                   + (f", not {direction}" if given else ""))


def _value(material, key: str, physics: str, temperature, wavelength, frequency):
    """``(what the document holds, the note of its source)`` of one property."""
    if key == HEAT_CAPACITY:
        rho, how_rho = _number(material, "mass_density", temperature)
        cp, how_cp = _number(material, "specific_heat_capacity", temperature)
        return f"{rho * cp!r} J/(m^3 K)", f"density {rho!r} kg/m^3 times specific heat {cp!r} J/(kg K) ({how_rho}; {how_cp})"
    if key == "refractive_index":
        return _index(material, wavelength, temperature)
    if key in AT_FREQUENCY:
        held = _check_frequency(material, key, physics, frequency)
        value, how = _number(material, key, temperature)
        return value, f"{held}, {how}"
    value, how = _number(material, key, temperature)
    unit = _LIBRARY_PROPERTY[key][1]
    return (value if unit == "-" else f"{value!r} {unit}"), how


def _check_frequency(material, key: str, physics: str, frequency) -> str:
    """Refuse a permittivity or loss tangent where it does not hold; how it holds, for the source."""
    where, held = f"{LIBRARY_PREFIX}{material.name}: {key}", material.properties[key].frequency
    if held is None:
        raise LibraryMaterialError(f"{where} depends on frequency, and the record states where it holds in words only "
                                   f"({material.properties[key].condition}); write the value yourself")
    low, high = held
    if high == 0:
        if physics not in STATIC_FIELD:
            raise LibraryMaterialError(f"{where} is the static value, and {physics} solves at a frequency; write a value "
                                       "that holds there yourself")
        if frequency is not None:
            raise LibraryMaterialError(f"{where} is the static value and {physics} is static; leave --frequency out")
        return "static"
    span = f"{low:g} Hz" if low == high else f"{low:g} to {high:g} Hz"
    if physics in STATIC_FIELD:
        if low > 0:
            raise LibraryMaterialError(f"{where} holds at {span}, and {physics} is static")
        if frequency is not None:
            raise LibraryMaterialError(f"{physics} is static; leave --frequency out")
        return f"holds at {span}, taken for a static field"
    if frequency is None:
        raise LibraryMaterialError(f"{where} depends on frequency ({span}); say at which with --frequency")
    inside = abs(frequency - low) <= FREQUENCY_MATCH * max(frequency, low) if low == high else low <= frequency <= high and frequency > 0
    if not inside:
        raise LibraryMaterialError(f"{where} holds at {span}, not at {frequency:g} Hz")
    return f"holds at {span}, taken for {frequency:g} Hz"


def _number(material, key: str, temperature):
    name = key if key in AT_FREQUENCY else _LIBRARY_PROPERTY[key][0]
    prop = material.properties[name]
    where = f"{LIBRARY_PREFIX}{material.name}: {key}"
    how = (f"{prop.condition}; {prop.source}" if prop.mean else
           prop.source + (f"; {prop.condition}" if prop.condition else ""))
    if prop.relative_uncertainty is not None:
        how += f"; relative uncertainty {prop.relative_uncertainty:.1%}"
    if isinstance(prop.value, (int, float)):
        at = prop.reference_temperature
        if temperature is not None and (at is None or abs(temperature - at) > TEMPERATURE_MATCH):
            table = f"{_substance(material.name)}_vs_temperature"
            other = (f"; {LIBRARY_PREFIX}{table} gives it over temperature" if table in physmat.temperature_table_names()
                     and callable(getattr(physmat.material(table).properties.get(name), "value", None))
                     else "")
            raise LibraryMaterialError(f"{where} is one constant "
                                       + (f"at {at:g} K" if at is not None else "with no temperature of its own in the record")
                                       + f", not known to hold at {temperature:g} K{other}")
        kind = "mean value over a range of temperature, " if prop.mean else f"constant at {at:g} K, " if at is not None else \
            "constant, "
        return float(prop.value), kind + how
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


def _index(material, wavelength, temperature):
    where = f"{LIBRARY_PREFIX}{material.name}: refractive_index"
    at = material.datum_temperature
    if temperature is not None and (at is None or abs(temperature - at) > TEMPERATURE_MATCH):
        raise LibraryMaterialError(f"{where} " + (f"is given at {at:g} K" if at is not None else "states no temperature")
                                   + f", not known to hold at {temperature:g} K")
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
