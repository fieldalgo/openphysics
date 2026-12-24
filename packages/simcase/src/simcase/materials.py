# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Material references of a format 0.3 document (rule 2.6).

A material reference is a local name, which resolves only to its record in ``materials``, or
``physmat:<Name>``, matched exactly against ``physmat.names()`` and ``physmat.thermomechanical_names()``
(no case folding, no aliases); a thermal and mechanical record has no optical model (``is_thermomechanical``). Which library references a document may use is its kind's
policy: ``any``, ``vacuum`` (only ``physmat:vacuum``) or ``none``. A local name is any
non-empty string without ``:``. ``check_record_model`` checks the Sellmeier model form of
``refractive_index`` beyond what each of its values checks on its own.
"""

from __future__ import annotations

import difflib

import physmat
from physmat.units import Diagnostic, Suggestion

LIBRARY_PREFIX = "physmat:"
LIBRARY_POLICIES = ("any", "vacuum", "none")


# -- format 0.3 -----------------------------------------------------------------------------------

def check_local_name(name, path: str) -> Diagnostic | None:
    """``E-ID-CLASH`` for a local material name that is empty or holds ``:`` (rule 2.6)."""
    if not isinstance(name, str) or not name:
        return Diagnostic("E-ID-CLASH", path, "a local material name is a non-empty string")
    if ":" in name:
        return Diagnostic("E-ID-CLASH", path, f'local material name "{name}" holds ":", which is reserved for '
                                              'library references such as "physmat:SiO2"; rename it')
    return None


def _fold(text: str) -> str:
    """A name folded for "did you mean": lower case, letters and digits only."""
    return "".join(ch for ch in text.lower() if ch.isalnum())


def library_names() -> list[str]:
    """Every name a ``physmat:`` reference may take: the optical records, then the thermal and mechanical
    constants, then the temperature tables."""
    return physmat.names() + physmat.thermomechanical_names() + physmat.temperature_table_names()


def is_thermomechanical(name: str) -> bool:
    """True for a library name of the thermal and mechanical records (no optical model): the constants and the
    temperature tables."""
    return name in physmat.thermomechanical_names() or name in physmat.temperature_table_names()


def is_temperature_table(name: str) -> bool:
    """True for a library name of physmat's temperature tables (``*_vs_temperature``)."""
    return name in physmat.temperature_table_names()


def _folded_library_name(name: str) -> str | None:
    """The library name ``name`` matches when case, spaces and punctuation are ignored, or through one of the
    record's other names (``aliases``). physmat.material matches exactly; this is simcase's own suggestion.
    An optical record is preferred; a thermal and mechanical record is tried when none matches."""
    key, found = _fold(name), None
    for library_name in physmat.names():
        if key in {_fold(n) for n in (library_name, *physmat.material(library_name).aliases)}:
            found = library_name                       # the last record wins, as physmat's folded look-up did
    if found is None:
        found = next((n for n in physmat.thermomechanical_names() + physmat.temperature_table_names()
                      if _fold(n) == key), None)
    return found


def _named_with(word: str) -> list[str]:
    """The library names that hold ``word`` as one of their words (``steel``: ``stainless_steel_304``,
    ``structural_steel``): a general name is a common first try, and it is too short for a close match."""
    return [n for n in library_names() if word.lower() in n.lower().split("_")]


def _gives(name: str, keys) -> bool:
    """Whether a kind that reads ``keys`` from the library takes ``name``: the record gives each as a constant or a
    temperature table; a kind that reads none takes the optical records only."""
    if not keys:
        return not is_thermomechanical(name)
    return all(library_constant(name, k) is not None or library_table(name, k) is not None for k in keys)


def _same_material(name: str, keys) -> list[str]:
    """The thermal and mechanical records named as one of an optical record's other names (``Cu``: ``copper``)
    that give ``keys``."""
    others = {_fold(n) for n in physmat.material(name).aliases}
    return [n for n in physmat.thermomechanical_names() if _fold(n) in others and _gives(n, keys)]


def _library_hints(name: str, keys=None) -> list[str]:
    """Library names to suggest for ``name``; with ``keys`` (what the kind reads from the library), only names it
    takes."""
    hints = []
    folded = _folded_library_name(name)
    if folded is not None:
        hints.append(folded)                           # case and the library's own aliases
    if name.lower() == "air":
        hints += ["vacuum", "standard_air"]
    hints += difflib.get_close_matches(name, library_names(), n=2, cutoff=0.6)
    hints += _named_with(name)
    hints = list(dict.fromkeys(hints))
    if keys is None:
        return hints
    if folded is not None:
        hints = list(dict.fromkeys(_same_material(folded, keys) + hints))
    return [h for h in hints if _gives(h, keys)]


def _ref_suggestions(names) -> tuple[Suggestion, ...]:
    return tuple(Suggestion(f"{LIBRARY_PREFIX}{n}", None, None, "1") for n in names)


def resolve_reference(ref, local: dict, path: str, policy: str, keys=None) -> tuple[tuple | None, list[Diagnostic]]:
    """``(("local", name) or ("library", name) or None, diagnostics)`` of one reference. ``keys`` are the properties
    the kind reads from the library: names are suggested only when they give them."""
    if policy not in LIBRARY_POLICIES:
        raise ValueError(f"library policy: expected one of {LIBRARY_POLICIES}, got {policy!r}")
    if not isinstance(ref, str) or not ref:
        return None, [Diagnostic("E-VALUE-FORM", path, "a material reference is a local name or \"physmat:<Name>\"")]
    if ref.startswith(LIBRARY_PREFIX):
        name = ref[len(LIBRARY_PREFIX):]
        if name not in library_names():
            hints = _library_hints(name, keys)
            msg = f'"{ref}" is not a physmat library material; names are matched exactly, without aliases.'
            if hints:
                msg += " Did you mean " + " or ".join(f'"{LIBRARY_PREFIX}{h}"' for h in hints) + "?"
            msg += f" Library names: {' '.join(physmat.names())}."
            msg += f" Thermal and mechanical: {' '.join(physmat.thermomechanical_names())}."
            msg += f" Temperature tables: {' '.join(physmat.temperature_table_names())}."
            return None, [Diagnostic("E-LIBRARY-UNKNOWN", path, msg, suggestions=_ref_suggestions(hints))]
        if policy == "none":
            hint = ""
            if is_temperature_table(name):
                hint = (f'; a local record may name its table for one property it reads as a table, such as '
                        f'"thermal_conductivity": "{ref}", and give its other properties itself')
            return None, [Diagnostic("E-CONTRACT", path,
                                     f'{path}: "{ref}": library properties for this physics are not supported in '
                                     f"this release; write a local record in materials{hint}")]
        if policy == "vacuum" and name != "vacuum":
            return None, [Diagnostic("E-CONTRACT", path, f'{path}: "{ref}": this physics takes constant '
                                                         'relative_permittivity only; of the library it reads '
                                                         '"physmat:vacuum"')]
        return ("library", name), []
    if ref in local:
        return ("local", ref), []
    msg = f'material "{ref}" has no record in materials; a bare name is local only.'
    hints = [] if policy == "none" else _library_hints(ref, keys)
    if ref in library_names() and ref not in hints and (keys is None or _gives(ref, keys)):
        hints.insert(0, ref)
    if hints and policy != "none":
        msg += " For the library material write " + " or ".join(f'"{LIBRARY_PREFIX}{h}"' for h in hints) + "."
    return None, [Diagnostic("E-MATERIAL-UNKNOWN", path, msg, suggestions=_ref_suggestions(hints))]


#: the physmat property names of the registry quantities a kind may read from the library
_LIBRARY_PROPERTY = {"thermal_conductivity": ("thermal_conductivity", "W/(m K)"),
                     "youngs_modulus": ("youngs_modulus", "Pa"), "poisson_ratio": ("poisson_ratio", "-"),
                     "mass_density": ("density", "kg/m^3"),
                     "linear_expansion_coefficient": ("thermal_expansion", "1/K"),
                     "electrical_conductivity": ("electrical_conductivity", "S/m"),
                     "dynamic_viscosity": ("dynamic_viscosity", "Pa s"),
                     "specific_heat_capacity": ("specific_heat", "J/(kg K)")}
#: the interpolations of physmat's tables each key's engine model reproduces (k linear in T; sigma as physmat
#: gives it, the reciprocal of a resistivity linear in T); a key not listed takes linear tables only
_INTERPOLATIONS = {"thermal_conductivity": ("linear",), "electrical_conductivity": ("reciprocal_of_linear",)}


def library_constant(name: str, key: str) -> float | None:
    """The SI value of a library material's property ``key`` when physmat gives it as one constant
    number in its SI unit (``Si``: thermal_conductivity 148.0, a 300 K handbook value); None for a
    property physmat gives as a temperature model (``Cu``, ``Al``) or does not give."""
    prop_name, unit = _LIBRARY_PROPERTY[key]
    prop = physmat.material(name).properties.get(prop_name)
    if prop is None or prop.unit != unit or isinstance(prop.value, bool) or not isinstance(prop.value, (int, float)):
        return None
    return float(prop.value)


def library_table(name: str, key: str) -> dict | None:
    """A library material's property ``key`` as the ``temperature_table`` record a local material would give
    (SI points: K and the property's SI unit) when physmat gives it as a temperature table
    (``physmat.temperature_table_names()``); None otherwise. The points are the table's own, so the engine
    model built from the record (linear between them, nothing extrapolated) evaluates what physmat does."""
    prop_name, unit = _LIBRARY_PROPERTY[key]
    if not is_temperature_table(name):
        return None
    prop = physmat.material(name).properties.get(prop_name)
    table = getattr(prop, "value", None)
    if prop is None or prop.unit != unit or getattr(table, "interpolation", None) not in _INTERPOLATIONS.get(key, ("linear",)):
        return None
    out = {"model": "temperature_table", "temperature": [float(t) for t in table.temperature],
           "values": [float(v) for v in table.values]}
    if table.interpolation != "linear":
        out["interpolation"] = table.interpolation       # sigma(T) = 1 / rho(T), rho linear between the points
    return out


def library_value_note(name: str, key: str) -> str:
    """How the summary describes a constant library value: an optical record's 300 K handbook value, or a
    thermal and mechanical record's sourced constant with its reference temperature and relative uncertainty."""
    if not is_thermomechanical(name):
        return "physmat, constant 300 K handbook value"
    prop = physmat.material(name).properties[_LIBRARY_PROPERTY[key][0]]
    return (f"physmat, constant at {prop.reference_temperature:g} K, relative uncertainty "
            f"{prop.relative_uncertainty:.1%}")


def library_table_note(name: str, key: str, record: dict) -> str:
    """How the summary describes a library temperature table: its points, range and source."""
    prop = physmat.material(name).properties[_LIBRARY_PROPERTY[key][0]]
    t = record["temperature"]
    how = ("1/sigma linear" if record.get("interpolation") == "reciprocal_of_linear" else "linear")
    return (f"{key} temperature table, {len(t)} points, {t[0]:g} to {t[-1]:g} K, {how}, not extrapolated "
            f"(physmat, relative uncertainty {prop.relative_uncertainty:.1%}; {prop.source})")


def library_property_note(name: str, key: str) -> str:
    """Why a library material gives no usable ``key``: a model, or nothing."""
    prop = physmat.material(name).properties.get(_LIBRARY_PROPERTY[key][0])
    if prop is None:
        return f'"{LIBRARY_PREFIX}{name}" gives no {key} in the library'
    if is_temperature_table(name):
        return (f'"{LIBRARY_PREFIX}{name}" gives {key} as a temperature table, which this physics does not read '
                "(steady heat reads it; it is never replaced by a constant)")
    others = "".join(f'; "{LIBRARY_PREFIX}{n}" gives it as a constant' for n in _same_material(name, (key,))[:1])
    return (f'"{LIBRARY_PREFIX}{name}" gives {key} as a temperature model ({type(prop.value).__name__}), which '
            f"this physics does not read{others}")


#: the properties a local record may give as a ``physmat:`` reference to a temperature table (rule of
#: ``property_reference``), with the physics types that read each table
PROPERTY_REFERENCE_KEYS = ("thermal_conductivity", "electrical_conductivity", "mass_density", "dynamic_viscosity",
                           "specific_heat_capacity")
#: keys beside an electrical_conductivity reference that would define sigma(T) a second time
SECOND_DEFINITION_KEYS = ("reference_conductivity", "reference_temperature", "resistivity_temperature_coefficient",
                          "temperature_coefficient", "reference_resistivity", "valid")


def _table_records(key: str) -> list[str]:
    """The temperature-table records that give ``key`` as a table a property reference can name."""
    return [n for n in physmat.temperature_table_names() if library_table(n, key) is not None]


def property_reference(ref: str, key: str, path: str) -> tuple[dict | None, list[Diagnostic]]:
    """A local record's property ``key`` written as ``"physmat:<record>"``: the record's own table as the
    ``temperature_table`` a local record would give (SI points; linear between them, nothing extrapolated),
    with ``record`` naming the physmat record; or None and the refusal, by name and with the reason. Only a
    printed-point table is taken: a record that gives ``key`` as one constant, as an equation, or not at all is
    refused, and an equation is never sampled into a table."""
    name = ref[len(LIBRARY_PREFIX):]
    if name not in library_names():
        _target, found = resolve_reference(ref, {}, path, "any")
        return None, found
    tables = ", ".join(f'"{LIBRARY_PREFIX}{n}"' for n in _table_records(key))
    table = library_table(name, key)
    if table is not None:
        table["record"] = f"{LIBRARY_PREFIX}{name}"
        return table, []
    prop = physmat.material(name).properties.get(_LIBRARY_PROPERTY[key][0])
    if prop is None:
        why = f"gives no {key}"
    elif not is_temperature_table(name):
        at = getattr(prop, "reference_temperature", None)
        why = (f"gives {key} as one constant ({prop.value:g} {prop.unit}"
               + (f" at {at:g} K" if isinstance(at, (int, float)) else "") + "), not a temperature table")
    elif getattr(prop.value, "interpolation", None) is None and hasattr(prop.value, "range_k"):
        low, high = prop.value.range_k
        why = (f"gives {key} as its source's printed equation ({low:g} to {high:g} K), not as printed points; "
               "an equation is not sampled into a table here")
    else:
        why = f"gives {key} in a form this reference does not read ({type(prop.value).__name__})"
    return None, [Diagnostic("E-CONTRACT", path,
                             f'{path}: "{ref}" {why}. A property written as "{LIBRARY_PREFIX}<record>" names a '
                             f"temperature table of printed points ({tables}); otherwise write the value, with "
                             "its source")]


#: physmat's directions in words
DIRECTION_WORDS = {"in_plane": "in the plane of the laminate or film", "through_thickness": "through the thickness",
                   "ordinary_ray": "ordinary ray only", "crystal_110": "along <110> of the crystal",
                   "unknown": "the source does not say which"}


def value_direction(material, key: str) -> str | None:
    """physmat's word for the direction the document property ``key`` of a library material holds along, or None."""
    if key == "refractive_index":
        return material.optical_direction
    prop = material.properties.get(_LIBRARY_PROPERTY[key][0]) if key in _LIBRARY_PROPERTY else None
    return None if prop is None else prop.direction


def direction_diagnostic(name: str, keys, path: str) -> Diagnostic | None:
    """``W-LIBRARY-DIRECTION`` for a library record that gives one of ``keys`` along one direction only."""
    material = physmat.material(name)
    held = [(k, d) for k in keys if (d := value_direction(material, k)) is not None]
    if not held:
        return None
    said = "; ".join(f"{k}: {DIRECTION_WORDS[d]}" for k, d in held)
    return Diagnostic("W-LIBRARY-DIRECTION", path,
                      f'"{LIBRARY_PREFIX}{name}" gives values that hold along one direction ({said}), and this physics uses '
                      "them in every direction; accept W-LIBRARY-DIRECTION on the physics entry if that is meant")


#: how far from its own temperature a library constant is used before it is noted, K
TEMPERATURE_NOTE = 1.0
#: from how far on it is a warning, K
TEMPERATURE_WARNING = 100.0
#: the temperature of an optical record's constants, which have none as a field: the "300 K handbook value" of the summaries
HANDBOOK_TEMPERATURE = 300.0


def _tabulated_range(name: str) -> tuple[float, float] | None:
    """The widest temperature range of the same substance's tables (``liquid_water``: 273.15 to 368.15 K), or None."""
    table = f"{name}_vs_temperature"
    if table not in physmat.temperature_table_names():
        return None
    spans = [p.value.range_k for p in physmat.material(table).properties.values() if hasattr(p.value, "range_k")]
    return (min(s[0] for s in spans), max(s[1] for s in spans)) if spans else None


def temperature_diagnostic(name: str, key: str, low: float, high: float, path: str, what: str) -> Diagnostic | None:
    """``I-LIBRARY-TEMPERATURE`` or ``W-LIBRARY-TEMPERATURE`` where a document uses the constant ``key`` of a library
    record between ``low`` and ``high`` (K; ``what`` says whose temperatures they are), away from its own temperature."""
    if library_constant(name, key) is None:
        return None
    prop = physmat.material(name).properties[_LIBRARY_PROPERTY[key][0]]
    at = HANDBOOK_TEMPERATURE if prop.reference_temperature is None else float(prop.reference_temperature)
    far = max((low, high), key=lambda t: abs(t - at))
    if not abs(far - at) > TEMPERATURE_NOTE:
        return None
    text = f'{key} of "{LIBRARY_PREFIX}{name}" is one constant at {at:g} K, and {what} {far:g} K'
    span = _tabulated_range(name)
    # an end of the tables that leaves the constant's own temperature out (silicon's heat capacity starts at 298.15 K) says
    # nothing about where the constant holds; the 100 K rule still judges that side
    outside = span is not None and (low < span[0] <= at or high > span[1] >= at)
    if abs(far - at) < TEMPERATURE_WARNING and not outside:
        return Diagnostic("I-LIBRARY-TEMPERATURE", path, text)
    if outside:
        text += f"; physmat's tables of this substance hold from {span[0]:g} to {span[1]:g} K"
    table = f"{name}_vs_temperature"
    if span is not None and library_table(table, key) is not None:
        text += f'; "{LIBRARY_PREFIX}{table}" gives it over temperature'
    return Diagnostic("W-LIBRARY-TEMPERATURE", path, text + "; use a value for this temperature, or accept "
                                                            "W-LIBRARY-TEMPERATURE on the physics entry")


def solved_temperature_diagnostics(doc, region_materials: dict, elements, element_regions, region_names, temperature) -> list:
    """The temperature diagnostics of the library constants of a steady heat document, each judged on the solved
    temperatures of the regions that use it. ``element_regions`` are indices into ``region_names``."""
    import numpy as np
    from .diagnostics import acknowledge
    elements, element_regions = np.asarray(elements), np.asarray(element_regions)
    found = []
    entry = doc.data["physics"][doc.sole_physics()[0]]
    for material in dict.fromkeys(region_materials.values()):
        if not isinstance(material, str) or not material.startswith(LIBRARY_PREFIX):
            continue
        ids = [i for i, r in enumerate(region_names) if region_materials.get(r) == material]
        nodes = elements[np.isin(element_regions, ids)]
        if not nodes.size:
            continue
        values = temperature[nodes]
        d = temperature_diagnostic(material[len(LIBRARY_PREFIX):], "thermal_conductivity", float(values.min()),
                                   float(values.max()), f"materials.{material}", "its region reaches")
        if d is not None:
            reason = (entry.get("accept") or {}).get(d.code)
            found.append(acknowledge(d, reason) if reason is not None and d.severity == "warning" else d)
    return found


def datum_diagnostic(name: str, path: str) -> Diagnostic | None:
    """``I-DATUM-ASSUMED`` for a library record whose source states no reference temperature."""
    material = physmat.material(name)
    if getattr(material, "datum_assumed", False):
        return Diagnostic("I-DATUM-ASSUMED", path,
                          f'"{LIBRARY_PREFIX}{name}": its source states no temperature for its data, so the '
                          "data are assumed to hold at room temperature (an error under --strict)")
    return None


#: the most points of a ``temperature_table``
TEMPERATURE_TABLE_POINTS = 200


def _table_values(value):
    """The list of numbers of a tagged array as written, or None."""
    if isinstance(value, dict):
        value = value.get("values")
    return value if isinstance(value, list) else None


def check_temperature_table(model: dict, path: str) -> list[Diagnostic]:
    """A ``temperature_table``: 2 to ``TEMPERATURE_TABLE_POINTS`` strictly increasing temperatures and as many
    values (each value was converted, and its domain checked, on its own already)."""
    found = []
    t, k = _table_values(model.get("temperature")), _table_values(model.get("values"))
    if t is None or k is None:
        return found
    if not 2 <= len(t) <= TEMPERATURE_TABLE_POINTS:
        found.append(Diagnostic("E-DOMAIN", f"{path}.temperature", f"a temperature table takes 2 to "
                                f"{TEMPERATURE_TABLE_POINTS} temperatures (found {len(t)})"))
    elif len(k) != len(t):
        found.append(Diagnostic("E-VALUE-FORM", f"{path}.values", f"a temperature table gives one value per "
                                f"temperature ({len(t)} temperatures, {len(k)} values)"))
    for i, (a, b) in enumerate(zip(t, t[1:]), 1):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not b > a:
            found.append(Diagnostic("E-DOMAIN", f"{path}.temperature.values[{i}]",
                                    "the temperatures of a table increase strictly"))
            break
    return found


def check_record_model(model: dict, path: str) -> list[Diagnostic]:
    """Checks of a model object that span its values.

    Each value was converted on its own already (the reader also checks that a
    ``valid.vacuum_wavelength`` range has ``lo < hi``, or ``null`` for an open lower bound);
    here: at least one Sellmeier term, and one wavelength form per term; the counts and order of a
    ``temperature_table``."""
    found = []
    if model.get("model") == "temperature_table":
        return check_temperature_table(model, path)
    if model.get("model") == "rii_formula":
        return found
    if model.get("terms") == []:                 # format 0.2 refused an empty B and C too
        found.append(Diagnostic("E-DOMAIN", f"{path}.terms", "a Sellmeier model needs at least one term"))
    for i, term in enumerate(model.get("terms") or []):
        if not isinstance(term, dict):
            continue
        given = [k for k in ("resonance_wavelength_squared", "resonance_wavelength") if k in term]
        where = f"{path}.terms[{i}]"
        if len(given) == 2:
            found.append(Diagnostic("E-OVERDETERMINED", where, "a Sellmeier term takes one of "
                                    "resonance_wavelength_squared and resonance_wavelength, not both"))
        elif not given:
            found.append(Diagnostic("E-KEY-MISSING", f"{where}.resonance_wavelength_squared",
                                    "a Sellmeier term needs resonance_wavelength_squared (or "
                                    "resonance_wavelength)"))
    return found
