# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A material's ``thermal_conductivity`` given as a ``temperature_table``, as galerkin's k(T) model.

The record ``{"model": "temperature_table", "temperature": [...], "values": [...]}`` (SI after reading: K and
W/(m K)) becomes ``galerkin.thermal.ThermalConductivityModel``: k is linear between the points
(``numpy.interp``), dk/dT the slope of the interval (at a point, the interval to its right; at the last point,
the last interval), and the valid range the first and last temperatures. Nothing is extrapolated: the engine
refuses a temperature outside the range.
"""
from __future__ import annotations

import numpy as np

TABLE = "temperature_table"


def is_table(value) -> bool:
    """True for a ``temperature_table`` record (as read into SI)."""
    return isinstance(value, dict) and value.get("model") == TABLE


def table_arrays(value) -> tuple[np.ndarray, np.ndarray]:
    """(temperatures K, conductivities W/(m K)) of a read ``temperature_table``."""
    return np.asarray(value["temperature"], dtype=float), np.asarray(value["values"], dtype=float)


def conductivity_model(value):
    """``galerkin.thermal.ThermalConductivityModel`` of a read ``temperature_table``."""
    from galerkin.thermal import ThermalConductivityModel
    t, k = table_arrays(value)
    slopes = np.diff(k) / np.diff(t)

    def evaluate(temperature):
        return np.interp(temperature, t, k)

    def derivative(temperature):
        index = np.clip(np.searchsorted(t, temperature, side="right") - 1, 0, len(slopes) - 1)
        return slopes[index]

    return ThermalConductivityModel(evaluate=evaluate, temperature_range=(float(t[0]), float(t[-1])),
                                    derivative=derivative)


def conductivity_argument(value):
    """The engine's per-region conductivity value: a float for a constant, a model for a table."""
    return conductivity_model(value) if is_table(value) else float(value)


def describe(value) -> dict:
    """The summary entry of a table: its points and range in SI; for a local record's
    ``"physmat:<record>"`` property also the record, its relative uncertainty and its source."""
    t, k = table_arrays(value)
    out = {"model": TABLE, "points": int(len(t)), "temperature_range": {"unit": "K", "values": [float(t[0]),
                                                                                                 float(t[-1])]},
           "minimum": {"value": float(k.min()), "unit": "W/(m K)"}, "maximum": {"value": float(k.max()),
                                                                                "unit": "W/(m K)"}}
    named = record_of(value)
    if named is not None:
        import physmat
        prop = physmat.material(named[len("physmat:"):]).properties["thermal_conductivity"]
        out.update(record=named, relative_uncertainty=float(prop.relative_uncertainty), source=prop.source)
    return out


#: galerkin's message when no halving of a Newton step keeps every node in a model's range (no radiation)
_STEP_LEFT = "Newton step keeps a node outside a thermal conductivity model's range"


def _remedy(material, value=None) -> str:
    """What the user can do about a table's range: extend a local table; a physmat table (a library material,
    or a local record's ``"physmat:<record>"`` property) is fixed, so a local table that covers the temperatures
    (with the user's own source) replaces it."""
    named = record_of(value) or (str(material) if str(material).startswith("physmat:") else None)
    if named is not None:
        return (f"\"{named}\" is physmat's sourced table and is not extended; give a local temperature_table that "
                "covers these temperatures, with your own source")
    return "extend the table"


def record_of(value) -> str | None:
    """The physmat record a read table came from (a local record's ``"physmat:<record>"`` property), or None."""
    return value.get("record") if is_table(value) else None


def _covers(value) -> str:
    """``the temperature table [("physmat:<record>")] covers a to b K``."""
    t, _k = table_arrays(value)
    named = record_of(value)
    return (f"the temperature table{f' ({named}, as entered)' if named else ''} covers {t[0]:.6g} to {t[-1]:.6g} K "
            "and is not extrapolated")


def _step(chain, times) -> str:
    """The transient step a refusal happened in, from the engine's words (``time index i, time=t`` in 2D, ``on
    interval i`` in 3D) and the study times in s; empty when neither is found or there are no times."""
    import re
    if not times:
        return ""
    for e in chain:
        found = re.search(r"time index (\d+)", str(e))
        if found and 0 < int(found.group(1)) < len(times):
            i = int(found.group(1))
            return f" during the time step from {times[i - 1]:.6g} s to {times[i]:.6g} s"
        found = re.search(r"on interval (\d+)", str(e))
        if found and int(found.group(1)) + 1 < len(times):
            i = int(found.group(1))
            return f" during the time step from {times[i]:.6g} s to {times[i + 1]:.6g} s"
    return ""


def _chain(exc) -> list:
    chain, link = [], exc
    while link is not None and link not in chain:      # a transient engine wraps the step's error
        chain.append(link)
        link = link.__cause__ if link.__cause__ is not None else link.__context__
    return chain


def _element_nodes(mesh):
    """(elements, region index per element, region names) of a 2D or 3D mesh, or None."""
    elements = getattr(mesh, "triangles", None)
    if elements is None:
        elements = getattr(mesh, "tets", None)
    regions, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)
    if elements is None or regions is None or names is None:
        return None
    return np.asarray(elements), np.asarray(regions), list(names)


def input_refusal(arguments: dict, region_materials: dict, materials: dict, mesh):
    """Before the solve: E-DOMAIN at ``materials.<m>.thermal_conductivity`` when an input temperature lies outside
    the entered range of a table a local record names as ``"physmat:<record>"`` (the initial temperature at a
    node of the table's regions, a prescribed temperature at such a node, any constant ambient temperature of
    convection or radiation), naming the record, the range and the temperature; None otherwise. A prescribed
    temperature given per study time is read at the study times; other callbacks are not sampled here, and the
    engine's own range checks still hold for them."""
    named = {m: materials[m]["thermal_conductivity"] for m in sorted(set(region_materials.values()))
             if m is not None and record_of(materials.get(m, {}).get("thermal_conductivity"))}
    if not named:
        return None
    layout = _element_nodes(mesh)
    if layout is None:
        return None
    elements, regions, names = layout
    from .diagnostics import DocumentError

    def refuse(material, what):
        where = f"materials.{material}.thermal_conductivity"
        return DocumentError(f"{where}: {_covers(named[material])}; {what}; {_remedy(material, named[material])}",
                             path=where, code="E-DOMAIN")

    initial = arguments.get("initial_temperature")
    prescribed = arguments.get("prescribed_temperature") or {}
    times = list(arguments.get("time", ())) if np.ndim(arguments.get("time", ())) == 1 else []
    for index, region in enumerate(names):
        material = region_materials.get(region)
        if material not in named:
            continue
        t, _k = table_arrays(named[material])
        nodes = np.unique(elements[regions == index])
        if nodes.size == 0:
            continue
        if initial is not None and not callable(initial):
            values = np.asarray(initial, dtype=float)
            values = values[nodes] if values.ndim == 1 and values.size > int(nodes.max()) else values.reshape(-1)
            if values.size and (values.min() < t[0] or values.max() > t[-1]):
                span = (f"{values.min():.6g} K" if values.min() == values.max()
                        else f"{values.min():.6g} to {values.max():.6g} K")
                return refuse(material, f"the initial_temperature in region {region!r} is {span}")
        if isinstance(prescribed, dict):
            inside = set(int(n) for n in nodes)
            for node, value in prescribed.items():
                if int(node) not in inside or isinstance(value, bool):
                    continue
                try:
                    # a constant, or the document's samples at the study times (simcase's lookup of time)
                    samples = np.asarray([value(float(t_)) for t_ in times] if callable(value) else value,
                                         dtype=float).reshape(-1)
                except (TypeError, ValueError):
                    continue
                outside = samples[(samples < t[0]) | (samples > t[-1])]
                if outside.size:
                    return refuse(material, f"a prescribed_temperature of {float(outside[0]):.6g} K is fixed at a "
                                            f"node of region {region!r}")
    for key in ("convection", "radiation"):
        given = arguments.get(key) or {}
        for tag, value in (given.items() if isinstance(given, dict) else ()):
            ambient = value[-1] if isinstance(value, (tuple, list)) and value else None
            if isinstance(ambient, (int, float)) and not isinstance(ambient, bool):
                for material, table in named.items():
                    t, _k = table_arrays(table)
                    if not t[0] <= float(ambient) <= t[-1]:
                        return refuse(material, f"the ambient_temperature of {key} on {tag!r} is "
                                                f"{float(ambient):.6g} K")
    return None


def _step_refusal(exc, region_materials, materials, mesh, step=""):
    """The refusal of a Newton step that no halving keeps in a table's range: galerkin does not name the
    model, so the table material whose range the last accepted iterate is nearest to leaving is named."""
    temperature = getattr(exc, "last_temperature", None)
    elements = getattr(mesh, "triangles", None)
    if elements is None:
        elements = getattr(mesh, "tets", None)
    regions, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)
    if temperature is None or elements is None or regions is None or names is None:
        return None
    temperature, elements, regions = np.asarray(temperature), np.asarray(elements), np.asarray(regions)
    best = None
    for index, region in enumerate(names):
        material = region_materials.get(region)
        value = materials.get(material, {}).get("thermal_conductivity") if material is not None else None
        if not is_table(value):
            continue
        t, _k = table_arrays(value)
        nodes = np.unique(elements[regions == index])
        if nodes.size == 0:
            continue
        T = temperature[nodes]
        margin = float(min(T.min() - t[0], t[-1] - T.max()))
        if best is None or margin < best[0]:
            best = (margin, material, region, float(T.min()), float(T.max()), t)
    if best is None:
        return None
    _margin, material, region, low, high, t = best
    from .diagnostics import DocumentError
    where = f"materials.{material}.thermal_conductivity"
    value = materials[material]["thermal_conductivity"]
    return DocumentError(f"{where}: {_covers(value)}; a Newton step leaves it (the last accepted iterate is "
                         f"{low:.6g} to {high:.6g} K in region {region!r}, the table region nearest to its range's "
                         f"end){step}; {_remedy(material, value)}",
                         path=where, code="E-DOMAIN")


#: the physics keys that bring no heat in other than through the temperatures they give: with only these the solution has
#: a bound from those temperatures (``document_bound``). Any other key (a source, an inward flux, or one added later) gives
#: no bound, so the refusal never claims one it cannot know.
_BOUNDED_KEYS = frozenset({"type", "thermal_conductivity", "volumetric_heat_capacity", "material_axes", "preconditioner",
                           "accept", "check_resolution", "prescribed_temperature", "initial_temperature", "convection",
                           "radiation", "natural_convection", "enclosure_radiation"})
#: the boundary groups whose every ``*temperature*`` entry, at any depth, is a temperature the surroundings hold
_AMBIENT_GROUPS = ("convection", "radiation", "natural_convection", "enclosure_radiation")


def _temperatures(value):
    """The kelvin values of a temperature entry (SI): a number, a list, or {region or face: value}; ValueError for
    anything else (a linear field, a table of times), whose extremes are not read here."""
    if isinstance(value, dict):
        if any(not isinstance(key, str) or "gradient" in key or "reference" in key for key in value):
            raise ValueError("not a plain temperature entry")
        return [v for item in value.values() for v in _temperatures(item)]
    if isinstance(value, (list, tuple)):
        return [v for item in value for v in _temperatures(item)]
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError("not a temperature")
    return [float(value)]


def _ambient(entry):
    """Every value under a key holding ``temperature`` in a boundary group's entry, at any depth."""
    found = []
    if isinstance(entry, dict):
        for key, value in entry.items():
            found += _temperatures(value) if "temperature" in str(key) else _ambient(value)
    elif isinstance(entry, (list, tuple)):
        for item in entry:
            found += _ambient(item)
    return found


def document_bound(p):
    """(lowest, highest) K that the exact solution of the SI physics entry ``p`` stays between, by the maximum
    principle: its prescribed, ambient and initial temperatures, when only keys that bring no other heat in are given
    (``_BOUNDED_KEYS``); None otherwise, or when a temperature entry is not a plain value (a linear initial field). A
    coupled source is its caller's to rule out."""
    if any(key not in _BOUNDED_KEYS for key, value in p.items() if value is not None):
        return None
    found = []
    try:
        found += _temperatures(p.get("prescribed_temperature") or {})
        for group in _AMBIENT_GROUPS:
            found += _ambient(p.get(group) or {})
        if p.get("initial_temperature") is not None:
            found += _temperatures(p["initial_temperature"])
    except ValueError:
        return None
    return (min(found), max(found)) if found else None


def _inside_every_table(bound, materials: dict, region_materials: dict) -> bool:
    """Whether ``bound`` lies inside the range of every table of the regions, by 1 % of the range."""
    names = set(region_materials.values())
    ranges = [table_arrays(materials[m]["thermal_conductivity"])[0] for m in names
              if is_table((materials.get(m) or {}).get("thermal_conductivity"))]
    return bool(ranges) and all(t[0] + 0.01 * (t[-1] - t[0]) <= bound[0] and bound[1] <= t[-1] - 0.01 * (t[-1] - t[0])
                                for t in ranges)


# galerkin's words for a second try that fails too (kept equal by a test)
TOO_STEEP = "the conductivity changes too steeply with the temperature for these elements"


def steep_refusal(name, kind, exc, bound):
    """The refusal of a Newton step that left a table whose range holds the whole solution: the conductivity changes too
    steeply for the elements, the range is not the cause."""
    from .diagnostics import DocumentError
    iterations = max(len(getattr(exc, "history", ()) or ()) - 1, 0)
    return DocumentError(
        f"the {kind} solve does not converge with these values ({TOO_STEEP}: the solution lies between the given "
        f"temperatures, {bound[0]:.6g} to {bound[1]:.6g} K, inside every table, but a Newton step left a table; "
        f"{iterations} Newton iterations); the table's range is not the cause. Use smaller elements where the "
        "conductivity changes, or a table that changes less steeply", path=f"physics.{name}", code="E-DOMAIN")


def bound_words(doc, name, kind, coupled=False) -> dict:
    """The ``bound`` and ``steep`` arguments of ``range_refusal`` for a solve of the document's physics entry ``name``;
    none when a coupled source brings heat in (``coupled``)."""
    if coupled:
        return {}
    p = (doc.si.get("physics") or {}).get(name) or {}
    bound = document_bound(p)
    return {} if bound is None else {"bound": bound, "steep": lambda exc, found: steep_refusal(name, kind, exc, found)}


def range_refusal(exc, region_materials: dict, materials: dict, mesh=None, times=None, *, bound=None, steep=None):
    """As ``_range_refusal``; with ``bound`` (``document_bound``) inside every table's range, a Newton step that left a
    table gives ``steep(exc, bound)`` instead, the words that the conductivity changes too steeply: the exact solution
    cannot reach the table's end. A prescribed temperature outside a table keeps its words."""
    refusal = _range_refusal(exc, region_materials, materials, mesh, times)
    if refusal is None or bound is None or steep is None or "a prescribed_temperature of" in str(refusal):
        return refusal
    if not _inside_every_table(bound, materials, region_materials):
        return refusal
    return steep(exc, bound)


def _range_refusal(exc, region_materials: dict, materials: dict, mesh=None, times=None):
    """The refusal of a k(T) table the solve left (galerkin's ``MaterialStateError``, the cause of its
    ``HeatNewtonError``), or whose range a prescribed temperature lies outside (the engine's ``ValueError``
    before the solve): E-DOMAIN at ``materials.<m>.thermal_conductivity`` with the table's range and the
    temperatures reached, or None when ``exc`` is not that. With ``mesh`` (its regions named as in
    ``region_materials``), a Newton step that no halving keeps in range names a table too (``_step_refusal``)."""
    import re
    # galerkin's MaterialStateError (a ValueError) is not a public name: recognised by its class name
    chain, link = [], exc
    while link is not None and link not in chain:      # a transient engine wraps the step's error
        chain.append(link)
        link = link.__cause__
    cause = next((e for e in chain if type(e).__name__ == "MaterialStateError"), None)
    # the engine's check before the solve: a prescribed temperature outside a model's range (a ValueError)
    prescribed = next((m for m in (re.search(r"prescribed_temperature ([-+0-9.eE]+) K at node \d+ lies outside the range "
                                             r".* of thermal conductivity model '([^']+)'", str(e))
                                   for e in chain if isinstance(e, ValueError)) if m), None)
    if cause is None and prescribed is None:
        left = next((e for e in chain if str(e).split(" on interval ")[0] == _STEP_LEFT), None)
        if mesh is not None and left is not None:
            return _step_refusal(left, region_materials, materials, mesh, _step(_chain(exc), times))
        return None
    text = str(cause if cause is not None else next(e for e in chain if prescribed.group(0) in str(e)))
    found = re.search(r"model '([^']+)'", text)
    region = found.group(1) if found else None
    material = region_materials.get(region)
    if material is None or not is_table(materials.get(material, {}).get("thermal_conductivity")):
        return None
    t, _k = table_arrays(materials[material]["thermal_conductivity"])
    tail = re.sub(r"np\.float\d+\(", "(", text.split("temperature", 1)[-1])     # numpy's repr of a scalar
    numbers = [float(v) for v in re.findall(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", tail)]
    reached = f"; the solve reached {min(numbers[:-2]):.6g} to {max(numbers[:-2]):.6g} K" if len(numbers) > 2 else ""
    if prescribed is not None and cause is None:
        reached = f"; a prescribed_temperature of {float(prescribed.group(1)):.6g} K lies"
    from .diagnostics import DocumentError
    where = f"materials.{material}.thermal_conductivity"
    value = materials[material]["thermal_conductivity"]
    return DocumentError(f"{where}: {_covers(value)}{reached} in region {region!r}{_step(_chain(exc), times)}; "
                         f"{_remedy(material, value)}", path=where, code="E-DOMAIN")
