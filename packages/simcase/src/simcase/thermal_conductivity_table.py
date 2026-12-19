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
    """The summary entry of a table: its points and range in SI."""
    t, k = table_arrays(value)
    return {"model": TABLE, "points": int(len(t)), "temperature_range": {"unit": "K", "values": [float(t[0]),
                                                                                                  float(t[-1])]},
            "minimum": {"value": float(k.min()), "unit": "W/(m K)"}, "maximum": {"value": float(k.max()),
                                                                                 "unit": "W/(m K)"}}


#: galerkin's message when no halving of a Newton step keeps every node in a model's range (no radiation)
_STEP_LEFT = "Newton step keeps a node outside a thermal conductivity model's range"


def _remedy(material) -> str:
    """What the user can do about a table's range: extend a local table; a physmat table is fixed, so a local
    table that covers the temperatures (with the user's own source) replaces it."""
    if str(material).startswith("physmat:"):
        return (f"\"{material}\" is physmat's sourced table and is not extended; give a local temperature_table that "
                "covers these temperatures, with your own source")
    return "extend the table"


def _step_refusal(exc, region_materials, materials, mesh):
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
    return DocumentError(f"{where}: the temperature table covers {t[0]:.6g} to {t[-1]:.6g} K and is not extrapolated; "
                         f"a Newton step leaves it (the last accepted iterate is {low:.6g} to {high:.6g} K in region "
                         f"{region!r}, the table region nearest to its range's end); {_remedy(material)}",
                         path=where, code="E-DOMAIN")


def range_refusal(exc, region_materials: dict, materials: dict, mesh=None):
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
    prescribed = re.search(r"prescribed_temperature ([-+0-9.eE]+) K at node \d+ lies outside the range .* of thermal "
                           r"conductivity model '([^']+)'", str(exc)) if isinstance(exc, ValueError) else None
    if cause is None and prescribed is None:
        left = next((e for e in chain if str(e).split(" on interval ")[0] == _STEP_LEFT), None)
        if mesh is not None and left is not None:
            return _step_refusal(left, region_materials, materials, mesh)
        return None
    text = str(cause if cause is not None else exc)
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
    return DocumentError(f"{where}: the temperature table covers {t[0]:.6g} to {t[-1]:.6g} K and is not extrapolated"
                         f"{reached} in region {region!r}; {_remedy(material)}", path=where, code="E-DOMAIN")
