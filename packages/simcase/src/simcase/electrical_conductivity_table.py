# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A material's ``electrical_conductivity`` named as ``"physmat:<record>"``: physmat's sigma(T) table in the Joule
kinds that evaluate a conductivity at a temperature (``joule.temperature2d`` region documents, ``joule.steady3d``,
``joule.transient3d``). The thermoelectric kinds build their sigma(T) of such a record with ``model`` too; the
refusal words and the summary entry below are the Joule kinds'.

The reader gives the record's printed points as ``{"model": "temperature_table", "temperature": [...],
"values": [...], "interpolation": "reciprocal_of_linear", "record": "physmat:<record>"}`` (SI: K and S/m). It
becomes galerkin's ``temperature_joule_heating.ConductivityModel`` that evaluates what physmat does: the
resistivity rho = 1/sigma linear between the points and sigma its reciprocal, dsigma/dT = -sigma^2 drho/dT with
drho/dT the slope of the interval (at a point, the interval to its right; at the last point, the last interval),
and the range the first and last temperatures. Nothing is extrapolated: a temperature outside the range is refused,
naming the record.
"""
from __future__ import annotations

import re

import numpy as np

TABLE = "temperature_table"


def is_table(spec) -> bool:
    """True for a read sigma(T) table (a local record's ``"physmat:<record>"`` electrical_conductivity)."""
    return isinstance(spec, dict) and spec.get("model") == TABLE


def table_arrays(spec) -> tuple[np.ndarray, np.ndarray]:
    return np.asarray(spec["temperature"], dtype=float), np.asarray(spec["values"], dtype=float)


def temperature_range(spec) -> tuple[float, float]:
    """``(lo, hi)`` K of a conductivity model: a table's first and last temperatures, or a ``linear_resistivity``
    record's ``valid.temperature``."""
    if is_table(spec):
        t, _s = table_arrays(spec)
        return float(t[0]), float(t[-1])
    lo, hi = spec["valid"]["temperature"]
    return lo, hi


def model(spec):
    """galerkin's ``ConductivityModel`` of a read sigma(T) table."""
    from galerkin.temperature_joule_heating import ConductivityModel
    t, s = table_arrays(spec)
    if spec.get("interpolation") != "reciprocal_of_linear":
        raise ValueError(f"{spec.get('record')}: sigma(T) tables are read as physmat gives them, 1/sigma linear "
                         "between the points")
    rho = 1.0 / s
    slopes = np.diff(rho) / np.diff(t)

    def evaluate(temperature):
        return 1.0 / np.interp(temperature, t, rho)

    def derivative(temperature):            # d(1/rho)/dT = -sigma^2 drho/dT on the interval
        index = np.clip(np.searchsorted(t, temperature, side="right") - 1, 0, len(slopes) - 1)
        return -evaluate(temperature) ** 2 * slopes[index]

    return ConductivityModel(evaluate=evaluate, temperature_range=(float(t[0]), float(t[-1])), derivative=derivative)


def owner(spec, material) -> str:
    """Whose range a temperature must lie in, for the refusal words."""
    if is_table(spec):
        return f"the electrical conductivity table {spec['record']} (materials.{material}, as entered)"
    return f"the conductivity model's (materials.{material})"


def covers(spec) -> str:
    lo, hi = temperature_range(spec)
    return (f"the electrical conductivity table ({spec['record']}, as entered) covers {lo:.6g} to {hi:.6g} K and is "
            "not extrapolated")


def remedy(spec) -> str:
    return (f"\"{spec['record']}\" is physmat's sourced table and is not extended; give a constant or a "
            "linear_resistivity model that covers these temperatures, with your own source, or lower the "
            "potentials")


def describe(spec) -> dict:
    """The summary entry of a table: the record, its points, range, extremes, uncertainty and source."""
    import physmat
    t, s = table_arrays(spec)
    prop = physmat.material(spec["record"][len("physmat:"):]).properties["electrical_conductivity"]
    return {"model": TABLE, "record": spec["record"], "points": int(len(t)),
            "interpolation": spec.get("interpolation", "linear"),
            "temperature_range": {"unit": "K", "values": [float(t[0]), float(t[-1])]},
            "minimum": {"value": float(s.min()), "unit": "S/m"}, "maximum": {"value": float(s.max()), "unit": "S/m"},
            "relative_uncertainty": float(prop.relative_uncertainty), "source": prop.source}


_LEFT = re.compile(r"material '([^']+)': temperature \[([^,\]]+), ([^\]]+)\] K outside \[([^,\]]+), ([^\]]+)\] K")


def refusal(exc, region_materials: dict, materials: dict, step: str = ""):
    """E-DOMAIN at ``materials.<m>.electrical_conductivity`` when galerkin's words say a region's temperatures left
    a named table's range (its ``material '<region>': temperature [a, b] K outside [lo, hi] K``), naming the
    record, the range and the reached temperatures; None otherwise (a ``linear_resistivity`` model keeps its own
    refusal)."""
    chain, link = [], exc
    while link is not None and link not in chain:
        chain.append(link)
        link = link.__cause__
    for e in chain:
        found = _LEFT.search(re.sub(r"np\.float\d+\(([^)]*)\)", r"\1", str(e)))
        if found is None:
            continue
        region = found.group(1)
        material = region_materials.get(region, region)
        spec = (materials.get(material) or {}).get("electrical_conductivity")
        if not is_table(spec):
            return None
        low, high = float(found.group(2)), float(found.group(3))
        from .diagnostics import DocumentError
        where = f"materials.{material}.electrical_conductivity"
        return DocumentError(f"{where}: {covers(spec)}; the solve reached {low:.6g} to {high:.6g} K in region "
                             f"{region!r}{step}; {remedy(spec)}", path=where, code="E-DOMAIN")
    return None
