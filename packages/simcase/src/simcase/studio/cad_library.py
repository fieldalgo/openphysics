# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The physmat values a CAD material can take, for the Studio materials picker.

Only what physmat holds is offered: its optical and electrical library (``physmat.names()``) and then its
thermal and mechanical constants (``physmat.thermomechanical_names()``, for one "aluminum" with its
Young's modulus, Poisson's ratio and expansion, each with its own source). A material without a thermal conductivity cannot be a CAD
material (section 4 of the CAD document makes it required), so it is listed under ``left_out``
with that reason instead of being offered with a made-up value. Each value comes with its unit,
its source and the temperature it stands for:

* ``"law"``: physmat gives a temperature law (Hust and Lankford for Al and Cu); the value is the law
  evaluated at the asked temperature;
* ``"reference"``: the property states its reference temperature;
* ``"source"``: the source text names one temperature ("handbook value, 300 K");
* ``None``: no temperature is stated anywhere, and the reply says so.
"""

from __future__ import annotations

import math
import re

import physmat

#: physmat key -> (CAD document key, the unit the CAD document writes, the physmat unit it equals)
PROPERTIES = {
    "thermal_conductivity": ("thermal_conductivity", "W/(m·K)", "W/(m K)"),
    "density": ("density", "kg/m³", "kg/m^3"),
    "specific_heat": ("specific_heat", "J/(kg·K)", "J/(kg K)"),
    "electrical_conductivity": ("electrical_conductivity", "S/m", "S/m"),
    "youngs_modulus": ("young_modulus", "Pa", "Pa"),
    "poisson_ratio": ("poisson_ratio", "", "-"),
    "thermal_expansion": ("thermal_expansion", "1/K", "1/K"),
}
#: the temperatures the picker may ask for, in K (physmat's metal laws run from 1 K to the melting point)
TEMPERATURE_RANGE = (1.0, 3000.0)
_ONE_KELVIN = re.compile(r"(?<![\w.])(\d+(?:\.\d+)?) K\b")


def _stated_temperature(prop) -> tuple[float | None, str | None]:
    if prop.reference_temperature is not None:
        return float(prop.reference_temperature), "reference"
    found = {float(t) for t in _ONE_KELVIN.findall(prop.source or "")}
    return (found.pop(), "source") if len(found) == 1 else (None, None)


def _entry(m, key: str, temperature_k: float):
    prop = m.properties[key]
    cad_key, unit, physmat_unit = PROPERTIES[key]
    if prop.unit != physmat_unit:  # a unit the picker does not know is not converted by guess
        return cad_key, None, f"physmat gives it in {prop.unit}, not {physmat_unit}"
    if callable(prop.value):
        try:
            value = float(m.property(key, temperature=temperature_k))
        except physmat.OutOfRange as exc:
            return cad_key, None, str(exc)
        at, basis = float(temperature_k), "law"
    else:
        value = float(prop.value)
        at, basis = _stated_temperature(prop)
    if not math.isfinite(value):
        return cad_key, None, "physmat gives no finite value"
    out = {"value": value, "unit": unit, "source": prop.source, "temperature_k": at, "temperature_basis": basis}
    if prop.condition:
        out["condition"] = prop.condition
    if prop.relative_uncertainty is not None:
        out["relative_uncertainty"] = prop.relative_uncertainty
    return cad_key, out, None


def library(temperature_k: float = 300.0) -> dict:
    """``{temperature_k, materials: [{name, source, properties: {cad key: entry}, missing: {cad key:
    reason}}], left_out: [{name, reason}]}``; a material is offered when physmat gives its thermal
    conductivity at ``temperature_k``."""
    lo, hi = TEMPERATURE_RANGE
    if not (isinstance(temperature_k, (int, float)) and math.isfinite(temperature_k) and lo <= temperature_k <= hi):
        raise ValueError(f"temperature_k is the temperature in K at which a law is evaluated, from {lo:g} to {hi:g}")
    offered, left_out = [], []
    library_names = list(physmat.names())
    for name in library_names + [n for n in physmat.thermomechanical_names() if n not in library_names]:
        m = physmat.material(name)
        props, missing = {}, {}
        for key, (cad_key, _, _) in PROPERTIES.items():
            if key not in m.properties:
                missing[cad_key] = "not in physmat"
                continue
            cad_key, entry, why = _entry(m, key, temperature_k)
            if entry is None:
                missing[cad_key] = why
            else:
                props[cad_key] = entry
        if "thermal_conductivity" not in props:
            left_out.append({"name": "physmat:" + name,
                             "reason": "no thermal conductivity in physmat"
                                       + ("" if missing.get("thermal_conductivity") == "not in physmat"
                                          else ": " + missing["thermal_conductivity"])})
            continue
        offered.append({"name": "physmat:" + name, "source": m.source.split(";")[0],
                        "properties": props, "missing": missing})
    return {"temperature_k": float(temperature_k), "materials": offered, "left_out": left_out}
