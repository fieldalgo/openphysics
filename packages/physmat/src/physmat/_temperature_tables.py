# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Built-in temperature tables of thermal and mechanical properties (private module).

The records are read from ``temperature_tables.json`` next to this module. Each property is
a source's own table: the points as printed (temperature, value in the source's unit), the
exact decimal scale to physmat's SI unit, the source, its stated relative uncertainty in
temperature bands, and an independent second source. The value at a temperature is linear
between the source's points (``TemperatureTable``); a temperature outside the first and last
point raises ``OutOfRange``. Nothing is extrapolated and there is no switch to do so.

Each point converts to SI with the decimal rule: ``float(Fraction(text) * Fraction(scale))``,
one rounding per point, so a value printed with at most 15 significant digits is the nearest
double of the exact product. An electrical conductivity table stores the printed resistivity:
its points are ``float(1 / (Fraction(text) * Fraction(scale)))`` and the table is linear in
resistivity between them (``interpolation = "reciprocal_of_linear"``: sigma(T) = 1 / rho(T)),
linear in the quantity the source prints. A molar specific heat is stored as printed with the exact scale
``1000000/M`` (M the molar mass in mg/mol that the source uses), so the same one-rounding rule holds. The second
source is a model (Hust-Lankford) or a second table; a second table is compared only at the temperatures both
sources print (at least three), never interpolated. The second source is checked at the primary's temperatures
inside its own range, with the spread measure and the class tolerance of the constants file
(``_thermomechanical``): beyond the tolerance a table is flagged as wide in its
``cross_check``; beyond twice the tolerance it is not entered, and loading refuses a file that
breaks this. A table without an independent second source is kept under ``not_entered``
with its numbers and is not a record.

The records have new names (``*_vs_temperature``) and no optical model; the constant records
of ``thermomechanical.json`` and the optical library are unchanged.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from fractions import Fraction
from importlib import resources

import numpy as np

from . import _thermomechanical, thermal
from ._material import Material, Property
from .dispersion import OutOfRange


def _data() -> dict:
    text = resources.files(__package__).joinpath("temperature_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


DATA = _data()

#: the unit string of each property key a table may hold: the constants file's, and electrical conductivity
UNIT = {**_thermomechanical.UNIT, "electrical_conductivity": "S/m"}
INTERPOLATIONS = ("linear", "reciprocal_of_linear")
#: the fewest temperatures a second table must share with the primary (registered before the comparison)
MIN_COMMON = 3


def si_value(text: str, scale: str) -> float:
    """One printed value in SI: the exact decimal product, rounded once."""
    return float(Fraction(text) * Fraction(scale))


@dataclass(frozen=True)
class TemperatureTable:
    """A property versus temperature in kelvin: linear between the points, refused outside them.

    ``temperature`` and ``values`` are the points in SI (K and ``unit``), strictly increasing in
    temperature. Calling the table with a temperature (a number or an array, K) returns the linear
    interpolation; a temperature outside ``range_k`` raises ``OutOfRange``, a NaN ``ValueError``.
    At a tabulated temperature the value is the point's value.
    """
    name: str
    key: str
    temperature: tuple[float, ...]
    values: tuple[float, ...]
    unit: str
    interpolation: str = "linear"

    def __post_init__(self):
        t = np.asarray(self.temperature, dtype=float)
        v = np.asarray(self.values, dtype=float)
        if t.ndim != 1 or len(t) < 2 or len(t) != len(v):
            raise ValueError(f"{self.name}.{self.key}: a table needs at least two points and one value per temperature")
        if not np.all(np.isfinite(t)) or not np.all(np.isfinite(v)):
            raise ValueError(f"{self.name}.{self.key}: the points must be finite")
        if not np.all(np.diff(t) > 0) or t[0] <= 0:
            raise ValueError(f"{self.name}.{self.key}: temperatures must be positive and strictly increasing")
        if self.interpolation not in INTERPOLATIONS:
            raise ValueError(f"{self.name}.{self.key}: interpolation {self.interpolation!r}; one of {INTERPOLATIONS}")
        if self.interpolation == "reciprocal_of_linear" and not np.all(v > 0):
            raise ValueError(f"{self.name}.{self.key}: a reciprocal table needs positive values")

    @property
    def range_k(self) -> tuple[float, float]:
        """The first and last tabulated temperature, K: the only temperatures the table answers for."""
        return (self.temperature[0], self.temperature[-1])

    @property
    def points(self) -> list[tuple[float, float]]:
        """The tabulated points ``(temperature K, value)`` in SI."""
        return list(zip(self.temperature, self.values))

    def __call__(self, temperature):
        T = np.asarray(temperature, dtype=float)
        if np.any(np.isnan(T)):
            raise ValueError(f"{self.name}.{self.key}: temperature is NaN")
        lo, hi = self.range_k
        if np.any(T < lo) or np.any(T > hi):
            outside = T[(T < lo) | (T > hi)]
            raise OutOfRange(f"{self.name}.{self.key}: temperature {float(outside.flat[0]):g} K outside the table "
                             f"[{lo:g}, {hi:g}] K; a temperature table is not extrapolated")
        t, v = np.asarray(self.temperature), np.asarray(self.values)
        if self.interpolation == "reciprocal_of_linear":
            return 1.0 / np.interp(T, t, 1.0 / v)
        return np.interp(T, t, v)


def _bands(entry: dict) -> list[tuple[float, float, float]]:
    return [(float(Fraction(lo)), float(Fraction(hi)), float(u)) for lo, hi, u in entry.get("stated_relative_uncertainty") or []]


def table_of(name: str, key: str, entry: dict) -> TemperatureTable:
    """The table of one stored property (points converted to SI)."""
    if entry["unit"] != UNIT[key]:
        raise ValueError(f"{name}.{key}: unit {entry['unit']!r}, expected {UNIT[key]!r}")
    if entry["temperature_unit"] != "K":
        raise ValueError(f"{name}.{key}: temperature_unit {entry['temperature_unit']!r}; the tables are in K")
    t = tuple(float(Fraction(T)) for T, _v in entry["source_points"])
    if entry.get("conversion") == "reciprocal":
        v = tuple(float(1 / (Fraction(value) * Fraction(entry["scale"]))) for _T, value in entry["source_points"])
    else:
        v = tuple(si_value(value, entry["scale"]) for _T, value in entry["source_points"])
    return TemperatureTable(name, key, t, v, entry["unit"], entry.get("interpolation", "linear"))


def hust_lankford_resistivity(metal: str, T, rrr: float, parameters, exponent: str = "P2-P4",
                              rho_c: dict | None = None) -> np.ndarray:
    """Electrical resistivity (ohm m) of Hust and Lankford's Eq. 1.2.3-1.2.6 (NBSIR 84-3007, p. 8):
    rho = rho0 + rhoi + rhoi0, rhoi = P1 T^P2 / (1 + P1 P3 T^e exp(-(P5/T)^P6)) + rhoc,
    rhoi0 = P7 rhoi rho0 / (rhoi + rho0), rho0 = rho_i,273 / (RRR - 1) as in ``physmat.thermal``.
    ``parameters`` are P1..P7 as printed (Sections 2.3, 3.3 and 5.3).

    ``rho_c`` is the metal's correction term of Eq. 1.2.5 where the report gives one (none for Cu or Al; tungsten,
    Section 5.3: rhoc = 0.7e-8 ln(T/560) exp(-(ln(T/1000)/0.6)^2) ohm m), as the printed numbers
    ``{"amplitude", "t_zero", "t_peak", "width"}``: rhoc = amplitude ln(T/t_zero) exp(-(ln(T/t_peak)/width)^2).

    The report prints e = P2 + P4 with P4 = +1.14 (Cu) and +1.26 (Al); read so, rhoi vanishes at high T and
    rho stays at rho0, which contradicts the report's own curves of Eq. 1.2.3 (Figs. 2.3.7 and 3.3.7). The
    exponent ``"P2-P4"`` reproduces those curves and is the one used (Amendment 1b, a post hoc reading);
    ``"P2+P4"`` evaluates the equation as printed, kept for the record and the tests."""
    if exponent not in ("P2-P4", "P2+P4"):
        raise ValueError(f"exponent {exponent!r}: 'P2-P4' or 'P2+P4'")
    p1, p2, p3, p4, p5, p6, p7 = (float(Fraction(x)) for x in parameters)
    e = p2 - p4 if exponent == "P2-P4" else p2 + p4
    T = np.asarray(T, dtype=float)
    rho0 = thermal._metal(metal).rho_i273 / (float(rrr) - 1.0)
    rhoi = p1 * T ** p2 / (1.0 + p1 * p3 * T ** e * np.exp(-(p5 / T) ** p6))
    if rho_c is not None:
        a, t0, tp, w = (float(Fraction(rho_c[k])) for k in ("amplitude", "t_zero", "t_peak", "width"))
        rhoi = rhoi + a * np.log(T / t0) * np.exp(-(np.log(T / tp) / w) ** 2)
    return rho0 + rhoi + p7 * rhoi * rho0 / (rhoi + rho0)


def second_values(entry: dict, table: TemperatureTable) -> list[tuple[float, float]]:
    """``(temperature K, second-source value in SI)`` at the primary's temperatures inside the second's range."""
    second = entry["second"]
    if second.get("model") == "hust_lankford":
        model = thermal.HustLankford(second["metal"], float(second["rrr"]))
        lo, hi = model.range_k
        return [(T, float(model(T))) for T in table.temperature if lo <= T <= hi]
    if second.get("model") == "hust_lankford_resistivity":
        lo, hi = thermal.HustLankford(second["metal"], float(second["rrr"])).range_k
        return [(T, float(1.0 / hust_lankford_resistivity(second["metal"], T, second["rrr"], second["parameters"],
                                                          second["exponent"], second.get("rho_c"))))
                for T in table.temperature if lo <= T <= hi]
    if second.get("form") == "points":
        # a second table: compared only at the temperatures both sources print (no interpolation of the second)
        own = {Fraction(T) for T, _v in second["points"]}
        if len(own) != len(second["points"]):
            raise ValueError(f"{table.name}.{table.key}: the second source repeats a temperature")
        common = [(float(Fraction(T)), si_value(value, second["scale"])) for T, value in second["points"]
                  if float(Fraction(T)) in table.temperature]
        if len(common) < MIN_COMMON or len(common) != len(second["points"]):
            raise ValueError(f"{table.name}.{table.key}: the second source's points must be at {MIN_COMMON} or more of "
                             f"the table's own temperatures (got {len(common)} of {len(second['points'])})")
        return common
    raise ValueError(f"{table.name}.{table.key}: unknown second-source form {second!r}")


def tolerance(klass: str, key: str) -> float:
    """The class tolerance of ``key``: the constants file's, or this file's own (electrical conductivity,
    registered by amendment before any comparison)."""
    own = DATA.get("tolerances", {}).get(klass, {})
    return float(own[key] if key in own else _thermomechanical.DATA["tolerances"][klass][key])


def assess(key: str, klass: str, entry: dict, table: TemperatureTable) -> tuple[float, float, int, float, bool]:
    """``(largest spread, its temperature, number of points compared, relative_uncertainty, wide)``; ValueError
    beyond twice the class tolerance or with no point to compare."""
    tol = tolerance(klass, key)
    pairs = second_values(entry, table)
    if not pairs:
        raise ValueError(f"{table.name}.{key}: the second source covers none of the table's temperatures")
    spreads = [(_thermomechanical.spread(key, float(table(T)), s), T) for T, s in pairs]
    worst, at = max(spreads)
    if worst > 2 * tol:
        raise ValueError(f"{table.name}.{key}: spread {worst:.4g} at {at:g} K exceeds twice the class {klass} "
                         f"tolerance {tol}: not entered")
    stated = max((u for _lo, _hi, u in _bands(entry)), default=0.0)
    relative = worst / abs(float(table(at))) if key == "poisson_ratio" else worst
    return worst, at, len(pairs), max(relative, stated), worst > tol


def _cross_check(entry: dict, worst: float, at: float, count: int, wide: bool) -> str:
    second = entry["second"]
    text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
            + f": largest relative spread {worst:.2%} at {at:g} K over {count} tabulated temperatures")
    independence = entry.get("independence", "").lower()
    if "not independent" in independence or "partly" in independence or "aggregator" in independence:
        text += " (possibly not independent of the primary source)"
    return text + (" (wide: beyond the class tolerance)" if wide else "")


def _property(name: str, key: str, klass: str, entry: dict) -> Property:
    table = table_of(name, key, entry)
    worst, at, count, uncertainty, wide = assess(key, klass, entry, table)
    source = f"{entry['source']}" + (f" <{entry['url']}>" if entry.get("url") else "")
    return Property(table, entry["unit"], source, condition=entry["condition"], relative_uncertainty=uncertainty,
                    cross_check=_cross_check(entry, worst, at, count, wide))


def _material(record: dict) -> Material:
    unknown = sorted(set(record["properties"]) - set(UNIT))
    if unknown:
        raise ValueError(f"{record['name']}: unknown property keys {unknown}")
    props = {key: _property(record["name"], key, record["class"], entry) for key, entry in record["properties"].items()}
    source = ("temperature tables: each property the source's own points, linear between them, refused outside "
              "them, with an independent cross-check")
    return Material(record["name"], None, source, properties=props, description=record["description"])


MATERIALS: list[Material] = [_material(r) for r in DATA["materials"]]
BY_NAME: dict[str, Material] = {m.name: m for m in MATERIALS}


def names() -> list[str]:
    """The names of the temperature-table records, in file order."""
    return [m.name for m in MATERIALS]


def is_table(prop: Property) -> bool:
    """True for a property whose value is a temperature table."""
    return isinstance(prop.value, TemperatureTable)
