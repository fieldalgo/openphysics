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

The structural-alloy records live in ``structural_alloy_tables.json`` (same record shape) and add a second kind
of table: a source's **printed equation** (``EquationTable``), its coefficients stored verbatim as strings with
the printed form (a polynomial in T), the stated range and the exact scale to SI. It is evaluated on demand,
refused outside its range and never joined with another source. Only the part of the stated range that the second
source covers is entered (``entered_range``, the span of the comparison temperatures): a value that rests on one
source is not entered. A closed list of exact rules turns the
printed quantity into physmat's (``RULES``): ``identity``; ``alpha_from_mean_coefficient`` (a mean expansion
coefficient B referred to ``t_ref`` gives the instantaneous alpha = B + (T - t_ref) B'); ``alpha_from_density``
(a density D with room-temperature D_0 gives the strain (D_0/D)^(1/3) - 1 of a free isotropic solid and
alpha = -D' D_0^(1/3) / (3 D^(4/3))); ``alpha_from_length_polynomial`` (a printed relative length change
y = L/L_0 - 1 gives alpha = y'). An equation printed in another temperature variable t = T - ``origin_k`` (273.15 for
degrees Celsius) keeps its coefficients as printed; its range is stated in K. A primary equation is compared with its second source at the record's
registered ``comparison_temperatures``; a second equation is evaluated at the primary's temperatures inside its
own range, and a second table must print each of those temperatures.

The fluid records live in ``fluid_tables.json`` (same record shape, 1 atm): air and liquid water against
temperature, with the key ``dynamic_viscosity`` (Pa s) and its class tolerance stored in that file. A property may
have several second sources (``second`` a list): each is assessed by the same rule, the largest spread decides, and
the cross-check names each with its own spread. A second source may be a single printed point at a stated
temperature (``"form": "point"``), compared at that temperature only, where the registration says so.

Further metal records live in ``metal_tables.json`` (same record shape). Its ``materials`` are new records; its
``additions`` give further property keys to a record of ``temperature_tables.json``, whose file is unchanged. An
addition never replaces a property, and its description is appended to the record's.

Dielectric tables live in ``dielectric_tables.json``: its ``additions`` give the key ``relative_permittivity`` (the
static value, dimensionless) to a record of ``fluid_tables.json``, whose file is unchanged, with the class tolerance
stored in that file.

A third kind holds a **value at a stated temperature** (``"kind": "value_at_temperature"``, registered for density
only): the printed value and the exact scale to SI, and the source's temperature, either a number in K
(``temperature_k``) or, when the source states none, a text (``temperature_text``) that no code path turns into a
number. It is returned as a constant ``Property`` with that ``reference_temperature``, as the constants of
``thermomechanical.json`` are; its temperature dependence is not represented. The primary must state a number;
a text temperature is allowed for the second source only. The two values are compared as the constants are.
"""

from __future__ import annotations

import json
import math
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


def _alloy_data() -> dict:
    text = resources.files(__package__).joinpath("structural_alloy_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


ALLOY_DATA = _alloy_data()


def _fluid_data() -> dict:
    text = resources.files(__package__).joinpath("fluid_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


FLUID_DATA = _fluid_data()


def _metal_data() -> dict:
    text = resources.files(__package__).joinpath("metal_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


METAL_DATA = _metal_data()


def _dielectric_data() -> dict:
    text = resources.files(__package__).joinpath("dielectric_tables.json").read_text(encoding="utf-8")
    return json.loads(text)


DIELECTRIC_DATA = _dielectric_data()

#: the unit string of each property key a table may hold: the constants file's, and electrical conductivity
UNIT = {**_thermomechanical.UNIT, "electrical_conductivity": "S/m", "dynamic_viscosity": "Pa s",
        "relative_permittivity": "-"}
INTERPOLATIONS = ("linear", "reciprocal_of_linear")
#: the property keys a value at a stated temperature may hold (registered for density only)
VALUE_KEYS = ("density",)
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


#: the printed equation forms a record may use
EQUATION_FORMS = ("polynomial",)


def _polynomial(coefficients, T):
    """(y, dy/dT) of y = sum c_n T^n, Horner's scheme."""
    y = np.zeros_like(T)
    dy = np.zeros_like(T)
    for c in reversed(coefficients):
        dy = dy * T + y
        y = y * T + c
    return y, dy


def _rule_identity(y, dy, T, parameters):
    return y


def _rule_alpha_from_mean_coefficient(y, dy, T, parameters):
    t_ref = float(Fraction(parameters["t_ref"]))
    return y + (T - t_ref) * dy


def _rule_alpha_from_density(y, dy, T, parameters):
    d0 = float(Fraction(parameters["d_0"]))
    return -dy * d0 ** (1 / 3) / (3 * y ** (4 / 3))


def _rule_alpha_from_length_polynomial(y, dy, T, parameters):
    return dy


def _strain_alpha_from_length_polynomial(y, T, parameters):
    return y


def _strain_alpha_from_mean_coefficient(y, T, parameters):
    return y * (T - float(Fraction(parameters["t_ref"])))


def _strain_alpha_from_density(y, T, parameters):
    return (float(Fraction(parameters["d_0"])) / y) ** (1 / 3) - 1


#: name -> (value from the printed y and dy/dT, thermal strain from y or None)
RULES = {"identity": (_rule_identity, None),
         "alpha_from_mean_coefficient": (_rule_alpha_from_mean_coefficient, _strain_alpha_from_mean_coefficient),
         "alpha_from_density": (_rule_alpha_from_density, _strain_alpha_from_density),
         "alpha_from_length_polynomial": (_rule_alpha_from_length_polynomial, _strain_alpha_from_length_polynomial)}


@dataclass(frozen=True)
class EquationTable:
    """A property versus temperature in kelvin from a source's printed equation: refused outside its range.

    ``coefficients`` are the printed coefficients (in the source's unit, increasing powers of T in K) as
    strings; ``scale`` the exact factor to SI of the printed quantity; ``rule`` the closed-form transform to the
    stored quantity (``RULES``) with its ``parameters``. Calling it with a temperature (a number or an array,
    K) evaluates the equation; a temperature outside ``range_k`` raises ``OutOfRange``, a NaN ``ValueError``.
    """
    name: str
    key: str
    form: str
    coefficients: tuple[str, ...]
    range_text: tuple[str, str]
    scale: str
    unit: str
    rule: str = "identity"
    parameters: tuple = ()
    #: the source's own stated range where only a part of it is entered (``range_text``), else None
    stated_range: tuple[str, str] | None = None
    #: the printed equation's variable is t = T - origin_k, in K (0: the equation is in K)
    origin_k: str = "0"

    def __post_init__(self):
        if self.form not in EQUATION_FORMS:
            raise ValueError(f"{self.name}.{self.key}: equation form {self.form!r}; one of {EQUATION_FORMS}")
        if self.rule not in RULES:
            raise ValueError(f"{self.name}.{self.key}: rule {self.rule!r}; one of {tuple(RULES)}")
        if not self.coefficients:
            raise ValueError(f"{self.name}.{self.key}: an equation needs coefficients")
        lo, hi = self.range_k
        if not 0 < lo < hi:
            raise ValueError(f"{self.name}.{self.key}: the stated range must be positive and increasing")
        if self.stated_range is not None:
            a, b = (float(Fraction(x)) for x in self.stated_range)
            if not a <= lo < hi <= b:
                raise ValueError(f"{self.name}.{self.key}: the entered range must lie inside the source's stated range")

    @property
    def range_k(self) -> tuple[float, float]:
        """The range the equation answers for, K: the source's stated range, or the entered part of it."""
        return (float(Fraction(self.range_text[0])), float(Fraction(self.range_text[1])))

    def _check(self, temperature):
        T = np.asarray(temperature, dtype=float)
        if np.any(np.isnan(T)):
            raise ValueError(f"{self.name}.{self.key}: temperature is NaN")
        lo, hi = self.range_k
        if np.any(T < lo) or np.any(T > hi):
            outside = T[(T < lo) | (T > hi)]
            if self.stated_range is None:
                where = f"equation's stated range [{lo:g}, {hi:g}] K"
            else:
                a, b = (float(Fraction(x)) for x in self.stated_range)
                where = (f"entered range [{lo:g}, {hi:g}] K (the compared part of the source's stated range "
                         f"[{a:g}, {b:g}] K)")
            raise OutOfRange(f"{self.name}.{self.key}: temperature {float(outside.flat[0]):g} K outside the {where}; "
                             f"it is not extrapolated")
        return T

    def printed(self, temperature):
        """``(y, dy/dT)`` of the printed equation in SI at ``temperature`` (K)."""
        T = self._check(temperature)
        scale = float(Fraction(self.scale))
        y, dy = _polynomial([float(Fraction(c)) for c in self.coefficients], T - float(Fraction(self.origin_k)))
        return y * scale, dy * scale

    def strain(self, temperature):
        """The thermal strain the rule implies (expansion rules only), referred to the rule's reference state."""
        strain = RULES[self.rule][1]
        if strain is None:
            raise ValueError(f"{self.name}.{self.key}: rule {self.rule!r} has no strain")
        y, _dy = self.printed(temperature)
        return strain(y, self._check(temperature), dict(self.parameters))

    def __call__(self, temperature):
        T = self._check(temperature)
        y, dy = self.printed(T)
        return RULES[self.rule][0](y, dy, T, dict(self.parameters))


def equation_of(name: str, key: str, equation: dict, unit: str) -> EquationTable:
    """The ``EquationTable`` of a stored printed equation. With ``entered_range`` (the part of the source's range
    that its second source covers) the table answers only there; the source's ``range`` is kept as stated."""
    rule = equation.get("rule", {"name": "identity"})
    parameters = tuple(sorted((k, v) for k, v in rule.items() if k != "name"))
    if "entered_range" in equation:
        return EquationTable(name, key, equation["form"], tuple(equation["coefficients"]),
                             tuple(equation["entered_range"]), equation["scale"], unit, rule["name"], parameters,
                             tuple(equation["range"]), equation.get("origin_k", "0"))
    return EquationTable(name, key, equation["form"], tuple(equation["coefficients"]), tuple(equation["range"]),
                         equation["scale"], unit, rule["name"], parameters, origin_k=equation.get("origin_k", "0"))


def _bands(entry: dict) -> list[tuple[float, float, float]]:
    if entry.get("stated_relative_uncertainty") == "not stated":
        return []
    return [(float(Fraction(lo)), float(Fraction(hi)), float(u)) for lo, hi, u in entry.get("stated_relative_uncertainty") or []]


def table_of(name: str, key: str, entry: dict) -> TemperatureTable | EquationTable:
    """The table of one stored property (points converted to SI, or a printed equation)."""
    if entry.get("kind") not in (None, "equation"):
        raise ValueError(f"{name}.{key}: kind {entry.get('kind')!r} is not a temperature table")
    if entry["unit"] != UNIT[key]:
        raise ValueError(f"{name}.{key}: unit {entry['unit']!r}, expected {UNIT[key]!r}")
    if entry["temperature_unit"] != "K":
        raise ValueError(f"{name}.{key}: temperature_unit {entry['temperature_unit']!r}; the tables are in K")
    if entry.get("kind") == "equation":
        return equation_of(name, key, entry["equation"], entry["unit"])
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


def comparison_temperatures(entry: dict, table) -> tuple[float, ...]:
    """The primary's temperatures: its printed points, or for a printed equation the registered grid."""
    if isinstance(table, EquationTable):
        return tuple(float(Fraction(T)) for T in entry["comparison_temperatures"])
    return table.temperature


def seconds_of(entry: dict) -> list[dict]:
    """The second sources of a stored property: one entry, or the list of entries."""
    second = entry["second"]
    return list(second) if isinstance(second, list) else [second]


def second_values(entry: dict, table, second: dict | None = None) -> list[tuple[float, float]]:
    """``(temperature K, second-source value in SI)`` at the primary's temperatures inside the second's range, for
    ``second`` (default: the entry's only second source)."""
    if second is None:
        seconds = seconds_of(entry)
        if len(seconds) != 1:
            raise ValueError(f"{table.name}.{table.key}: several second sources; name the one to compare")
        second = seconds[0]
    if second.get("form") == "equation":
        model = equation_of(table.name, table.key, second["equation"], table.unit)
        lo, hi = model.range_k
        return [(T, float(model(T))) for T in comparison_temperatures(entry, table) if lo <= T <= hi]
    if second.get("model") == "hust_lankford":
        model = thermal.HustLankford(second["metal"], float(second["rrr"]))
        lo, hi = model.range_k
        return [(T, float(model(T))) for T in table.temperature if lo <= T <= hi]
    if second.get("model") == "hust_lankford_resistivity":
        lo, hi = thermal.HustLankford(second["metal"], float(second["rrr"])).range_k
        return [(T, float(1.0 / hust_lankford_resistivity(second["metal"], T, second["rrr"], second["parameters"],
                                                          second["exponent"], second.get("rho_c"))))
                for T in table.temperature if lo <= T <= hi]
    if second.get("form") == "point":
        # one printed value at a stated temperature (registered as such); compared there only
        T = float(Fraction(second["temperature_k"]))
        if T not in comparison_temperatures(entry, table):
            raise ValueError(f"{table.name}.{table.key}: the second source's point {T:g} K is not one of the table's "
                             f"own temperatures")
        return [(T, si_value(second["printed"], second["scale"]))]
    if second.get("form") == "points":
        # a second table: compared only at the temperatures both sources print, or for a primary equation at its
        # registered grid (no interpolation of the second)
        own = {Fraction(T) for T, _v in second["points"]}
        if len(own) != len(second["points"]):
            raise ValueError(f"{table.name}.{table.key}: the second source repeats a temperature")
        at = comparison_temperatures(entry, table)
        common = [(float(Fraction(T)), si_value(value, second["scale"])) for T, value in second["points"]
                  if float(Fraction(T)) in at]
        if len(common) < MIN_COMMON or len(common) != len(second["points"]):
            raise ValueError(f"{table.name}.{table.key}: the second source's points must be at {MIN_COMMON} or more of "
                             f"the table's own temperatures (got {len(common)} of {len(second['points'])})")
        return common
    raise ValueError(f"{table.name}.{table.key}: unknown second-source form {second!r}")


def tolerance(klass: str, key: str) -> float:
    """The class tolerance of ``key``: the constants file's, or this file's own (electrical conductivity,
    registered by amendment before any comparison)."""
    for data in (DATA, FLUID_DATA, DIELECTRIC_DATA):
        own = data.get("tolerances", {}).get(klass, {})
        if key in own:
            return float(own[key])
    return float(_thermomechanical.DATA["tolerances"][klass][key])


def assess_each(key: str, table, entry: dict) -> list[tuple[dict, float, float, int]]:
    """``(second source, its largest spread, the temperature, number of points)`` for each second source."""
    out = []
    for second in seconds_of(entry):
        pairs = second_values(entry, table, second)
        if not pairs:
            raise ValueError(f"{table.name}.{key}: the second source covers none of the table's temperatures")
        worst, at = max((_thermomechanical.spread(key, float(table(T)), s), T) for T, s in pairs)
        out.append((second, worst, at, len(pairs)))
    return out


def assess(key: str, klass: str, entry: dict, table: TemperatureTable) -> tuple[float, float, int, float, bool]:
    """``(largest spread, its temperature, number of points compared, relative_uncertainty, wide)`` over all second
    sources; ValueError beyond twice the class tolerance or with no point to compare."""
    tol = tolerance(klass, key)
    each = assess_each(key, table, entry)
    worst, at = max((w, t) for _s, w, t, _n in each)
    count = sum(n for *_rest, n in each)
    if worst > 2 * tol:
        raise ValueError(f"{table.name}.{key}: spread {worst:.4g} at {at:g} K exceeds twice the class {klass} "
                         f"tolerance {tol}: not entered")
    stated = tol if entry.get("stated_relative_uncertainty") == "not stated" else \
        max((u for _lo, _hi, u in _bands(entry)), default=0.0)
    relative = worst / abs(float(table(at))) if key == "poisson_ratio" else worst
    return worst, at, count, max(relative, stated), worst > tol


def _dependent(text: str) -> bool:
    text = text.lower()
    return "not independent" in text or "partly" in text or "aggregator" in text


def _cross_check(entry: dict, worst: float, at: float, count: int, wide: bool, each=None) -> str:
    if each is None or len(each) == 1:
        second = seconds_of(entry)[0]
        text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
                + f": largest relative spread {worst:.2%} at {at:g} K over {count} tabulated temperatures")
        if _dependent(entry.get("independence", "")) or _dependent(second.get("independence", "")):
            text += " (possibly not independent of the primary source)"
        return text + (" (wide: beyond the class tolerance)" if wide else "")
    parts = []
    for second, w, t, n in each:
        part = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
                + f": largest relative spread {w:.2%} at {t:g} K over {n} tabulated temperature{'s' if n != 1 else ''}")
        if _dependent(second.get("independence", "")):
            part += " (possibly not independent of the primary source)"
        parts.append(part)
    return "; ".join(parts) + (" (wide: beyond the class tolerance)" if wide else "")


def value_at_temperature(name: str, key: str, entry: dict, role: str = "primary") -> tuple[float, float | None]:
    """``(value in SI, temperature in K or None)`` of a stored value at a stated temperature. ``role`` is
    ``"primary"`` (must state ``temperature_k``) or ``"second"`` (may state ``temperature_text`` instead). A text
    temperature is returned as None, never parsed."""
    if key not in VALUE_KEYS:
        raise ValueError(f"{name}.{key}: a value at a stated temperature is registered for {VALUE_KEYS} only")
    if entry.get("unit") != UNIT[key]:
        raise ValueError(f"{name}.{key}: unit {entry.get('unit')!r}, expected {UNIT[key]!r}")
    printed = entry.get("printed")
    if not isinstance(printed, str):
        raise ValueError(f"{name}.{key}: no printed value")
    try:
        value = si_value(printed, entry["scale"])
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError(f"{name}.{key}: printed value {printed!r} is not a finite decimal") from exc
    if not math.isfinite(value):
        raise ValueError(f"{name}.{key}: printed value {printed!r} is not finite")
    if ("temperature_k" in entry) == ("temperature_text" in entry):
        raise ValueError(f"{name}.{key}: give exactly one of temperature_k and temperature_text")
    if "temperature_text" in entry:
        if role == "primary":
            raise ValueError(f"{name}.{key}: the primary source must state temperature_k (a number)")
        if not isinstance(entry["temperature_text"], str) or not entry["temperature_text"]:
            raise ValueError(f"{name}.{key}: temperature_text must be a non-empty text")
        return value, None
    t = float(Fraction(entry["temperature_k"]))
    if not t > 0:
        raise ValueError(f"{name}.{key}: temperature_k {entry['temperature_k']!r} is not positive")
    return value, t


def _value_property(name: str, key: str, klass: str, entry: dict) -> Property:
    """A value at a stated temperature, compared with its second source as the constants are."""
    value, t = value_at_temperature(name, key, entry, "primary")
    second = entry["second"]
    other, t2 = value_at_temperature(name, key, second, "second")
    tol = tolerance(klass, key)
    s = _thermomechanical.spread(key, value, other)
    if s > 2 * tol:
        raise ValueError(f"{name}.{key}: spread {s:.4g} exceeds twice the class {klass} tolerance {tol}: not entered")
    stated = entry.get("stated_relative_uncertainty")
    stated = 0.0 if stated in (None, "not stated") else float(stated)
    where = f"{t2:g} K" if t2 is not None else second["temperature_text"]
    text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
            + f": {second['printed']} {second['source_unit']} = {other:g} {entry['unit']} at {where}"
            + (f" (stated uncertainty {second['stated_uncertainty']}, not used in the decision)"
               if second.get("stated_uncertainty") else "")
            + f"; relative spread {s:.2%}")
    if t2 != t:
        text += f"; the two values are stated at different temperatures ({t:g} K and {where}), not adjusted"
    independence = entry.get("independence", "").lower()
    if "not independent" in independence or "partly" in independence or "aggregator" in independence:
        text += " (possibly not independent of the primary source)"
    text += " (wide: beyond the class tolerance)" if s > tol else ""
    source = f"{entry['source']}" + (f" <{entry['url']}>" if entry.get("url") else "")
    return Property(value, entry["unit"], source, reference_temperature=t, condition=entry["condition"],
                    relative_uncertainty=max(s, stated), cross_check=text)


def _property(name: str, key: str, klass: str, entry: dict) -> Property:
    if entry.get("kind") == "value_at_temperature":
        return _value_property(name, key, klass, entry)
    table = table_of(name, key, entry)
    worst, at, count, uncertainty, wide = assess(key, klass, entry, table)
    source = f"{entry['source']}" + (f" <{entry['url']}>" if entry.get("url") else "")
    each = assess_each(key, table, entry) if isinstance(entry["second"], list) else None
    return Property(table, entry["unit"], source, condition=entry["condition"], relative_uncertainty=uncertainty,
                    cross_check=_cross_check(entry, worst, at, count, wide, each),
                    frequency=tuple(map(float, entry["frequency_hz"])) if "frequency_hz" in entry else None)


def _material(record: dict) -> Material:
    unknown = sorted(set(record["properties"]) - set(UNIT))
    if unknown:
        raise ValueError(f"{record['name']}: unknown property keys {unknown}")
    props = {key: _property(record["name"], key, record["class"], entry) for key, entry in record["properties"].items()}
    kinds = {entry.get("kind") for entry in record["properties"].values()}
    if "value_at_temperature" in kinds:
        source = ("temperature tables: each property the source's own points (linear between them) or its printed "
                  "equation, refused outside the source's range, or a value stated at one temperature (a constant), "
                  "each with an independent cross-check")
    elif "equation" in kinds:
        source = ("temperature tables: each property the source's own points (linear between them) or its printed "
                  "equation, refused outside the source's range, with an independent cross-check")
    else:
        source = ("temperature tables: each property the source's own points, linear between them, refused outside "
                  "them, with an independent cross-check")
    return Material(record["name"], None, source, properties=props, description=record["description"])


def with_additions(records: list[dict], additions: list[dict]) -> list[dict]:
    """``records`` with each addition's property keys appended to the record it names. ValueError for an unknown or
    repeated name and for a key the record already has: an addition never replaces a value."""
    names = [a["name"] for a in additions]
    if len(set(names)) != len(names) or not set(names) <= {r["name"] for r in records}:
        raise ValueError(f"additions must each name one existing record: {names}")
    by_name = {a["name"]: a for a in additions}
    out = []
    for record in records:
        added = by_name.get(record["name"])
        if added is not None:
            both = sorted(set(record["properties"]) & set(added["properties"]))
            if both:
                raise ValueError(f"{record['name']}: an addition may not replace {both}")
            record = dict(record, properties={**record["properties"], **added["properties"]},
                          description=f"{record['description']} {added['description']}")
        out.append(record)
    return out


MATERIALS: list[Material] = [_material(r) for r in with_additions(DATA["materials"], METAL_DATA["additions"])
                             + ALLOY_DATA["materials"] + METAL_DATA["materials"]
                             + with_additions(FLUID_DATA["materials"], DIELECTRIC_DATA["additions"])]
BY_NAME: dict[str, Material] = {m.name: m for m in MATERIALS}


def names() -> list[str]:
    """The names of the temperature-table records, in file order."""
    return [m.name for m in MATERIALS]


def is_table(prop: Property) -> bool:
    """True for a property whose value is a temperature table (printed points or a printed equation)."""
    return isinstance(prop.value, (TemperatureTable, EquationTable))
