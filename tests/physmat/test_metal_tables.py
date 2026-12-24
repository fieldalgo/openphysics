# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's further metal temperature tables (``metal_tables.json``): new records and added properties.

Checks registered before the differences between the sources were computed, never loosened:

- R1: every earlier record, unit, source and value is unchanged; an addition appends keys and never replaces one.
- R2: the two-source rule recomputed from the stored numbers with the class M tolerances typed again. Registered, not
  met: titanium's c_p (13.29 % at 1100 K) and iron's k (its second source's equation does not reproduce its own
  report's table at one of 30 points) are listed under ``not_entered`` and are not records.
- R4: each point is the exact conversion of the printed value; five values per table typed again from the sources.
- R5: a table refuses a temperature outside its points, an array with one outside, and NaN; each table spans exactly
  the temperatures compared, so no phase change or Curie point lies inside one.
- R6: the rule ``alpha_from_length_polynomial`` equals a central difference of the printed length equation.
- R8: agreement with the constant records at room temperature, where one exists.
"""
import hashlib
import json
import math
from fractions import Fraction
from importlib import resources

import pytest

import physmat
import thermomechanical_before
from physmat import _temperature_tables as tables
from physmat.dispersion import OutOfRange

TOLERANCE_M = {"specific_heat": 0.03, "thermal_expansion": 0.05, "thermal_conductivity": 0.10}
NEW = ["iron_vs_temperature", "molybdenum_vs_temperature", "magnesium_vs_temperature", "lead_vs_temperature",
       "zinc_vs_temperature"]

#: record, key -> (range, points, molar mass g/mol or None, printed values typed from the page, largest spread, at K)
TABLES = {
    ("iron_vs_temperature", "specific_heat"): (
        (298.15, 1000.0), 18, "55.847",
        {"298.15": "25.084", "500": "29.639", "750": "36.153", "925": "45.152", "1000": "54.458"}, 0.0021, 500.0),
    ("molybdenum_vs_temperature", "specific_heat"): (
        (298.15, 2800.0), 34, "95.94",
        {"300": "23.918", "1000": "28.380", "1900": "35.145", "2000": "36.540", "2800": "51.485"}, 0.0098, 1900.0),
    ("magnesium_vs_temperature", "specific_heat"): (
        (298.15, 900.0), 10, "24.3050",
        {"298.15": "24.775", "350": "25.642", "500": "27.218", "700": "29.284", "900": "32.010"}, 0.0038, 298.15),
    ("lead_vs_temperature", "specific_heat"): (
        (298.15, 600.0), 8, "207.2",
        {"298.15": "26.650", "350": "27.254", "450": "28.295", "550": "29.264", "600": "29.736"}, 0.0112, 600.0),
    ("zinc_vs_temperature", "specific_heat"): (
        (298.15, 600.0), 5, "65.39",
        {"298.15": "25.390", "300": "25.410", "400": "26.226", "500": "27.220", "600": "28.820"}, 0.0079, 600.0),
    ("aluminum_vs_temperature", "specific_heat"): (
        (298.15, 900.0), 8, "26.981539",
        {"298.15": "24.200", "400": "25.735", "600": "28.043", "800": "31.006", "900": "33.210"}, 0.0275, 900.0),
    ("copper_vs_temperature", "thermal_expansion"): (
        (293.0, 560.0), 15, None,
        {"293": "16.64", "340": "17.07", "400": "17.53", "480": "18.11", "560": "18.67"}, 0.0176, 560.0),
    ("tungsten_vs_temperature", "thermal_expansion"): (
        (180.0, 750.0), 17, None,
        {"180": "3.97", "240": "4.27", "293": "4.42", "480": "4.66", "750": "4.86"}, 0.0496, 180.0),
}


def _raw(name="metal_tables.json"):
    return json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))


def _entry(name, key):
    data = _raw()
    return next(r for r in data["materials"] + data["additions"] if r["name"] == name)["properties"][key]


def _spread(p, s):
    return abs(p - s) / ((p + s) / 2)


def _second(entry):
    """The second source at the primary's temperatures, computed here without the loader."""
    second = entry["second"]
    scale = Fraction(second["scale"]) if "scale" in second else None
    if second["form"] == "points":
        return {T: float(Fraction(v) * scale) for T, v in second["points"]}
    equation = second["equation"]
    zero, a, b = (Fraction(c) for c in equation["coefficients"])
    assert zero == 0 and equation["origin_k"] == "273.15" and equation["scale"] == "1e-6"
    lo, hi = (Fraction(x) for x in equation["range"])
    return {T: float((a + 2 * b * (Fraction(T) - Fraction("273.15"))) / 10 ** 6)
            for T, _v in entry["source_points"] if lo <= Fraction(T) <= hi}


# ---- R1 -----------------------------------------------------------------------------------------------------

EARLIER_FILES = {"thermomechanical.json": "099070b8f67a2840ee2b7a045d33ed600406d82d68afee0eef840db9bf62d5d2",
                 "temperature_tables.json": "dd60bfa8f8719b92fd288eb7221858b65726bc129208a0efd4cfc90bed768e78",
                 "structural_alloy_tables.json": "f95524ae95b181c759c408b59c4ad789f7db71ce5baed1266f38d638f2fc774e",
                 "fluid_tables.json": "d682849ddd414b96a82f1f7a9d0d07576ea8173810b5809388ef3a22638c1b62"}


def test_r1_earlier_data_files_are_byte_identical():
    for name, digest in EARLIER_FILES.items():
        assert hashlib.sha256(thermomechanical_before.raw_bytes(name)).hexdigest() == digest, name


def test_r1_additions_only_append():
    earlier = {r["name"]: r for r in _raw("temperature_tables.json")["materials"]}
    for addition in _raw()["additions"]:
        record, material = earlier[addition["name"]], physmat.material(addition["name"])
        assert list(material.properties) == list(record["properties"]) + list(addition["properties"])
        assert material.description == f"{record['description']} {addition['description']}"
        for key, entry in record["properties"].items():
            assert material.properties[key] == tables._property(addition["name"], key, record["class"], entry)


def test_r1_only_copper_expansion_resolves_an_earlier_not_entered_item():
    earlier = {(e["name"], e["property"]) for e in _raw("temperature_tables.json")["not_entered"]}
    data = _raw()
    entered = {(r["name"], k): e for r in data["materials"] + data["additions"] for k, e in r["properties"].items()}
    resolved = {pair for pair, entry in entered.items() if entry.get("resolves_not_entered")}
    assert resolved == earlier & set(entered) == {("copper_vs_temperature", "thermal_expansion")}


def test_r1_an_addition_may_not_replace_repeat_or_name_an_unknown_record():
    records = [{"name": "a", "description": "A.", "properties": {"density": 1}}]
    new = {"name": "a", "description": "B.", "properties": {"specific_heat": 2}}
    assert tables.with_additions(records, [new]) == [
        {"name": "a", "description": "A. B.", "properties": {"density": 1, "specific_heat": 2}}]
    assert records[0]["properties"] == {"density": 1}
    for bad in ([dict(new, properties={"density": 3})], [new, new], [dict(new, name="b")]):
        with pytest.raises(ValueError):
            tables.with_additions(records, bad)


def test_r1_new_names_follow_the_alloys():
    names = physmat.temperature_table_names()
    at = names.index("inconel_718_vs_temperature") + 1
    assert names[at:at + len(NEW)] == NEW and len(set(names)) == len(names)


# ---- R2 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name, key", TABLES)
def test_r2_two_source_rule_recomputed(name, key):
    *_rest, worst, at = TABLES[name, key]
    entry, tol = _entry(name, key), TOLERANCE_M[key]
    own = {T: float(Fraction(v) * Fraction(entry["scale"])) for T, v in entry["source_points"]}
    second = _second(entry)
    assert len(second) >= 3 and set(second) <= set(own)
    w, T = max((_spread(own[T], s), float(T)) for T, s in second.items())
    assert (round(w, 4), T) == (worst, at) and w <= tol
    prop = physmat.material(name).properties[key]
    assert "wide" not in prop.cross_check and f"{w:.2%}" in prop.cross_check
    stated = entry["stated_relative_uncertainty"]
    shown = tol if stated == "not stated" else max(u for _lo, _hi, u in stated)
    assert prop.relative_uncertainty == pytest.approx(max(w, shown), rel=1e-12)


def test_r2_every_pair_is_entered_or_listed_with_its_reason():
    data = _raw()
    entered = {(r["name"], k) for r in data["materials"] + data["additions"] for k in r["properties"]}
    assert entered == set(TABLES)
    listed = {(e["name"], e["property"]): e for e in data["not_entered"]}
    assert set(listed) == {("titanium_vs_temperature", "specific_heat"), ("iron_vs_temperature", "thermal_conductivity"),
                           ("iron_vs_temperature", "electrical_conductivity"), ("magnesium_oxide", "specific_heat"),
                           ("aluminum_oxide", "specific_heat")}
    assert "titanium_vs_temperature" not in physmat.temperature_table_names()
    assert list(physmat.material("iron_vs_temperature").properties) == ["specific_heat"]
    assert all(e["reason"] for e in listed.values())


def test_r2_titanium_is_registered_not_met_with_its_numbers():
    listed = next(e for e in _raw()["not_entered"] if e["name"] == "titanium_vs_temperature")
    record = listed["record"]
    own = {T: float(Fraction(v) * Fraction(record["scale"])) for T, v in record["source_points"]}
    spreads = {float(T): _spread(own[T], s) for T, s in _second(record).items()}
    assert len(spreads) == 10
    assert [T for T, w in spreads.items() if w > 0.03] == [800.0, 1100.0]
    assert (round(spreads[1100.0], 4), round(spreads[800.0], 4)) == (0.1329, 0.0328)
    assert listed["reason"].startswith("registered, not met") and "13.29 % at 1100 K" in listed["reason"]
    with pytest.raises(ValueError, match="exceeds twice"):
        tables.assess("specific_heat", "M", record, tables.table_of("titanium", "specific_heat", record))


def test_r2_iron_second_source_misses_one_point_of_its_own_table():
    """Registered, not met (pinned): NBSIR 84-3007's iron equation against its own Table 4.4.1, 0.5 W/(m K) allowed."""
    printed = {30: [88, 82, 77, 67, 60, 53, 47, 41, 37, 32], 100: [91, 85, 79, 68, 60, 54, 47, 42, 37, 33],
               300: [92, 85, 79, 69, 61, 54, 47, 42, 37, 33]}
    temperatures = [200, 250, 300, 400, 500, 600, 700, 800, 900, 1000]

    def k(T, rrr):
        ln = math.log
        w0 = 87.0e-9 / (rrr - 1) / 2.443e-8 / T
        wi = 166.9e-8 * T ** 1.868 / (1 + 166.9e-8 * 1.503e5 * T ** (1.868 - 1.22) * math.exp(-(238.6 / T) ** 1.392))
        wc = -0.004 * ln(T / 440) * math.exp(-(ln(T / 650) / 0.8) ** 2) \
            - 0.002 * ln(T / 90) * math.exp(-(ln(T / 90) / 0.45) ** 2)
        return 1 / (w0 + wi + wc)

    misses = [(rrr, T, round(k(T, rrr), 2)) for rrr, row in printed.items() for T, v in zip(temperatures, row)
              if abs(k(T, rrr) - v) > 0.5]
    assert misses == [(100, 300, 78.48)]


# ---- R4, R5, R8 ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name, key", TABLES)
def test_r4_points_are_the_exact_conversion_of_the_typed_values(name, key):
    (lo, hi), count, molar, typed, *_rest = TABLES[name, key]
    entry, prop = _entry(name, key), physmat.material(name).properties[key]
    scale = 1000 / Fraction(molar) if molar else Fraction(1, 10 ** 6)
    assert Fraction(entry["scale"]) == scale and prop.unit == tables.UNIT[key]
    assert len(prop.value.points) == count and prop.value.range_k == (lo, hi)
    printed = dict(entry["source_points"])
    for T, v in typed.items():
        assert printed[T] == v
        assert float(prop(temperature=float(T))) == pytest.approx(float(Fraction(v) * scale), rel=1e-12)
    for (T, v), (t, value) in zip(entry["source_points"], prop.value.points):
        assert t == float(Fraction(T)) and value == float(Fraction(v) * scale)


@pytest.mark.parametrize("name, key", TABLES)
def test_r5_refuses_outside_and_spans_only_the_compared_range(name, key):
    table = physmat.material(name).properties[key].value
    lo, hi = table.range_k
    compared = sorted(float(T) for T in _second(_entry(name, key)))
    assert (compared[0], compared[-1]) == (lo, hi)
    table(lo), table(hi)
    for T in (lo - 1e-9, lo - 1.0, hi + 1e-9, hi + 1.0, [lo, hi + 1.0]):
        with pytest.raises(OutOfRange):
            table(T)
    with pytest.raises(ValueError):
        table(float("nan"))


@pytest.mark.parametrize("name, a, b, lo, hi", [("copper_vs_temperature", 16.23, 0.00483, 16.0, 300.0),
                                                ("tungsten_vs_temperature", 4.28, 0.00058, -105.0, 502.0)])
def test_r6_length_polynomial_rule(name, a, b, lo, hi):
    """The printed L = L0 (1 + a t + b t^2), t in deg C, typed again, against the stored second equation."""
    model = tables.equation_of(name, "thermal_expansion", _entry(name, "thermal_expansion")["second"]["equation"], "1/K")
    assert model.range_k == pytest.approx((lo + 273.15, hi + 273.15), abs=1e-9)
    h = 1e-3
    for t in [lo + 1 + (hi - lo - 2) * i / 20 for i in range(21)]:
        T = t + 273.15
        difference = (float(model.strain(T + h)) - float(model.strain(T - h))) / (2 * h)
        assert float(model(T)) == pytest.approx(difference, rel=1e-7)
        assert float(model(T)) == pytest.approx((a + 2 * b * t) * 1e-6, rel=1e-12)
        assert float(model.strain(T)) == pytest.approx((a * t + b * t * t) * 1e-6, rel=1e-9, abs=1e-15)
    for T in (lo + 273.15 - 0.01, hi + 273.15 + 0.01):
        with pytest.raises(OutOfRange):
            model(T)


@pytest.mark.parametrize("table, constant, key, T", [
    ("aluminum_vs_temperature", "aluminum", "specific_heat", 298.15),
    ("molybdenum_vs_temperature", "molybdenum", "specific_heat", 300.0),
    ("copper_vs_temperature", "copper", "thermal_expansion", 293.15),
    ("tungsten_vs_temperature", "tungsten", "thermal_expansion", 293.15)])
def test_r8_agrees_with_the_constant_record(table, constant, key, T):
    a = float(physmat.material(table).property(key, temperature=T))
    b = float(physmat.material(constant).property(key, temperature=293.15))
    assert _spread(a, b) <= TOLERANCE_M[key]
