# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's fluid temperature tables at 1 atm (``fluid_tables.json``).

Checks registered before any value of one source was compared with another (registration and Amendment 1),
never loosened:

- M1: each record loads; each printed point converts exactly (one rounding); outside its points a table raises
  OutOfRange, NaN ValueError; the new key ``dynamic_viscosity`` has the registry's unit; a second source may be a
  list (each assessed by the same rule) or a single printed point compared at its own temperature.
- M2 (in tree): five points per table and the scales typed again from the sources.
- M3: where a source prints its own equation, the equation reproduces its own table within half a unit of the last
  printed digit. Registered, not met (pinned, source-internal, no entered value changes): NBS Circular 564's
  viscosity equation (Table 1-B) misses 20 of its 65 entered points (worst 2.55 half-digits at 780 K), its
  conductivity equation (Table 1-C) 6 of 41 (worst 1.74 at 230 K); Bingham & Jackson's Eq. (10) in their printed form
  misses 42 of 91 entered points (worst 9.60 half-digits at 6 °C); Osborne et al.'s absolute-joule equation misses
  3 of 91 (worst 1.02 at 49 °C).
- M4: the two-source rule recomputed from the typed numbers, class R tolerances typed again: air density 0.23 % at
  200 K, c_p 0.16 % at 310 K (entered); air viscosity 3.02 % at 1000 K (entered, wide); air conductivity 4.85 % at
  500 K (not entered); water density 0.001 % at 23 °C, viscosity 0.30 % at 95 °C (Hardy & Cottington) and 0.31 % at
  20 °C (Swindells et al.), c_p 0.28 % at 95 °C (entered).
- M6: thermomechanical.json, temperature_tables.json and structural_alloy_tables.json are byte-identical.
- M7: every fluid x property of the scope is entered or listed under not_entered.
- M10: linear interpolation between the entered points against the source's own equation, at every midpoint, within a
  tenth of the class tolerance (viscosity 0.2 %, k 0.2 %, c_p 0.1 %).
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
from physmat._thermomechanical import spread
from physmat.dispersion import OutOfRange

AIR, WATER = "dry_air_vs_temperature", "liquid_water_vs_temperature"
TOLERANCE_R = {"density": 0.005, "thermal_conductivity": 0.02, "specific_heat": 0.01, "dynamic_viscosity": 0.02}


def _raw(name="fluid_tables.json"):
    return json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))


def _record(name):
    return next(r for r in _raw()["materials"] if r["name"] == name)["properties"]


def _air_k():
    return next(e for e in _raw()["not_entered"] if e["name"] == AIR and e["property"] == "thermal_conductivity")["record"]


def _celsius(text):
    return float(Fraction(text) - Fraction("273.15"))


# ---- M1 -----------------------------------------------------------------------------------------------------

def test_m1_records_load_and_convert_each_point_exactly():
    assert physmat.temperature_table_names()[-2:] == [AIR, WATER]
    for name in (AIR, WATER):
        material = physmat.material(name)
        for key, entry in _record(name).items():
            prop = material.properties[key]
            assert prop.unit == entry["unit"] == tables.UNIT[key]
            for (t, v), (T, value) in zip(entry["source_points"], prop.value.points):
                assert T == float(Fraction(t)) and value == float(Fraction(v) * Fraction(entry["scale"]))
    assert physmat.units.quantity("dynamic_viscosity").unit == tables.UNIT["dynamic_viscosity"] == "Pa s"


@pytest.mark.parametrize("name, key, lo, hi", [(AIR, "density", 200.0, 1000.0), (AIR, "dynamic_viscosity", 200.0, 1000.0),
                                               (WATER, "density", 273.15, 314.15),
                                               (WATER, "dynamic_viscosity", 278.15, 368.15),
                                               (WATER, "specific_heat", 278.15, 368.15)])
def test_m1_tables_refuse_outside_their_points(name, key, lo, hi):
    table = physmat.material(name).properties[key].value
    assert table.range_k == (lo, hi)
    table(lo), table(hi)
    for T in (lo - 0.01, hi + 0.01):
        with pytest.raises(OutOfRange):
            table(T)
    with pytest.raises(ValueError):
        table(float("nan"))


def test_m1_a_point_second_source_is_compared_at_its_own_temperature_only():
    entry = _record(WATER)["dynamic_viscosity"]
    table = tables.table_of(WATER, "dynamic_viscosity", entry)
    point = entry["second"][1]
    assert tables.second_values(entry, table, point) == [(293.15, float(Fraction("0.010019") * Fraction("0.1")))]
    moved = dict(point, temperature_k="293.65")
    with pytest.raises(ValueError, match="not one of the table's own temperatures"):
        tables.second_values(entry, table, moved)
    with pytest.raises(ValueError, match="several second sources"):
        tables.second_values(entry, table)
    text = physmat.material(WATER).properties["dynamic_viscosity"].cross_check
    hardy, swindells = text.split("; ")
    assert "Hardy" in hardy and "(possibly not independent of the primary source)" in hardy
    assert "Swindells" in swindells and "possibly not independent" not in swindells


# ---- M2 (in tree) -------------------------------------------------------------------------------------------

def test_m2_values_typed_again_from_the_sources():
    air, water = _record(AIR), _record(WATER)
    pts = {k: dict(e["source_points"]) for k, e in air.items()}
    sec = {k: dict(e["second"]["points"]) for k, e in air.items()}
    # NBS Circular 564, Tables 2-2, 2-3, 2-8 (1 atm columns) and NASA TP-1906 Table 1A
    assert [pts["density"][T] for T in ("200", "300", "500", "800", "1000")] == ["1.3681", ".9102", ".5458", ".3411", ".27290"]
    assert [pts["dynamic_viscosity"][T] for T in ("200", "300", "500", "780", "1000")] == [".7742", "1.076", "1.556", "2.080", "2.420"]
    assert [pts["specific_heat"][T] for T in ("800", "850")] == ["3.828", "3.869"]
    assert [sec["density"][T] for T in ("200", "500", "900")] == ["1.7649e-3", "7.0598e-4", "3.9221e-4"]
    assert [sec["dynamic_viscosity"][T] for T in ("200", "290", "460", "1000")] == ["133", "180", "253", "428"]
    assert [sec["specific_heat"][T] for T in ("200", "390", "1000")] == ["1.0079", "1.0120", "1.1410"]
    assert [e["scale"] for e in (air["density"], air["specific_heat"], air["dynamic_viscosity"], _air_k())] == \
        ["1.29304", "287.041", "1.716e-5", "0.024141680"]
    assert Fraction(_air_k()["scale"]) == Fraction("5.770e-5") * Fraction("4.184") * 100     # thermochemical calorie
    # Circular 19 Tables 31 (Thiesen) and 32 (Chappuis); Bingham & Jackson Table 6; Osborne et al. Table 6
    rho = dict(water["density"]["source_points"]); rho2 = dict(water["density"]["second"]["points"])
    assert [rho[T] for T in ("273.15", "277.15", "293.15", "302.15", "314.15")] == ["0.99987", "1.00000", "0.99823",
                                                                                     "0.99597", "0.99186"]
    assert [rho2[T] for T in ("273.15", "278.15", "298.15", "314.15")] == ["0.9998681", "0.9999919", "0.9970770",
                                                                            "0.9918661"]
    assert water["density"]["scale"] == "1000000000/1000028"
    eta = dict(water["dynamic_viscosity"]["source_points"])
    assert [eta[T] for T in ("278.15", "293.15", "306.15", "340.15", "368.15")] == ["1.5188", "1.0050", "0.7523",
                                                                                     "0.4233", ".2994"]
    assert dict(water["dynamic_viscosity"]["second"][0]["points"])["313.15"] == "0.6551"
    cp = dict(water["specific_heat"]["source_points"])
    assert [cp[T] for T in ("278.15", "280.15", "304.15", "344.15", "368.15")] == ["4.2022", "4.1977", "4.1784",
                                                                                    "4.1902", "4.2103"]
    # post hoc (added after injection H5 was caught by M4 rather than by this pin): the water scales
    assert [water["dynamic_viscosity"]["scale"], water["dynamic_viscosity"]["second"][0]["scale"],
            water["dynamic_viscosity"]["second"][1]["scale"], water["specific_heat"]["scale"],
            water["specific_heat"]["second"]["scale"], water["density"]["second"]["scale"]] == \
        ["1e-3", "1e-3", "0.1", "1000", "1000", "1000000000/1000028"]


# ---- M3 -----------------------------------------------------------------------------------------------------

def _half_digit_misses(points, equation):
    out = []
    for T, v in points:
        half = 0.5 * 10 ** -len(v.split(".")[1])
        out.append((abs(equation(float(T)) - float(v)) / half, round(float(T))))
    return sum(1 for x, _T in out if x > 1 + 1e-9), max(out)


def test_m3_c564_equations_against_their_tables_registered_not_met():
    """Registered, not met: C564's tables are not its Table 1-B and 1-C equations rounded (pinned)."""
    eta = lambda T: 145.8 * T ** 1.5 / (T + 110.4) * 1e-7 / 1716e-7                       # noqa: E731
    k = lambda T: 0.6325e-5 * math.sqrt(T) / (1 + (245.4 / T) * 10 ** (-12 / T)) / 5.770e-5  # noqa: E731
    misses, (worst, at) = _half_digit_misses(_record(AIR)["dynamic_viscosity"]["source_points"], eta)
    assert (misses, round(worst, 2), at) == (20, 2.55, 780)
    misses, (worst, at) = _half_digit_misses(_air_k()["source_points"], k)
    assert (misses, round(worst, 2), at) == (6, 1.74, 230)


def test_m3_water_equations_against_their_tables_registered_not_met():
    """Registered, not met: Bingham & Jackson's Table 6 against their Eq. (10) in the printed form, and Osborne et
    al.'s Table 6 against their absolute-joule equation (pinned)."""
    phi = lambda t: 2.1482 * ((t - 8.435) + math.sqrt(8078.4 + (t - 8.435) ** 2)) - 120          # noqa: E731
    water = _record(WATER)
    eta = [(_celsius(T), v) for T, v in water["dynamic_viscosity"]["source_points"]]
    misses, (worst, at) = _half_digit_misses(eta, lambda t: 100 / phi(t))
    assert (misses, round(worst, 2), at) == (42, 9.6, 6)
    cp = lambda t: 4.169828 + 0.000364 * (t + 100) ** 5.26 * 1e-10 + 0.046709 * 10 ** (-0.036 * t)  # noqa: E731
    misses, (worst, at) = _half_digit_misses([(_celsius(T), v) for T, v in water["specific_heat"]["source_points"]], cp)
    assert (misses, round(worst, 2), at) == (3, 1.02, 49)


# ---- M4 -----------------------------------------------------------------------------------------------------

def _pairs(entry, second=None):
    second = second or entry["second"]
    own = {T: Fraction(v) * Fraction(entry["scale"]) for T, v in entry["source_points"]}
    if second.get("form") == "point":
        return [(float(Fraction(second["temperature_k"])), own[second["temperature_k"]],
                 Fraction(second["printed"]) * Fraction(second["scale"]))]
    return [(float(Fraction(T)), own[T], Fraction(v) * Fraction(second["scale"])) for T, v in second["points"]]


def _worst(entry, key, second=None):
    return max((spread(key, float(p), float(s)), T) for T, p, s in _pairs(entry, second))


@pytest.mark.parametrize("name, key, worst, at, verdict", [
    (AIR, "density", 0.0023, 200.0, "within"), (AIR, "specific_heat", 0.0016, 310.0, "within"),
    (AIR, "dynamic_viscosity", 0.0302, 1000.0, "wide"),
    (WATER, "density", 0.0000, 296.15, "within"), (WATER, "specific_heat", 0.0028, 368.15, "within")])
def test_m4_decisions_recomputed(name, key, worst, at, verdict):
    w, T = _worst(_record(name)[key], key)
    assert (round(w, 4), T) == (worst, at)
    tol = TOLERANCE_R[key]
    assert verdict == ("within" if w <= tol else "wide" if w <= 2 * tol else "out")
    prop = physmat.material(name).properties[key]
    assert ("wide" in prop.cross_check) == (verdict == "wide")
    stated = 0.02 if (name, key) == (AIR, "dynamic_viscosity") else tol      # 'not stated' shows the tolerance
    assert prop.relative_uncertainty == pytest.approx(max(w, stated), rel=1e-12)


def test_m4_water_viscosity_both_seconds_within():
    entry = _record(WATER)["dynamic_viscosity"]
    hardy, swindells = entry["second"]
    w, T = _worst(entry, "dynamic_viscosity", hardy)
    assert (round(w, 4), T) == (0.0030, 368.15) and 293.15 not in [t for t, _p, _s in _pairs(entry, hardy)]
    w2, T2 = _worst(entry, "dynamic_viscosity", swindells)
    assert (round(w2, 4), T2) == (0.0031, 293.15)
    assert max(w, w2) <= TOLERANCE_R["dynamic_viscosity"]


def test_m4_air_conductivity_is_not_entered_with_its_numbers():
    assert "thermal_conductivity" not in physmat.material(AIR).properties
    record = _air_k()
    w, T = _worst(record, "thermal_conductivity")
    assert (round(w, 4), T) == (0.0485, 500.0) and w > 2 * TOLERANCE_R["thermal_conductivity"]
    reason = next(e for e in _raw()["not_entered"] if e["name"] == AIR)["reason"]
    assert reason.startswith("registered, not met") and "4.85 % at 500 K" in reason
    with pytest.raises(ValueError, match="exceeds twice"):
        tables.assess("thermal_conductivity", "R", record, tables.table_of(AIR, "thermal_conductivity", record))


# ---- M6 -----------------------------------------------------------------------------------------------------

BASE_FILES = {"thermomechanical.json": "099070b8f67a2840ee2b7a045d33ed600406d82d68afee0eef840db9bf62d5d2",
              "temperature_tables.json": "dd60bfa8f8719b92fd288eb7221858b65726bc129208a0efd4cfc90bed768e78",
              "structural_alloy_tables.json": "f95524ae95b181c759c408b59c4ad789f7db71ce5baed1266f38d638f2fc774e"}


def test_m6_existing_data_files_are_byte_identical():
    for name, digest in BASE_FILES.items():
        assert hashlib.sha256(thermomechanical_before.raw_bytes(name)).hexdigest() == digest, name


# ---- M7 -----------------------------------------------------------------------------------------------------

def test_m7_every_fluid_and_property_is_entered_or_listed():
    data = _raw()
    entered = {(r["name"], k) for r in data["materials"] for k in r["properties"]}
    assert entered == {(AIR, "density"), (AIR, "specific_heat"), (AIR, "dynamic_viscosity"),
                       (WATER, "density"), (WATER, "specific_heat"), (WATER, "dynamic_viscosity")}
    listed = {(e["name"], e["property"]) for e in data["not_entered"]}
    assert {(AIR, "thermal_conductivity"), (WATER, "thermal_conductivity"), (WATER, "density above 314.15 K")} <= listed
    assert {e["name"] for e in data["not_entered"]} >= {"engine_oil_mil_prf_23699", "glycol_water"}
    for entry in data["not_entered"]:
        assert entry["reason"] and "PLACEHOLDER" not in entry["reason"]
    assert data["tolerances"] == {"R": {"dynamic_viscosity": 0.02}}
    assert tables.tolerance("R", "dynamic_viscosity") == 0.02


# ---- M10 ----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("which", ["air_viscosity", "air_conductivity", "water_viscosity", "water_specific_heat"])
def test_m10_linear_interpolation_against_the_source_equation(which):
    if which == "air_viscosity":
        entry, f, gate = _record(AIR)["dynamic_viscosity"], (lambda T: 145.8 * T ** 1.5 / (T + 110.4) * 1e-8), 0.002
    elif which == "air_conductivity":
        entry, gate = _air_k(), 0.002
        f = lambda T: 0.6325e-5 * math.sqrt(T) / (1 + (245.4 / T) * 10 ** (-12 / T)) * 418.4      # noqa: E731
    elif which == "water_viscosity":
        entry, gate = _record(WATER)["dynamic_viscosity"], 0.002
        f = lambda T: 1e-1 / (2.1482 * ((T - 273.15 - 8.435) + math.sqrt(8078.4 + (T - 273.15 - 8.435) ** 2)) - 120)  # noqa: E731
    else:
        entry, gate = _record(WATER)["specific_heat"], 0.001
        f = lambda T: 1000 * (4.169828 + 0.000364 * (T - 173.15) ** 5.26 * 1e-10 + 0.046709 * 10 ** (-0.036 * (T - 273.15)))  # noqa: E731
    table = tables.table_of("x", "dynamic_viscosity" if "viscosity" in which else
                            "thermal_conductivity" if "conductivity" in which else "specific_heat", entry)
    T = table.temperature
    worst = max(abs(float(table((a + b) / 2)) / f((a + b) / 2) - 1) for a, b in zip(T, T[1:]))
    assert worst <= gate, worst
