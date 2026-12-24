# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's temperature tables (``*_vs_temperature``) and the records they must not change.

Checks registered before the implementation (never loosened):

- P1: every stored point is the exact decimal conversion of the transcribed source value (relative
  difference <= 1e-15), and the table evaluated at each tabulated temperature returns it (relative <= 1e-12).
- P2 (part in this file): the source points of each entered table are strictly increasing in temperature and
  decrease above the table's maximum (thermal conductivity of a pure metal above its broad maximum). The
  double transcription itself is recorded in the study, not repeated here. Exception, as the registration
  asks, quoted from the source: aluminum's printed values fall from 2.48 W/(cm K) at 150 K to 2.35 at
  223.2-250 K and rise to 2.40 at 350-400 K before falling to the melting point (Ho, Powell and Liley, p. 305,
  where the curve shows the same shallow minimum); the check runs above that second maximum (400 K) and the
  dip is pinned as printed.
- P3: leave-one-out on each table's interior points (linear between the two neighbours): the largest relative
  error is within the source's stated relative uncertainty at that temperature.
- P4: the second source at the primary's temperatures inside its own range: the largest spread is within twice
  the class tolerance (loading refuses beyond it, shown on a doctored entry), the record's cross_check and
  relative_uncertainty say so; a table without a second source is kept under not_entered, not as a record.
- P5: outside the first and last point a table raises OutOfRange (1e-9 K and 1 K beyond each end, an array with
  one value outside); NaN raises ValueError; both ends are accepted; there is no switch to extrapolate.
- P6(b): every record that existed before (19 optical, 23 thermal and mechanical; existing_records_eb7b721.json,
  written from eb7b721 before this change) is unchanged: names in order, units and sources equal, constants
  equal, model values within relative 1e-13 (platform libm may differ by an ulp).
"""
import dataclasses
import inspect
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import physmat
from physmat import _temperature_tables as tables
from physmat import _thermomechanical

SNAPSHOT = json.loads(Path(__file__).with_name("existing_records_eb7b721.json").read_text(encoding="utf-8"))

# The tables these checks were registered for. Tables added later (test_materials_expansion.py) carry their own
# registration's criteria; every check here still runs on each of these four, unchanged.
EARLIER = {("copper_vs_temperature", "thermal_conductivity"), ("copper_vs_temperature", "electrical_conductivity"),
           ("aluminum_vs_temperature", "thermal_conductivity"), ("aluminum_vs_temperature", "electrical_conductivity")}
ENTERED = [(r["name"], key, entry, r["class"]) for r in tables.DATA["materials"] for key, entry in r["properties"].items()
           if (r["name"], key) in EARLIER]
IDS = [f"{name}.{key}" for name, key, _e, _c in ENTERED]

# Values pinned from the source pages (P1), independent of the data file: (record, temperature K, W/(m K)).
PINNED = [("copper_vs_temperature", 300.0, 401.0), ("copper_vs_temperature", 1357.6, 328.0),
          ("aluminum_vs_temperature", 400.0, 240.0), ("aluminum_vs_temperature", 933.52, 208.0)]


def _table(name, key):
    return physmat.material(name).properties[key].value


def test_names_are_new_and_disjoint():
    new = physmat.temperature_table_names()
    assert new[:2] == ["copper_vs_temperature", "aluminum_vs_temperature"]       # later tables follow, in file order
    assert len(ENTERED) == len(EARLIER)
    assert not set(new) & set(physmat.names()) and not set(new) & set(physmat.thermomechanical_names())
    assert all(n.endswith("_vs_temperature") for n in new)


@pytest.mark.parametrize("name, key, entry, klass", ENTERED, ids=IDS)
def test_p1_points_are_the_source_values(name, key, entry, klass):
    table = _table(name, key)
    assert len(table.temperature) == len(entry["source_points"])
    for (T_text, v_text), T, v in zip(entry["source_points"], table.temperature, table.values):
        exact_t, exact_v = Fraction(T_text), Fraction(v_text) * Fraction(entry["scale"])
        if entry.get("conversion") == "reciprocal":          # the printed resistivity; the table holds sigma
            exact_v = 1 / exact_v
        assert abs(Fraction(T) - exact_t) <= Fraction(1, 10**15) * exact_t
        assert abs(Fraction(v) - exact_v) <= Fraction(1, 10**15) * exact_v
        assert float(table(T)) == pytest.approx(v, rel=1e-12)


@pytest.mark.parametrize("name, T, value", PINNED)
def test_p1_pinned_source_values(name, T, value):
    assert physmat.material(name).property("thermal_conductivity", temperature=T) == pytest.approx(value, rel=1e-12)


# Electrical conductivity pinned from the printed resistivity (P1): Matula p. 1161 (copper), Desai p. 1133 (aluminum).
PINNED_SIGMA = [("copper_vs_temperature", 300.0, 1e8 / 1.725), ("copper_vs_temperature", 1357.6, 1e8 / 10.171),
                ("aluminum_vs_temperature", 300.0, 1e8 / 2.733), ("aluminum_vs_temperature", 933.52, 1e8 / 10.565)]


@pytest.mark.parametrize("name, T, value", PINNED_SIGMA)
def test_p1_pinned_electrical_conductivity(name, T, value):
    assert physmat.material(name).property("electrical_conductivity", temperature=T) == pytest.approx(value, rel=1e-12)


def test_electrical_conductivity_is_the_reciprocal_of_linear_resistivity_between_points():
    sigma = physmat.material("copper_vs_temperature").properties["electrical_conductivity"]
    assert sigma(temperature=450.0) == pytest.approx(1e8 / ((2.402 + 3.090) / 2), rel=1e-12)


# The temperature above which each table must not rise again: its maximum, or the quoted exception.
DECREASING_ABOVE = {("copper_vs_temperature", "thermal_conductivity"): 150.0,
                    ("aluminum_vs_temperature", "thermal_conductivity"): 400.0,
                    ("copper_vs_temperature", "electrical_conductivity"): 150.0,
                    ("aluminum_vs_temperature", "electrical_conductivity"): 150.0}


@pytest.mark.parametrize("name, key, entry, klass", ENTERED, ids=IDS)
def test_p2_points_increase_and_decrease_above_the_maximum(name, key, entry, klass):
    table = _table(name, key)
    t, v = np.asarray(table.temperature), np.asarray(table.values)
    assert np.all(np.diff(t) > 0)
    above = t >= DECREASING_ABOVE[(name, key)]
    assert v[above][0] == pytest.approx(v[above].max(), rel=1e-15)
    assert np.all(np.diff(v[above]) <= 0), "values must not rise again above the maximum"


def test_p2_aluminum_dip_is_the_printed_one():
    k = physmat.material("aluminum_vs_temperature").properties["thermal_conductivity"]
    assert k(temperature=np.array([150.0, 223.2, 250.0, 350.0, 400.0])) == pytest.approx(
        [248.0, 235.0, 235.0, 240.0, 240.0], rel=1e-12)


def _band(entry, T):
    us = [u for lo, hi, u in tables._bands(entry) if lo <= T <= hi]
    assert us, f"no stated uncertainty band covers {T} K"
    return min(us)


@pytest.mark.parametrize("name, key, entry, klass", ENTERED, ids=IDS)
def test_p3_leave_one_out_within_the_stated_uncertainty(name, key, entry, klass, record_property):
    """Linear tables: leave-one-out on the value. Reciprocal tables (sigma = 1 / rho): on the printed rho
    (Amendment 1a); the leave-one-out of a model linear in sigma (Amendment 1) is reported beside it."""
    table = _table(name, key)
    t, v = table.temperature, table.values
    if table.interpolation == "reciprocal_of_linear":
        sigma_linear = max(abs(np.interp(t[i], [t[i - 1], t[i + 1]], [v[i - 1], v[i + 1]]) - v[i]) / v[i]
                           for i in range(1, len(t) - 1))
        record_property("leave_one_out_linear_in_sigma", sigma_linear)
        print(f"{name}.{key}: leave-one-out linear in sigma (Amendment 1, not used) {sigma_linear:.3%}")
        v = tuple(1.0 / x for x in v)
    worst = 0.0
    for i in range(1, len(t) - 1):
        guess = np.interp(t[i], [t[i - 1], t[i + 1]], [v[i - 1], v[i + 1]])
        error = abs(guess - v[i]) / abs(v[i])
        worst = max(worst, error)
        assert error <= _band(entry, t[i]), (t[i], error)
    record_property("leave_one_out_max", worst)
    print(f"{name}.{key}: leave-one-out max {worst:.3%}")


@pytest.mark.parametrize("name, key, entry, klass", ENTERED, ids=IDS)
def test_p4_cross_check_within_the_class_rule(name, key, entry, klass, record_property):
    table = _table(name, key)
    tol = tables.tolerance(klass, key)
    pairs = tables.second_values(entry, table)
    assert len(pairs) >= 2
    spreads = [_thermomechanical.spread(key, float(table(T)), s) for T, s in pairs]
    worst = max(spreads)
    record_property("largest_spread", worst)
    print(f"{name}.{key}: {len(pairs)} points, largest spread {worst:.2%} (tolerance {tol:.0%})")
    assert worst <= 2 * tol
    prop = physmat.material(name).properties[key]
    assert f"{worst:.2%}" in prop.cross_check
    assert ("wide" in prop.cross_check) == (worst > tol)
    stated = max(u for _lo, _hi, u in tables._bands(entry))
    assert prop.relative_uncertainty == pytest.approx(max(worst, stated), rel=1e-12)


def test_p4_loading_refuses_a_spread_beyond_twice_the_tolerance():
    name, key, entry, klass = ENTERED[0]
    doctored = json.loads(json.dumps(entry))
    doctored["scale"] = "130"                    # 30 % above the source: beyond twice the class M tolerance (10 %)
    with pytest.raises(ValueError, match="not entered"):
        tables._property(name, key, klass, doctored)


def test_p4_not_entered_tables_are_not_records():
    for item in tables.DATA["not_entered"]:
        assert item["reason"] and item["source"]
        if item["name"] in physmat.temperature_table_names():
            # a later file may enter it with a second source found since, and must then say which reason it resolves
            resolved = {(a["name"], key) for a in tables.METAL_DATA["additions"] for key, entry in a["properties"].items()
                        if entry.get("resolves_not_entered")}
            assert (item["property"] not in physmat.material(item["name"]).properties
                    or (item["name"], item["property"]) in resolved), item
        else:
            with pytest.raises(KeyError):
                physmat.material(item["name"])


@pytest.mark.parametrize("name, key, entry, klass", ENTERED, ids=IDS)
def test_p5_outside_the_table_is_refused(name, key, entry, klass):
    prop = physmat.material(name).properties[key]
    lo, hi = prop.value.range_k
    for T in (lo - 1e-9, lo - 1.0, hi + 1e-9, hi + 1.0, 0.0, -10.0):
        with pytest.raises(physmat.OutOfRange, match="not extrapolated"):
            prop(temperature=T)
    with pytest.raises(physmat.OutOfRange):
        prop(temperature=np.array([lo, 0.5 * (lo + hi), hi + 1e-6]))
    with pytest.raises(ValueError, match="NaN"):
        prop(temperature=float("nan"))
    ends = prop(temperature=np.array([lo, hi]))
    assert ends[0] == pytest.approx(prop.value.values[0], rel=1e-12)
    assert ends[1] == pytest.approx(prop.value.values[-1], rel=1e-12)


def test_p5_no_switch_to_extrapolate():
    fields = {f.name for f in dataclasses.fields(tables.TemperatureTable)}
    assert not fields & {"strict", "extrapolate", "clamp"}
    assert list(inspect.signature(tables.TemperatureTable.__call__).parameters) == ["self", "temperature"]


#: snapshot points that a record no longer answers: the density of moist air was stored at 400 K, outside its equation's
#: stated -40 to +100 degC, and is refused there since 2026-12-24
REFUSED_SINCE = {("standard_air", "density", 400.0)}


#: values that were replaced after the snapshot, 2026-12-24: unsourced handbook values gave way to the sourced records
REPLACED = {("Si", "youngs_modulus"): 162720000000.0, ("Si", "poisson_ratio"): 0.2228,
            ("Al", "electrical_conductivity"): 37735849.056603774}


def test_p6_existing_records_unchanged():
    assert physmat.names() == SNAPSHOT["names"]
    earlier = SNAPSHOT["thermomechanical_names"]
    assert physmat.thermomechanical_names()[:len(earlier)] == earlier          # new records only follow them
    for name, props in SNAPSHOT["properties"].items():
        material = physmat.material(name)
        assert sorted(material.properties) == sorted(props), name
        for key, stored in props.items():
            prop = material.properties[key]
            if (name, key) in REPLACED:
                assert prop.value == REPLACED[name, key] != stored["constant"] and prop.unit == stored["unit"]
                continue
            assert (prop.unit, prop.source) == (stored["unit"], stored["source"]), (name, key)
            if "constant" in stored:
                value = prop.value
                assert (list(value) if isinstance(value, tuple) else value) == stored["constant"], (name, key)
            else:
                for T, expected in stored["model_at"].items():
                    if (name, key, float(T)) in REFUSED_SINCE:
                        with pytest.raises(physmat.OutOfRange):
                            prop(temperature=float(T))
                        continue
                    got = float(np.asarray(prop(temperature=float(T))))
                    assert got == pytest.approx(expected, rel=1e-13), (name, key, T)


# Amendment 1b: the report's own curves of Eq. 1.2.3 at RRR 100, read from Figs. 2.3.7 (copper, p. 58) and
# 3.3.7 (aluminum, p. 118); independent of Matula and Desai. (metal, T K, low, high) in ohm m.
HL_FIGURE = [("Cu", 300.0, 1.5e-8, 1.9e-8), ("Cu", 900.0, 5.5e-8, 6.5e-8), ("Al", 900.0, 0.8e-7, 1.2e-7)]
HL_PRINTED = {"Cu": ("0.1171e-16", "4.49", "3.841e10", "1.14", "50", "6.428", "0.4531"),
              "Al": ("0.09052e-16", "4.551", "5.173e10", "1.26", "40", "13.64", "0.7416")}


@pytest.mark.parametrize("metal, T, low, high", HL_FIGURE)
def test_hust_lankford_resistivity_reading_reproduces_the_report_figures(metal, T, low, high):
    rho = float(tables.hust_lankford_resistivity(metal, T, 100, HL_PRINTED[metal]))
    assert low <= rho <= high
    literal = float(tables.hust_lankford_resistivity(metal, T, 100, HL_PRINTED[metal], "P2+P4"))
    assert not low <= literal <= high                   # the equation as printed misses the report's own curve


@pytest.mark.parametrize("metal", ["Cu", "Al"])
def test_hust_lankford_resistivity_plateau_is_the_residual(metal):
    rho0 = physmat.thermal._metal(metal).rho_i273 / 99.0
    assert float(tables.hust_lankford_resistivity(metal, 4.0, 100, HL_PRINTED[metal])) == pytest.approx(rho0, rel=0.1)
