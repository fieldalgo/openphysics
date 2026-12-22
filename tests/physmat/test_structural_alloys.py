# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's structural-alloy temperature tables (``structural_alloy_tables.json``).

Checks registered before any value of one source was compared with another (two amendments before the
comparison: the density-to-alpha rule of a length-held wire, and the spread measure), never loosened:

- M1: the record loads; each printed point converts exactly; outside its range a table raises OutOfRange, NaN
  ValueError, both ends are accepted; a printed equation is refused outside its stated range in the same way.
- M2 (in tree): five specific-heat points and the equation coefficients typed again from the source pages.
- M3: each printed equation reproduces the source's own printed values: Kim Eq. 7 against Table 2 (316L c_p, within
  half the last printed digit) and Pichler's density fit against Table 6 (within 0.5 kg/m^3 plus the fit's own
  coefficient rounding) are met. Registered, not met (pinned): Kim Eq. 24 against Table 7 (half a digit; 0.561 digit
  at 800 K, 0.500 at 1200 K) and Pichler's Table 6 V/V0 against D_0/D (5e-4; up to 1.44e-3 at 1000 K).
- M4: the two-source rule recomputed from the stored numbers (spread |p - s| / mean, class tolerance typed again):
  316L c_p is entered and flagged wide (3.47 % at 893 K); 316L alpha is not entered (20.96 % at 500 K).
- M5: each expansion rule is the derivative of its own strain function (central difference, 1e-7 relative), and the
  mean-coefficient rule at its reference temperature is the printed coefficient.
- M6: temperature_tables.json and thermomechanical.json are byte-identical to the base (24b23261a).
- M7: every pair of the surveyed grid (9 alloys x k, c_p, E, alpha) is entered or listed as not entered.
- M9 (Amendment 1): a synthetic isotropic solid of known alpha, its density from its volume, returns that alpha
  through alpha_from_density; the withdrawn square-root rule returns 1.5 alpha (injection E9).
"""
import hashlib
import json
from fractions import Fraction
from importlib import resources

import numpy as np
import pytest

import physmat
from physmat import _temperature_tables as tables
from physmat._thermomechanical import spread
from physmat.dispersion import OutOfRange

NAME = "stainless_steel_316l_vs_temperature"
TOLERANCE_M = {"specific_heat": 0.03, "thermal_expansion": 0.05}          # typed again from the registration


def _raw(name):
    return json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))


def _not_entered(name, key):
    return next(e for e in tables.ALLOY_DATA["not_entered"] if e["name"] == name and e["property"] == key)


def _alpha_record():
    return _not_entered(NAME, "thermal_expansion")["record"]


# ---- M1 -----------------------------------------------------------------------------------------------------

def test_m1_the_record_loads_and_converts_each_point_exactly():
    assert NAME in physmat.temperature_table_names()
    assert physmat.temperature_table_names()[:4] == ["copper_vs_temperature", "aluminum_vs_temperature",
                                                     "silicon_vs_temperature", "tungsten_vs_temperature"]
    prop = physmat.material(NAME).properties["specific_heat"]
    entry = tables.ALLOY_DATA["materials"][0]["properties"]["specific_heat"]
    assert prop.unit == "J/(kg K)" and len(entry["source_points"]) == 40
    for (t, v), (T, value) in zip(entry["source_points"], prop.value.points):
        assert T == float(Fraction(t)) and value == float(Fraction(v) * 1000)
    assert tables.is_table(prop)


def test_m1_tables_and_equations_refuse_outside_their_range():
    table = physmat.material(NAME).properties["specific_heat"].value
    assert table(473.0) == 528.0 and table(1253.0) == 624.0
    for T in (472.999, 1253.001):
        with pytest.raises(OutOfRange):
            table(T)
    with pytest.raises(ValueError):
        table(float("nan"))
    record = _alpha_record()
    equation = tables.equation_of(NAME, "thermal_expansion", record["equation"], "1/K")
    assert equation.range_k == (500.0, 1675.0)
    equation(500.0), equation(1675.0)
    for T in (499.9, 1675.1, [600.0, 1700.0]):
        with pytest.raises(OutOfRange):
            equation(T)
    with pytest.raises(ValueError):
        equation(float("nan"))
    with pytest.raises(ValueError):
        tables.EquationTable("x", "thermal_expansion", "spline", ("1",), ("1", "2"), "1", "1/K")
    with pytest.raises(ValueError):
        tables.EquationTable("x", "thermal_expansion", "polynomial", ("1",), ("1", "2"), "1", "1/K", "extrapolate")


# ---- M2 (in tree) -------------------------------------------------------------------------------------------

def test_m2_values_typed_again_from_the_sources():
    points = dict(tables.ALLOY_DATA["materials"][0]["properties"]["specific_heat"]["source_points"])
    # Pichler et al. 2020, Table 7
    assert {T: points[T] for T in ("473", "693", "873", "1053", "1253")} == {
        "473": "0.528", "693": "0.556", "873": "0.595", "1053": "0.610", "1253": "0.624"}
    second = tables.ALLOY_DATA["materials"][0]["properties"]["specific_heat"]["second"]["equation"]
    assert second["coefficients"] == ["0.1097", "3.174e-5"] and second["scale"] == "4184"          # Kim Eq. 7
    record = _alpha_record()
    assert record["equation"]["coefficients"] == ["8052", "-0.564"] and record["equation"]["rule"]["d_0"] == "7904"
    assert record["second"]["equation"]["coefficients"] == ["1.7887e-5", "2.3977e-9", "3.2692e-13"]  # Kim Eq. 24


# ---- M3 -----------------------------------------------------------------------------------------------------

KIM_TABLE2_316L_CP = {300: "0.1192", 400: "0.1224", 500: "0.1256", 600: "0.1287", 700: "0.1319", 800: "0.1351",
                      900: "0.1383", 1000: "0.1414", 1100: "0.1446", 1200: "0.1478", 1300: "0.1510", 1400: "0.1541",
                      1500: "0.1573", 1600: "0.1605", 1700: "0.1637"}
KIM_TABLE7_316L_MEAN = {400: "1.890", 500: "1.917", 600: "1.944", 700: "1.973", 800: "2.002", 900: "2.031",
                        1000: "2.061", 1100: "2.092", 1200: "2.123", 1300: "2.156", 1400: "2.188", 1500: "2.222",
                        1600: "2.256", 1700: "2.291"}
PICHLER_TABLE6 = {500: (7770, "1.017"), 600: (7714, "1.025"), 700: (7657, "1.033"), 800: (7601, "1.041"),
                  900: (7544, "1.049"), 1000: (7488, "1.057"), 1100: (7432, "1.065"), 1200: (7375, "1.073"),
                  1300: (7319, "1.081"), 1400: (7263, "1.089"), 1500: (7206, "1.097"), 1600: (7150, "1.105")}


def test_m3_kim_equation_7_reproduces_table_2():
    for T, printed in KIM_TABLE2_316L_CP.items():
        assert abs(0.1097 + 3.174e-5 * T - float(printed)) <= 5e-5 + 1e-12, T


def test_m3_kim_equation_24_against_table_7_registered_not_met():
    """Registered, not met: Eq. 24 reproduces Table 7 within half the last printed digit (5e-9 1/K) at 12 of 14
    temperatures; at 800 K it is 0.561 digit off and at 1200 K 0.500 digit (just over). Kim computed Table 7 from
    the densities (Eq. 20) and fitted Eq. 24 to it, so the two need not agree to rounding. Pinned."""
    diffs = {T: (1.7887e-5 + 2.3977e-9 * T + 3.2692e-13 * T ** 2) - float(v) * 1e-5
             for T, v in KIM_TABLE7_316L_MEAN.items()}
    beyond = sorted(T for T, d in diffs.items() if abs(d) > 5e-9)
    assert beyond == [800, 1200]
    assert round(abs(diffs[800]) / 1e-8, 3) == 0.561 and abs(diffs[1200]) < 5.01e-9
    assert max(abs(d) for d in diffs.values()) < 6e-9


def test_m3_pichler_density_fit_reproduces_table_6():
    for T, (printed, _v) in PICHLER_TABLE6.items():
        fit = 8052 - 0.564 * T
        assert abs(fit - printed) <= 0.5 + (0.5 + 0.0005 * T), T          # table rounding + coefficient rounding


def test_m3_pichler_volume_ratio_registered_not_met():
    """Registered, not met: Table 6's V/V0 is not D_0/D to 5e-4; the largest difference, 1.44e-3 at 1000 K, is
    pinned (a property of the source: the V/V0 column rises linearly by 0.008 per 100 K)."""
    diffs = {T: 7904 / (8052 - 0.564 * T) - float(v) for T, (_d, v) in PICHLER_TABLE6.items()}
    worst = max(diffs, key=lambda T: abs(diffs[T]))
    assert worst == 1000 and abs(abs(diffs[worst]) - 1.44e-3) < 1e-5
    assert sum(abs(d) > 5e-4 for d in diffs.values()) == 9


# ---- M4 -----------------------------------------------------------------------------------------------------

def test_m4_specific_heat_is_entered_and_wide():
    prop = physmat.material(NAME).properties["specific_heat"]
    table = prop.value
    spreads = {T: spread("specific_heat", float(table(T)), (0.1097 + 3.174e-5 * T) * 4184) for T in table.temperature}
    worst = max(spreads, key=spreads.get)
    assert worst == 893.0 and round(spreads[worst], 4) == 0.0347
    assert TOLERANCE_M["specific_heat"] < spreads[worst] <= 2 * TOLERANCE_M["specific_heat"]
    assert "wide" in prop.cross_check and round(prop.relative_uncertainty, 4) == 0.0347


def test_m4_thermal_expansion_is_not_entered_with_its_numbers():
    assert "thermal_expansion" not in physmat.material(NAME).properties
    record = _alpha_record()
    primary = tables.equation_of(NAME, "thermal_expansion", record["equation"], "1/K")
    second = tables.equation_of(NAME, "thermal_expansion", record["second"]["equation"], "1/K")
    grid = [float(Fraction(T)) for T in record["comparison_temperatures"]]
    assert len(grid) == 25 and grid[0] == 500.0 and grid[-1] == 1675.0
    spreads = {T: spread("thermal_expansion", float(primary(T)), float(second(T))) for T in grid}
    assert round(spreads[500.0], 4) == 0.2096 and round(min(spreads.values()), 4) == 0.0037
    assert max(spreads.values()) > 2 * TOLERANCE_M["thermal_expansion"]
    assert "registered, not met" in _not_entered(NAME, "thermal_expansion")["reason"]
    # the loader refuses the record if it is put back
    with pytest.raises(ValueError, match="exceeds twice"):
        tables.assess("thermal_expansion", "M", record, primary)


# ---- M5 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("which", ["primary", "second"])
def test_m5_expansion_rules_are_derivatives_of_their_strain(which):
    record = _alpha_record()
    equation = tables.equation_of(NAME, "thermal_expansion",
                                  record["equation"] if which == "primary" else record["second"]["equation"], "1/K")
    h = 1e-3
    for T in (600.0, 1000.0, 1500.0):
        numeric = (float(equation.strain(T + h)) - float(equation.strain(T - h))) / (2 * h)
        assert abs(numeric / float(equation(T)) - 1) <= 1e-7, T


def test_m5_mean_coefficient_rule_at_its_reference():
    second = _alpha_record()["second"]["equation"]
    equation = tables.equation_of(NAME, "thermal_expansion", second, "1/K")
    b = 1.7887e-5 + 2.3977e-9 * 298.15 + 3.2692e-13 * 298.15 ** 2
    assert float(equation(298.15)) == pytest.approx(b, rel=1e-15, abs=0)


# ---- M6 -----------------------------------------------------------------------------------------------------

BASE_FILES = {"temperature_tables.json": "dd60bfa8f8719b92fd288eb7221858b65726bc129208a0efd4cfc90bed768e78",
              "thermomechanical.json": "099070b8f67a2840ee2b7a045d33ed600406d82d68afee0eef840db9bf62d5d2"}


def test_m6_existing_data_files_are_byte_identical():
    for name, digest in BASE_FILES.items():
        assert hashlib.sha256(resources.files("physmat").joinpath(name).read_bytes()).hexdigest() == digest, name


# ---- M7 -----------------------------------------------------------------------------------------------------

def test_m7_every_surveyed_pair_is_entered_or_listed():
    data = _raw("structural_alloy_tables.json")
    listed = {(e["name"], e["property"]) for e in data["not_entered"]}
    entered = {(r["name"], k) for r in data["materials"] for k in r["properties"]}
    assert entered == {(NAME, "specific_heat")}
    for key in ("thermal_conductivity", "thermal_expansion"):
        assert (NAME, key) in listed
    for key in ("specific_heat", "thermal_conductivity", "thermal_expansion"):
        assert ("stainless_steel_304l_vs_temperature", key) in listed
    assert ("stainless_steel_304_316_vs_temperature", "youngs_modulus") in listed
    cryogenic = {e["name"] for e in data["not_entered"] if e["name"].endswith("_cryogenic")}
    assert cryogenic == {f"{k}_cryogenic" for k in ("ss304", "ss316", "al5083", "al6061", "ti64", "cu", "in718",
                                                    "invar")}
    above = next(e for e in data["not_entered"] if e["name"] == "alloys_above_300_k")
    assert len(above["materials"]) == 7
    for entry in data["not_entered"]:
        assert entry["reason"] and "PLACEHOLDER" not in entry["reason"]
        if entry.get("source"):
            assert entry.get("redistribution"), entry["name"]


# ---- M9 (Amendment 1) and E9 --------------------------------------------------------------------------------

def _synthetic(alpha0, T, d0=7904.0, t0=293.15):
    """A free isotropic solid with instantaneous alpha0(T) (per current length): its L/L0, density and dD/dT."""
    from scipy.integrate import quad
    ln_ratio = quad(alpha0, t0, T, epsabs=0, epsrel=1e-13)[0]
    ratio = np.exp(ln_ratio)
    density = d0 / ratio ** 3
    return ratio, density, -3 * alpha0(T) * density


@pytest.mark.parametrize("alpha0", [lambda T: 1.6e-5, lambda T: 1.2e-5 + 4e-9 * (T - 293.15)])
def test_m9_alpha_from_density_returns_the_synthetic_alpha(alpha0):
    rule = tables.RULES["alpha_from_density"][0]
    for T in (500.0, 1000.0, 1500.0):
        ratio, density, slope = _synthetic(alpha0, T)
        got = float(rule(np.array(density), np.array(slope), np.array(T), {"d_0": "7904"}))
        assert abs(got / (alpha0(T) * ratio) - 1) <= 1e-9, T      # de/dT = alpha0 (1 + e), strain referred to L0
        # E9: the withdrawn square-root rule (diameter strain of a length-held wire) fails by a factor near 1.5
        root = -slope * 7904 ** 0.5 / (2 * density ** 1.5)
        assert abs(root / (1.5 * alpha0(T) * ratio ** 1.5) - 1) <= 1e-9 and abs(root / got - 1) > 0.4
