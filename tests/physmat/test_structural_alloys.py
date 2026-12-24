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

Stage 2 (Amendments 3 and 4, registered before the comparisons), Inconel 718:
- B1 c_p (Agazhanov et al. Eq. 1) and B2 k (Eq. 9) against Pawel & Williams Table 5 at 300, 400, 500 K; B3 density
  as a value at a stated temperature (Pawel & Williams 8.24 Mg/m^3 at 293 K against Agazhanov's 8.17 g/cm^3 at an
  unstated room temperature). M1 (load, exact conversion, range and kind refusals, the text temperature stays text),
  M2 (values typed again), M3 (Eqs. 1 and 9 against the source's own Table 2 within half a unit of the last printed
  digit: the registration's M3 rule, which Amendment 3 named without a number; fixed before the check was run) and
  M4 (the decision recomputed from the stored numbers): c_p 2.43 % at 300 K, k 9.12 % at 400 K, density 0.85 %,
  each within the class tolerance and entered.
- Range (ruling after stage 2, before release): single-source values are not entered, so c_p and k are entered only
  at 300-500 K, the span of the comparison temperatures; 298-300 K and 500-800 K of the stated range are listed under
  not_entered and refused (M1).
"""
import hashlib
import json
from fractions import Fraction
from importlib import resources

import numpy as np
import pytest

import physmat
import thermomechanical_before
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
        assert hashlib.sha256(thermomechanical_before.raw_bytes(name)).hexdigest() == digest, name


# ---- M7 -----------------------------------------------------------------------------------------------------

def test_m7_every_surveyed_pair_is_entered_or_listed():
    data = _raw("structural_alloy_tables.json")
    listed = {(e["name"], e["property"]) for e in data["not_entered"]}
    entered = {(r["name"], k) for r in data["materials"] for k in r["properties"]}
    assert entered == {(NAME, "specific_heat"), (IN718, "specific_heat"), (IN718, "thermal_conductivity"),
                       (IN718, "density")}
    for key in ("thermal_expansion", "high_temperature_phase"):
        assert (IN718, key) in listed
    for key in ("thermal_conductivity", "thermal_expansion"):
        assert (NAME, key) in listed
    for key in ("specific_heat", "thermal_conductivity", "thermal_expansion"):
        assert ("stainless_steel_304l_vs_temperature", key) in listed
    assert ("stainless_steel_304_316_vs_temperature", "youngs_modulus") in listed
    cryogenic = {e["name"] for e in data["not_entered"] if e["name"].endswith("_cryogenic")}
    assert cryogenic == {f"{k}_cryogenic" for k in ("ss304", "ss316", "al5083", "al6061", "ti64", "cu", "in718",
                                                    "invar")}
    above = next(e for e in data["not_entered"] if e["name"] == "alloys_above_300_k")
    assert len(above["materials"]) == 6 and "Inconel 718" not in above["materials"]   # IN718 has its record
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


# ---- Stage 2: Inconel 718 (Amendments 3 and 4) --------------------------------------------------------------

IN718 = "inconel_718_vs_temperature"
TOLERANCE_M_STAGE2 = {"specific_heat": 0.03, "thermal_conductivity": 0.10, "density": 0.01}   # typed again
ONE_SOURCE = ("From 500 K to 800 K these values rest on one source (Agazhanov et al. 2019); the second source covers "
              "only 300-500 K.")         # withdrawn: single-source values are not entered (the sentence must be gone)


def _in718(key):
    return next(r for r in tables.ALLOY_DATA["materials"] if r["name"] == IN718)["properties"][key]


def _density_entry(**changes):
    import copy
    entry = copy.deepcopy(_in718("density"))
    for k, v in changes.items():
        if v is None:
            entry.pop(k, None)
        else:
            entry[k] = v
    return entry


def test_stage2_m1_equations_are_entered_only_where_compared_300_500_k():
    """Only the span of the comparison temperatures (300-500 K) is entered; 298-300 K and 500-800 K of the source's
    stated range rest on one source and are listed under not_entered (single-source values are not entered)."""
    material = physmat.material(IN718)
    assert set(material.properties) == {"specific_heat", "thermal_conductivity", "density"}
    cp = material.properties["specific_heat"].value
    k = material.properties["thermal_conductivity"].value
    assert cp.range_k == (300.0, 500.0) and k.range_k == (300.0, 500.0)
    assert cp.stated_range == ("298", "800") and k.stated_range == ("298", "800")
    assert float(cp(400.0)) == pytest.approx((0.362 + 2.118e-4 * 400) * 1000, rel=1e-15)
    assert float(k(400.0)) == pytest.approx(5.291 + 0.0152 * 400 + 1.382e-6 * 400 ** 2, rel=1e-15)
    for table in (cp, k):
        table(300.0), table(500.0)
        for T in (299.9, 500.1, 800.0, 823.15, [400.0, 900.0]):   # F3: into the one-source part and the transformation
            with pytest.raises(OutOfRange, match=r"outside the entered range \[300, 500\] K \(the compared part of "
                                                 r"the source's stated range \[298, 800\] K\)"):
                table(T)
    assert ONE_SOURCE not in material.description
    for key in ("specific_heat", "thermal_conductivity"):
        assert ONE_SOURCE not in material.properties[key].condition
        assert _in718(key)["equation"]["entered_range"] == ["300", "500"]
        listed = next(e for e in tables.ALLOY_DATA["not_entered"]
                      if e["name"] == IN718 and e["property"] == f"{key} 298-300 K and 500-800 K")
        assert listed["not_entered_ranges"] == [["298", "300"], ["500", "800"]]
        assert listed["equation"]["coefficients"] == _in718(key)["equation"]["coefficients"]
    with pytest.raises(ValueError, match="inside the source's stated range"):
        tables.EquationTable("x", "specific_heat", "polynomial", ("1",), ("200", "500"), "1", "J/(kg K)",
                             stated_range=("298", "800"))


def test_stage2_m1_density_is_a_constant_at_its_stated_temperature():
    prop = physmat.material(IN718).properties["density"]
    assert prop.value == float(Fraction("8.24") * 1000) == 8240.0 and prop.unit == "kg/m^3"
    assert prop.reference_temperature == 293.0
    assert not tables.is_table(prop) and not callable(prop.value)
    for T in (4.0, 293.0, 1500.0):
        assert prop(temperature=T) == 8240.0
    assert "temperature dependence is not represented" in prop.condition
    assert "different temperatures" in prop.cross_check and "+-0.08 g/cm^3" in prop.cross_check


@pytest.mark.parametrize("changes, message", [
    ({"printed": None}, "no printed value"),
    ({"printed": "nan"}, "finite"),
    ({"printed": "inf"}, "finite"),
    ({"printed": 8.24}, "no printed value"),
    ({"temperature_text": "293 K"}, "exactly one"),                                # both
    ({"temperature_k": None}, "exactly one"),                                      # neither
    ({"temperature_k": "0"}, "not positive"),
    ({"temperature_k": "-5"}, "not positive"),
    ({"unit": "g/cm^3"}, "unit"),
    ({"temperature_k": None, "temperature_text": "room temperature"}, "primary source must state"),   # G2
])
def test_stage2_m1_value_at_temperature_refusals(changes, message):
    with pytest.raises(ValueError, match=message):
        tables._property(IN718, "density", "M", _density_entry(**changes))


def test_stage2_m1_value_at_temperature_is_for_density_only():
    entry = _density_entry()                                                          # G3
    entry["unit"] = "J/(kg K)"
    with pytest.raises(ValueError, match="registered for"):
        tables._property(IN718, "specific_heat", "M", entry)
    with pytest.raises(ValueError, match="not a temperature table"):
        tables.table_of(IN718, "density", _density_entry())


def test_stage2_m1_the_second_sources_text_temperature_stays_text(monkeypatch):
    second = _in718("density")["second"]
    assert second["temperature_text"] == "room temperature (not stated)" and "temperature_k" not in second
    value, temperature = tables.value_at_temperature(IN718, "density", second, "second")
    assert value == 8170.0 and temperature is None
    # a text that looks like a number is still not parsed
    numeric_looking = dict(second, temperature_text="293")
    assert tables.value_at_temperature(IN718, "density", numeric_looking, "second")[1] is None
    # no Fraction or float is ever built from the text
    seen = []
    real = tables.Fraction

    def spy(*args):
        seen.append(args)
        return real(*args)
    monkeypatch.setattr(tables, "Fraction", spy)
    tables.value_at_temperature(IN718, "density", second, "second")
    tables._property(IN718, "density", "M", _in718("density"))
    assert all(second["temperature_text"] not in map(str, args) for args in seen)
    assert "room temperature (not stated)" in physmat.material(IN718).properties["density"].cross_check


def test_stage2_m2_values_typed_again_from_the_sources():
    # Agazhanov et al. 2019, Eq. (1) and Eq. (9), 298 <= T <= 800 K
    assert _in718("specific_heat")["equation"]["coefficients"] == ["0.362", "2.118e-4"]
    assert _in718("specific_heat")["equation"]["scale"] == "1000"
    assert _in718("thermal_conductivity")["equation"]["coefficients"] == ["5.291", "0.0152", "1.382e-6"]
    for key in ("specific_heat", "thermal_conductivity"):
        assert _in718(key)["equation"]["range"] == ["298", "800"]
        assert _in718(key)["comparison_temperatures"] == ["300", "400", "500"]
    # Pawel & Williams 1985, Table 5
    assert _in718("specific_heat")["second"]["points"] == [["300", "436"], ["400", "456"], ["500", "479"]]
    assert _in718("thermal_conductivity")["second"]["points"] == [["300", "10.9"], ["400", "12.7"], ["500", "14.2"]]
    density = _in718("density")
    assert (density["printed"], density["scale"], density["temperature_k"]) == ("8.24", "1000", "293")
    assert (density["second"]["printed"], density["second"]["scale"]) == ("8.17", "1000")


AGAZHANOV_TABLE2 = {298: ("9.94", "0.425"), 400: ("11.59", "0.447"), 500: ("13.24", "0.468"),
                    600: ("14.91", "0.489"), 700: ("16.61", "0.510"), 800: ("18.34", "0.531")}


def test_stage2_m3_equations_1_and_9_reproduce_table_2():
    for T, (k, cp) in AGAZHANOV_TABLE2.items():
        assert abs(Fraction("0.362") + Fraction("2.118e-4") * T - Fraction(cp)) <= Fraction("0.0005"), T
        assert abs(Fraction("5.291") + Fraction("0.0152") * T + Fraction("1.382e-6") * T * T
                   - Fraction(k)) <= Fraction("0.005"), T


@pytest.mark.parametrize("key, worst_at, worst", [("specific_heat", 300.0, 0.0243),
                                                   ("thermal_conductivity", 400.0, 0.0912)])
def test_stage2_m4_b1_b2_are_entered_within_the_class_tolerance(key, worst_at, worst):
    printed = {"specific_heat": lambda T: (0.362 + 2.118e-4 * T) * 1000,
               "thermal_conductivity": lambda T: 5.291 + 0.0152 * T + 1.382e-6 * T ** 2}[key]
    second = {"specific_heat": {300.0: 436.0, 400.0: 456.0, 500.0: 479.0},
              "thermal_conductivity": {300.0: 10.9, 400.0: 12.7, 500.0: 14.2}}[key]
    spreads = {T: spread(key, printed(T), s) for T, s in second.items()}
    at = max(spreads, key=spreads.get)
    assert at == worst_at and round(spreads[at], 4) == worst
    assert spreads[at] <= TOLERANCE_M_STAGE2[key]
    prop = physmat.material(IN718).properties[key]
    assert "wide" not in prop.cross_check and "over 3 tabulated temperatures" in prop.cross_check
    stated = {"specific_heat": 0.03, "thermal_conductivity": 0.05}[key]
    assert prop.relative_uncertainty == pytest.approx(max(spreads[at], stated), rel=1e-12)


def test_stage2_m4_b3_density_is_entered_within_one_percent():
    s = spread("density", 8240.0, 8170.0)
    assert round(s, 4) == 0.0085 and s <= TOLERANCE_M_STAGE2["density"]
    prop = physmat.material(IN718).properties["density"]
    assert prop.relative_uncertainty == pytest.approx(s, rel=1e-12)   # no uncertainty stated by the primary
    assert "wide" not in prop.cross_check and "relative spread 0.85%" in prop.cross_check
