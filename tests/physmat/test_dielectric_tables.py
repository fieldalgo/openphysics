# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's dielectric temperature tables (``dielectric_tables.json``): the static permittivity of liquid water.

Criteria registered before the comparison, never loosened (both sources had been seen when they were registered, so
the outcome of A-1 was foreseeable):

- A-1: largest spread over the ten common temperatures <= 0.5 % (wide up to 1.0 %, not entered beyond): 0.198 % at 10 degC.
- A-2: every entered number typed again from the page image.
- A-3: the table returns each entered row exactly and refuses temperatures outside 10-90 degC.
- A-4: a changed digit, a swapped row and a wrong temperature unit are each caught.
- A-5: the record states the static value, the span, the pressure, both sources, the spread, and that no loss is given.
"""
import copy
import hashlib
import json
from importlib import resources

import pytest

import physmat
from physmat import _temperature_tables as tables
from physmat.dispersion import OutOfRange

WATER, KEY = "liquid_water_vs_temperature", "relative_permittivity"
#: Malmberg & Maryott 1956, Table 2, column "eq (5)", typed from the page image: degC -> value
PRIMARY = {10: 83.832, 15: 81.946, 20: 80.103, 25: 78.304, 30: 76.546, 35: 74.828, 40: 73.151, 45: 71.512, 50: 69.910,
           55: 68.345, 60: 66.815, 65: 65.319, 70: 63.857, 75: 62.427, 80: 61.027, 85: 59.659, 90: 58.319}
#: Fernandez et al. (JPCRD 24, 33, p. 63), typed from the page image: degC of the partner -> (ITS-90 K, value)
SECOND = {10: (283.142, 83.998), 20: (293.143, 80.226), 25: (298.138, 78.388), 30: (303.132, 76.637), 40: (313.131, 73.195),
          50: (323.129, 69.946), 60: (333.120, 66.790), 70: (343.127, 63.861), 80: (353.121, 60.968), 90: (363.127, 58.317)}
FLUID_SHA256 = "d682849ddd414b96a82f1f7a9d0d07576ea8173810b5809388ef3a22638c1b62"


def _raw():
    return json.loads(resources.files("physmat").joinpath("dielectric_tables.json").read_text(encoding="utf-8"))


def _entry():
    return _raw()["additions"][0]["properties"][KEY]


def _faults(entry):
    """What differs from the numbers typed above, or a spread beyond the registered tolerance."""
    out = []
    if {float(T): float(v) for T, v in entry["source_points"]} != {round(c + 273.15, 2): v for c, v in PRIMARY.items()}:
        out.append("primary")
    if {float(T): float(v) for T, v in entry["second"]["points"]} != {round(c + 273.15, 2): v for c, (_t, v) in SECOND.items()}:
        out.append("second")
    return out


def test_a1_spread_recomputed_from_the_typed_numbers():
    spreads = {c: abs(PRIMARY[c] - v) / ((PRIMARY[c] + v) / 2) for c, (_t, v) in SECOND.items()}
    worst = max(spreads, key=spreads.get)
    assert (worst, round(spreads[worst], 5)) == (10, 0.00198)
    assert spreads[worst] <= 0.005 == tables.tolerance("R", KEY)
    prop = physmat.material(WATER).properties[KEY]
    assert prop.relative_uncertainty == pytest.approx(spreads[worst], rel=1e-12)
    assert "0.20% at 283.15 K over 10" in prop.cross_check and "wide" not in prop.cross_check


def test_a2_every_number_typed_again():
    entry = _entry()
    assert _faults(entry) == [] and entry["scale"] == entry["second"]["scale"] == "1"
    assert [float(T) for T in entry["second"]["temperature_its90_k"]] == [t for t, _v in SECOND.values()]


def test_a2_the_abstract_equation_gives_the_table_and_the_equation_in_the_text_does_not():
    """The text prints 0.4008 for the linear coefficient, the abstract 0.40008: the table settles which is meant."""
    def worst(b):
        return max(abs(87.740 - b * t + 9.398e-4 * t * t - 1.410e-6 * t ** 3 - v) for t, v in PRIMARY.items())
    assert worst(0.40008) < 0.0025
    assert worst(0.4008) > 0.06


def test_a3_rows_exactly_and_refusals():
    prop = physmat.material(WATER).properties[KEY]
    assert prop.unit == "-" and prop.value.range_k == (283.15, 363.15)
    for c, value in PRIMARY.items():
        assert float(prop(temperature=float(f"{c + 273}.15"))) == value
    for T in (25.0, 273.15, 283.14, 363.16, 373.15):
        with pytest.raises(OutOfRange):
            prop(temperature=T)
    with pytest.raises(ValueError):
        prop(temperature=float("nan"))


def test_a4_injected_errors_are_caught():
    digit, swapped, celsius = (copy.deepcopy(_entry()) for _ in range(3))
    digit["source_points"][3][1] = "78.504"
    a, b = swapped["source_points"][5], swapped["source_points"][6]
    a[1], b[1] = b[1], a[1]
    celsius["temperature_unit"] = "degC"
    assert _faults(digit) == ["primary"] and _faults(swapped) == ["primary"]
    with pytest.raises(ValueError, match="the tables are in K"):
        tables.table_of(WATER, KEY, celsius)
    far = copy.deepcopy(_entry())
    far["second"]["points"][0][1] = "84.700"                   # 1.03 %: beyond twice the tolerance
    with pytest.raises(ValueError, match="not entered"):
        tables._property(WATER, KEY, "R", far)


def test_a5_the_record_says_what_it_is():
    material = physmat.material(WATER)
    prop = material.properties[KEY]
    for words in ("about 1 atm", "283.15-363.15 K", "static", "no loss", "microwave"):
        assert words in prop.condition
    assert "Malmberg" in prop.source and "Fernández" in prop.cross_check
    assert "no loss" in material.description
    assert "loss_tangent" not in material.properties


def test_the_fluid_file_is_unchanged_and_the_addition_only_appends():
    blob = resources.files("physmat").joinpath("fluid_tables.json").read_bytes()
    assert hashlib.sha256(blob).hexdigest() == FLUID_SHA256
    record = next(r for r in json.loads(blob)["materials"] if r["name"] == WATER)
    material = physmat.material(WATER)
    assert list(material.properties) == [*record["properties"], KEY]
    for key, entry in record["properties"].items():
        assert material.properties[key] == tables._property(WATER, key, "R", entry)
