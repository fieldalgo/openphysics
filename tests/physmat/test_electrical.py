# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's electrical and dielectric records (``*_electrical``) and tungsten's conductivity table.

Checks registered before any value was collected (never loosened):

- N1: the earlier records are unchanged: thermomechanical.json and nonlinear_materials.json have their base blocks
  (base 0250f06ee), every earlier temperature-table entry its base canonical-JSON sha256; tungsten_vs_temperature
  only gains electrical_conductivity (its description names it). The optical records are pinned by the earlier
  snapshot tests.
- N2: every value meets the two-source rule recomputed here from the stored numbers and the class tolerances typed
  again from the registration; outcomes and the numbers of every value not entered are pinned.
- N3: relative permittivity and loss tangent pairs state the same frequency (within 10 %); a pair at 1 kHz against
  1 GHz is refused at load.
- N4: units close on the registry and lie in its band; each printed resistivity converts exactly (one rounding);
  five values are pinned from the source pages, independently of the data file.
- N6: tungsten sigma(T): exact conversion of every point, OutOfRange outside, NaN refused, the second-source spread
  within the class tolerance, and the second source reproduces the report's own Fig. 5.3.7.
- N7: two fresh processes with PYTHONHASHSEED 0 and 1 dump every record identically.
- N8: electrical_names() lists the records in file order, disjoint from every other name list; material() finds each.
"""
import copy
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from importlib import resources

import numpy as np
import pytest

import physmat
from physmat import _electrical, _temperature_tables as tables
from physmat.dispersion import OutOfRange
from physmat.units import q, quantity

# typed again from the registration
TOLERANCE = {"M": {"electrical_conductivity": 0.05}, "A": {"electrical_conductivity": 0.10},
             "C": {"relative_permittivity": 0.05, "loss_tangent": 0.50},
             "G": {"relative_permittivity": 0.10, "loss_tangent": 0.50}}
UNITS = {"electrical_conductivity": "S/m", "relative_permittivity": "-", "loss_tangent": "-"}
RECORDS = ["copper_electrical", "aluminum_electrical", "gold_electrical", "silver_electrical", "tungsten_electrical",
           "molybdenum_electrical", "brass_c26000_electrical"]


def _raw(name):
    return json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


# ---- N1 -----------------------------------------------------------------------------------------------------

BASE_BLOCKS = {
    ("thermomechanical.json", "format"): "6b86b273ff34fce19d6b804eff5a3f5747ada4eaa22f1d49c01e52ddb7875b4b",
    ("thermomechanical.json", "reference_temperature"):
        "64be7ac8f6bfe3b262d4e85d241d069884e1354bcc0fe8faaa4cf0d0dfc85387",
    ("thermomechanical.json", "tolerances"): "a27e4e20c2483aa3892fce300200c5e82beede42596a0a95e1fd8a6d20a72b84",
    ("nonlinear_materials.json", "format"): "6b86b273ff34fce19d6b804eff5a3f5747ada4eaa22f1d49c01e52ddb7875b4b",
    ("nonlinear_materials.json", "note"): "5f2d0b1b1671fd0e4965e7eb4a378dd0f670bdbe8c1bad6ccf444072ca150a45",
    ("nonlinear_materials.json", "tolerances"): "b6724e776f4ef50724fb1c2f4c63473a849ece769ddc86ab94e5277ac3ac0c86",
    ("nonlinear_materials.json", "not_entered"): "75a9d41f75e76ba07a4525151eb667d59073948148c1fa66c2b13ada089b71fa",
    ("temperature_tables.json", "format"): "6b86b273ff34fce19d6b804eff5a3f5747ada4eaa22f1d49c01e52ddb7875b4b",
    ("temperature_tables.json", "note"): "fae97a129c4f19265795b102e3ae7fc47b32ce5c9bab193a46162a17a1e05ddb",
    ("temperature_tables.json", "tolerances"): "3323a1e14f80b1fd5562fd6b5a77166e78f1ab07f9354cf78930e03ace75dd42",
    ("temperature_tables.json", "not_entered"): "4f47a3f8702656e7bab14cd6e4d5bc918356a329137d1c546f7a74b3e9cecbf5",
}
# the base's materials lists: (number of records, digest of that prefix)
BASE_MATERIALS = {"thermomechanical.json": (28, "98106aab5047a6352ef250ecac61f8d192b40038bcbec39c26ecc0c5180961fb"),
                  "nonlinear_materials.json": (17, "5ad1bf4c708f620887e06840e7df053ccbeede3f4a063a3284bfe1c58b647d3b")}
BASE_TABLES = {
    "copper_vs_temperature": "fd8ad6aef764a736141f92783a8dcc17df3b23313cd7835d4923abf1cdd57f48",
    "aluminum_vs_temperature": "e923f58d34c79b377326094c4d1b2a69599238c56588c58a1208a70a8b7e3481",
    "silicon_vs_temperature": "12b5d43a1740c12e3fc86eac287e7fb9b2a4406c91a74cb1253eb9cb69c4a95f",
    "tungsten_vs_temperature.thermal_conductivity": "e6ac8aada6a7357580a3e770329a208985b281e9b06e052b573d5d0954321735",
    "tungsten_vs_temperature.specific_heat": "fd0a29e8a8a923d1cf99b962b324e0d556a9efdbde23d9727824ded03a8ed4ac",
    "tungsten_vs_temperature.(record)": "e3378d84e1bccbedb5184d6c5a3884a3f94143946b9ad94e1c334110089154e5",
}


def test_n1_the_earlier_records_are_unchanged():
    for (file, block), digest in BASE_BLOCKS.items():
        assert _digest(_raw(file)[block]) == digest, (file, block)
    for file, (count, digest) in BASE_MATERIALS.items():
        assert _digest(_raw(file)["materials"][:count]) == digest, file
    records = {r["name"]: r for r in _raw("temperature_tables.json")["materials"]}
    for key, digest in BASE_TABLES.items():
        name, _, part = key.partition(".")
        record = records[name]
        value = (record if not part else
                 {x: y for x, y in record.items() if x not in ("properties", "description")} if part == "(record)"
                 else record["properties"][part])
        assert _digest(value) == digest, key
    tungsten = records["tungsten_vs_temperature"]
    assert sorted(tungsten["properties"]) == ["electrical_conductivity", "specific_heat", "thermal_conductivity"]
    assert "electrical conductivity" in tungsten["description"]


# ---- N2 -----------------------------------------------------------------------------------------------------

def _si(entry):
    if "printed" not in entry:
        return float(entry["value"])
    exact = Fraction(entry["printed"]) * Fraction(entry["scale"])
    return float(1 / exact) if entry.get("conversion") == "reciprocal" else float(exact)


def _spread(a, b):
    return abs(a - b) / ((a + b) / 2)


# (record, key) -> outcome, fixed from the stored numbers when the data were entered (the results list them)
OUTCOME = {(name, "electrical_conductivity"): "entered" for name in RECORDS}

# every attempted value that is not entered: (name, property) -> (reason, value, second value)
NOT_ENTERED = {
    ("fused_silica_electrical", "relative_permittivity"): ("source terms restrict copying; held for decision", None,
                                                           None),
    ("aluminum_nitride_electrical", "relative_permittivity"): ("source terms restrict copying; held for decision",
                                                               8.5, None),
    ("alumina_96_electrical", "relative_permittivity"): ("source terms restrict copying; held for decision", 9.4,
                                                         None),
    ("ti6al4v_electrical", "electrical_conductivity"): ("source terms restrict copying; held for decision", None,
                                                        float(1 / (Fraction("0.000178") / 100))),
    ("stainless_steel_304_electrical", "electrical_conductivity"): (
        "source terms restrict copying; held for decision", None, float(1 / (Fraction("0.73") / 10 ** 6))),
    ("nickel_electrical", "electrical_conductivity"): ("no primary evaluation reached", None,
                                                       float(1 / (Fraction("7.2") / 10 ** 8))),
    ("tin_electrical", "electrical_conductivity"): ("no primary evaluation reached", None,
                                                    float(1 / (Fraction("11.5") / 10 ** 8))),
    ("sac305_electrical", "electrical_conductivity"): ("spread beyond twice the class A tolerance",
                                                       float(1 / (Fraction("13.2") / 10 ** 8)), 16.6 * 580000),
    ("alumina_96_electrical", "loss_tangent"): ("second source ambiguous", 0.0004, None),
    ("aluminum_nitride_electrical", "loss_tangent"): ("second source ambiguous", 0.0003, None),
    ("fused_silica_electrical", "loss_tangent"): ("single source; source terms restrict copying", None, None),
    ("fr4_electrical", "relative_permittivity"): ("single source", 4.17, None),
    ("fr4_electrical", "loss_tangent"): ("single source", 0.0161, None),
    ("polyimide_electrical", "relative_permittivity"): ("single source", 3.4, None),
    ("polyimide_electrical", "loss_tangent"): ("single source", 0.0018, None),
    ("epoxy_mold_compound_electrical", "relative_permittivity"): ("single source", 3.1, None),
    ("epoxy_mold_compound_electrical", "loss_tangent"): ("single source", 0.011, None),
    ("underfill_electrical", "relative_permittivity"): ("no source with a stated frequency", None, None),
    ("solder_mask_electrical", "relative_permittivity"): ("single source", 3.5, None),
    ("ptfe_electrical", "relative_permittivity"): ("no independent second source", 2.1, None),
}


def test_n2_two_source_rule_from_the_stored_numbers():
    data = _raw("electrical.json")
    assert data["tolerances"] == TOLERANCE
    seen = {}
    for record in data["materials"]:
        for key, entry in record["properties"].items():
            a, b = _si(entry), _si(entry["second"])
            assert entry["value"] == a, (record["name"], key)
            s, tol = _spread(a, b), TOLERANCE[record["class"]][key]
            assert s <= 2 * tol, (record["name"], key, s)
            seen[(record["name"], key)] = "wide" if s > tol else "entered"
            prop = physmat.material(record["name"]).properties[key]
            assert prop.value == a and prop.relative_uncertainty == max(s, entry["stated_relative_uncertainty"] or 0)
            assert ("(wide: beyond the class tolerance)" in prop.cross_check) == (s > tol)
            assert entry["second"]["source"] != entry["source"]
    assert seen == OUTCOME
    got = {(e["name"], e["property"]): (e["reason"], e["value"], e["second_value"]) for e in data["not_entered"]}
    assert got == NOT_ENTERED
    for (name, key), (_reason, a, b) in NOT_ENTERED.items():
        assert (name, key) not in seen
    # the SAC305 pair is decided by the rule: beyond twice the class A tolerance
    a, b = NOT_ENTERED[("sac305_electrical", "electrical_conductivity")][1:]
    assert _spread(a, b) > 2 * TOLERANCE["A"]["electrical_conductivity"]
    entered = {name for name, _key in seen}
    assert entered == set(RECORDS)


def test_n2_a_value_beyond_twice_the_tolerance_is_refused():
    record = copy.deepcopy(next(r for r in _electrical.DATA["materials"] if r["name"] == "copper_electrical"))
    entry = record["properties"]["electrical_conductivity"]
    entry["second"]["printed"] = "1.90"                 # 12 % from 1.678: beyond 2 x 5 %
    with pytest.raises(ValueError, match="exceeds twice the class M tolerance"):
        _electrical._material(record)
    entry["second"]["printed"] = "1.80"                 # 7 %: entered, flagged wide
    prop = _electrical._material(record).properties["electrical_conductivity"]
    assert "(wide: beyond the class tolerance)" in prop.cross_check


def test_n2_second_source_equal_to_the_primary_is_refused():
    record = copy.deepcopy(_electrical.DATA["materials"][0])
    entry = record["properties"]["electrical_conductivity"]
    entry["second"]["source"] = entry["source"]
    with pytest.raises(ValueError, match="the second source is the primary"):
        _electrical._material(record)


# ---- N3 -----------------------------------------------------------------------------------------------------

def _dielectric_record(f1, f2, value=9.4, second=9.6, key="relative_permittivity"):
    entry = {"value": value, "unit": "-", "frequency_hz": f1, "condition": f"{float(Fraction(f1)):g} Hz",
             "source": "primary sheet", "stated_relative_uncertainty": None,
             "second": {"value": second, "frequency_hz": f2, "condition": "second", "source": "second sheet"}}
    return {"name": "doctored_electrical", "class": "C", "description": "doctored", "properties": {key: entry}}


def test_n3_frequencies_must_match():
    for record in _electrical.DATA["materials"]:
        for key, entry in record["properties"].items():
            if key in ("relative_permittivity", "loss_tangent"):
                f1, f2 = Fraction(entry["frequency_hz"]), Fraction(entry["second"]["frequency_hz"])
                assert abs(f1 - f2) <= max(f1, f2) / 10, (record["name"], key)
                assert entry["condition"].startswith(("1 MHz", "1 GHz", "1 kHz")), (record["name"], key)
    with pytest.raises(ValueError, match="frequencies"):
        _electrical._material(_dielectric_record("1000", "1000000000"))
    with pytest.raises(ValueError, match="frequencies"):
        _electrical._material(_dielectric_record("1000000", "1120000"))
    del_second = _dielectric_record("1000000", "1000000")
    del del_second["properties"]["relative_permittivity"]["second"]["frequency_hz"]
    with pytest.raises(ValueError, match="state frequency_hz"):
        _electrical._material(del_second)
    ok = _electrical._material(_dielectric_record("1000000", "1050000"))
    assert ok.properties["relative_permittivity"].condition == "1e+06 Hz"


# ---- N4 -----------------------------------------------------------------------------------------------------

# typed from the source pages, independently of the data file (printed value, scale to SI)
PINNED = {"copper_electrical": ("1.678", Fraction(1, 10 ** 8), True),
          "gold_electrical": ("2.214", Fraction(1, 10 ** 8), True),
          "tungsten_electrical": ("5.28", Fraction(1, 10 ** 8), True),
          "molybdenum_electrical": ("5.34", Fraction(1, 10 ** 8), True),
          "brass_c26000_electrical": ("28", Fraction(58 * 10 ** 6, 100), False)}


def test_n4_units_bands_and_exact_conversion():
    for name in physmat.electrical_names():
        for key, prop in physmat.material(name).properties.items():
            assert prop.unit == UNITS[key]
            si = q(prop.value, key) if prop.unit == "-" else q(f"{prop.value!r} {prop.unit}", key)
            assert si == prop.value
            band = quantity(key).band or {}
            lo, hi = band.get("abs_range") or band.get("range")
            assert (lo is None or float(lo) <= abs(si)) and abs(si) <= float(hi), (name, key, si)
    for entry in _raw("electrical.json")["not_entered"]:
        band = quantity(entry["property"]).band or {}
        lo, hi = band.get("abs_range") or band.get("range")
        for v in (entry["value"], entry["second_value"]):
            assert v is None or ((lo is None or float(lo) <= v) and v <= float(hi)), entry
    for name, (printed, scale, reciprocal) in PINNED.items():
        exact = Fraction(printed) * scale
        assert physmat.material(name).properties["electrical_conductivity"].value == (
            float(1 / exact) if reciprocal else float(exact)), name


def test_n4_a_stored_value_must_be_the_conversion_of_the_printed_one():
    record = copy.deepcopy(_electrical.DATA["materials"][0])
    record["properties"]["electrical_conductivity"]["value"] = 59.59475566150179      # MS/m as S/m
    with pytest.raises(ValueError, match="is not the conversion"):
        _electrical._material(record)


# ---- N6 -----------------------------------------------------------------------------------------------------

# Desai et al. 1984, Table 5, corrected column, typed from the page: five points (K, 1e-8 Ohm m)
W_PINNED = {200.0: "3.18", 700.0: "15.76", 1000.0: "24.51", 2000.0: "57.33", 3600.0: "118.3"}
# Hust & Lankford (1984) Fig. 5.3.7, read from the figure at RRR 100: band of the curve, nOhm m
FIG_5_3_7 = {200.0: (31.9, 35.7), 300.0: (54.3, 59.1), 500.0: (102.1, 108.5), 1000.0: (241.2, 256.3),
             2000.0: (548.4, 582.8)}


def _tungsten_entry():
    record = next(r for r in tables.DATA["materials"] if r["name"] == "tungsten_vs_temperature")
    return record["properties"]["electrical_conductivity"]


def test_n6_tungsten_table_points_and_range():
    entry = _tungsten_entry()
    table = physmat.material("tungsten_vs_temperature").properties["electrical_conductivity"].value
    assert len(table.temperature) == 31 and table.range_k == (200.0, 3600.0)
    for (T, printed), t, v in zip(entry["source_points"], table.temperature, table.values):
        exact = 1 / (Fraction(printed) / 10 ** 8)
        assert t == float(Fraction(T)) and abs(v - float(exact)) <= 1e-15 * float(exact)
    for T, printed in W_PINNED.items():
        exact = float(1 / (Fraction(printed) / 10 ** 8))
        assert table.values[table.temperature.index(T)] == exact, T
        assert abs(float(table(T)) - exact) <= 1e-15 * exact, T          # 1 / (1 / v): at most one rounding off
    assert table(3600.0) > 0 and table(200.0) > 0
    for T in (199.9, 3600.1, 3660.0):
        with pytest.raises(OutOfRange):
            table(T)
    with pytest.raises(ValueError):
        table(float("nan"))
    rho = np.interp(1050.0, [1000.0, 1100.0], [24.51e-8, 27.57e-8])
    assert float(table(1050.0)) == pytest.approx(1 / rho, rel=1e-14)


def test_n6_second_source_within_the_class_tolerance():
    entry = _tungsten_entry()
    table = tables.table_of("tungsten_vs_temperature", "electrical_conductivity", entry)
    worst, at, count, _u, wide = tables.assess("electrical_conductivity", "M", entry, table)
    assert count == 31 and not wide and worst <= 0.10
    assert worst == pytest.approx(0.0287, abs=5e-4) and at == 200.0


def test_n6_second_source_reproduces_fig_5_3_7():
    second = _tungsten_entry()["second"]
    for T, (lo, hi) in FIG_5_3_7.items():
        rho = float(tables.hust_lankford_resistivity("W", T, second["rrr"], second["parameters"], second["exponent"],
                                                     second["rho_c"])) * 1e9
        assert lo <= rho <= hi, (T, rho)
    printed = [float(tables.hust_lankford_resistivity("W", T, 100, second["parameters"], "P2+P4",
                                                      second["rho_c"])) * 1e9 for T in FIG_5_3_7]
    assert sum(lo <= r <= hi for r, (lo, hi) in zip(printed, FIG_5_3_7.values())) < 2


# ---- N7 -----------------------------------------------------------------------------------------------------

DUMP = r"""
import json, physmat
from physmat import _temperature_tables as t
out = []
for name in physmat.electrical_names() + ["tungsten_vs_temperature"]:
    m = physmat.material(name)
    for key in sorted(m.properties):
        p = m.properties[key]
        v = p.value
        value = [list(v.temperature), list(v.values)] if t.is_table(p) else v
        out.append([name, key, p.unit, p.source, p.condition, repr(value), repr(p.relative_uncertainty), p.cross_check])
print(json.dumps(out))
"""


def test_n7_two_processes_dump_the_same_records():
    dumps = []
    for seed in ("0", "1"):
        env = dict(os.environ, PYTHONHASHSEED=seed)
        done = subprocess.run([sys.executable, "-c", DUMP], env=env, capture_output=True, timeout=300)
        assert done.returncode == 0, done.stderr
        dumps.append(done.stdout)
    assert dumps[0] == dumps[1] and len(json.loads(dumps[0])) == len(RECORDS) + 3


# ---- N8 -----------------------------------------------------------------------------------------------------

def test_n8_names_and_lookup():
    assert physmat.electrical_names() == RECORDS
    others = (physmat.names() + physmat.thermomechanical_names() + physmat.temperature_table_names()
              + physmat.nonlinear_names())
    assert not set(RECORDS) & set(others)
    for name in RECORDS:
        m = physmat.material(name)
        assert m.name == name and m.optical is None
        for prop in m.properties.values():
            assert prop.source and prop.condition and prop.cross_check and prop.reference_temperature == 293.15
    with pytest.raises(KeyError, match="electrical_names"):
        physmat.material("Copper_electrical")
