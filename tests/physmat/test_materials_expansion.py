# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first expansion of physmat's material library: three specific-heat tables and a tungsten conductivity table,
and five new constant records (tungsten, molybdenum, brass_c26000, zirconia_3y, pet).

Checks registered before the data were entered (never loosened):

- M1: the earlier records are unchanged: each earlier constant record, each earlier table entry and the files' shared
  blocks have the canonical-JSON sha256 they had on the base (d70f081d8); the earlier snapshot tests also pass.
- M2: every new value meets the two-source rule recomputed here from the stored numbers: within the class tolerance
  entered, within twice it entered and flagged wide, beyond it not entered (kept under not_entered with its numbers).
  A second table is compared only at the temperatures both sources print, at least three of them.
- M3: every table point is the exact conversion of the transcribed value (relative 1e-15), with molar masses typed
  here from the sources; five values per table are pinned from the source pages, independently of the data file.
- M4: each specific-heat table agrees with its base constant record near room temperature within the class
  tolerance, and the tungsten conductivity table with the tungsten record; checks that share a source say so.
- M6: outside its points a table raises OutOfRange; NaN raises ValueError; both ends are accepted.
- M7: two fresh processes with PYTHONHASHSEED 0 and 1 dump every record identically.
- M8: units close on the registry (as T1); the new names follow the earlier ones in file order.
"""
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
import thermomechanical_before
from physmat import _temperature_tables as tables
from physmat.dispersion import OutOfRange
from physmat.units import q, quantity

NEW_RECORDS = ["tungsten", "molybdenum", "brass_c26000", "zirconia_3y", "pet"]
NEW_TABLES = [("copper_vs_temperature", "specific_heat"), ("silicon_vs_temperature", "specific_heat"),
              ("tungsten_vs_temperature", "thermal_conductivity"), ("tungsten_vs_temperature", "specific_heat")]
# typed again from the registration (the constants file's class tolerances)
TOLERANCE = {"M": {"density": 0.01, "thermal_conductivity": 0.10, "specific_heat": 0.03, "youngs_modulus": 0.05,
                   "poisson_ratio": 0.02, "thermal_expansion": 0.05},
             "C": {"density": 0.02, "thermal_conductivity": 0.15, "specific_heat": 0.05, "youngs_modulus": 0.10,
                   "poisson_ratio": 0.03, "thermal_expansion": 0.15},
             "G": {"density": 0.05, "thermal_conductivity": 0.30, "specific_heat": 0.15, "youngs_modulus": 0.30,
                   "poisson_ratio": 0.05, "thermal_expansion": 0.30}}
UNITS = {"density": ("mass_density", "kg/m^3"), "thermal_conductivity": ("thermal_conductivity", "W/(m K)"),
         "specific_heat": ("specific_heat_capacity", "J/(kg K)"), "youngs_modulus": ("youngs_modulus", "Pa"),
         "poisson_ratio": ("poisson_ratio", "-"), "thermal_expansion": ("linear_expansion_coefficient", "1/K")}


def _raw(name):
    return json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


# ---- M1 -----------------------------------------------------------------------------------------------------

BASE = {
    "copper": "1fec7f512d5a988acfd525ca6cc8a00008e0f1411b6b5c32a20a2aea9af3fd2c",
    "aluminum": "43c28d85aabccf239e1e1af1d6fd05665d3b3835d20c919ba8d3f058aece1b93",
    "aluminum_6061_t6": "6c3ee842bc2cfcdad3928e4c3b5b523eb9e7a7c5d04de517df0c8d73df2d95b2",
    "gold": "b45da32fe925105c88455d223d99064e908bb9f22e89ea1d9aa79a99651e77a9",
    "silver": "ecafe2319797b98f804eb9a0df0b2b45bb45cca35eccee098f4e8e58faf92172",
    "nickel": "d810cb3b7f3816ad027ec7b4eb584e7cb05a99fc257956fade1f8df52746d46a",
    "tin": "e1a356fbc3220102f3ef0567c893ac2c5aef99b6f804650f4acb436bfffcf3a5",
    "sac305": "60ba0d8b38b3e388b059f0cdbba95e48902a24f2eefe522ab2bb691976bb9ba0",
    "stainless_steel_304": "e04ef4990b7f6f7ad89cdd0bfdc6621498a7630e961cc61bf40834feee602965",
    "structural_steel": "9bd9eaecabd9209103b841d1aeb49e2bc47265e7b8f4363b598b0d81143026d7",
    "ti6al4v": "59ce3e3871991fa522ec53bd6536b8f1b6c931e8413cb08739b1136c2b843d12",
    "silicon": "60c2e1f83d3fe9c226e21133b2f908a6c1f2091525af6ce51e294ffa60b038e9",
    "fused_silica": "e4041da0131031ed6ea29ff95a38e6ef28263bd0b7afe2789e5c3780be257dbd",
    "alumina_96": "eee2eecbe724fa2bd13e51ea8d6bb2282e7f1d5b5506dbf1c50ab86510d81ae1",
    "aluminum_nitride": "9d17654ea1a0ec94a3f4f875c81d06cd14648fc28be1bc9b6da94d170e3bb6c7",
    "silicon_carbide": "380b89ad24f6e51b3fd02ec37949a87a934c91dd0ae9482e27b1fccecb5e5cd6",
    "fr4_in_plane": "f8e3dedaee45af1ca64483c1e9c7b965c9d17ef2ac47e4585baa28392cfb3a8d",
    "fr4_through_thickness": "cc5e4cb5a661ad2f9d4ac670fcf89d3d925f62b675e7a3c283f96e94f0bc9a5a",
    "polyimide": "5fba6153bbf36ec6f2614c0833b7a276d5099a74b4d1e896f847c6190bb60383",
    "epoxy_mold_compound_generic": "f1e44a07a408453347604919a1b2d87913e86120580fea3717c79449472b4e87",
    "underfill_generic": "e0d274a4c746ee1b61ad499f8fd6e7201ad4d8de417a81333382d1876c483a57",
    "dry_air": "cfe2434925ff065ea6c28c7db7ca5988aca90e9fdf2b011c21fcf32318f12b37",
    "liquid_water": "11fe42c7f7756b1abe72f288f00f932a2c4d842e5a407e7559784cf57a089329",
}
BASE_TABLES = {
    "copper_vs_temperature.thermal_conductivity": "791da914ca288f5aec50832a7a8d8803a3d53a71856122e292a82d7f3cf07d72",
    "copper_vs_temperature.electrical_conductivity": "1133b4589bd677015eebfd189af0938814f18398933285e91589ba7ae735493b",
    "copper_vs_temperature.(record)": "8e9377778b3fb421185838b2764d833a5cfcb40156f42d1aeb96fa39a4ccdc9b",
    "aluminum_vs_temperature.thermal_conductivity": "89b7f521a8fe80f665197d655ca95afdabc6735217f38908c334386ef403d046",
    "aluminum_vs_temperature.electrical_conductivity": "a2c8719c4bd6656617d501acaee9296af6a125d44cb20095b79a2ce9d0a1bad2",
    "aluminum_vs_temperature.(record)": "269a9d96d3067a6b841a4f6082aa6271f5fd373bb68ce791577be331ade04a79",
}
BASE_FILE = {
    ("thermomechanical.json", "tolerances"): "a27e4e20c2483aa3892fce300200c5e82beede42596a0a95e1fd8a6d20a72b84",
    ("thermomechanical.json", "reference_temperature"):
        "64be7ac8f6bfe3b262d4e85d241d069884e1354bcc0fe8faaa4cf0d0dfc85387",
    ("temperature_tables.json", "tolerances"): "3323a1e14f80b1fd5562fd6b5a77166e78f1ab07f9354cf78930e03ace75dd42",
    ("temperature_tables.json", "not_entered"): "4f47a3f8702656e7bab14cd6e4d5bc918356a329137d1c546f7a74b3e9cecbf5",
    ("temperature_tables.json", "note"): "fae97a129c4f19265795b102e3ae7fc47b32ce5c9bab193a46162a17a1e05ddb",
}


def test_m1_the_earlier_entries_are_unchanged():
    constants = thermomechanical_before.raw("thermomechanical.json")
    by_name = {r["name"]: r for r in constants["materials"]}
    assert [r["name"] for r in constants["materials"]][:len(BASE)] == list(BASE)
    for name, digest in BASE.items():
        assert _digest(by_name[name]) == digest, name
    tabled = _raw("temperature_tables.json")
    records = {r["name"]: r for r in tabled["materials"]}
    for key, digest in BASE_TABLES.items():
        name, part = key.split(".")
        record = records[name]
        value = ({x: y for x, y in record.items() if x not in ("properties", "description")} if part == "(record)"
                 else record["properties"][part])
        assert _digest(value) == digest, key
    assert "specific_heat" not in records["aluminum_vs_temperature"]["properties"]
    for (file, block), digest in BASE_FILE.items():
        assert _digest(_raw(file)[block]) == digest, (file, block)


# ---- M2 -----------------------------------------------------------------------------------------------------

def _spread(key, a, b):
    return abs(a - b) if key == "poisson_ratio" else abs(a - b) / ((a + b) / 2)


# (record, key) -> outcome, fixed from the stored numbers when the data were entered (the results list them)
OUTCOME = {("tungsten", "density"): "entered", ("tungsten", "thermal_conductivity"): "entered",
           ("tungsten", "specific_heat"): "entered", ("tungsten", "thermal_expansion"): "entered",
           ("molybdenum", "density"): "entered", ("molybdenum", "thermal_conductivity"): "entered",
           ("molybdenum", "specific_heat"): "entered", ("molybdenum", "thermal_expansion"): "wide",
           ("brass_c26000", "thermal_conductivity"): "entered", ("brass_c26000", "specific_heat"): "entered",
           ("brass_c26000", "thermal_expansion"): "entered", ("brass_c26000", "youngs_modulus"): "entered",
           ("zirconia_3y", "density"): "entered", ("zirconia_3y", "thermal_conductivity"): "wide",
           ("zirconia_3y", "thermal_expansion"): "wide", ("zirconia_3y", "youngs_modulus"): "entered",
           ("zirconia_3y", "poisson_ratio"): "entered",
           ("pet", "density"): "entered", ("pet", "thermal_conductivity"): "entered",
           ("pet", "specific_heat"): "entered", ("pet", "thermal_expansion"): "entered"}
NOT_ENTERED = {("tungsten", "youngs_modulus"), ("tungsten", "poisson_ratio"), ("molybdenum", "youngs_modulus"),
               ("molybdenum", "poisson_ratio"), ("brass_c26000", "density"), ("brass_c26000", "poisson_ratio"),
               ("zirconia_3y", "specific_heat"), ("pet", "youngs_modulus"), ("pet", "poisson_ratio")}


def test_m2_new_constants_meet_the_two_source_rule():
    records = {r["name"]: r for r in _raw("thermomechanical.json")["materials"]}
    seen, absent = {}, set()
    for name in NEW_RECORDS:
        record = records[name]
        assert len(record["properties"]) >= 3, name
        for key, entry in record["properties"].items():
            a, b = float(entry["value"]), float(entry["second"]["value"])
            tol = TOLERANCE[record["class"]][key]
            s = _spread(key, a, b)
            assert s <= 2 * tol, (name, key, s)
            assert entry["second"]["source"] != entry["source"]
            for field in ("condition", "how_obtained", "independence", "redistribution"):
                assert entry[field].strip(), (name, key, field)
            prop = physmat.material(name).properties[key]
            assert ("(wide:" in prop.cross_check) is (s > tol), (name, key)
            stated = entry.get("stated_relative_uncertainty") or 0.0
            assert prop.relative_uncertainty == pytest.approx(max(s / a if key == "poisson_ratio" else s, stated),
                                                              rel=1e-12, abs=0.0)
            seen[(name, key)] = "wide" if s > tol else "entered"
        for key, why in record.get("not_entered", {}).items():
            assert why["reason"].strip() and key not in physmat.material(name).properties
            absent.add((name, key))
            first, second = why.get("value"), why.get("second_value")
            if first is not None and second is not None:      # a measured disagreement: beyond twice the tolerance
                assert _spread(key, float(first), float(second)) > 2 * TOLERANCE[record["class"]][key], (name, key)
    assert seen == OUTCOME and absent == NOT_ENTERED


def test_m2_new_tables_meet_the_two_source_rule():
    expected = {("copper_vs_temperature", "specific_heat"): (11, False),
                ("silicon_vs_temperature", "specific_heat"): (15, False),
                ("tungsten_vs_temperature", "thermal_conductivity"): (59, False),
                ("tungsten_vs_temperature", "specific_heat"): (23, True)}
    records = {r["name"]: r for r in tables.DATA["materials"]}
    for name, key in NEW_TABLES:
        record, entry = records[name], records[name]["properties"][key]
        table = tables.table_of(name, key, entry)
        worst, at, count, uncertainty, wide = tables.assess(key, record["class"], entry, table)
        tol = TOLERANCE[record["class"]][key]
        assert worst <= 2 * tol and (count, wide) == expected[(name, key)], (name, key, worst, count)
        if entry["second"].get("form") == "points":
            # recomputed here, independently of the loader: common temperatures only, no interpolation
            mine = {Fraction(T): Fraction(v) for T, v in entry["source_points"]}
            spreads = []
            for T, v in entry["second"]["points"]:
                a = mine[Fraction(T)] * Fraction(entry["scale"])
                b = Fraction(v) * Fraction(entry["second"]["scale"])
                spreads.append(float(abs(a - b) / ((a + b) / 2)))
            assert len(spreads) >= 3 and max(spreads) == pytest.approx(worst, rel=1e-12)
        prop = physmat.material(name).properties[key]
        assert ("(wide:" in prop.cross_check) is wide and prop.relative_uncertainty == pytest.approx(uncertainty)


def test_m2_a_second_table_must_share_the_primarys_temperatures():
    entry = json.loads(json.dumps(tables.DATA["materials"][0]["properties"]["specific_heat"]))
    table = tables.table_of("copper_vs_temperature", "specific_heat", entry)
    moved = json.loads(json.dumps(entry))
    moved["second"]["points"][0][0] = "298.15"                    # not a temperature the primary prints
    with pytest.raises(ValueError, match="table's own temperatures"):
        tables.second_values(moved, table)
    few = json.loads(json.dumps(entry))
    few["second"]["points"] = few["second"]["points"][:2]
    with pytest.raises(ValueError, match="3 or more"):
        tables.second_values(few, table)
    twice = json.loads(json.dumps(entry))
    twice["second"]["points"].append(list(twice["second"]["points"][0]))
    with pytest.raises(ValueError, match="repeats"):
        tables.second_values(twice, table)


def test_m2_loading_refuses_a_second_table_shifted_by_ten_percent():
    entry = json.loads(json.dumps(tables.DATA["materials"][0]["properties"]["specific_heat"]))
    entry["second"]["scale"] = str(Fraction(entry["second"]["scale"]) * Fraction(11, 10))
    table = tables.table_of("copper_vs_temperature", "specific_heat", entry)
    with pytest.raises(ValueError, match="exceeds twice the class M tolerance"):
        tables.assess("specific_heat", "M", entry, table)


# ---- M3 -----------------------------------------------------------------------------------------------------

MOLAR_G = {("copper_vs_temperature", "specific_heat"): "63.54",       # White & Collocott: "1 mol = 63.54 g"
           ("silicon_vs_temperature", "specific_heat"): "28.0855",    # Desai: atomic weight 28.0855
           ("tungsten_vs_temperature", "specific_heat"): "183.85"}    # White & Collocott: "one mole = 183.85 g"
# (table, key, K, value in SI) typed from the source pages
PINNED = [("copper_vs_temperature", "specific_heat", 300.0, 24.45 / 0.06354),
          ("copper_vs_temperature", "specific_heat", 650.0, 26.73 / 0.06354),
          ("copper_vs_temperature", "specific_heat", 1000.0, 28.66 / 0.06354),
          ("copper_vs_temperature", "specific_heat", 1250.0, 31.12 / 0.06354),
          ("copper_vs_temperature", "specific_heat", 1300.0, 32.16 / 0.06354),
          ("silicon_vs_temperature", "specific_heat", 298.15, 20.007 / 0.0280855),
          ("silicon_vs_temperature", "specific_heat", 450.0, 23.000 / 0.0280855),
          ("silicon_vs_temperature", "specific_heat", 850.0, 25.865 / 0.0280855),
          ("silicon_vs_temperature", "specific_heat", 1200.0, 27.360 / 0.0280855),
          ("silicon_vs_temperature", "specific_heat", 1600.0, 28.674 / 0.0280855),
          ("tungsten_vs_temperature", "thermal_conductivity", 150.0, 192.0),
          ("tungsten_vs_temperature", "thermal_conductivity", 300.0, 174.0),
          ("tungsten_vs_temperature", "thermal_conductivity", 1873.2, 99.7),
          ("tungsten_vs_temperature", "thermal_conductivity", 3073.0, 89.2),
          ("tungsten_vs_temperature", "thermal_conductivity", 3400.0, 88.2),
          ("tungsten_vs_temperature", "specific_heat", 300.0, 24.35 / 0.18385),
          ("tungsten_vs_temperature", "specific_heat", 1700.0, 30.13 / 0.18385),
          ("tungsten_vs_temperature", "specific_heat", 2200.0, 33.04 / 0.18385),
          ("tungsten_vs_temperature", "specific_heat", 2800.0, 38.44 / 0.18385),
          ("tungsten_vs_temperature", "specific_heat", 3000.0, 40.86 / 0.18385)]
COUNTS = {("copper_vs_temperature", "specific_heat"): (16, 300.0, 1300.0),
          ("silicon_vs_temperature", "specific_heat"): (22, 298.15, 1600.0),
          ("tungsten_vs_temperature", "thermal_conductivity"): (59, 150.0, 3400.0),
          ("tungsten_vs_temperature", "specific_heat"): (23, 300.0, 3000.0)}


@pytest.mark.parametrize("name, key", NEW_TABLES, ids=[f"{n}.{k}" for n, k in NEW_TABLES])
def test_m3_points_are_the_exact_conversion(name, key):
    entry = {r["name"]: r for r in tables.DATA["materials"]}[name]["properties"][key]
    table = physmat.material(name).properties[key].value
    count, lo, hi = COUNTS[(name, key)]
    assert len(table.temperature) == count and table.range_k == (lo, hi)
    scale = (1000 / Fraction(MOLAR_G[(name, key)])) if (name, key) in MOLAR_G else Fraction(100)
    for (T_text, v_text), T, v in zip(entry["source_points"], table.temperature, table.values):
        exact = Fraction(v_text) * scale
        assert abs(Fraction(T) - Fraction(T_text)) <= Fraction(1, 10**15) * Fraction(T_text)
        assert abs(Fraction(v) - exact) <= Fraction(1, 10**15) * exact, (name, key, T_text)
        assert float(table(T)) == pytest.approx(v, rel=1e-12)


@pytest.mark.parametrize("name, key, T, value", PINNED)
def test_m3_pinned_source_values(name, key, T, value):
    assert physmat.material(name).property(key, temperature=T) == pytest.approx(value, rel=1e-12)


# ---- M4 -----------------------------------------------------------------------------------------------------

# (table, key, table temperature K, constant record, independent of the constant's sources?)
CONSISTENCY = [("copper_vs_temperature", "specific_heat", 300.0, "copper", True),
               ("silicon_vs_temperature", "specific_heat", 298.15, "silicon", False),
               ("tungsten_vs_temperature", "specific_heat", 300.0, "tungsten", False),
               ("tungsten_vs_temperature", "thermal_conductivity", 300.0, "tungsten", False)]


@pytest.mark.parametrize("name, key, T, base, independent", CONSISTENCY)
def test_m4_tables_agree_with_their_constant_records(name, key, T, base, independent, record_property):
    table = physmat.material(name).property(key, temperature=T)
    constant = physmat.material(base).properties[key]
    s = _spread(key, table, constant.value)
    record_property("spread", s)
    klass = {r["name"]: r for r in tables.DATA["materials"]}[name]["class"]
    assert s <= TOLERANCE[klass][key], (name, key, s)
    sources = {constant.source.split(" <")[0], constant.cross_check.split(" <")[0].split(":")[0]}
    entry = {r["name"]: r for r in tables.DATA["materials"]}[name]["properties"][key]
    shared = any(src.startswith(entry["source"].split(",")[0]) for src in sources) or any(
        "JANAF" in src for src in sources) and "JANAF" in entry["second"].get("source", "")
    assert shared is (not independent), (name, key, sources)


# ---- M6 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name, key", NEW_TABLES, ids=[f"{n}.{k}" for n, k in NEW_TABLES])
def test_m6_tables_refuse_outside_their_points(name, key):
    table = physmat.material(name).properties[key].value
    lo, hi = table.range_k
    for T in (lo - 1e-9, lo - 1.0, hi + 1e-9, hi + 1.0):
        with pytest.raises(OutOfRange):
            table(T)
    with pytest.raises(OutOfRange):
        table(np.array([lo, (lo + hi) / 2, hi + 1.0]))
    with pytest.raises(ValueError):
        table(float("nan"))
    assert np.isfinite(table(lo)) and np.isfinite(table(hi))


# ---- M7 -----------------------------------------------------------------------------------------------------

DUMP = r"""
import json, physmat
from physmat import _temperature_tables as t
out = []
for name in physmat.thermomechanical_names() + physmat.temperature_table_names():
    m = physmat.material(name)
    for key in sorted(m.properties):
        p = m.properties[key]
        v = p.value
        if isinstance(v, t.TemperatureTable):
            value = [list(v.temperature), list(v.values)]
        elif t.is_table(p):                                   # a printed equation: its stored form and range
            value = [v.form, list(v.coefficients), list(v.range_text), v.scale, v.rule, list(v.parameters)]
        else:
            value = v
        out.append([name, key, p.unit, p.source, repr(value), repr(p.relative_uncertainty), p.cross_check])
print(json.dumps(out))
"""


def test_m7_two_processes_dump_the_same_records():
    dumps = []
    for seed in ("0", "1"):
        env = dict(os.environ, PYTHONHASHSEED=seed)
        done = subprocess.run([sys.executable, "-c", DUMP], env=env, capture_output=True, timeout=300)
        assert done.returncode == 0, done.stderr
        dumps.append(done.stdout)
    assert dumps[0] == dumps[1] and len(json.loads(dumps[0])) > 100


# ---- M8 -----------------------------------------------------------------------------------------------------

def test_m8_names_follow_the_earlier_ones():
    assert physmat.thermomechanical_names()[-5:] == NEW_RECORDS
    assert physmat.temperature_table_names()[2:4] == ["silicon_vs_temperature", "tungsten_vs_temperature"]
    for name in NEW_RECORDS + ["silicon_vs_temperature", "tungsten_vs_temperature"]:
        assert physmat.material(name).name == name


def test_m8_units_close_on_the_registry():
    for record in _raw("thermomechanical.json")["materials"]:
        if record["name"] not in NEW_RECORDS:
            continue
        for key, entry in record["properties"].items():
            qname, unit = UNITS[key]
            assert entry["unit"] == unit
            si = q(float(entry["value"]), qname) if unit == "-" else q(f"{float(entry['value'])!r} {unit}", qname)
            assert si == float(entry["value"])
            band = quantity(qname).band or {}
            lo, hi = band.get("abs_range") or band.get("range")
            assert float(lo) <= abs(si) <= float(hi), (record["name"], key, si)
    for name, key in NEW_TABLES:
        assert physmat.material(name).properties[key].unit == UNITS[key][1]


def test_m3_post_hoc_the_molar_scale_is_the_exact_quotient():
    """Post hoc (added after E8 was not caught): a molar table's scale is exactly 1000 / M with the source's M.
    M3's registered 1e-15 tolerance cannot see a scale rounded to a float first (at most one ulp per point)."""
    records = {r["name"]: r for r in tables.DATA["materials"]}
    for (name, key), molar in MOLAR_G.items():
        entry = records[name]["properties"][key]
        assert Fraction(entry["scale"]) == 1000 / Fraction(molar), (name, key)
        assert entry["molar_mass"] == f"{molar} g/mol"
