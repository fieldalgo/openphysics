# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The sourced thermal and mechanical records (physmat.thermomechanical_names()).

T1 units closure, T2 provenance and the two-source acceptance rule recomputed from the
stored numbers (independently of the loader), T3 the 19 earlier records unchanged
(library_properties_64dd918.json, written from main 64dd918 before this change), T4
disjoint names. The simcase document checks are tests/simcase/test_physmat_thermomechanical.py.
"""
import json
import math
from importlib import resources
from pathlib import Path

import pytest

import physmat
from physmat.units import q, quantity

KEYS = {"density": ("mass_density", "kg/m^3"), "thermal_conductivity": ("thermal_conductivity", "W/(m K)"),
        "specific_heat": ("specific_heat_capacity", "J/(kg K)"), "youngs_modulus": ("youngs_modulus", "Pa"),
        "poisson_ratio": ("poisson_ratio", "-"), "thermal_expansion": ("linear_expansion_coefficient", "1/K")}

# The tolerances fixed before any value was collected, written here again so that the test does not read them from the data file.
TOLERANCE = {
    "R": {"density": 0.005, "thermal_conductivity": 0.02, "specific_heat": 0.01},
    "M": {"density": 0.01, "thermal_conductivity": 0.10, "specific_heat": 0.03, "youngs_modulus": 0.05,
          "poisson_ratio": 0.02, "thermal_expansion": 0.05},
    "A": {"density": 0.02, "thermal_conductivity": 0.15, "specific_heat": 0.05, "youngs_modulus": 0.15,
          "poisson_ratio": 0.03, "thermal_expansion": 0.10},
    "C": {"density": 0.02, "thermal_conductivity": 0.15, "specific_heat": 0.05, "youngs_modulus": 0.10,
          "poisson_ratio": 0.03, "thermal_expansion": 0.15},
    "G": {"density": 0.05, "thermal_conductivity": 0.30, "specific_heat": 0.15, "youngs_modulus": 0.30,
          "poisson_ratio": 0.05, "thermal_expansion": 0.30},
}

NAMES = ["copper", "aluminum", "aluminum_6061_t6", "gold", "silver", "nickel", "tin", "sac305",
         "stainless_steel_304", "structural_steel", "ti6al4v", "silicon", "fused_silica", "alumina_96",
         "aluminum_nitride", "silicon_carbide", "fr4_in_plane", "fr4_through_thickness", "polyimide",
         "epoxy_mold_compound_generic", "underfill_generic", "dry_air", "liquid_water"]
FLUIDS = {"dry_air", "liquid_water"}

# The values whose relative uncertainty is 0 under rule 1 (both sources give the same number, the primary states no
# uncertainty): the "uncertainty > 0" clause of T2, fixed with the tolerances, is not met for these.
ZERO_UNCERTAINTY = {("aluminum", "density"), ("aluminum_6061_t6", "density"), ("aluminum_6061_t6", "poisson_ratio"),
                    ("structural_steel", "density"), ("structural_steel", "poisson_ratio"),
                    ("alumina_96", "thermal_conductivity"), ("aluminum_nitride", "density"),
                    ("aluminum_nitride", "youngs_modulus"), ("aluminum_nitride", "thermal_expansion"),
                    ("fr4_in_plane", "density"), ("fr4_through_thickness", "density"), ("polyimide", "density")}


def _raw():
    text = resources.files("physmat").joinpath("thermomechanical.json").read_text(encoding="utf-8")
    return json.loads(text)


def _earlier():
    """The 23 records these checks were registered for (later records: test_materials_expansion.py)."""
    records = [r for r in _raw()["materials"] if r["name"] in NAMES]
    assert [r["name"] for r in records] == NAMES
    return records


def _values():
    for record in _earlier():
        for key, entry in record["properties"].items():
            yield record, key, entry


def test_the_registered_materials_in_order_with_their_classes():
    raw = _raw()
    assert physmat.thermomechanical_names()[:len(NAMES)] == NAMES               # later records follow, in file order
    assert raw["reference_temperature"] == 293.15 and raw["tolerances"] == TOLERANCE
    for record in _earlier():
        assert record["class"] == ("R" if record["name"] in FLUIDS else record["class"])
        assert record["class"] in TOLERANCE and record["description"]
        allowed = set(TOLERANCE[record["class"]])
        assert set(record["properties"]) <= allowed and set(record.get("not_entered", {})) <= allowed
        assert not set(record["properties"]) & set(record.get("not_entered", {}))


def test_t1_units_close_on_the_registry_and_values_lie_in_its_bands():
    for record, key, entry in _values():
        name, unit = KEYS[key]
        assert entry["unit"] == unit, (record["name"], key)
        if unit == "-":
            assert quantity(name).unit == "1"
            si = q(float(entry["value"]), name)
        else:
            assert quantity(name).unit == unit                 # the registry's SI unit, so the factor is 1
            si = q(f"{float(entry['value'])!r} {unit}", name)
        assert si == float(entry["value"])                 # the stored number converts to itself
        band = quantity(name).band or {}
        lo, hi = band.get("abs_range") or band.get("range")
        assert float(lo) <= abs(si) <= float(hi), (record["name"], key, si)


def test_t2_every_value_has_its_sources_and_meets_the_two_source_rule():
    counted, zero = {"entered": 0, "wide": 0}, set()
    for record, key, entry in _values():
        where = (record["name"], key)
        for field in ("source", "condition"):
            assert isinstance(entry[field], str) and entry[field].strip(), where
        second = entry["second"]
        for field in ("source", "condition"):
            assert isinstance(second[field], str) and second[field].strip(), where
        assert second["source"] != entry["source"], where
        a, b = float(entry["value"]), float(second["value"])
        s = abs(a - b) if key == "poisson_ratio" else abs(a - b) / ((a + b) / 2)
        tol = TOLERANCE[record["class"]][key]
        assert s <= 2 * tol, (where, s, tol)               # rule 3: nothing beyond twice the tolerance enters
        prop = physmat.material(record["name"]).properties[key]
        stated = entry.get("stated_relative_uncertainty") or 0.0
        expected = max(s / a if key == "poisson_ratio" else s, stated)
        # Rule 1 exactly. The registration also asked for an uncertainty > 0; that clause is registered and not
        # met for the 12 values whose two sources state the same number and whose primary states no uncertainty
        # (rule 1 then gives 0). They are listed in ZERO_UNCERTAINTY and pinned, not hidden.
        assert prop.relative_uncertainty == pytest.approx(expected, rel=1e-12, abs=0.0), where
        if prop.relative_uncertainty == 0:
            zero.add(where)
        assert ("(wide:" in prop.cross_check) is (s > tol), where
        counted["wide" if s > tol else "entered"] += 1
        assert prop.value == a and prop.unit == entry["unit"] and prop.reference_temperature == 293.15
        assert prop.source.startswith(entry["source"]) and prop.condition == entry["condition"]
        assert prop(temperature=293.15) == a
    for record in _earlier():
        for key, why in record.get("not_entered", {}).items():
            assert why["reason"].strip() and key not in physmat.material(record["name"]).properties
    assert zero == ZERO_UNCERTAINTY
    assert counted == {"entered": 90, "wide": 15}        # 89 as registered, and the in-plane conductivity of FR-4
    print("entered", counted)


# Properties another change added to the earlier records after the 64dd918 snapshot was taken: the strain-optic
# coefficients of the stress-optic modes (galerkin.stress_optic). They are new keys, not changed values; every key of
# the snapshot is still compared below, and any other new key fails.
ADDED_AFTER_SNAPSHOT = {"SiO2": {"photoelastic_p11", "photoelastic_p12"},
                        "Si": {"photoelastic_p11", "photoelastic_p12", "photoelastic_p44"}}


def test_t3_the_earlier_records_are_unchanged():
    snapshot = json.loads(Path(__file__).with_name("library_properties_64dd918.json").read_text(encoding="utf-8"))
    assert physmat.names() == snapshot["names"]
    assert set(ADDED_AFTER_SNAPSHOT) <= set(snapshot["properties"])
    for name, props in snapshot["properties"].items():
        material = physmat.material(name)
        added = ADDED_AFTER_SNAPSHOT.get(name, set())
        assert not added & set(props), name
        assert sorted(material.properties) == sorted(set(props) | added), name
        for key, want in props.items():
            prop = material.properties[key]
            assert (prop.unit, prop.source) == (want["unit"], want["source"]), (name, key)
            if "value" in want:
                assert prop.value == want["value"], (name, key)
            else:
                # A model evaluated at a temperature goes through numpy, whose SIMD path depends on the
                # CPU: the same snapshot differed by 1 ulp between runners. Constants, units, sources
                # and keys above stay exact; only these evaluations may differ by up to 4 ulp.
                for temperature, value in want["model_at"].items():
                    got = float(prop(temperature=float(temperature)))
                    assert abs(got - value) <= 4 * math.ulp(value), (name, key, temperature, got, value)
            assert prop.reference_temperature is None and prop.cross_check == "" and prop.relative_uncertainty is None


def test_t4_names_are_disjoint_and_exact():
    assert not set(physmat.names()) & set(physmat.thermomechanical_names())
    for name in physmat.thermomechanical_names():
        material = physmat.material(name)
        assert material.name == name and material.optical is None and material.description
        assert material.datum_temperature is None and not material.datum_assumed
        with pytest.raises(ValueError, match="no optical model"):
            material.refractive_index(vacuum_wavelength=1.55e-6)
    with pytest.raises(KeyError, match="thermomechanical_names"):
        physmat.material("Copper")                          # exact names, no case folding


def test_fluids_are_thermal_only_and_solids_carry_what_their_sources_support():
    for name in FLUIDS:
        assert set(physmat.material(name).properties) <= {"density", "thermal_conductivity", "specific_heat"}
    for record in _raw()["materials"]:
        entered = set(record["properties"]) | set(record.get("not_entered", {}))
        assert entered == set(TOLERANCE[record["class"]]), record["name"]   # every property is decided


def test_property_refuses_a_text_reference_temperature():
    with pytest.raises(TypeError, match="SI numbers only"):
        physmat.Property(1.0, "-", reference_temperature="293 K")


def test_the_in_plane_conductivity_of_fr4_from_the_printed_coefficients():
    """NIST's nine printed coefficients (G-10 CR, warp direction) at 293 K, against Graebner's board without copper."""
    printed = (-2.64827, 8.80228, -24.8998, 41.1625, -39.8754, 23.1778, -7.95635, 1.48806, -0.11701)
    fit = 10 ** sum(c * math.log10(293.0) ** n for n, c in enumerate(printed))
    prop = physmat.material("fr4_in_plane").properties["thermal_conductivity"]
    assert prop.value == round(fit, 4) == 0.8512
    spread = (0.8512 - 0.81) / ((0.8512 + 0.81) / 2)
    assert round(spread, 4) == 0.0496 and prop.relative_uncertainty == 0.05       # the fit's own 5 % is the larger
    assert "warp direction" in prop.condition and "along the laminate" in prop.condition
    across = physmat.material("fr4_through_thickness").properties["thermal_conductivity"]
    assert "normal direction" in across.condition and across.value == 0.5958


def test_records_say_how_far_a_value_may_be_off():
    text = {r["name"]: r["remarks"] for r in _raw()["materials"]}
    assert "0.4 (Isola 370HR) to 0.59 W/(m K)" in text["fr4_through_thickness"]
    assert "their original could not be read" in text["fr4_through_thickness"]
    assert "0.29" not in text["fr4_through_thickness"]                             # a number nobody here has read
    for name in ("fr4_in_plane", "fr4_through_thickness"):
        assert "may be about 10 % too high" in text[name]
        assert round(976.8 / 887, 2) == 1.10 and round(976.8 / 760, 2) == 1.29
    assert "about 5 % too high" in text["aluminum_6061_t6"] and round(942.911 / 896, 2) == 1.05
    steel = physmat.material("structural_steel").properties["thermal_conductivity"]
    assert "design equation" in steel.condition and steel.value == 53.334
