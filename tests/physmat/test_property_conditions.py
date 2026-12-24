# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The conditions of a property that are fields: ``direction`` and ``frequency``."""
import json
import re
from importlib import resources

import pytest

import physmat
from physmat import _electrical, _thermomechanical


def records():
    return [physmat.material(n) for names in (physmat.names, physmat.thermomechanical_names, physmat.temperature_table_names,
                                              physmat.electrical_names) for n in names()]


def test_the_fields_of_the_library():
    directions, frequencies = {}, {}
    for m in records():
        if m.optical_direction:
            directions[m.name, "refractive index"] = m.optical_direction
        for key, prop in m.properties.items():
            if prop.direction is not None:
                directions[m.name, key] = prop.direction
            if prop.frequency is not None:
                frequencies[m.name, key] = prop.frequency
    assert directions == {
        ("fr4_in_plane", "youngs_modulus"): "in_plane", ("fr4_in_plane", "thermal_expansion"): "in_plane",
        ("fr4_through_thickness", "thermal_conductivity"): "through_thickness",
        ("fr4_through_thickness", "thermal_expansion"): "through_thickness",
        ("polyimide", "thermal_conductivity"): "unknown", ("polyimide", "youngs_modulus"): "in_plane",
        ("polyimide", "poisson_ratio"): "in_plane", ("pet", "thermal_conductivity"): "unknown",
        ("pet", "thermal_expansion"): "in_plane",
        ("Al2O3", "thermal_conductivity"): "unknown",
        **{(n, "refractive index"): "ordinary_ray" for n in ("Al2O3", "MgF2", "LiNbO3", "TiO2")}}
    assert frequencies == {("liquid_water_vs_temperature", "relative_permittivity"): (0.0, 0.0)}


#: records whose words name a direction and whose values have none, and why
NO_DIRECTION = {"tin": "values for random texture", "silicon": "Voigt-Reuss-Hill averages", "sac305": "a polycrystal; the words "
                "warn of small joints", "aluminum_nitride": "randomly oriented grains"}


def test_every_record_that_names_a_direction_has_the_field():
    """Descriptions, conditions and sources are read (the first version left out the sources, and missed five records)."""
    words = re.compile(r"in-plane|through-thickness|\bdirection|oriented|parallel|ordinary ray|<\d+>|\[\d{3}\]|\balong\b|\bwarp\b", re.I)
    named = {m.name for m in records() if words.search(" ".join(
        [m.description, m.source, *(t for p in m.properties.values() for t in (p.condition, p.source))]))}
    have = {m.name for m in records() if m.optical_direction or any(p.direction for p in m.properties.values())}
    assert named == have | set(NO_DIRECTION) and not have & set(NO_DIRECTION)


def test_a_uniaxial_crystal_says_so_of_its_conductivity_too():
    """The record of sapphire had the ordinary ray's index and a conductivity that said nothing of direction."""
    for m in records():
        if m.optical_direction == "ordinary_ray" and "thermal_conductivity" in m.properties:
            assert m.properties["thermal_conductivity"].direction == "unknown", m.name


#: properties whose words speak of a mean that is not one over temperature, and what it is over
OTHER_MEAN = {("tin", "thermal_expansion"): "the two crystal axes"}


def test_every_mean_over_temperature_is_marked():
    said = {(m.name, k) for m in records() for k, p in m.properties.items()
            if re.search(r"\bmean\b", f"{p.condition} {p.source}", re.I)}
    marked = {(m.name, k) for m in records() for k, p in m.properties.items() if p.mean}
    assert said == marked | set(OTHER_MEAN) and len(marked) == 7


def test_a_condition_changes_nothing_else():
    entries = json.loads(resources.files("physmat").joinpath("thermomechanical.json").read_text(encoding="utf-8"))
    for record in entries["materials"]:
        for key, entry in record["properties"].items():
            plain = _thermomechanical._property(key, record["class"], entry)
            prop = physmat.material(record["name"]).properties[key]
            for field in ("value", "unit", "source", "reference_temperature", "condition", "relative_uncertainty", "cross_check"):
                assert getattr(prop, field) == getattr(plain, field), (record["name"], key, field)


def test_what_is_refused():
    with pytest.raises(ValueError, match="direction"):
        physmat.Property(1.0, "-", direction="sideways")
    with pytest.raises(ValueError, match="direction"):
        physmat.Material("x", optical_direction="sideways")
    for frequency in ((2e9, 1e9), (-1.0, 1e9), (float("nan"), 1e9)):
        with pytest.raises(ValueError, match="frequency"):
            physmat.Property(1.0, "-", frequency=frequency)
    with pytest.raises(TypeError, match="frequency"):
        physmat.Property(1.0, "-", frequency="1 GHz")
    with pytest.raises(ValueError, match="does not have"):
        _thermomechanical._with_conditions("fr4_in_plane", {})


def test_an_electrical_entry_gives_its_frequency():
    entry = {"value": "4", "unit": "-", "frequency_hz": "1e9", "condition": "1 GHz", "source": "a",
             "second": {"value": "4", "frequency_hz": "1e9", "condition": "1 GHz", "source": "b"}}
    klass = next(k for k, v in _electrical.DATA["tolerances"].items() if "relative_permittivity" in v)
    assert _electrical._property("x", "relative_permittivity", klass, entry).frequency == (1e9, 1e9)


def test_values_without_a_source_were_replaced_by_the_sourced_records():
    """Si had E along <110> with the Poisson ratio of <100>, and Al a conductivity 7 % below the sourced record."""
    for name, key, record in (("Si", "youngs_modulus", "silicon"), ("Si", "poisson_ratio", "silicon"),
                              ("Al", "electrical_conductivity", "aluminum_electrical")):
        prop = physmat.material(name).properties[key]
        assert prop == physmat.material(record).properties[key] and prop.reference_temperature == 293.15 and prop.cross_check
    si = physmat.material("Si").properties
    bulk = si["youngs_modulus"].value / (3 * (1 - 2 * si["poisson_ratio"].value))
    assert abs(bulk / 97.8e9 - 1) < 0.002                       # (C11 + 2 C12) / 3 of the cited constants 165.7 and 63.9 GPa
