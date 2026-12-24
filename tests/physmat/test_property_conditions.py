# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The conditions of a property that are fields: ``direction`` and ``frequency``."""
import json
from importlib import resources

import pytest

import physmat
from physmat import _electrical, _thermomechanical


def test_the_fields_of_the_library():
    stated = {}
    for names in (physmat.names, physmat.thermomechanical_names, physmat.temperature_table_names, physmat.electrical_names):
        for name in names():
            for key, prop in physmat.material(name).properties.items():
                if prop.direction is not None or prop.frequency is not None:
                    stated[name, key] = (prop.direction, prop.frequency)
    plane, through = ("in_plane", None), ("through_thickness", None)
    assert stated == {
        ("fr4_in_plane", "youngs_modulus"): plane, ("fr4_in_plane", "thermal_expansion"): plane,
        ("fr4_through_thickness", "thermal_conductivity"): through, ("fr4_through_thickness", "thermal_expansion"): through,
        ("polyimide", "thermal_conductivity"): plane, ("polyimide", "youngs_modulus"): plane,
        ("polyimide", "poisson_ratio"): plane, ("pet", "thermal_conductivity"): plane, ("pet", "thermal_expansion"): plane,
        ("liquid_water_vs_temperature", "relative_permittivity"): (None, (0.0, 0.0))}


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
    for frequency in ((2e9, 1e9), (-1.0, 1e9), (float("nan"), 1e9)):
        with pytest.raises(ValueError, match="frequency"):
            physmat.Property(1.0, "-", frequency=frequency)
    with pytest.raises(TypeError, match="frequency"):
        physmat.Property(1.0, "-", frequency="1 GHz")
    with pytest.raises(ValueError, match="does not have"):
        _thermomechanical._with_directions("fr4_in_plane", {})


def test_an_electrical_entry_gives_its_frequency():
    entry = {"value": "4", "unit": "-", "frequency_hz": "1e9", "condition": "1 GHz", "source": "a",
             "second": {"value": "4", "frequency_hz": "1e9", "condition": "1 GHz", "source": "b"}}
    klass = next(k for k, v in _electrical.DATA["tolerances"].items() if "relative_permittivity" in v)
    assert _electrical._property("x", "relative_permittivity", klass, entry).frequency == (1e9, 1e9)
