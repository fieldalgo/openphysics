# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Refusals of common first mistakes: what the message suggests must itself be accepted."""

import copy

import physmat
import pytest

from simcase import Document, DocumentError, examples, run

SLAB = examples.EXAMPLES["thermal_slab"]
REGIONS = examples.EXAMPLES["thermal_regions"]


def refused(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return caught.value


def with_material(name):
    tree = copy.deepcopy(REGIONS)
    tree["geometry"]["shapes"][0]["material"] = name
    return tree


def test_c_for_celsius_suggests_degc():
    tree = copy.deepcopy(SLAB)
    held = tree["physics"]["heat1"]["prescribed_temperature"]
    held["left"] = "80 C"
    found = refused(tree).diagnostics[0]
    assert found.code == "E-UNIT-DIMENSION" and found.message.endswith("Degrees Celsius are written degC.")
    (suggestion,) = found.suggestions
    assert (suggestion.value, suggestion.si_after) == ("80 degC", 353.15)
    held["left"] = suggestion.value
    Document.from_dict(tree)


def test_c_where_degc_is_not_taken_suggests_nothing():
    """A difference takes no degC, and a charge takes coulomb."""
    found = physmat.units.convert("5 C", "temperature_difference").diagnostics[0]
    assert "degC" not in found.message and not found.suggestions
    assert not physmat.units.convert("5 C", "charge").diagnostics


@pytest.mark.parametrize("name", ["aluminium", "Copper", "physmat:Aluminium", "silica"])
def test_every_suggested_library_material_runs_in_heat(name):
    found = refused(with_material(name)).diagnostics[0]
    assert found.suggestions
    for suggestion in found.suggestions:
        Document.from_dict(with_material(suggestion.value))


@pytest.mark.parametrize("name, other", [("Cu", "copper"), ("Al", "aluminum")])
def test_a_temperature_model_names_the_constant_record(name, other):
    assert f'"physmat:{other}" gives it as a constant' in str(refused(with_material(f"physmat:{name}")))
    Document.from_dict(with_material(f"physmat:{other}"))


def test_convection_alone_takes_an_empty_prescribed_temperature():
    tree = copy.deepcopy(SLAB)
    p = tree["physics"]["heat1"]
    del p["prescribed_temperature"]
    p["convection"] = {"left": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K"}}
    assert "write {} when convection alone sets the temperature" in str(refused(tree))
    p["prescribed_temperature"] = {}
    Document.from_dict(tree)


def test_a_wavelength_outside_the_data_names_no_python_switch():
    tree = copy.deepcopy(examples.EXAMPLES["soi_strip"])
    tree["physics"]["em1"]["vacuum_wavelength"] = "500 nm"
    tree["study"] = {"type": "single"}
    with pytest.raises(ValueError) as caught:
        run(Document.from_dict(tree), verbose=False)
    assert "not extrapolated" in str(caught.value) and "strict" not in str(caught.value)


@pytest.mark.parametrize("value", [SLAB, "thermal_slab.json", None])
def test_run_refuses_what_is_not_a_document(value):
    with pytest.raises(TypeError, match=r"Document\.load\(path\).*Document\.from_dict\(data\)"):
        run(value)
