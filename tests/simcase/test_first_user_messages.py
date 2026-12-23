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


@pytest.mark.parametrize("text", ["-300 C", "-273.15 C"])
def test_c_not_above_absolute_zero_suggests_nothing_and_says_why(text):
    tree = copy.deepcopy(SLAB)
    tree["physics"]["heat1"]["prescribed_temperature"]["left"] = text
    found = refused(tree).diagnostics[0]
    assert not found.suggestions
    assert found.message.endswith(f"{text[:-2]} degC is not above absolute zero, -273.15 degC.")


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


def _frame(change=lambda tree: None, name="frame_cantilever_tip_load", kind="beam"):
    tree = copy.deepcopy(examples.EXAMPLES[name])
    for member in tree["geometry"]["frame"]["members"].values():
        member["material"] = "no such material"
        member["kind"] = kind
    change(tree)
    return tree


def _offered(tree, name):
    """Whether the refusal of ``name`` as a member's material suggests a library record, and it is then accepted."""
    for member in tree["geometry"]["frame"]["members"].values():
        member["material"] = name
    found = [d for d in refused(tree).diagnostics if d.code == "E-MATERIAL-UNKNOWN"][0]
    for suggestion in found.suggestions:
        again = copy.deepcopy(tree)
        for member in again["geometry"]["frame"]["members"].values():
            member["material"] = suggestion.value
        Document.from_dict(again)
    return [s.value for s in found.suggestions]


@pytest.mark.parametrize("name", ["ti6al4v", "silicon_carbide"])
def test_a_frame_is_offered_every_material_it_takes(name):
    assert f"physmat:{name}" in _offered(_frame(), name.upper())
    assert f"physmat:{name}" in _offered(_frame(name="frame_beam_modes"), name.upper())


def test_a_frame_is_offered_no_material_its_loads_refuse():
    def heated(tree):
        entry = next(iter(tree["physics"].values()))
        member = next(iter(tree["geometry"]["frame"]["members"]))
        entry["member_loads"] = [{"member": member, "temperature_change": "10 K"}]
    assert "physmat:ti6al4v" not in _offered(_frame(heated), "TI6AL4V")
    assert "physmat:copper" in _offered(_frame(heated), "COPPER")
    assert "physmat:brass_c26000" not in _offered(_frame(), "BRASS_C26000")      # no Poisson ratio for a beam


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
    with pytest.raises(physmat.OutOfRange, match="pass strict=False to extrapolate"):       # Python has the switch
        physmat.material("Si").optical.index(0.5)


@pytest.mark.parametrize("value", [SLAB, "thermal_slab.json", None])
def test_run_refuses_what_is_not_a_document(value):
    with pytest.raises(TypeError, match=r"Document\.load\(path\).*Document\.from_dict\(data\)"):
        run(value)
