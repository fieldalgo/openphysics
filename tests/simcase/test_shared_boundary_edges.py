# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A side and a selection on the same edges, both given data: refused by both names. A load was applied twice, other data were dropped."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError, examples, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def strip(entry, material, time):
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.125, "ymin": 0, "ymax": 1},
                "background": {"material": "m"}}}},
            "materials": {"m": {"source": "test", "permeability": "1e-13 m^2", "dynamic_viscosity": "0.001 Pa s", "storage_coefficient": "2e-8 1/Pa",
                                **material}},
            "physics": {"p": entry}, "mesh": {"element_size": "0.05 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": time}}, "results": {"save_fields": False, "plots": False}}


def named(name):
    path = EXAMPLES / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else copy.deepcopy(examples.EXAMPLES[name])


CASES = {
    "flow.darcy_transient2d": (lambda: strip({
        "type": "flow.darcy_transient2d", "initial_pore_pressure": "10 kPa", "prescribed_pore_pressure": {"top": "0 Pa"},
        "inward_volumetric_flux": {"bottom": "1e-9 m/s"}}, {}, [0, 1]), "inward_volumetric_flux", "bottom"),
    "mechanics.poroelasticity2d": (lambda: strip({
        "type": "mechanics.poroelasticity2d", "prescribed_displacement": {"bottom": {"x": "0 m", "y": "0 m"}},
        "prescribed_pore_pressure": {"top": "0 Pa"}, "traction": {"top": {"x": "0 Pa", "y": "-10 kPa"}}},
        {"youngs_modulus": "10 MPa", "poisson_ratio": 0.25, "biot_coefficient": 1}, [0, 2.5]), "traction", "top"),
    "flow.stokes2d": (lambda: named("flow_channel_post"), "traction", "right"),
    "flow.transient_navier_stokes2d": (lambda: named("transient_channel_startup"), "traction", "left"),
    "thermal.conjugate2d": (lambda: named("conjugate_chip_channel"), "flow.traction", "right"),
    "electrochemistry.secondary2d": (lambda: named("electrochemistry_secondary_cell"), "electrodes", "left")}


def with_selection(d, side, kind):
    """(document, its physics entry of that kind) with a selection ``again`` equal to ``side``."""
    component = next(iter(d["geometry"]["components"].values()))
    component.setdefault("selections", {})["again"] = {"boundary": side}
    return d, next(e for e in d["physics"].values() if e["type"] == kind)


FLOWS = {"flow.stokes2d": ("flow_channel_post", "left"), "flow.navier_stokes2d": ("flow_lid_cavity", "top"),
         "flow.transient_navier_stokes2d": ("transient_channel_startup", "bottom"), "thermal.conjugate2d": ("conjugate_chip_channel", "left"),
         "buoyant": ("buoyant_cavity", "left"), "fsi.steady2d": ("fsi_flap_steady", "left")}


def flow_case(kind):
    name, side = FLOWS[kind]
    d = named(name)
    d, entry = with_selection(d, side, next(e["type"] for e in d["physics"].values()))
    return d, entry.get("flow", entry)["prescribed_velocity"], entry.get("flow", entry), side


@pytest.mark.parametrize("kind", FLOWS)
def test_two_different_velocities_on_the_same_edges(kind):
    """The first name used to win without a word."""
    d, held, _entry, side = flow_case(kind)
    held["again"] = ["0.123 m/s", "0 m/s"]
    with pytest.raises(DocumentError, match=f"'again'.*{side}") as said:
        run(Document.from_dict(d), verbose=False)
    assert "different values" in str(said.value) or kind == "buoyant"                       # which takes no two names on one edge at all


@pytest.mark.parametrize("kind", ["flow.stokes2d", "flow.transient_navier_stokes2d"])
def test_equal_velocities_on_the_same_edges_are_one(kind):
    d, held, _entry, side = flow_case(kind)
    held["again"] = copy.deepcopy(held[side])
    run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("kind", [k for k in FLOWS if not k.startswith("fsi")])                     # which has no traction
def test_a_traction_on_edges_of_prescribed_velocity(kind):
    d, _held, entry, side = flow_case(kind)
    entry.setdefault("traction", {})["again"] = ["1 Pa", "0 Pa"]
    with pytest.raises(DocumentError, match=f"'again'.*{side}"):
        run(Document.from_dict(d), verbose=False)


def test_an_electrode_on_edges_of_prescribed_potential():
    d, entry = with_selection(named("electrochemistry_secondary_cell"), "left", "electrochemistry.secondary2d")
    entry["prescribed_electric_potential"]["again"] = "0 V"
    with pytest.raises(DocumentError, match="electrodes tag 'left' and prescribed_electric_potential tag 'again'.*no effect"):
        run(Document.from_dict(d), verbose=False)
    d, entry = with_selection(named("electrochemistry_binary_layer"), "left", "electrochemistry.tertiary2d")
    entry["bulk"]["again"] = copy.deepcopy(entry["bulk"]["right"])
    with pytest.raises(DocumentError, match="electrodes tag 'left' and bulk with an electric_potential tag 'again'.*no effect"):
        run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("kind", CASES)
def test_the_same_load_under_a_side_and_an_equal_selection(kind):
    make, key, side = CASES[kind]
    d = make()
    d, entry = with_selection(d, side, kind)
    for part in key.split("."):
        entry = entry[part]
    entry["again"] = copy.deepcopy(entry[side])
    with pytest.raises(DocumentError, match=f"tags '{side}' and 'again' share [0-9]+ mesh edges.*applied twice"):
        run(Document.from_dict(d), verbose=False)
    del entry[side]                                                                        # the selection alone stands for the side
    run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("key, value", [("inward_heat_flux", "500 W/m^2"),
                                        ("convection", {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "350 K"})])
def test_a_heat_load_of_the_conjugate_kind(key, value):
    """Under two names it was applied twice, on edges of prescribed temperature it was dropped."""
    d, entry = with_selection(named("conjugate_chip_channel"), "bottom", "thermal.conjugate2d")
    entry[key] = {"bottom": value, "again": value}
    with pytest.raises(DocumentError, match=f"{key}: tags 'bottom' and 'again' share [0-9]+ mesh edges.*applied twice"):
        run(Document.from_dict(d), verbose=False)
    d, entry = with_selection(named("conjugate_chip_channel"), "left", "thermal.conjugate2d")
    entry[key] = {"again": value}
    with pytest.raises(DocumentError, match=f"{key} tag 'again' and prescribed_temperature tag 'left' share.*no effect"):
        run(Document.from_dict(d), verbose=False)


def test_two_names_for_one_current_collector():
    """The current was split between them."""
    d, entry = with_selection(named("electrochemistry_porous_transient"), "right", "electrochemistry.tertiary2d")
    entry["prescribed_electrode_potential"]["again"] = "-50 mV"
    with pytest.raises(DocumentError, match="prescribed_electrode_potential: tags 'right' and 'again' share.*split"):
        run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("name, key, value, support", [
    ("explicit_sphere_indentation", "traction", ["1 kPa", "0 Pa", "0 Pa"], "bottom"),
    ("explicit_sphere_indentation", "traction", {"value": ["0 Pa", "0 Pa", "1 kPa"], "factor": {"waveform": "sine", "frequency": "1 kHz", "amplitude": 1}}, "bottom"),
    ("vibroacoustic_plate_cavity", "gauge_pressure", "1 kPa", "left")])
def test_a_load_on_a_held_component_in_3d(name, key, value, support):
    """The other mechanical kinds refused it; these two ran as if it were not there."""
    d = named(name)
    (_label, entry), = d["physics"].items()
    side = next(s for s in entry["supports"] if s in (support, "z0", "x0", "left"))
    entry[key] = {**entry.get(key, {}), side: value}
    with pytest.raises(DocumentError, match=f"{key}.{side}: loads the . component of a face whose . displacement support '{side}' holds"):
        run(Document.from_dict(d), verbose=False)


def test_two_different_vector_potentials_on_the_same_edges():
    d, entry = with_selection(named("em_magnetostatics_busbar_pair"), "left", "em.magnetostatics2d")
    held = entry["prescribed_magnetic_vector_potential"]
    held["again"] = held["left"]
    run(Document.from_dict(d), verbose=False)
    held["again"] = "1 Wb/m"
    with pytest.raises(DocumentError, match="'again' and 'left' share [0-9]+ edge.*different values"):
        run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("kind, key, side, words", [
    ("flow.darcy_transient2d", "prescribed_pore_pressure", "top", "prescribed_pore_pressure: tags 'top' and 'again'.*reported flow would be split"),
    ("mechanics.poroelasticity2d", "prescribed_displacement", "bottom", "prescribed_displacement component 0: tags 'bottom' and 'again'.*reaction force")])
def test_one_condition_under_two_names_in_porous_flow(kind, key, side, words):
    d, entry = with_selection(CASES[kind][0](), side, kind)
    entry[key]["again"] = copy.deepcopy(entry[key][side])
    with pytest.raises(DocumentError, match=words):
        run(Document.from_dict(d), verbose=False)
