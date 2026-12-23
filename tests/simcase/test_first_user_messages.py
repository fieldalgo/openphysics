# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Refusals of common first mistakes: what the message suggests must itself be accepted."""

import copy
import json
from pathlib import Path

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


# ----------------------------------------------------------------------------- the kinds added after the first round

def _without_meshloom(example, renamed):
    """A shipped box example as one ``layers`` feature, with its supports renamed: what the page tells a user without
    meshloom to write."""
    doc = copy.deepcopy(examples.EXAMPLES[example])
    component, = doc["geometry"]["components"].values()
    domain = component["domain"]
    material = component["background"]["material"]
    component["background"] = {"material": None}
    component["features"] = [{"name": "stack", "type": "layers", "z0": domain["zmin"], "layers": [
        {"name": "body", "thickness": domain["zmax"] - domain["zmin"], "material": material}]}]
    entry, = doc["physics"].values()
    entry["supports"] = {renamed.get(k, k): v for k, v in entry["supports"].items()}
    return doc


@pytest.mark.parametrize("example, size, summary_key, array", [
    ("random_vibration_cantilever", "4 mm", "largest_rms_stress_by_component", "rms_stress"),
    ("response_spectrum_cantilever", "25 mm", "peak_stress_by_component", "stress")])
def test_the_modal_kinds_report_their_stress_and_run_as_layers(example, size, summary_key, array):
    doc = _without_meshloom(example, {"x0": "left"})
    doc["mesh"]["element_size"] = size
    result = run(Document.from_dict(doc), verbose=False)
    assert result.route == "extrude"
    stress = result.arrays()[array]
    shown = result.summary()[summary_key]
    assert list(shown) == ["xx", "yy", "zz", "yz", "xz", "xy"]
    for name, entry in shown.items():
        i, j = ("xyz".index(c) for c in name)
        assert entry["value"] == {"value": float(stress[:, i, j].max()), "unit": "Pa"}
        assert stress[entry["tetrahedron"], i, j] == entry["value"]["value"]
        centroid = result.mesh.nodes[result.mesh.tets[entry["tetrahedron"]]].mean(axis=0)
        assert entry["centroid"]["values"] == [float(v) for v in centroid]
    assert any("stress by component: xx " in line for line in result.log)


@pytest.mark.parametrize("ratio", [1, 2, {"values": [0.02, 0.02, 0.02, 0.02, 0.02, 5]}])
def test_a_damping_ratio_in_percent_is_refused(ratio):
    doc = copy.deepcopy(examples.EXAMPLES["random_vibration_cantilever"])
    doc["physics"]["shaker"]["modal_damping_ratio"] = ratio
    with pytest.raises(DocumentError, match="write 2 % as 0.02.*For 1 or more, give the Rayleigh") as err:
        Document.from_dict(doc)
    assert err.value.path == "physics.shaker.modal_damping_ratio" and err.value.code == "E-DOMAIN"


def test_a_direction_asks_for_numbers():
    doc = copy.deepcopy(examples.EXAMPLES["random_vibration_cantilever"])
    doc["physics"]["shaker"]["excitation_direction"] = "z"
    with pytest.raises(DocumentError, match="a list of at most 3 numbers"):
        Document.from_dict(doc)


@pytest.mark.parametrize("radius, warned", [("1 mm", True), ("2 mm", True), ("8 mm", False)])
def test_a_filter_that_reaches_no_neighbour_is_warned_about(radius, warned):
    doc = copy.deepcopy(examples.EXAMPLES["topology_cantilever2d"])
    doc["physics"]["design"].update(filter_radius=radius, iteration_limit=1)
    result = run(Document.from_dict(doc), verbose=False)
    found = [d for d in result.doc.diagnostics if d.code == "W-FILTER-RADIUS"]
    assert [d.path for d in found] == ["physics.design.filter_radius"] * warned
    assert ("W-FILTER-RADIUS" in "\n".join(result.log)) == warned


@pytest.mark.parametrize("limit, tolerance, reason, warned", [
    (3, 0.01, "iteration_limit", True), (0, 0.01, "iteration_limit", False), (300, 0.15, "converged", False)])
def test_an_optimization_that_stops_at_its_limit_is_warned_about(limit, tolerance, reason, warned):
    doc = copy.deepcopy(examples.EXAMPLES["topology_cantilever2d"])
    doc["physics"]["design"].update(iteration_limit=limit, relative_tolerance=tolerance)
    result = run(Document.from_dict(doc), verbose=False)
    assert result.reason == reason
    found = [d for d in result.doc.diagnostics if d.code == "W-ITERATION-LIMIT"]
    assert [d.path for d in found] == ["physics.design.iteration_limit"] * warned
    assert ("W-ITERATION-LIMIT" in "\n".join(result.log)) == warned
    assert ("W-ITERATION-LIMIT" in [d["code"] for d in result.summary()["diagnostics"]]) == warned
    if warned:
        assert f"limit of {limit} update(s)" in found[0].message
        assert f"by {result.relative_update[-1]:.2g}, and relative_tolerance is 0.01" in found[0].message


@pytest.mark.parametrize("limit, warned", [(1, True), (0, False)])
def test_a_3d_optimization_too(limit, warned):
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "topology_cantilever3d.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["physics"]["design"].update(iteration_limit=limit, filter_radius="0.5 m")
    doc["mesh"]["element_size"] = "0.25 m"
    result = run(Document.from_dict(doc), verbose=False)
    assert [d.path for d in result.doc.diagnostics if d.code == "W-ITERATION-LIMIT"] \
        == ["physics.design.iteration_limit"] * warned


@pytest.mark.parametrize("radius, warned", [("0.05 m", True), ("0.15 m", False)])
def test_the_3d_filter_too(radius, warned):
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "topology_cantilever3d.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    entry, = doc["physics"].values()
    entry.update(filter_radius=radius, iteration_limit=0)
    if warned:
        doc["mesh"]["element_size"] = "0.25 m"
    result = run(Document.from_dict(doc), verbose=False)
    assert [d.code for d in result.doc.diagnostics if d.code == "W-FILTER-RADIUS"] == ["W-FILTER-RADIUS"] * warned
