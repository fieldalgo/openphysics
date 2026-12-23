# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.state_space3d`` documents: the gates E1, E2, E3, E5 and E6 of the registration of 2026-12-23, fixed before the code.

- E1: the kind equals ``reduce_heat_3d`` called directly on the same mesh, every array bit for bit.
- E2: lengths in mm and in m, and inputs and outputs in another order: 1e-9 relative, matched by name.
- E3: a step response against ``thermal.transient3d`` with halved steps: at most 1 % of the range, from a start that is
  steady and from one that is not.
- E5: the saved archives hold the numbers of the run; the FMU starts its inputs at the document's values.
- E6: each refusal with code and path, before any solve.
"""
import copy
import json
import re
import zipfile

import numpy as np
import pytest

from galerkin import state_space3d as engine
from galerkin.state_space_export import load_state_space
from simcase import Document, DocumentError, build_thermal3d_mesh, run
from simcase import thermal_state_space3d as kind
from simcase.examples import EXAMPLES

EXAMPLE = EXAMPLES["state_space_chip_plate"]
ARRAYS = ("decay_rate", "input_matrix", "output_matrix", "output_offset", "initial_state", "checked_frequency",
          "estimated_relative_error", "estimated_relative_error_of_start")


def document(**physics):
    """The example with entries of its physics replaced (None removes one)."""
    out = copy.deepcopy(EXAMPLE)
    for key, value in physics.items():
        if value is None:
            out["physics"]["heat"].pop(key)
        else:
            out["physics"]["heat"][key] = value
    return out


def solve(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.fixture(scope="module")
def example():
    return solve(EXAMPLE)


# ---- E1 -------------------------------------------------------------------------------------------------------------

def same_model(found, wanted):
    assert found.input_names == wanted.input_names and found.output_names == wanted.output_names
    for name in ARRAYS:
        assert np.array_equal(getattr(found, name), getattr(wanted, name)), name


def test_e1_the_kind_equals_the_engine_called_directly(example):
    mesh = build_thermal3d_mesh(copy.deepcopy(EXAMPLE))
    direct = engine.reduce_heat_3d(
        mesh, thermal_conductivity={"plate": 200.0, "chip": 130.0},
        volumetric_heat_capacity={"plate": 2.4e6, "chip": 1.66e6}, initial_temperature=300.0,
        convection={"z1": (10.0, 300.0)}, time_range=(0.1, 1000.0),
        inputs={"power": engine.HeatRateInput(region="chip"),
                "coolant": engine.AmbientTemperatureInput("z0", heat_transfer_coefficient=500.0)},
        outputs={"chip": engine.MeanTemperatureOutput(region="chip"),
                 "corner": engine.PointTemperatureOutput(position=(0.0, 0.0, 0.007))})
    assert example.route == "extrude"
    same_model(example.model, direct)


def test_e1_every_other_kind_of_entry_on_a_meshed_block():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = document(
        prescribed_temperature={"x0": "310 K"}, inward_heat_flux={"y0": "100 W/m^2"}, convection=None,
        heat_source_density={"chip": "1e5 W/m^3"},
        inputs={"flux": {"type": "heat_flux", "boundary": "x1"}, "side": {"type": "heat_rate", "boundary": "y0"},
                "all": {"type": "heat_source"}, "inside": {"type": "heat_source", "region": "chip"}},
        outputs={"lid": {"type": "mean_temperature", "boundary": "lid"},
                 "side": {"type": "temperature", "position": ["10 mm", "0 mm", "2 mm"]}})
    tree["physics"]["heat"]["outputs"]["edge"] = tree["physics"]["heat"]["outputs"].pop("side")
    component = tree["geometry"]["components"]["module"]
    component["features"] = [
        {"name": "plate", "type": "box", "xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 5,
         "material": "aluminium", "region": "plate"},
        {"name": "chip", "type": "box", "xmin": 5, "xmax": 15, "ymin": 5, "ymax": 15, "zmin": 5, "zmax": 7,
         "material": "silicon", "region": "chip"}]
    component["selections"] = {"lid": {"boundary": "chip.z1"}}
    tree["mesh"]["element_size"] = "2.5 mm"
    found = solve(tree)
    built = build_thermal3d_mesh(copy.deepcopy(tree))
    mesh = built.mesh
    top = np.isclose(mesh.nodes[:, 2], 0.007)
    faces = np.array([f for f in mesh.outward_boundary_faces() if top[f].all()])
    assert np.isclose(faces.size / 3 and np.linalg.norm(np.cross(
        mesh.nodes[faces[:, 1]] - mesh.nodes[faces[:, 0]], mesh.nodes[faces[:, 2]] - mesh.nodes[faces[:, 0]]), axis=1).sum() / 2, 1e-4)
    direct = engine.reduce_heat_3d(
        found.mesh, thermal_conductivity={"plate": 200.0, "chip": 130.0},
        volumetric_heat_capacity={"plate": 2.4e6, "chip": 1.66e6}, initial_temperature=300.0,
        prescribed_temperature={int(n): 310.0 for n in np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))},
        heat_source_density={"plate": 0.0, "chip": 1e5}, inward_heat_flux={"y0": 100.0}, time_range=(0.1, 1000.0),
        inputs={"flux": engine.HeatFluxInput("x1"), "side": engine.HeatRateInput(faces="y0"),
                "all": engine.HeatSourceInput(), "inside": engine.HeatSourceInput("chip")},
        outputs={"lid": engine.MeanTemperatureOutput(faces="lid"),
                 "edge": engine.PointTemperatureOutput(position=(0.01, 0.0, 0.002))})
    assert found.route == "meshloom" and np.array_equal(found.mesh.nodes, mesh.nodes)
    assert {tuple(sorted(f)) for f in found.mesh.tagged_faces["lid"].tolist()} == {tuple(sorted(f)) for f in faces.tolist()}
    same_model(found.model, direct)


# ---- E2 -------------------------------------------------------------------------------------------------------------

def by_name(model, frequency):
    """{(output, input): response}, {output: constant part and decay of the start}."""
    table = model.frequency_response(frequency=frequency)
    pairs = {(o, i): table[j, k] for j, o in enumerate(model.output_names) for k, i in enumerate(model.input_names)}
    starts = {o: model.output_offset[j] + model.output_matrix[j] @ (model.initial_state[:, None]
              * np.exp(-model.decay_rate[:, None] * [0.1, 10.0, 1000.0])) for j, o in enumerate(model.output_names)}
    return {**pairs, **starts}


def test_e2_units_and_the_order_of_names_do_not_matter(example):
    metres = document(initial_temperature="300 K")
    component = metres["geometry"]["components"]["module"]
    component["length_unit"] = "m"
    component["domain"] = {"xmin": 0, "xmax": 0.02, "ymin": 0, "ymax": 0.02, "zmin": 0, "zmax": 0.007}
    for layer, thickness in zip(component["features"][0]["layers"], (0.005, 0.002)):
        layer["thickness"] = thickness
    metres["mesh"]["element_size"] = "0.001 m"
    heat = metres["physics"]["heat"]
    heat["outputs"]["corner"]["position"] = ["0 m", "0 m", "0.007 m"]
    heat["inputs"], heat["outputs"] = (dict(reversed(heat[key].items())) for key in ("inputs", "outputs"))
    other = solve(metres).model
    assert other.input_names == ("coolant", "power") and other.output_names == ("corner", "chip")
    frequency = example.model.checked_frequency
    first, second = by_name(example.model, frequency), by_name(other, frequency)
    for key, value in first.items():
        assert np.max(np.abs(second[key] - value) / np.abs(value)) <= 1e-9, key


# ---- E3 -------------------------------------------------------------------------------------------------------------

def coarse(**physics):
    """The example on 2 mm elements, for the time of the full solves."""
    out = document(**physics)
    out["mesh"]["element_size"] = "2 mm"
    return out


def full(steps, initial):
    """Mean temperature of the chip and that of its corner for 10 W in the chip and a coolant of 290 K, by thermal.transient3d."""
    tree = coarse()
    times = [0.0, *np.geomspace(0.1, 1000.0, steps)]
    tree["physics"] = {"heat": {
        "type": "thermal.transient3d", "initial_temperature": initial, "heat_source_density": {"chip": "1.25e7 W/m^3"},
        "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"},
                       "z0": {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "290 K"}}}}
    tree["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    tree["results"] = {"plots": False}
    result = solve(tree)
    mesh = result.mesh
    chip = mesh.regions == mesh.region_names.index("chip")
    volume = mesh.volumes()[chip]
    mean = result.temperature[:, mesh.tets[chip]].mean(axis=2) @ volume / volume.sum()
    corner = np.argmin(np.linalg.norm(mesh.nodes - [0, 0, 0.007], axis=1))
    return np.array(times), np.column_stack([mean, result.temperature[:, corner]])


@pytest.mark.parametrize("initial", [pytest.param("290 K", marks=pytest.mark.slow), "330 K"])
def test_e3_a_step_agrees_with_the_transient_kind(initial):
    # 290 K is the coolant, but the air is at 300 K: both starts decay, the second one far more.
    model = solve(coarse(initial_temperature=initial)).model
    errors = []
    for steps in (50, 99, 197):                                  # each halves the steps on the logarithmic scale
        time, wanted = full(steps, initial)
        with pytest.warns(engine.StateSpaceRangeWarning):         # the first time is 0.1 s after a start that is not steady
            found = model.simulate(time=np.concatenate([[0.0, 0.05], time[1:]]), inputs={"power": 10.0, "coolant": 290.0}).output
        found = np.delete(found, 1, axis=0)
        errors.append(np.max(np.abs(found - wanted)[1:] / np.ptp(wanted, axis=0)))
    print("step", initial, errors)
    assert errors[-1] <= 1e-2
    # The error of the implicit steps of the full solve halves with them, so most of the difference is that.
    assert 1.6 < errors[0] / errors[1] < 2.4 and 1.6 < errors[1] / errors[2] < 2.4


# ---- E5 -------------------------------------------------------------------------------------------------------------

def test_e5_the_files_hold_the_model_of_the_run(example, tmp_path):
    folder = example.save(tmp_path / "result")
    assert sorted(p.name for p in folder.iterdir()) == ["log.txt", "model.json", "state_space.fmu", "state_space.mat",
                                                        "state_space.npz", "summary.json"]
    for name in ("state_space.npz", "state_space.mat"):
        same_model(load_state_space(folder / name), example.model)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    assert summary["model_files"] == ["state_space.npz", "state_space.mat", "state_space.fmu"]
    assert [(r["name"], r["unit"], r["start"]) for r in summary["inputs"]] == [("power", "W", 0.0), ("coolant", "K", 300.0)]
    assert [(r["name"], r["unit"]) for r in summary["outputs"]] == [("chip", "K"), ("corner", "K")]
    assert summary["state_count"] == example.model.order and summary["result_format"] == kind.RESULT_FORMAT
    table = np.array([r["estimated_relative_error"] for r in summary["inputs"]]).T
    assert np.array_equal(table, example.model.estimated_relative_error)
    with zipfile.ZipFile(folder / "state_space.fmu") as unit:
        text = unit.read("modelDescription.xml").decode()
    assert 'modelName="Chip on a plate, state-space model"' in text
    starts = dict(re.findall(r'<Float64 name="(\w+)" valueReference="\d+" causality="input" unit="[^"]*" start="([^"]*)"', text))
    assert starts == {"power": "0.0", "coolant": "300.0"}


def test_only_the_archive_is_written_when_nothing_else_is_asked(tmp_path):
    tree = document()
    tree.pop("results")
    folder = solve(tree).save(tmp_path / "result")
    assert sorted(p.name for p in folder.glob("state_space.*")) == ["state_space.npz"]


def test_a_warning_of_the_document_travels_with_its_reason(tmp_path):
    # Not a gate: every warning of the run goes into the files, here one of the reader.
    tree = document()
    tree["materials"]["silicon"]["thermal_conductivity"] = {"value": "90000 W/(m K)", "accept": {"W-MAGNITUDE": "a made-up heat spreader"}}
    result = solve(tree)
    (note,) = result.model.notes
    assert note.startswith("W-MAGNITUDE: ") and note.endswith("(acknowledged: a made-up heat spreader)")
    folder = result.save(tmp_path / "result")
    assert load_state_space(folder / "state_space.npz").notes == (note,)
    assert json.loads((folder / "summary.json").read_text(encoding="utf-8"))["warnings"] == [note]
    with zipfile.ZipFile(folder / "state_space.fmu") as unit:
        assert "a made-up heat spreader" in unit.read("modelDescription.xml").decode()


@pytest.mark.parametrize("reason", [None, "a reference reading"])
def test_an_output_on_a_fixed_temperature_warns_and_strict_wants_a_reason(reason, tmp_path, capsys):
    from simcase.cli import main
    wall = {"type": "temperature", "position": ["0 mm", "10 mm", "2.5 mm"]}
    tree = coarse(prescribed_temperature={"left": "300 K"}, outputs={"chip": EXAMPLE["physics"]["heat"]["outputs"]["chip"], "wall": wall})
    if reason is not None:
        tree["physics"]["heat"]["accept"] = {"W-NO-EFFECT": reason}
    (tmp_path / "model.json").write_text(json.dumps(tree), encoding="utf-8")
    code = main(["run", str(tmp_path / "model.json"), "--strict", "-o", str(tmp_path / "result")])
    said = capsys.readouterr()
    assert (code == 0) == (reason is not None), said.err
    (note,) = json.loads((tmp_path / "result" / "summary.json").read_text(encoding="utf-8"))["warnings"]
    assert note.startswith("W-NO-EFFECT: output wall: it never changes, because every node it reads has a prescribed temperature")
    assert note.endswith("(acknowledged: a reference reading)") == (reason is not None)


# ---- E6 -------------------------------------------------------------------------------------------------------------

HEAT = "physics.heat"
POWER, COOLANT = EXAMPLE["physics"]["heat"]["inputs"].values()
CHIP, CORNER = EXAMPLE["physics"]["heat"]["outputs"].values()


def inputs(**more):
    return document(inputs={"power": POWER, "coolant": COOLANT, **more})


def outputs(**more):
    return document(outputs={"chip": CHIP, "corner": CORNER, **more})


def changed(section, value):
    out = document()
    out[section] = value
    return out


def table():
    out = document()
    out["materials"]["silicon"]["thermal_conductivity"] = {
        "model": "temperature_table", "temperature": {"unit": "K", "values": [300, 400]},
        "values": {"unit": "W/(m K)", "values": [150, 100]}}
    return out


REFUSED = {
    "unknown input type": (inputs(x={"type": "voltage", "boundary": "z0"}), "E-VALUE-FORM", "inputs.x.type"),
    "prescribed temperature as input": (inputs(x={"type": "prescribed_temperature", "boundary": "z0"}), "E-CONTRACT", "inputs.x.type"),
    "maximum as output": (outputs(x={"type": "maximum_temperature", "region": "chip"}), "E-CONTRACT", "outputs.x.type"),
    "unknown boundary": (inputs(x={"type": "heat_flux", "boundary": "lid"}), "E-SELECTION-UNKNOWN", "inputs.x.boundary"),
    "unknown region": (outputs(x={"type": "mean_temperature", "region": "lid"}), "E-SELECTION-UNKNOWN", "outputs.x.region"),
    "a name twice": (outputs(power=CORNER), "E-CONTRACT", "outputs.power"),
    "a point in a name": (outputs(**{"a.b": CORNER}), "E-CONTRACT", 'outputs.a.b'),
    "the name time": (outputs(time=CORNER), "E-CONTRACT", "outputs.time"),
    "no input": (document(inputs={}), "E-KEY-MISSING", "inputs"),
    "no output": (document(outputs={}), "E-KEY-MISSING", "outputs"),
    "a point outside": (outputs(x={"type": "temperature", "position": ["0 mm", "0 mm", "8 mm"]}), "E-SELECTION-UNKNOWN", "outputs.x.position"),
    "two coordinates": (outputs(x={"type": "temperature", "position": ["0 mm", "0 mm"]}), "E-VALUE-FORM", "outputs.x.position"),
    "no steady temperature": (document(convection=None, inputs={"power": POWER}), "E-CONTRACT", ""),
    "a temperature table": (table(), "E-CONTRACT", "materials.silicon.thermal_conductivity"),
    "radiation": (document(radiation={"z1": {}}), "E-CONTRACT", "radiation"),
    "natural convection": (document(natural_convection={"z1": {}}), "E-CONTRACT", "natural_convection"),
    "a source window": (document(heat_source_window=["0 s", "1 s"]), "E-CONTRACT", "heat_source_window"),
    "time range reversed": (document(time_range=["10 s", "1 s"]), "E-DOMAIN", "time_range"),
    "time range from zero": (document(time_range=["0 s", "1 s"]), "E-DOMAIN", "time_range"),
    "one time": (document(time_range=["1 s"]), "E-VALUE-FORM", "time_range"),
    "51 inputs": (inputs(**{f"x{i}": POWER for i in range(49)}), "E-CONTRACT", "inputs"),
    "201 outputs": (outputs(**{f"x{i}": CORNER for i in range(199)}), "E-CONTRACT", "outputs"),
    "a key of another type": (inputs(x={**POWER, "start": "300 K"}), "E-KEY-UNKNOWN", "inputs.x.start"),
    "no start": (inputs(x={k: v for k, v in COOLANT.items() if k != "start"}), "E-KEY-MISSING", "inputs.x.start"),
    "no heat transfer": (inputs(x={**COOLANT, "heat_transfer_coefficient": "0 W/(m^2 K)"}), "E-DOMAIN",
                         "inputs.x.heat_transfer_coefficient"),
    "boundary and region": (inputs(x={**POWER, "boundary": "z1"}), "E-KEY-MISSING", "inputs.x"),
    "input on a fixed face": (document(prescribed_temperature={"z0": "300 K"}), "E-CONTRACT", "inputs.coolant.boundary"),
    "tolerance": (document(relative_tolerance=1.0), "E-DOMAIN", "relative_tolerance"),
    "fields": (changed("results", {"save_fields": True}), "E-CONTRACT", "results.save_fields"),
    "plots": (changed("results", {"plots": True}), "E-CONTRACT", "results.plots"),
    "a file twice": (changed("results", {"model_files": ["fmu", "fmu"]}), "E-CONTRACT", "results.model_files"),
    "an unknown file": (changed("results", {"model_files": ["ssp"]}), "E-VALUE-FORM", "results.model_files[0]"),
    "a long name": (changed("name", "x" * 101), "E-CONTRACT", "name"),
    "a transient study": (changed("study", {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}), "E-CONTRACT", "study.type"),
}


@pytest.mark.parametrize("case", list(REFUSED))
def test_e6_refusals_name_the_place_before_any_solve(case, monkeypatch):
    from galerkin import _state_space3d
    monkeypatch.setattr(_state_space3d, "factor", lambda matrix: pytest.fail("a matrix was factored"))
    tree, code, place = REFUSED[case]
    with pytest.raises(DocumentError) as error:
        solve(tree)
    found = [(d.code, d.path) for d in error.value.diagnostics] or [(error.value.code, error.value.path)]
    print(case, found, str(error.value)[:200])
    wanted = place if place.partition(".")[0] in ("results", "study", "materials", "name") else f"{HEAT}.{place}".rstrip(".")
    assert len(found) == 1 and found[0][1].replace('["', ".").replace('"]', "").startswith(wanted)
    assert found[0][0] == code


def test_e6_the_size_bound(monkeypatch):
    monkeypatch.setattr(kind, "MAXIMUM_NODES", 100)
    with pytest.raises(DocumentError, match="takes at most 100") as error:
        solve(EXAMPLE)
    assert (error.value.code, error.value.path) == ("E-MESH-COUNT", "mesh.element_size")


def test_e6_two_names_that_share_faces():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = outputs(x={"type": "mean_temperature", "boundary": "bottom_side"})
    component = tree["geometry"]["components"]["module"]
    component["features"].append({"name": "hole", "type": "box", "xmin": 8, "xmax": 12, "ymin": 8, "ymax": 12, "zmin": 5, "zmax": 7,
                                  "material": "silicon", "region": "core"})
    component["selections"] = {"bottom_side": {"boundary": "domain.z0"}}
    tree["mesh"]["element_size"] = "4 mm"
    with pytest.raises(DocumentError, match="z0 and bottom_side share faces") as error:
        solve(tree)
    assert (error.value.code, error.value.path) == ("E-CONTRACT", f"{HEAT}.outputs.x.boundary")
