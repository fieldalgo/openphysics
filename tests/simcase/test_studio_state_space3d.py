# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's "Reduced model" run, server side: ``thermal.state_space3d`` and ``mechanics.state_space3d`` through
``POST /api/model3d/run``. Gates T1-T6 of the registration of 2026-12-23, with the coordinator's additions, fixed before
the code. The page has its own (T6 on the page, T7-T9).

- T1: both shipped examples: the model and the files equal ``simcase.run``'s: arrays bit for bit, npz and fmu byte for byte.
- T2: every curve against the model called directly: 1e-12 relative, inside the range of the model, with its units.
- T3: the field of each input against a solve of the full kind: 1e-6 of its largest value.
- T4: every refusal of the documents' tests: the same code and path from the check, and no child started.
- T5: Cancel ends the child within 2 s, also inside a factorization; nothing is kept and the next run works.
- T6: a warning, acknowledged or not, is in the values, and as text in each of the three files read back.
"""
import base64
import copy
import io
import json
import os
import re
import time
import warnings
import zipfile

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

import studio_state_space3d_child as marked  # noqa: E402
import test_mechanics_state_space3d as mechanics  # noqa: E402
import test_thermal_state_space3d as thermal  # noqa: E402
from galerkin.state_space_export import load_state_space  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.examples import EXAMPLES  # noqa: E402
from simcase.studio import app, model3d_api, state_space3d_runs as kind  # noqa: E402

NAMES = ("state_space_chip_plate", "state_space_arm")
WAIT = 120.0


def clear():
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.fixture
def client():
    yield TestClient(app)
    clear()


def coarse(tree):
    out = copy.deepcopy(tree)
    out["mesh"]["element_size"] = {"state_space_chip_plate": "2 mm", "state_space_arm": "5 mm"}.get(
        next((n for n in NAMES if EXAMPLES[n]["name"] == tree["name"]), None), tree["mesh"]["element_size"])
    return out


def finish(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc, "confirmed": True})
    assert reply.status_code == 200, reply.text
    start, place = time.monotonic(), f"/api/model3d/runs/{reply.json()['run']}"
    while (status := client.get(place).json())["status"] == "running":
        assert time.monotonic() - start < WAIT, status
        time.sleep(0.03)
    return place, status


@pytest.fixture(scope="module", params=NAMES)
def pair(request):
    """(client, address of the finished run, its values, the same document through ``simcase.run``)."""
    client, doc = TestClient(app), coarse(EXAMPLES[request.param])
    place, status = finish(client, doc)
    assert status["status"] == "done", status
    assert status["solve_estimate"]["confirm"] is False and status["solve_estimate"]["size"] > 0
    yield client, place, client.get(f"{place}/values").json(), run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    clear()


# ---- T1 -------------------------------------------------------------------------------------------------------------

def test_t1_the_model_and_its_files_are_those_of_simcase(pair, tmp_path):
    client, place, values, direct = pair
    folder = direct.save(tmp_path / "result")
    for name in kind.MODEL_FILES:
        reply = client.get(f"{place}/export/{name}")
        assert reply.status_code == 200 and reply.headers["content-disposition"].endswith(f'-{name}"')
        (tmp_path / name).write_bytes(reply.content)
        if not name.endswith(".mat"):
            assert reply.content == (folder / name).read_bytes(), name
        else:                                                         # its header holds the time of writing
            (mechanics if hasattr(direct.model, "natural_frequency") else thermal).same_model(load_state_space(tmp_path / name), direct.model)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    for key in ("state_count", "inputs", "outputs", "largest_estimated_relative_error", "warnings", "checked_frequency"):
        assert values[key] == summary[key], key
    assert values["model_files"] == list(kind.MODEL_FILES)


# ---- T2 -------------------------------------------------------------------------------------------------------------

def test_t2_every_curve_is_the_model_s_own_inside_its_range(pair):
    client, place, values, direct = pair
    model = direct.model
    for o, output in enumerate(model.output_names):
        for i, entry in enumerate(model.input_names):
            curve = client.get(f"{place}/curve", params={"output": o + 1, "input": i + 1}).json()
            assert (curve["output"], curve["input"]) == (output, entry)
            at = np.array(curve["at"]["values"])
            assert np.all(np.diff(at) > 0)
            unit = model.input_units[i]
            unit = f"{model.output_units[o]}/" + (f"({unit})" if re.search(r"[/*]", unit) else unit)
            if curve["response"] == "step":
                assert curve["at"]["unit"] == "s" and curve["change"]["unit"] == unit
                assert (at[0], at[-1]) == model.time_range
                rest = dict.fromkeys(model.input_names, 0.0)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    one, none = (model.simulate(time=np.append(0, at), inputs={**rest, entry: u}, hold=True).output[1:, o] for u in (1e3, 0.0))
                # The start is far larger than the answer to one unit, so the check takes a thousand units and the scale of what it subtracts.
                scale = np.abs(none).max() + np.abs(one).max()
                assert np.abs(np.array(curve["change"]["values"]) * 1e3 - (one - none)).max() <= 1e-12 * scale
                assert curve["change"]["values"][-1] == pytest.approx(
                    float((model.output_matrix[o] / model.decay_rate) @ model.input_matrix[:, i]), rel=1e-3)
            else:
                assert curve["at"]["unit"] == "Hz" and curve["magnitude"]["unit"] == unit and curve["phase"]["unit"] == "deg"
                assert at[-1] == model.frequency_limit and at[0] > 0
                natural = model.natural_frequency[model.natural_frequency <= model.frequency_limit]
                assert np.all(np.isin(natural, at))
                found = np.array(curve["magnitude"]["values"]) * np.exp(1j * np.radians(curve["phase"]["values"]))
                wanted = model.frequency_response(frequency=at)[o, i]
                assert np.all(np.abs(found - wanted) <= 1e-12 * np.abs(wanted).max())
    count = len(model.output_names)
    for wrong in ({"output": count + 1}, {"output": 0}, {"input": "x"}):
        assert client.get(f"{place}/curve", params=wrong).status_code == 400


# ---- the record -----------------------------------------------------------------------------------------------------

def test_the_record_keeps_the_values_the_fields_and_the_curves_but_not_the_model(pair):
    client, place, values, direct = pair
    record = client.get(f"{place}/record").json()
    assert record["result"] == kind.RECORD and record["values"] == values
    inputs, outputs = len(direct.model.input_names), len(direct.model.output_names)
    fields = np.frombuffer(base64.b64decode(record["surface"]["input_fields"]), dtype="<f4").reshape(inputs, -1)
    assert np.array_equal(fields[-1], surface(client, place, inputs)[0].astype("f4"))
    assert record["surface"]["input_field_max"]["values"][-1] == pytest.approx(float(fields[-1].max()), rel=1e-6)
    assert len(record["surface"]["curves"]) == inputs * outputs
    assert record["surface"]["curves"][1] == {k: v for k, v in client.get(f"{place}/curve", params={"output": 1, "input": 2}).json().items() if k not in ("ok", "run")}
    assert "input_matrix" not in json.dumps(record)


# ---- T1 and T2 without the shared runs ------------------------------------------------------------------------------

def test_t1_a_file_the_document_does_not_ask_for_is_the_one_it_would_have_written(client, tmp_path):
    doc = coarse(EXAMPLES["state_space_chip_plate"])
    folder = run(Document.from_dict(copy.deepcopy(doc)), verbose=False).save(tmp_path / "result")
    doc["results"] = {"model_files": ["npz"]}
    place, status = finish(client, doc)
    assert status["status"] == "done", status
    for name in ("state_space.npz", "state_space.fmu"):               # the FMU holds the starts and the name
        assert client.get(f"{place}/export/{name}").content == (folder / name).read_bytes(), name


def test_t2_without_damping_the_curve_has_no_infinite_point():
    model = mechanics.solve(mechanics.document(modal_damping_ratio=None)).model
    at = kind.axis_points(model)
    assert not np.any(np.isin(at, model.natural_frequency)) and np.all(np.isfinite(kind.curves(model, [(0, 0)])))


# ---- T3 -------------------------------------------------------------------------------------------------------------

def surface(client, place, entry):
    """(values, places in m) of the field of an input at the surface nodes, and the answer."""
    answer = client.get(f"{place}/surface", params={"mode": entry}).json()
    assert answer["ok"], answer
    decode = lambda key: np.frombuffer(base64.b64decode(answer[key]), dtype="<f4").astype(float)  # noqa: E731
    return decode("values"), decode("positions").reshape(-1, 3) + answer["origin_m"], answer


def test_t3_the_field_of_an_input_is_the_steady_answer_of_the_full_kind(client):
    # Heat: 1 W in the chip, and the coolant 1 K warmer, as differences of thermal.steady3d solves.
    doc = coarse(EXAMPLES["state_space_chip_plate"])
    place, status = finish(client, doc)
    assert status["status"] == "done", status

    def steady(power, coolant):
        tree = copy.deepcopy(doc)
        tree["physics"] = {"heat": {"type": "thermal.steady3d", "heat_source_density": {"chip": f"{power / 8e-7!r} W/m^3"}, "convection": {
            "z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"},
            "z0": {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": f"{coolant} K"}}}}
        tree["results"] = {"plots": False}
        return run(Document.from_dict(tree), verbose=False)

    base = steady(0.0, 300.0)
    for entry, other, factor in ((1, steady(100.0, 300.0), 100.0), (2, steady(0.0, 350.0), 50.0)):
        values, places, answer = surface(client, place, entry)
        assert answer["field"] == "temperature_change" and answer["maximum"]["unit"] == "K"
        wanted = (np.asarray(other.temperature) - base.temperature) / factor
        near = np.array([np.argmin(np.linalg.norm(other.mesh.nodes - x, axis=1)) for x in places])
        assert np.abs(values - wanted[near]).max() <= 1e-6 * np.abs(wanted).max()
        probe = client.post(f"{place}/probe", json={"point": [10, 10, 7], "mode": entry}).json()
        middle = np.argmin(np.linalg.norm(other.mesh.nodes - [0.01, 0.01, 0.007], axis=1))
        assert probe["temperature_change"]["value"] == pytest.approx(wanted[middle], rel=1e-6)
    text = client.get(f"{place}/export/surface.csv", params={"mode": 2}).text
    assert "# input: coolant (steady answer to 1 K)" in text and "temperature_change_K" in text

    # Structure: a pressure on the arm without an interface, against mechanics.elasticity3d on the same linear mesh.
    doc = mechanics.document(interfaces=None, element_order=1, frequency_limit="500 Hz")
    place, status = finish(client, doc)
    assert status["status"] == "done", status
    values, places, answer = surface(client, place, 1)
    assert answer["field"] == "displacement_magnitude" and answer["maximum"]["unit"] == "m"
    tree = copy.deepcopy(doc)
    tree["physics"] = {"arm": {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"}, "traction": {"z1": ["0 Pa", "0 Pa", "-1 kPa"]}}}
    tree["results"] = {"plots": False}
    full = run(Document.from_dict(tree), verbose=False)
    wanted = np.linalg.norm(full.displacement, axis=1) / 1e3
    near = np.array([np.argmin(np.linalg.norm(full.mesh.nodes - x, axis=1)) for x in places])
    assert np.abs(values - wanted[near]).max() <= 1e-6 * wanted.max()


def test_t3_a_free_body_shows_its_lowest_elastic_mode(client):
    doc = mechanics.document(supports={}, interfaces={"a": {"boundary": "left"}, "b": {"boundary": "right"}})
    place, status = finish(client, doc)
    values = client.get(f"{place}/values").json()
    assert values["view"] == {"field": "mode_shape_magnitude", "unit": "relative", "per_input": False}
    one, two = surface(client, place, 1)[0], surface(client, place, 7)[0]
    assert np.array_equal(one, two) and one.max() <= 1 and one.max() > 0.9
    # The first bending mode of a free beam: both ends and the middle move, two lines at 22 % from the ends do not.
    values, places, _ = surface(client, place, 1)
    along = lambda x: values[np.isclose(places[:, 0], x, atol=2e-3)].mean()  # noqa: E731
    assert along(0.0) > 0.9 and along(0.1) > 0.9 and 0.4 < along(0.05) < 0.8 and values[np.abs(places[:, 0] - 0.0224) < 3e-3].max() < 0.2
    refused = client.get(f"{place}/surface", params={"field": "displacement_magnitude"})
    assert refused.status_code == 400 and "this run has mode_shape_magnitude" in refused.json()["detail"]


# ---- T4 -------------------------------------------------------------------------------------------------------------

#: refusals that need the mesh: found on the kept mesh, before the child
ON_THE_MESH = {"a point outside", "interface beside a support", "interfaces that share nodes", "too few supports"}


@pytest.mark.parametrize("source", [thermal, mechanics], ids=["heat", "structure"])
def test_t4_every_refusal_keeps_its_code_and_path_and_starts_no_child(client, source):
    for case, (tree, code, place) in source.REFUSED.items():
        model3d_api.jobs.kept.clear()
        before = model3d_api.runs.solve_processes_started, model3d_api.jobs.processes_started
        checked = client.post("/api/model3d/check", json={"doc": tree}).json()
        wanted = place if place.partition(".")[0] in ("results", "study", "materials", "name") else f"physics.{'heat' if source is thermal else 'arm'}.{place}"
        if case in ON_THE_MESH:
            assert checked["run"]["ok"], (case, checked["run"])
            answer, status = finish(client, tree)
            found = status["error"]
            assert status["status"] == "error" and model3d_api.runs.solve_processes_started == before[0], case
            # The mesh is kept now, so the check says it too.
            checked = client.post("/api/model3d/check", json={"doc": tree}).json()["run"]
            assert (checked["ok"], checked["code"], checked["path"]) == (False, found["code"], found["path"]), case
        else:
            found = checked["run"] if "run" in checked else checked
            assert not found["ok"], case
            reply = client.post("/api/model3d/run", json={"doc": tree})
            assert reply.status_code == 400, case
            assert (model3d_api.runs.solve_processes_started, model3d_api.jobs.processes_started) == before, case
        assert found["code"] == code, (case, found)
        assert found["path"].replace('["', ".").replace('"]', "").startswith(wanted.rstrip(".")), (case, found)


def test_t4_a_refusal_found_while_computing_keeps_its_code_and_path(client):
    tree = mechanics.document(interfaces=None, element_order=1, frequency_limit="5 MHz")
    tree["mesh"]["element_size"] = "10 mm"
    _, status = finish(client, tree)
    assert (status["status"], status["error"]["code"], status["error"]["path"]) == ("error", "E-DOMAIN", "physics.arm.frequency_limit")
    assert "needs more than 200 modes; 200 serve up to" in status["error"]["message"]


def test_t4_the_size_bound_is_checked_on_the_mesh(client, monkeypatch):
    from simcase import mechanics_state_space3d
    monkeypatch.setattr(mechanics_state_space3d, "MAXIMUM_UNKNOWNS", 6000)
    before = model3d_api.runs.solve_processes_started
    _, status = finish(client, mechanics.document())
    assert (status["error"]["code"], status["error"]["path"]) == ("E-MESH-COUNT", "mesh.element_size")
    assert model3d_api.runs.solve_processes_started == before


def test_a_long_run_asks_once(client):
    # Not a gate: a cube near the bound says how long it may take, and starts no child.
    doc = coarse(EXAMPLES["state_space_chip_plate"])
    doc["mesh"]["element_size"] = "0.6 mm"
    before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": doc}).json()
    while (status := client.get(f"/api/model3d/runs/{reply['run']}").json())["status"] == "running":
        time.sleep(0.05)
    assert status["status"] == "confirm" and status["solve_estimate"]["seconds_high"] > 120
    assert model3d_api.runs.solve_processes_started == before


# ---- T5 -------------------------------------------------------------------------------------------------------------

def test_t5_cancel_ends_the_child_inside_a_factorization(client, monkeypatch, tmp_path):
    # A block whose factorizations take seconds. The child writes a file before each and removes it after.
    mark = tmp_path / "factoring"
    monkeypatch.setenv(marked.MARK, str(mark))
    monkeypatch.setattr(kind, "child", marked.child)
    doc = coarse(EXAMPLES["state_space_chip_plate"])
    component = doc["geometry"]["components"]["module"]
    component["domain"]["zmax"] = 20
    component["features"][0]["layers"][0]["thickness"] = 10
    component["features"][0]["layers"][1]["thickness"] = 10
    doc["physics"]["heat"]["outputs"]["corner"]["position"] = ["0 mm", "0 mm", "20 mm"]
    doc["mesh"]["element_size"] = "0.84 mm"
    place = f"/api/model3d/runs/{client.post('/api/model3d/run', json={'doc': doc, 'confirmed': True}).json()['run']}"
    held = model3d_api.runs.runs[place.rsplit("/", 1)[1]]
    start = time.monotonic()
    while not mark.exists():
        assert time.monotonic() - start < WAIT and held.status == "running", held.error
        time.sleep(0.05)
    time.sleep(0.3)
    process, folder = held.solve_process, held.solve_dir
    assert process.is_alive() and held.status == "running" and mark.read_text(encoding="utf-8") == str(process.pid)
    begin = time.monotonic()
    answer = client.post(f"{place}/cancel").json()
    spent = time.monotonic() - begin
    print("cancelled in", spent)
    assert answer["cancelled"] and answer["solve"]["exited"] and not process.is_alive() and spent <= 2.0
    assert mark.exists()                                         # it ended inside the factorization
    assert client.get(f"{place}/values").status_code == 409
    assert held.result is None
    start = time.monotonic()
    while os.path.exists(folder):
        assert time.monotonic() - start < 2.0
        time.sleep(0.02)
    monkeypatch.undo()
    assert finish(client, coarse(EXAMPLES["state_space_arm"]))[1]["status"] == "done"


# ---- T6 -------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("reason", [None, "a sketch, 스케치"])
def test_t6_a_warning_is_in_the_values_and_in_every_file(client, reason, tmp_path):
    doc = mechanics.document(element_order=1, **({} if reason is None else {"accept": {"W-P1-LOCKING": reason}}))
    doc["results"] = {"model_files": ["npz"]}                       # the downloads do not depend on the document's list
    place, status = finish(client, doc)
    assert status["status"] == "done", status
    (note,) = client.get(f"{place}/values").json()["warnings"]
    assert note.startswith("W-P1-LOCKING: ") and note.endswith(f"(acknowledged: {reason})") == (reason is not None)
    for name in ("state_space.npz", "state_space.mat"):
        (tmp_path / name).write_bytes(client.get(f"{place}/export/{name}").content)
        assert load_state_space(tmp_path / name).notes == (note,)
    from xml.etree import ElementTree
    with zipfile.ZipFile(io.BytesIO(client.get(f"{place}/export/state_space.fmu").content)) as unit:
        assert note in ElementTree.fromstring(unit.read("modelDescription.xml")).get("description")
