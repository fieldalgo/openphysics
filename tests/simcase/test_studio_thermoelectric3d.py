# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of thermoelectric documents, through the server's routes.

Checks registered before the code: S1 the values are the command line's summary, bit for bit; S2 the surface, the
cut and the probe answer the solved arrays, on both sides of a contact; S3 a contact's two sides keep their jump and
no vertex mixes them; S6 a duplicate key is refused; S7 Cancel ends the solve; S8 (the server's part) every
diagnostic of the run is in the values; S9 the engine's refusals, with code and path; S12 (the server's part) the
record. The solved values themselves are checked in test_thermoelectric3d_documents.py.
"""
import base64
import copy
import csv
import io
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import Document, run as command_line  # noqa: E402
from simcase.studio import heat3d_runs, server  # noqa: E402
from test_thermoelectric3d_documents import CASES, PAIR, TWO, changed, document, three_blocks  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2]/"examples"/"simcase"
DOCUMENTS = {**{name: json.loads((EXAMPLES/f"thermoelectric_{name}.json").read_text(encoding="utf-8"))
                for name in ("couple_cooler", "generator_leg", "pulse_cooling", "contact_cooling")},
             "convection and flux": CASES["voltage, convection, heat flux"], "transient contact": CASES["transient, contact"],
             "three contacts": three_blocks({"side": ["a", "b"], "under": ["a", "c"]})}
API = "/api/model3d/"


@pytest.fixture(scope="module")
def client():
    return TestClient(server.app, raise_server_exceptions=False)


def wait(client, run, until=lambda s: s["status"] != "running", seconds=100):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        status = client.get(f"{API}runs/{run}").json()
        if until(status):
            return status
        time.sleep(.01)
    raise AssertionError(status)


def solve(client, doc):
    reply = client.post(f"{API}run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"], wait(client, reply.json()["run"])


@pytest.fixture(scope="module")
def solved(client):
    """``name -> (run id, the same document's command-line result)``, each solved once."""
    kept = {}

    def of(name):
        if name not in kept:
            run, status = solve(client, DOCUMENTS[name])
            assert status["status"] == "done", status
            kept[name] = run, command_line(Document.from_dict(copy.deepcopy(DOCUMENTS[name])), verbose=False)
        return kept[name]
    return of


def answer(client, run, what, **query):
    reply = client.get(f"{API}runs/{run}/{what}", params=query)
    assert reply.status_code == 200, reply.text
    return reply.json()


def unpack(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


@pytest.mark.parametrize("name", DOCUMENTS)
def test_s1_s8_values_are_the_command_lines(client, solved, name):
    run, result = solved(name)
    values = answer(client, run, "values")
    summary = json.loads(json.dumps(result.summary(), default=float))
    summary.pop("timing")
    mesh = summary.pop("mesh")
    for key, want in summary.items():
        assert values[key] == want, key
    assert {k: values["mesh"][k] for k in mesh} == mesh
    assert len(values["diagnostics"]) == len(result.doc.diagnostics) > 0
    if np.ndim(result.temperature) == 1:
        for key, node in (("temperature_min", np.argmin(result.temperature)), ("temperature_max", np.argmax(result.temperature))):
            assert values[key]["value"] == result.temperature[node]
            assert values[key]["position_m"] == result.mesh.nodes[node].tolist()


def shown(client, run, **query):
    """(positions in metres, values, triangles, region name of each triangle, faces) of a surface answer."""
    s = answer(client, run, "surface", **query)
    positions = unpack(s["positions"], "<f4").reshape(-1, 3) + np.array(s["origin_m"])
    values = unpack(s["temperature"] if "temperature" in s else s["values"], "<f4")
    regions = [s["region_names"][r] for r in unpack(s["triangle_regions"], "<i4")]
    return positions, values, unpack(s["indices"], "<u4").reshape(-1, 3), np.array(regions), s


@pytest.mark.parametrize("name", DOCUMENTS)
def test_s2_the_surface_is_the_solution_of_each_triangles_own_side(client, solved, name):
    run, result = solved(name)
    steps = [None] if np.ndim(result.temperature) == 1 else [1, len(result.time) - 1]
    mesh = result.mesh
    of_region = {n: np.unique(mesh.tets[mesh.regions == i]) for i, n in enumerate(mesh.region_names)}
    for step in steps:
        query = {} if step is None else {"time": step}
        for field in ("temperature", "electric_potential"):
            positions, values, triangles, regions, _s = shown(client, run, field=field, **query)
            want = getattr(result, field)
            want = want if step is None else want[step if field == "temperature" else step - 1]
            for region in set(regions):
                corners = np.unique(triangles[regions == region])
                away, at = cKDTree(mesh.nodes[of_region[region]]).query(positions[corners])
                assert away.max() < 1e-9                         # single precision; every edge is over 1e-5 m
                nodes = of_region[region][at]
                assert np.array_equal(values[corners], want[nodes].astype(np.float32)), (field, region, step)


def area_mean(positions, triangles, values):
    p = positions[triangles]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return values[triangles].mean(axis=1)@area/area.sum()


def test_s3_a_contact_is_drawn_twice_and_never_mixed(client, solved):
    run, result = solved("contact_cooling")
    positions, values, triangles, regions, s = shown(client, run)
    owner, first = unpack(s["triangle_faces"], "<u4"), {f["id"]: f for f in s["faces"]}
    (other,) = [f for f in s["faces"] if "of" in f]
    sides = result.contacts()["solder"]["sides"]
    for face in (other, first[other["of"]]):
        (region,) = face["plus"] + face["minus"]
        mine = owner == face["id"]
        assert set(regions[mine]) == {region} and mine.sum() == face["triangle_count"]
        assert np.all(np.flatnonzero(mine) == face["first_triangle"] + np.arange(mine.sum()))
        assert area_mean(positions, triangles[mine], values) == pytest.approx(sides[region]["mean_temperature"], abs=1e-4)
    # a vertex belongs to the triangles of one region only
    copper = set(np.unique(triangles[regions == "copper"]))
    assert not copper & set(np.unique(triangles[regions == "p_type"]))
    plain = answer(client, solved("generator_leg")[0], "surface")
    assert not any("of" in f for f in plain["faces"])


@pytest.mark.parametrize("name", ["generator_leg", "contact_cooling", "transient contact"])
def test_s2_probe_and_cut(client, solved, name):
    run, result = solved(name)
    mesh, inside = result.mesh, 5
    point = (mesh.nodes[mesh.tets[inside]].mean(axis=0)*1e3).tolist()
    timed = np.ndim(result.temperature) == 2
    body = {"point": point, **({"time": 2} if timed else {})}
    found = client.post(f"{API}runs/{run}/probe", json=body).json()
    corners = mesh.tets[found["tetrahedron"]]
    t, v = (result.temperature[2], result.electric_potential[1]) if timed else (result.temperature, result.electric_potential)
    bary = np.array(found["barycentric"])
    assert found["temperature"]["value"] == pytest.approx(bary@t[corners], rel=1e-12)
    assert found["electric_potential"]["value"] == pytest.approx(bary@v[corners], rel=1e-12)
    if timed:
        series = client.post(f"{API}runs/{run}/probe", json={**body, "time": "all"}).json()
        assert len(series["electric_potential"]["values"]) == len(series["temperature"]["values"]) - 1 == len(result.time) - 1
        assert series["electric_potential"]["values"][1] == found["electric_potential"]["value"]
    else:
        j = result.solution.current_density[found["tetrahedron"]]
        assert found["current_density"]["value"] == j.tolist()
        assert found["heat_flux_magnitude"]["value"] == np.linalg.norm(result.solution.heat_flux[found["tetrahedron"]])
    cut = client.post(f"{API}runs/{run}/cut", json={"axis": "x", "at": .11, "field": "electric_potential",
                                                    **({"time": 2} if timed else {})}).json()
    low, high = unpack(cut["values"], "<f4").min(), unpack(cut["values"], "<f4").max()
    assert v.min() - 1e-9 <= low < high <= v.max() + 1e-9


def test_fields_and_times_that_do_not_exist_are_refused(client, solved):
    run, _ = solved("transient contact")
    for query, words in (({"field": "electric_potential", "time": 0}, "ends no interval"),
                         ({"field": "heat_flux_magnitude", "time": 1}, "steady run only"), ({"time": 9}, "index of a study time"),
                         ({"field": "stress", "time": 1}, "field: temperature")):
        reply = client.get(f"{API}runs/{run}/surface", params=query)
        assert reply.status_code == 400 and words in reply.json()["detail"], reply.text
    steady, _ = solved("contact_cooling")
    assert client.get(f"{API}runs/{steady}/surface", params={"time": 1}).status_code == 400


def test_exports(client, solved):
    run, result = solved("transient contact")
    text = client.get(f"{API}runs/{run}/export/surface.csv", params={"field": "electric_potential", "time": 2}).text
    rows = list(csv.reader(line for line in io.StringIO(text) if not line.startswith("#")))
    assert "study time 2" in text and rows[0][-1] == "electric_potential_V"
    assert float(max(float(r[-1]) for r in rows[1:])) == result.electric_potential[1].max()


def test_s6_a_duplicate_key_is_refused(client):
    text = json.dumps(DOCUMENTS["generator_leg"]).replace('"initial_temperature":', '"initial_temperature": "300 K", "initial_temperature":')
    reply = client.post(f"{API}run", content='{"doc": ' + text + "}", headers={"Content-Type": "application/json"})
    assert reply.status_code == 400 and "E-KEY-DUPLICATE" in reply.json()["detail"], reply.text


LONG = document("thermoelectric.transient3d", "0.04 mm", {"inward_current": {"z0": "0.4 A"}, "prescribed_temperature": {"z1": "300 K"}},
                time=np.linspace(0, 2, 200).tolist())
LONG_STEADY = document(size="0.03 mm", physics={"inward_current": {"z0": "0.4 A"}, "prescribed_temperature": {"z1": "300 K"}})


@pytest.mark.parametrize("doc", [LONG, LONG_STEADY], ids=["transient", "steady"])
def test_s7_cancel_ends_the_solve(client, doc):
    run = client.post(f"{API}run", json={"doc": doc}).json()["run"]
    held = heat3d_runs.runs.runs[run]
    wait(client, run, lambda s: s["status"] != "running" or held.solve_process is not None)
    time.sleep(.5)
    assert held.status == "running" and held.solve_process.is_alive()
    begun = time.monotonic()
    assert client.post(f"{API}runs/{run}/cancel").json()["cancelled"]
    held.solve_process.join(2)
    assert not held.solve_process.is_alive() and time.monotonic() - begun <= 2
    assert not Path(held.solve_dir).exists()
    assert client.get(f"{API}runs/{run}").json()["status"] == "cancelled" and held.result is None
    assert client.get(f"{API}runs/{run}/values").status_code == 409
    time.sleep(.2)
    assert solve(client, DOCUMENTS["generator_leg"])[1]["status"] == "done"          # at once usable again


HOT = document(layers=TWO, materials=PAIR, physics={"inward_current": {"z0": "3 A"}})
REFUSED_EARLY = {
    "the start is outside a table": (changed(DOCUMENTS["generator_leg"], "physics", "generator", "initial_temperature", to="100 K"),
                                     "E-OUTSIDE-VALID", "physics.generator.initial_temperature", "not extrapolated"),
    "Celsius written as K": (changed(DOCUMENTS["generator_leg"], "physics", "generator", "initial_temperature", to="25 K"),
                             "E-OUTSIDE-VALID", "physics.generator.initial_temperature", '"25 degC"'),
    "no such boundary": (changed(DOCUMENTS["generator_leg"], "physics", "generator", "prescribed_electric_potential", to={"lid": "0 V"}),
                         "E-SELECTION-UNKNOWN", "physics.generator.prescribed_electric_potential.lid", "expected one of"),
}
REFUSED_LATE = {
    "no steady state": (HOT, "E-LOOP-DIVERGED", "physics.te", "ower the current"),
    "a third region is bonded to both sides": (three_blocks({"side": ["a", "b"]}), "E-CONTRACT", "physics.te.contact.side",
                                                "c is bonded to both a and b"),
}


@pytest.mark.parametrize("name", REFUSED_EARLY)
def test_s9_refusals_before_anything_starts(client, name):
    doc, code, path, words = REFUSED_EARLY[name]
    reply = client.post(f"{API}run", json={"doc": doc})
    body = reply.json()
    assert reply.status_code == 400 and (body["code"], body["path"]) == (code, path) and words in body["detail"], body
    part = client.post(f"{API}check", json={"doc": doc}).json()["run"]
    assert part["ok"] is False and part["path"] == path and part["refused"] == body["detail"]


@pytest.mark.parametrize("name", REFUSED_LATE)
def test_s9_refusals_of_the_solve(client, name):
    doc, code, path, words = REFUSED_LATE[name]
    _run, status = solve(client, doc)
    error = status["error"]
    assert status["status"] == "error" and (error["code"], error["path"]) == (code, path) and words in error["message"], error


@pytest.mark.parametrize("name", ["contact_cooling", "pulse_cooling"])
def test_s12_records(client, solved, name):
    run, result = solved(name)
    record = answer(client, run, "record")
    assert record["result"] == {"contact_cooling": "thermoelectric-steady3d-run-v1",
                                "pulse_cooling": "thermoelectric-transient3d-run-v1"}[name]
    assert record["document"] == DOCUMENTS[name] and record["values"] == answer(client, run, "values")
    s = record["surface"]
    if name == "contact_cooling":
        now = answer(client, run, "surface")
        assert s["temperature"] == now["temperature"] and s["indices"] == now["indices"]
        for field in ("electric_potential", "current_density_magnitude", "heat_flux_magnitude"):
            assert s[field] == answer(client, run, "surface", field=field)["values"]
            assert s[f"{field}_max"]["value"] >= s[f"{field}_min"]["value"]
    else:
        assert record["frames"] == [0, len(result.time) - 1]
        assert client.get(f"{API}runs/{run}/record", params={"frames": ",".join(map(str, range(1, 12)))}).status_code == 400


def test_the_screens_module(client, solved, tmp_path):
    """studio_model3d_thermoelectric.cjs on records of this server: S4, S5, S10 to S12."""
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed")
    out = {}
    for name in ("couple_cooler", "generator_leg", "pulse_cooling", "contact_cooling", "transient contact"):
        run, result = solved(name)
        out[name] = {"record": answer(client, run, "record"), "expected": json.loads(json.dumps(result.summary(), default=float))}
        if name == "pulse_cooling":
            out[name]["live"] = {field: answer(client, run, "surface", field=field, time=3)
                                 for field in ("temperature", "electric_potential")}
    (tmp_path/"records.json").write_text(json.dumps(out), encoding="utf-8")
    done = subprocess.run([node, "--test", "--test-reporter=tap", str(Path(__file__).with_name("studio_model3d_thermoelectric.cjs"))], text=True,
                          capture_output=True, encoding="utf-8", env={**os.environ, "THERMO_RECORDS": str(tmp_path/"records.json"),
                                                                      "STUDIO_STATIC": str(Path(server.__file__).with_name("static"))})
    assert done.returncode == 0 and "# skipped 0" in done.stdout, done.stdout[-6000:]


@pytest.mark.parametrize("name", ["contact_cooling", "transient contact"])
# last: its runs push the shared ones out of the server's ten
def test_s8_the_record_lists_the_command_lines_warnings(client, solved, name):
    doc = json.loads(json.dumps(DOCUMENTS[name]))
    next(iter(doc["materials"].values()))["thermal_conductivity"] = "1e6 W/(m K)"        # outside its usual range
    run, status = solve(client, doc)
    assert status["status"] == "done", status
    said = [d.as_dict() for d in command_line(Document.from_dict(doc), verbose=False).doc.diagnostics]
    record = answer(client, run, "record")
    assert record["warnings"] == [{k: d[k] for k in ("code", "path", "message", "acknowledged")}
                                  for d in said if d["severity"] == "warning"]
    # the transient's two steps are too long with either conductivity: with its own, eight times as many move it by 5.8 K
    long_steps = ["W-TIME-STEP"] if name == "transient contact" else []
    assert [w["code"] for w in record["warnings"]] == ["W-MAGNITUDE", *long_steps]
    assert record["values"]["diagnostics"] == said
    own = answer(client, solved(name)[0], "record")
    assert [w["code"] for w in own["warnings"]] == long_steps if long_steps else "warnings" not in own
