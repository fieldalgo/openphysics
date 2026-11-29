# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D steady Joule run (J1): ``joule.steady3d`` documents through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation; never loosened; IDs from the Studio 3D physics draft §5):

- JH1 (PR): card 2 as ``joule.steady3d`` (1 V between z0 and z1) through the route against galerkin's
  ``solve_steady_electric_3d`` + ``solve_steady_heat_3d`` called directly: SHA-256 of V, J.E, T and the
  reactions identical; and the route's record equals the record written directly from
  ``solve_joule3d`` on the route's kept mesh (run ids excluded).
- JH2 (PR): three layers sigma = 1, 0.01, 0.5 S/m, 1 V across z0-z1 (extrude route) through the route:
  V against the piecewise-linear potential <= 1e-10 V; I <= 1e-9 relative.
- JH3 (PR): card 2 (sigma_via = 100, sigma_slab = 1 S/m, 1 V): (a) against the thermal.steady3d run with
  k = sigma and dT = 1 K on the same kept mesh, both through the route: <= 1e-10 relative; (b) the
  current against the parallel formula: e_I <= 1e-2 at h = 0.1 m (W18's gate).
- JH4 (PR): the powered bar (2 V, sigma = 10, k = 2, z0 300 K, z1 convecting at h = 20) at h = 0.02,
  0.01, 0.005 m through the route: I and P <= 1e-9 relative; the largest nodal temperature error over
  the largest rise <= 2 % at the finest size, and decreasing. Stated before measuring: the route is
  bit-identical to the engine (JH1), whose numbers were 2.0e-3, 5.9e-4, 1.8e-4; a difference stops J1.
- JH5 (PR): sum V_k I_k = Joule power = generated heat = outward heat, from the route's values,
  <= 1e-9 relative (the three bars and card 2).
- JH6 (PR half): the four refusals in the draft's words: an inner face and a missing conductivity from
  the check and the run route before anything starts (with the path the tree marks); shared nodes and a
  group without a fixed potential as the run's error after the mesh step, the keys as the tree's labels.
- PX1 (PR): Mesh, then a steady heat run and a Joule run of one geometry: mesh children after the first 0.
Also: the record's surface keys are exactly the approved set (A4); a heat run takes temperature only.
"""
import copy
import json
import math
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, build_joule3d_mesh, solve_joule3d  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api  # noqa: E402

import test_joule_steady3d as j3  # noqa: E402

WAIT = 600.0
STEADY_SURFACE = {"component", "unit", "origin_m", "faces", "regions", "region_names", "counts", "positions",
                  "indices", "triangle_faces", "triangle_regions", "ok", "run", "temperature", "temperature_min",
                  "temperature_max"}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def started(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return run_id, status


def done(client, doc):
    run_id, status = started(client, doc)
    assert status["status"] == "done", status["error"]
    return run_id


def held(run_id):
    return model3d_api.runs.get(run_id).result


def counts():
    return model3d_api.jobs.processes_started, sorted(model3d_api.jobs.jobs), sorted(model3d_api.runs.runs)


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


# ----------------------------------------------------------------------------- JH1

def test_jh1_card2_through_the_route_equals_galerkin_called_directly(client):
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase import build_mesh3d
    data = j3.card2()
    route_id = done(client, copy.deepcopy(data))
    got = held(route_id)
    mesh = build_mesh3d(copy.deepcopy(data)).mesh
    sigma = {"via": 100.0, "background": 1.0}
    electric = solve_steady_electric_3d(mesh, electrical_conductivity={r: sigma[r] for r in mesh.region_names},
                                        prescribed_electric_potential={"z0": 1.0, "z1": 0.0})
    fixed = {int(n): 300.0 for n in np.unique(mesh.tagged_faces["z0"])}
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={r: sigma[r] for r in mesh.region_names},
                                prescribed_temperature=dict(sorted(fixed.items())),
                                heat_source_density=np.asarray(electric.joule_power_density),
                                convection={"z1": (20.0, 300.0)})
    direct = j3._sha(mesh.nodes, mesh.tets, electric.electric_potential, electric.joule_power_density,
                     heat.temperature, list(electric.inward_current.values()), heat.reaction_heat_rate)
    route = j3._result_sha(got)
    print(f"JH1: route {route[:16]}, direct {direct[:16]}, identical {route == direct}")
    assert route == direct

    record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    runs, run = model3d_api.runs, model3d_api.runs.get(route_id)
    built = build_joule3d_mesh(copy.deepcopy(data))
    result = solve_joule3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False)
    twin = heat3d_runs.Run("h3d-000000000000", run.key, run.component, copy.deepcopy(data), run.expected,
                           status="done", step="done", reused=run.reused, route=run.route, kept=run.kept,
                           unit=run.unit, pm_per_unit=run.pm_per_unit)
    twin.result = result
    twin.values = runs._values(twin, result, run.kept)
    with runs.lock:
        runs.runs[twin.id] = twin
    want = json.loads(json.dumps(runs.record(twin.id)))
    print(f"JH1 record: equal {canonical(record) == canonical(want)}")
    assert canonical(record) == canonical(want)
    assert record["result"] == "joule-steady3d-run-v1"


def test_the_record_keeps_the_approved_surface_fields_only(client):
    run_id = done(client, j3.card2())
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert set(record["surface"]) == STEADY_SURFACE | {"electric_potential", "current_density_magnitude"}
    n = record["surface"]["counts"]
    import base64
    assert len(base64.b64decode(record["surface"]["electric_potential"])) == 4 * n["vertices"]
    assert len(base64.b64decode(record["surface"]["current_density_magnitude"])) == 4 * n["triangles"]
    values = record["values"]
    assert list(values)[:4] == ["run", "component", "document_sha256", "inward_current"]
    for key in ("potential_difference", "resistance", "joule_power", "inward_electric_power", "heat_rate_by_selection",
                "total_source", "balance_residual", "relative_balance_residual", "temperature_min", "temperature_max",
                "mesh"):
        assert key in values, key
    live = client.get(f"/api/model3d/runs/{run_id}/surface?field=joule_power_density").json()
    assert live["location"] == "triangles" and live["minimum"]["unit"] == "W/m^3"


# ----------------------------------------------------------------------------- JH2

def test_jh2_three_layers_in_series_through_the_route(client):
    run_id = done(client, j3.layered(0.8))
    got, values = held(run_id), client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert model3d_api.runs.get(run_id).route == "extrude"
    area = 1e-4
    d = [t * 1e-3 for t in j3.THICKNESS_MM]
    s = list(j3.SIGMA.values())
    resistance = sum(di / (si * area) for di, si in zip(d, s))
    current = 1.0 / resistance
    levels = np.cumsum([0.0, *d])
    drops = np.cumsum([0.0, *[current * di / (si * area) for di, si in zip(d, s)]])
    exact = 1.0 - np.interp(got.node_coordinates[:, 2], levels, drops)
    error = float(np.max(np.abs(got.electric_potential - exact)))
    i = values["inward_current"]["z0"]["value"]
    print(f"JH2: max |V_h - V| = {error:.3e} V; I = {i:.15g} A, relative {abs(i - current) / current:.3e}")
    assert error <= 1e-10
    assert abs(i - current) <= 1e-9 * current


# ----------------------------------------------------------------------------- JH3

def test_jh3_card2_against_steady_heat_with_k_sigma_and_the_parallel_formula(client):
    joule_id = done(client, j3.card2())
    data = json.loads(j3.CARD2.read_text(encoding="utf-8"))
    data["physics"]["heat"]["prescribed_temperature"] = {"z0": "301 K", "z1": "300 K"}
    heat_id = done(client, data)
    runs = model3d_api.runs
    assert runs.get(heat_id).reused                              # the one kept mesh
    joule, heat = held(joule_id), held(heat_id)
    assert np.array_equal(joule.mesh.nodes, heat.mesh.nodes) and np.array_equal(joule.mesh.tets, heat.mesh.tets)
    v_error = float(np.max(np.abs(joule.electric_potential - (np.asarray(heat.temperature) - 300.0))))
    current = client.get(f"/api/model3d/runs/{joule_id}/values").json()["inward_current"]["z0"]["value"]
    rate = client.get(f"/api/model3d/runs/{heat_id}/values").json()["heat_rate_by_selection"]["z0"]["value"]
    rel = abs(current - rate) / abs(rate)
    print(f"JH3a: max |V - (T - 300 K)| = {v_error:.3e}; I = {current:.15g} A, Q = {rate:.15g} W, relative {rel:.3e}")
    assert v_error <= 1e-10 and rel <= 1e-10
    r, side, length = 0.3, 2.0, 1.0
    via = math.pi * r * r
    expected = 1.0 / length * (100.0 * via + 1.0 * (side * side - via))
    e = abs(current - expected) / expected
    print(f"JH3b: I = {current:.12g} A, parallel formula {expected:.12g} A, e_I = {e:.3e}")
    assert e <= 1e-2


# ----------------------------------------------------------------------------- JH4 and JH5

@pytest.fixture
def bars(client):
    return {h: done(client, j3.bar(h)) for h in (0.02, 0.01, 0.005)}


def test_jh4_and_jh5_the_powered_bar_and_the_power_balance_through_the_route(client, bars):
    area = j3.BAR["side"] ** 2
    current = j3.BAR["sigma"] * area * j3.BAR["voltage"] / j3.BAR["length"]
    power = current * j3.BAR["voltage"]
    errors, spreads = [], []
    for h, run_id in bars.items():
        got, v = held(run_id), client.get(f"/api/model3d/runs/{run_id}/values").json()
        assert model3d_api.runs.get(run_id).route == "extrude"
        assert abs(v["inward_current"]["z0"]["value"] - current) <= 1e-9 * current
        for key in ("joule_power", "inward_electric_power"):
            assert abs(v[key]["value"] - power) <= 1e-9 * power, (h, key)
        theta, _ = j3._bar_reference(got.node_coordinates[:, 2])
        errors.append(float(np.max(np.abs(np.asarray(got.temperature) - 300.0 - theta)) / np.max(theta)))
        spreads.append(_spread(v))
    print("JH4: temperature-rise error " + ", ".join(f"{e:.3e}" for e in errors) + " at h = 0.02, 0.01, 0.005 m")
    print("JH5 bars: spread " + ", ".join(f"{s:.3e}" for s in spreads))
    assert errors[-1] <= 0.02
    assert errors[0] > errors[1] > errors[2]
    assert max(spreads) <= 1e-9
    card = done(client, j3.card2())
    spread = _spread(client.get(f"/api/model3d/runs/{card}/values").json())
    print(f"JH5 card 2: spread {spread:.3e}")
    assert spread <= 1e-9


def _spread(v):
    """(max - min)/max over sum V_k I_k (the engine's inward_electric_power), the Joule power, the generated
    and the outward heat, as the route's values give them."""
    supplied = v["inward_electric_power"]["value"]
    values = (supplied, v["joule_power"]["value"], v["generated_heat_rate"]["value"], v["outward_heat_rate"]["value"])
    return (max(values) - min(values)) / max(abs(x) for x in values)


# ----------------------------------------------------------------------------- JH6

def _check_and_run(client, doc):
    before = counts()
    answer = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]
    reply = client.post("/api/model3d/run", json={"doc": doc})
    return before, answer, reply


def test_jh6_reader_refusals_in_the_drafts_words_with_their_path(client):
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "via.z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}}
    data = j3.layered(via=True, physics=physics)
    missing = j3.layered()
    missing["geometry"]["components"]["pkg"]["features"][0]["layers"][1]["material"] = "SiO2"
    missing["materials"]["SiO2"] = {"thermal_conductivity": "1.4 W/(m K)"}
    for doc, words, path in (
            (data, "Fixed potential needs an outer face; via.z1 is inside.",
             "physics.joule.prescribed_electric_potential.via.z1"),
            (missing, "Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small "
                      "positive value).",
             "materials.SiO2.electrical_conductivity")):
        before, answer, reply = _check_and_run(client, doc)
        print(f"JH6: {reply.status_code} {reply.json()['detail']}")
        assert answer["ok"] is False and answer["refused"] == words and answer["path"] == path
        assert reply.status_code == 400 and reply.json()["detail"] == words and reply.json()["path"] == path
        assert counts() == before


def _two_pieces():
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
            "background": {"material": None},
            "features": [{"name": "pad", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 1, "material": "cu"},
                         {"name": "via", "type": "box", "xmin": 6, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 1, "material": "cu"}]}
    return {"openphysics": "0.3", "name": "Two pieces", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"cu": {"electrical_conductivity": "6e7 S/m", "thermal_conductivity": "400 W/(m K)"}},
            "physics": {"joule": {"type": "joule.steady3d",
                                  "prescribed_electric_potential": {"pad.x0": "1 V", "pad.x1": "0 V"},
                                  "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": "1 mm"}}


def test_jh6_studio_words_drop_the_engine_s_leading_path_and_keep_other_words():
    """studio_words: a path-first engine message loses its document path (the tree marks where) and is
    relabelled or capitalized; a message without a leading path passes through unchanged."""
    from simcase.studio import joule3d_runs
    doc = j3.bar(0.02, physics={"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "left": "0 V"},
                                "prescribed_temperature": {"z0": "300 K"}})
    words = joule3d_runs.studio_words
    assert words(doc, "physics.joule.prescribed_electric_potential.left: z0 and left share nodes; choose faces "
                      "that do not touch.") == "Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch."
    assert words(doc, "physics.joule.prescribed_electric_potential: the connected group of regions via has no "
                      "fixed potential.") == "The connected group of regions via has no fixed potential."
    for plain in ("z0 and left share nodes; choose faces that do not touch.",
                  "Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small "
                  "positive value).",
                  "the connected group of regions via has no fixed potential."):
        expected = ("Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch."
                    if plain.startswith("z0 and left") else plain)
        assert words(doc, plain) == expected


@pytest.mark.parametrize("make, words", [
    (lambda: j3.bar(0.02, physics={"type": "joule.steady3d",
                                   "prescribed_electric_potential": {"z0": "1 V", "left": "0 V"},
                                   "prescribed_temperature": {"z0": "300 K"}}),
     "Fixed potential 1 and Ground 1 share nodes; choose faces that do not touch."),
    (_two_pieces, "The connected group of regions via has no fixed potential."),
], ids=["shared-nodes", "unanchored-group"])
def test_jh6_mesh_time_refusals_end_the_run_in_the_drafts_words(client, make, words):
    doc = make()
    assert client.post("/api/model3d/check", json={"doc": doc}).json()["run"] == {"ok": True}
    run_id, status = started(client, doc)
    print(f"JH6: {status['status']} {status['error']}")
    assert status["status"] == "error" and status["error"]["message"] == words


# ----------------------------------------------------------------------------- PX1 and fields

def test_px1_one_mesh_for_the_steady_heat_and_the_joule_run(client):
    data = j3.card2()
    heat = json.loads(j3.CARD2.read_text(encoding="utf-8"))
    jobs = model3d_api.jobs
    meshed = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(heat)}).json()
    t0 = time.monotonic()
    while client.get(f"/api/model3d/jobs/{meshed['job']}").json()["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    first = jobs.processes_started
    a, b = done(client, heat), done(client, data)
    print(f"PX1: mesh children after the first: {jobs.processes_started - first}")
    assert jobs.processes_started - first == 0
    assert model3d_api.runs.get(a).reused and model3d_api.runs.get(b).reused


def test_a_heat_run_takes_temperature_only_and_a_field_must_be_known(client):
    heat_id = done(client, json.loads(j3.CARD2.read_text(encoding="utf-8")))
    words = "field: a heat run has temperature only"
    assert client.get(f"/api/model3d/runs/{heat_id}/surface?field=electric_potential").json() == {"detail": words}
    assert client.post(f"/api/model3d/runs/{heat_id}/cut", json={"axis": "z", "at": 0.5,
                                                                 "field": "current_density_magnitude"}).json() == {"detail": words}
    assert "values" not in client.get(f"/api/model3d/runs/{heat_id}/surface?field=temperature").json()
    joule_id = done(client, j3.card2())
    assert client.get(f"/api/model3d/runs/{joule_id}/surface?field=heat").json() == {
        "detail": "field: temperature, electric_potential, current_density_magnitude or joule_power_density"}
