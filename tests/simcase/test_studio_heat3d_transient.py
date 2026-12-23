# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D transient heat run (T1): ``thermal.transient3d`` documents through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation; never loosened; IDs from the Studio 3D physics draft §5):

- TH1 (PR): E1 (extrude) and card 1 (meshloom) through the route against ``build_thermal3d_mesh`` and
  galerkin's ``solve_transient_heat_3d`` called directly, with the inputs written out by hand: the SHA-256
  of nodes, tetrahedra, T (S × N) and the stored heat identical. Its record half (R0-1b's pattern): the
  route's record equals the record written directly from ``solve_transient_thermal3d`` on the route's kept
  mesh, in canonical JSON without the run ids.
- TH2 (PR): card 1 with every face insulated, Q_r = 4 K/s × C_r on 0.25–1 s, times 0, .25, .75, 1, 1.5, 2 s,
  through the route: max |T − T_exact| ≤ 1e-10 K; stored-heat increments within 1e-9 relative.
- TH3 is the engine's (#473) and is not repeated; TH1's identity carries it through the route.
- TH4 (PR): card 1 at 40 µm, source always on, geometric steps to 10 s, through the route against the
  thermal.steady3d route on the same document: max |T(10 s) − T_steady| ≤ 1e-6 K.
- TH5 (PR): the energy ledger per interval from the route's values, card 1 and the TH3 bar:
  |ΔH − Δt Σ(generated + reaction − outward)| ≤ 1e-9 relative, every interval.
- TH6 (PR): the cut and the probe at two frames against the rational P1 slice (W17's method) and the P1
  interpolant per row: ≤ 1e-12 K; the probe series' first sample equals the initial temperature exactly.
- TH8 (PR): the four refusals of §3.2 and a time list that does not increase, in the words written
  (A1, A3, A5); no process started; 5 / 5. Also here: the more-than-200-times words, Studio's two guards,
  and the size refusal of a mesh that is not kept (after the mesh child, before any solve child).
- PX1 (PR): Mesh, then a steady and a transient run of one geometry: mesh child processes after the
  first 0; solve children 0 for the steady run, 1 for the transient run.

TH7 (Cancel, main tier) is in test_studio_heat3d_transient_cancel.py.
"""
import base64
import copy
import json
import time
from fractions import Fraction

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, solve_transient_thermal3d  # noqa: E402
from simcase.studio import app, heat3d_runs, heat3d_slice, heat3d_transient, model3d_api  # noqa: E402

import test_studio_heat3d_slice as w17  # noqa: E402
import test_thermal_transient3d as t3  # noqa: E402

WAIT = 600.0


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()
    model3d_api.runs.dropped.clear()


def run_through_route(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    assert status["status"] == "done", status["error"]
    return run_id


def held(run_id):
    return model3d_api.runs.get(run_id).result


def counts():
    jobs, runs = model3d_api.jobs, model3d_api.runs
    return jobs.processes_started, runs.solve_processes_started, sorted(jobs.jobs), sorted(runs.runs)


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


# ----------------------------------------------------------------------------- TH1

@pytest.mark.parametrize("case", list(t3.CASES))
def test_th1_the_route_equals_the_mesher_and_galerkin_called_directly(client, case):
    make, inputs = t3.CASES[case]
    data = make()
    route_id = run_through_route(client, copy.deepcopy(data))
    got = held(route_id)
    route_run = model3d_api.runs.get(route_id)
    assert route_run.route == ("extrude" if case.startswith("E1") else "meshloom")
    built, mesh, solution = t3._direct(data, *inputs())
    a = t3._sha(got.mesh.nodes, got.mesh.tets, got.temperature, got.stored_heat)
    b = t3._sha(mesh.nodes, mesh.tets, solution.temperature, solution.stored_heat)
    print(f"TH1 {case}: route {a[:16]}, direct {b[:16]}, identical {a == b}")
    assert a == b

    # the record half: the route's record against the record written directly on the route's kept mesh
    record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    runs, kept = model3d_api.runs, route_run.kept
    result = solve_transient_thermal3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False)
    direct = heat3d_runs.Run("h3d-000000000000", route_run.key, route_run.component, copy.deepcopy(data),
                             route_run.expected, status="done", step="done", reused=route_run.reused,
                             route=route_run.route, kept=kept, unit=route_run.unit, pm_per_unit=route_run.pm_per_unit)
    direct.result = heat3d_transient.held_of(result)
    direct.values = runs._values(direct, direct.result, kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    want = json.loads(json.dumps(runs.record(direct.id)))
    print(f"TH1 {case} record: equal {canonical(record) == canonical(want)}")
    assert canonical(record) == canonical(want)
    assert record["result"] == "thermal-transient3d-run-v1" and record["frames"] == [0, len(got.time) - 1]
    assert record["values"]["time"]["values"] == got.time.tolist()


# ----------------------------------------------------------------------------- TH2

def test_th2_an_insulated_card_rises_uniformly_and_exactly_through_the_route(client):
    capacity = {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6}
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "heat_source_density": {r: f"{4 * c!r} W/m^3" for r, c in capacity.items()},
               "heat_source_window": ["0.25 s", "1 s"]}
    times = [0, 0.25, 0.75, 1, 1.5, 2]
    run_id = run_through_route(client, t3.card(physics=physics, times=times))
    got, values = held(run_id), client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert values["insulated"] == ["x0", "x1", "y0", "y1", "z0", "z1"]
    t = np.asarray(times, dtype=float)
    exact = 300.0 + 4.0 * np.clip(t - 0.25, 0.0, 0.75)
    error = float(np.max(np.abs(got.temperature - exact[:, None])))
    print(f"TH2: max |T - T_exact| = {error:.3e} K")
    assert error <= 1e-10
    mesh = got.mesh
    p = mesh.nodes[mesh.tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    heat_capacity = sum(capacity[r] * vol[mesh.regions == i].sum() for i, r in enumerate(mesh.region_names))
    expected = heat_capacity * np.diff(exact)
    stored = np.diff(values["stored_heat"]["values"])
    for i, (a, b) in enumerate(zip(stored, expected)):
        assert abs(a - b) <= 1e-9 * max(abs(b), heat_capacity * 4.0 * (t[i + 1] - t[i])), (i, a, b)


# ----------------------------------------------------------------------------- TH4 and PX1

def test_th4_and_px1_the_long_time_state_is_the_steady_route_s_on_one_kept_mesh(client):
    times = [0.0] + np.geomspace(1e-6, 10.0, 199).tolist()
    times[-1] = 10.0
    data = t3.card(times=times)
    assert data["mesh"]["element_size"] == "40 um" and len(times) == 200
    steady_doc = copy.deepcopy(data)
    del steady_doc["study"]
    steady_doc["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                      "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}
    jobs, runs = model3d_api.jobs, model3d_api.runs
    meshed = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(steady_doc)}).json()
    t0 = time.monotonic()
    while client.get(f"/api/model3d/jobs/{meshed['job']}").json()["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    first = (jobs.processes_started, runs.solve_processes_started)
    steady_id = run_through_route(client, steady_doc)
    after_steady = (jobs.processes_started, runs.solve_processes_started)
    transient_id = run_through_route(client, copy.deepcopy(data))
    after_transient = (jobs.processes_started, runs.solve_processes_started)
    print(f"PX1: mesh children after the first: {after_transient[0] - first[0]}; solve children: steady "
          f"{after_steady[1] - first[1]}, transient {after_transient[1] - after_steady[1]}")
    assert after_transient[0] - first[0] == 0
    assert (after_steady[1] - first[1], after_transient[1] - after_steady[1]) == (0, 1)
    assert runs.get(steady_id).reused and runs.get(transient_id).reused
    transient, steady = held(transient_id), runs.get(steady_id).result
    assert transient.time[-1] == 10.0
    assert np.array_equal(transient.mesh.nodes, steady.mesh.nodes)
    error = float(np.max(np.abs(transient.temperature[-1] - np.asarray(steady.temperature))))
    print(f"TH4: max |T(10 s) - T_steady| = {error:.3e} K")
    assert error <= 1e-6


# ----------------------------------------------------------------------------- TH5

@pytest.mark.parametrize("case", list(t3.LEDGER))
def test_th5_every_interval_closes_its_ledger_in_the_route_s_values(client, case):
    run_id = run_through_route(client, t3.LEDGER[case]())
    v = client.get(f"/api/model3d/runs/{run_id}/values").json()
    series = lambda key: np.asarray(v[key]["values"], dtype=float)  # noqa: E731
    dt, dh = np.diff(series("time")), np.diff(series("stored_heat"))
    g, r = series("generated_heat_rate"), -series("outward_reaction_heat_rate")
    pr, cv = series("outward_prescribed_heat_rate"), series("outward_convective_heat_rate")
    scale = dt * (np.abs(g) + np.abs(r) + np.abs(pr) + np.abs(cv))
    defect = np.abs(dh - dt * (g + r - pr - cv))
    assert np.all(defect[scale == 0] == 0)
    worst = float(np.max(defect[scale > 0] / scale[scale > 0]))
    print(f"TH5 {case}: {len(dt)} intervals, worst relative ledger defect {worst:.3e}")
    assert worst <= 1e-9


# ----------------------------------------------------------------------------- TH6

@pytest.mark.parametrize("axis, at_um", [("z", Fraction(550)), ("x", Fraction("123.4"))])
def test_th6_the_cut_and_the_probe_at_two_frames_are_exact_p1(client, axis, at_um):
    run_id = run_through_route(client, t3.LEDGER["card1"]())
    got = held(run_id)
    nodes, tets = np.asarray(got.mesh.nodes, dtype=float), np.asarray(got.mesh.tets, dtype=np.int64)
    worst = 0.0
    for i in (2, 5):
        cut = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": axis, "at": float(at_um), "time": i}).json()
        assert cut["time_index"] == i
        c = Fraction(cut["at_m"])
        exact = w17.exact_slice(nodes, tets, got.temperature[i], axis, c)
        mine = heat3d_slice.cut(nodes, tets, got.temperature[i], axis, float(c))
        assert cut["counts"]["points"] == len(mine.points) == len(exact)
        shown = np.frombuffer(base64.b64decode(cut["temperature"]), dtype="<f4")
        assert np.array_equal(shown, mine.values.astype(np.float32))      # the answer is the slice, as float32
        keys = list(exact)
        ref = np.array([[float(x) for x in p] for p in keys])
        for p, value in zip(mine.points, mine.values):
            k = int(np.argmin(np.abs(ref - p).max(axis=1)))
            worst = max(worst, abs(float(Fraction(float(value)) - exact[keys[k]])))
    print(f"TH6 cut {axis}={at_um} um at frames 2, 5: max |T_cut - T_exact| = {worst:.3e} K")
    assert worst <= 1e-12

    rng = np.random.default_rng(11)
    points = rng.uniform([5, 5, 5], [195, 195, 605], size=(6, 3))
    worst = 0.0
    for point in points.tolist():
        series = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": point, "time": "all"}).json()
        assert series["ok"], series
        values = series["temperature"]["values"]
        assert values[0] == 300.0                                       # the initial temperature, exactly
        bary = np.array(series["barycentric"])
        corners = tets[series["tetrahedron"]]
        for i in (2, 5):
            one = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": point, "time": i}).json()
            exact = sum(Fraction(float(b)) * Fraction(float(t)) for b, t in zip(bary, got.temperature[i][corners]))
            worst = max(worst, abs(float(Fraction(one["temperature"]["value"]) - exact)),
                        abs(float(Fraction(values[i]) - exact)))
            assert one["temperature"]["value"] == values[i]
    print(f"TH6 probe at frames 2, 5: max |T_probe - T_P1| = {worst:.3e} K")
    assert worst <= 1e-12


# ----------------------------------------------------------------------------- TH8

def _refused_before_anything(client, doc, words):
    before = counts()
    answer = client.post("/api/model3d/check", json={"doc": doc}).json()["run"]
    reply = client.post("/api/model3d/run", json={"doc": doc})
    print(f"TH8: {reply.status_code} {reply.json()['detail']}")
    assert answer["ok"] is False and answer["refused"] == words
    assert reply.status_code == 400 and reply.json()["detail"] == words
    assert counts() == before


def _physics(**extra):
    return {"type": "thermal.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
            "heat_source_density": {"Si (top)": "1e12 W/m^3"}, **extra}


TH8 = {
    "initial-differs": (lambda: t3.card(physics=_physics(prescribed_temperature={"z0": "300 K", "z1": "301 K"})),
                        "Initial temperature 300 K differs from Fixed temperature 301 K on z1; at t = 0 they must agree."),
    "window-not-a-time": (lambda: t3.card(physics=_physics(heat_source_window=["0 s", "1.5 ms"]), times=(0, 1e-3, 2e-3)),
                          "Heat source 1 turns off at 1.5 ms, which is not a study time; add it to the times."),
    "capacity-missing": (lambda: _without_capacity("SiO2"), "Heat capacity is missing for SiO2 (Materials)."),
    "times-not-increasing": (lambda: t3.card(times=(0, 1e-3, 3e-3, 2e-3)),
                             "Study times must increase; 2 ms comes after 3 ms."),
}


def _without_capacity(material):
    data = t3.card()
    del data["materials"][material]["volumetric_heat_capacity"]
    return data


@pytest.mark.parametrize("case", list(TH8))
def test_th8_the_refusals_are_in_studio_s_words_before_anything_starts(client, case):
    make, words = TH8[case]
    _refused_before_anything(client, make(), words)


def _size_case():
    data = t3._bar(0.0021)                  # 105,633 nodes on the extrude route
    data["study"] = t3._times([i / 16 for i in range(200)])
    return data


SIZE_WORDS = ("200 times × 105,633 nodes is over the 20,000,000 values a run keeps; use fewer times or a coarser "
              "mesh.")


def test_th8_the_size_of_a_kept_mesh_is_refused_before_any_process(client):
    data = _size_case()
    meshed = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(data)}).json()
    t0 = time.monotonic()
    while (job := client.get(f"/api/model3d/jobs/{meshed['job']}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    assert job["status"] == "done", job
    before = counts()
    reply = client.post("/api/model3d/run", json={"doc": data})
    print(f"TH8 size (kept mesh): {reply.status_code} {reply.json()['detail']}")
    assert reply.status_code == 400 and reply.json() == {"detail": SIZE_WORDS, "code": "E-CONTRACT"}
    assert counts() == before


def test_the_size_of_a_mesh_not_kept_is_refused_after_the_mesh_child_before_the_solve_child(client):
    before = counts()
    reply = client.post("/api/model3d/run", json={"doc": _size_case()})
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    assert status["status"] == "error" and status["error"] == {"message": SIZE_WORDS, "code": "E-CONTRACT"}
    assert counts()[:2] == (before[0] + 1, before[1])          # one mesh child, no solve child


@pytest.mark.parametrize("make, words", [
    (lambda: t3.card(times=[i * 1e-5 for i in range(201)]),
     "The study has 201 times; the 3D transient run takes at most 200 times."),
    (lambda: _capacity("Cu", "5e9 J/(m^3 K)"), "Heat capacity of Cu is 5e9 J/(m³ K); Studio takes 1e3 to 1e8."),
    (lambda: t3.card(physics=_physics(initial_temperature="0.5 K", prescribed_temperature={})),
     "Initial temperature 0.5 K is outside 1 to 2000 K."),
], ids=["over-200-times", "capacity-range", "initial-range"])
def test_studio_s_guards_are_in_its_words_before_anything_starts(client, make, words):
    _refused_before_anything(client, make(), words)


def _capacity(material, value):
    data = t3.card()
    data["materials"][material]["volumetric_heat_capacity"] = value
    return data


# ----------------------------------------------------------------------------- answers at a study time

def test_a_transient_answer_takes_a_study_time_index_and_a_steady_one_takes_none(client):
    run_id = run_through_route(client, t3.card())
    base = f"/api/model3d/runs/{run_id}"
    words = "time: the index of a study time, 0 to 4"
    assert client.get(f"{base}/surface").json() == {"detail": words}
    assert client.get(f"{base}/surface?time=5").json() == {"detail": words}
    assert client.get(f"{base}/surface?time=1.5").json() == {"detail": words}
    assert client.post(f"{base}/probe", json={"point": [100, 100, 600], "time": 9}).json() == {
        "detail": words + ' or "all"'}
    surface = client.get(f"{base}/surface?time=3").json()
    assert surface["time_index"] == 3 and surface["time"] == {"value": 5e-4, "unit": "s"}
    record = client.get(f"{base}/record?frames=2,3").json()
    assert record["frames"] == [0, 2, 3, 4] and record["surface"]["frames"] == [0, 2, 3, 4]
    n = record["surface"]["counts"]["vertices"]
    assert len(base64.b64decode(record["surface"]["temperature"])) == 4 * 4 * n
    assert client.get(f"{base}/record?maps=not%20kept").json()["frames"] == []
    csv = client.get(f"{base}/export/probe.csv?point=100,100,600").text.splitlines()
    assert csv[0] == "# probe over time: (100, 100, 600) um" and csv[3] == "# point_m: 0.0001, 0.0001, 0.0006"
    assert csv[5] == "time_s,temperature_K" and len(csv) == 6 + 5 and csv[6] == "0.0,300.0"

    steady = t3.card()
    del steady["study"]
    steady["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                  "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}
    for m in steady["materials"].values():
        m.pop("volumetric_heat_capacity")
    steady_id = run_through_route(client, steady)
    assert client.get(f"/api/model3d/runs/{steady_id}/surface?time=0").json() == {
        "detail": "time: a steady run has no study times"}
    assert "time_index" not in client.get(f"/api/model3d/runs/{steady_id}/surface").json()


def test_held_runs_over_the_byte_cap_ask_for_a_recompute(client, monkeypatch):
    first = run_through_route(client, t3.card())
    monkeypatch.setattr(heat3d_transient, "HELD_BYTES", held(first).nbytes + 1)
    second = run_through_route(client, t3.card(times=(0, 1e-4, 2e-4, 5e-4, 2e-3)))
    assert model3d_api.runs.get(second).status == "done"
    assert client.get(f"/api/model3d/runs/{first}/surface?time=3").json() == {
        "detail": "Recompute this run to show t = 0.5 ms."}
    assert client.get(f"/api/model3d/runs/{first}/values").json() == {
        "detail": "Recompute this run; the server no longer holds its results."}


def test_a_flow_run_has_no_study_times_and_is_not_freed(client, monkeypatch):
    """A flow answer is held without study times: over the cap, freeing it as a transient run raised and the next
    run never finished."""
    from types import SimpleNamespace
    first = run_through_route(client, t3.card())
    runs = model3d_api.runs
    flow = SimpleNamespace(id="h3d-flow", status="done", doc={}, result=SimpleNamespace(nbytes=10**15))
    monkeypatch.setattr(runs, "runs", {flow.id: flow, **runs.runs})
    monkeypatch.setattr(heat3d_transient, "HELD_BYTES", 1)
    runs._hold()
    assert flow.id in runs.runs and first in runs.runs and not runs.dropped


def test_the_mesh_job_is_refused_while_a_solve_child_holds_the_slot(client):
    jobs = model3d_api.jobs
    assert jobs.claim_slot("h3d-aaaaaaaaaaaa")
    try:
        reply = client.post("/api/model3d/mesh", json={"doc": t3.e1(h_mm=0.7)})
        assert reply.status_code == 429
        assert reply.json()["detail"] == "Studio is already running one 3D heat model; wait for it or cancel it."
        assert not jobs.claim_slot("h3d-bbbbbbbbbbbb")
    finally:
        jobs.release_slot("h3d-aaaaaaaaaaaa")



def test_studio_s_caps_are_the_engine_s():
    """Studio reads simcase through its public API only; its copies of the engine's caps stay equal."""
    from simcase import thermal_transient3d as engine
    assert (heat3d_transient.MAXIMUM_TIMES, heat3d_transient.MAXIMUM_VALUES) == (engine.MAXIMUM_TIMES,
                                                                                 engine.MAXIMUM_VALUES)


def test_a_transient_run_is_refused_while_a_mesh_job_holds_the_child_slot(client):
    """A run with a kept mesh solves beside a running mesh job; a transient run's solve child
    needs the one child slot, so it is refused then, in the mesh job's words, and nothing starts."""
    from simcase.studio.mesh3d_jobs import BUSY as MESH_BUSY, Job
    run_through_route(client, t3.card())                     # keeps the card's mesh
    jobs = model3d_api.jobs
    jobs.jobs["m3d-000000000fff"] = Job("m3d-000000000fff", "key", "stack3d", 1.0, {}, status="running")
    try:
        before = counts()
        reply = client.post("/api/model3d/run", json={"doc": t3.card(times=(0, 1e-4, 3e-4))})
        assert reply.status_code == 429 and reply.json() == {"detail": MESH_BUSY}
        assert counts() == before
    finally:
        del jobs.jobs["m3d-000000000fff"]


# ----------------------------------------------------------------------------- frames, constants, other routes
# Pre-registered with the port (fixed before measuring): (a) every kept frame's surface value is float32 of the
# float64 nodal temperature at that index, exactly, and so within 2^-24 |T| of it; the record's frames are
# strictly increasing. (b) The two size refusals' numbers are formatted from the guards' constants. (c) A
# thermal.transient3d document posted to the 2D thermal routes is refused there, before any job starts.

def test_kept_frames_are_float32_of_the_float64_temperature_at_their_index(client):
    run_id = run_through_route(client, t3.card())
    record = client.get(f"/api/model3d/runs/{run_id}/record?frames=1,3").json()
    frames = record["surface"]["frames"]
    assert frames == sorted(set(frames)) and frames == [0, 1, 3, 4]
    run = model3d_api.runs.get(run_id)
    T = np.asarray(run.result.temperature, dtype=np.float64)[np.ix_(frames, run.kept.surface["surface_nodes"])]
    kept = np.frombuffer(base64.b64decode(record["surface"]["temperature"]), dtype="<f4").reshape(T.shape)
    worst = float(np.max(np.abs(kept.astype(np.float64) - T) / np.abs(T)))
    print(f"frames {frames}: float32 equal {np.array_equal(kept, T.astype(np.float32))}; "
          f"worst relative |float32 - float64| {worst:.3e} (bound 2^-24 = {2.0 ** -24:.3e})")
    assert np.array_equal(kept, T.astype(np.float32))
    assert worst <= 2.0 ** -24


def test_studio_s_refusals_take_their_numbers_from_the_guards_constants(monkeypatch):
    monkeypatch.setattr(heat3d_transient, "MAXIMUM_VALUES", 12_345_678)
    monkeypatch.setattr(heat3d_transient, "MAXIMUM_TIMES", 7)
    doc = t3.card(times=[i * 1e-4 for i in range(8)])
    assert heat3d_transient.size_refusal(doc, 2_000_000) == (
        "8 times × 2,000,000 nodes is over the 12,345,678 values a run keeps; use fewer times or a coarser mesh.")

    class Refused(Exception):
        def __init__(self, status, words, code=None):
            super().__init__(words)
    with pytest.raises(Refused, match=r"^The study has 8 times; the 3D transient run takes at most 7 times\.$"):
        heat3d_transient.read(doc, Refused)
    monkeypatch.setattr(heat3d_transient, "MAXIMUM_TIMES", 200)
    monkeypatch.setattr(heat3d_transient, "CAPACITY_RANGE", (1e4, 1e7))
    monkeypatch.setattr(heat3d_transient, "INITIAL_RANGE", (2.0, 1500.0))
    hot = t3.card()
    hot["materials"]["Cu"]["volumetric_heat_capacity"] = "5e3 J/(m^3 K)"
    with pytest.raises(Refused, match=r"^Heat capacity of Cu is 5000 J/\(m³ K\); Studio takes 1e4 to 1e7\.$"):
        heat3d_transient.read(hot, Refused)
    cold = t3.card()
    cold["physics"]["heat"]["initial_temperature"] = "1.5 K"
    cold["physics"]["heat"]["prescribed_temperature"] = {"z0": "1.5 K"}
    with pytest.raises(Refused, match=r"^Initial temperature 1\.5 K is outside 2 to 1500 K\.$"):
        heat3d_transient.read(cold, Refused)


@pytest.mark.parametrize("route, message", [
    ("/api/thermal/transient/validate", "transient route accepts one thermal.transient2d entry"),
    ("/api/thermal/transient/run", "transient route accepts one thermal.transient2d entry"),
    ("/api/thermal/validate", "thermal Studio accepts one thermal.steady2d entry"),
    ("/api/thermal/run", "thermal Studio accepts one thermal.steady2d entry")])
def test_a_transient_3d_document_is_refused_by_the_2d_thermal_routes_before_any_job(client, route, message):
    from simcase.studio import server
    before = len(server._thermal_jobs._records)
    reply = client.post(route, json={"doc": t3.card(), "client_revision": 1, "request_seq": 1})
    assert reply.status_code == 400
    assert reply.json()["error"]["code"] == "unsupported_physics"
    assert reply.json()["error"]["message"] == message
    assert len(server._thermal_jobs._records) == before


def test_the_page_s_limits_are_studio_s():
    """The page formats its guards' numbers from its own constants; they equal the server's."""
    import re
    from pathlib import Path
    text = (Path(heat3d_runs.__file__).parent / "static" / "workspace-model3d-transient.mjs").read_text(encoding="utf-8")
    number = r"([0-9.e+]+)"
    assert float(re.search(rf"export const MAX_TIMES={number};", text).group(1)) == heat3d_transient.MAXIMUM_TIMES
    cap = re.search(rf"export const CAPACITY_RANGE=Object.freeze\(\[{number},{number}\]\);", text)
    ini = re.search(rf"export const INITIAL_RANGE=Object.freeze\(\[{number},{number}\]\);", text)
    assert (float(cap.group(1)), float(cap.group(2))) == heat3d_transient.CAPACITY_RANGE
    assert (float(ini.group(1)), float(ini.group(2))) == heat3d_transient.INITIAL_RANGE
