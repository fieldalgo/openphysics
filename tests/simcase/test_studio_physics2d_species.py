# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Species transport on Studio's 2D physics page: ``species.transport2d`` through the species adapter
(``physics2d_species``), registered before the code (2026-12-23). Its thresholds are the registration's.

- SP1: the route's ``result_sha256`` is the SHA-256 of every array of ``simcase.run`` for the shipped tubular reactor,
  the shipped Stokes channel at 1 mm (where the flow's corner split splits a triangle) and the page's filling tube
  (in time). The solve on the kind's mesh equals ``run`` bit for bit: ``test_species_transport2d_exports.py``.
- SP2: the record equals the result: the fields and the vector after float32 within 1e-6 of the largest entry, the
  mesh exactly (the solve's split mesh), the rows and values the summary's or the states' numbers exactly, the
  history within 1e-12 relative of an independent numpy Σ w c.
- SP4: the kept instants (in time): at most 101, the first and the last, no state shifted.
- SP5: the record bound before the solve; the estimate at or above the record, within 2 %.
- SP6: at least eight refusals in the kind's words at their paths through the check route, and a solve that does
  not converge after meshing (no record; the earlier run stays its own).
- SP7: Cancel ends the child within 2 s and keeps no record; the next run is SP1's.
- P7: the steady tube and three instants of the filling tube on stored meshes against their record fixtures
  (``studio_physics2d_species_fixtures.py``): float64 within 1e-9 of scale, float32 within 1e-6, under 2 MB.
SP3 (the species choice through the page's modules) and K (the setters) are in ``test_studio_physics2d_species_page.py``
and ``studio_physics2d_species.cjs``.
"""
from __future__ import annotations

import copy
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document, run
from simcase.studio import physics2d_child, physics2d_runs, physics2d_species
from simcase.studio.physics2d_runs import text_of
from simcase.studio.server import app

from studio_physics2d_cases import f32, f64, u32

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
STATIC = Path(physics2d_species.__file__).parent / "static"


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def page_example(name) -> dict:
    shipped = json.loads((STATIC / "physics2d-species-examples.json").read_text(encoding="utf-8"))
    return copy.deepcopy(next(x for x in shipped if x["name"] == name)["document"])


def tube() -> dict:
    return example("species_tubular_reactor")


def channel() -> dict:
    """The shipped Stokes channel at 1 mm: the flow's corner split splits one triangle (164 -> 166)."""
    d = example("species_channel_stokes_reactor")
    d["mesh"]["element_size"] = "1 mm"
    return d


def reordered() -> dict:
    """The shipped tube with its species written C, A, B: the record follows the document's order, not a sorted one."""
    d = tube()
    sp = d["physics"]["reactor"]["species"]
    d["physics"]["reactor"]["species"] = {n: sp[n] for n in ("C", "A", "B")}
    return d


def filling() -> dict:
    return page_example("species_tube_filling")


def channel_in_time() -> dict:
    """The channel at 1 mm in time, starting empty: the flow block's record in time (pressure and vector once)."""
    d = channel()
    p = d["physics"]["reactor"]
    p.update(initial_concentration={n: "0 mol/m^3" for n in "ABC"}, relative_tolerance=1e-3,
             concentration_tolerance="1e-6 mol/m^3")
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2, 4]}}
    return d


CASES = {"tube": tube, "reordered": reordered, "channel": channel, "filling": filling, "channel_in_time": channel_in_time}


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def route(client, doc, timeout=300.0):
    reply = client.post("/api/physics2d/run", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    start = time.monotonic()
    while True:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout
        time.sleep(0.05)
    record = client.get(f"/api/physics2d/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record


_ROUTED, _DIRECT = {}, {}


def routed(client, name):
    if name not in _ROUTED:
        doc = CASES[name]()
        _ROUTED[name] = (doc, *route(client, doc))
    return _ROUTED[name]


def direct(name):
    if name not in _DIRECT:
        _DIRECT[name] = run(Document.from_dict(CASES[name]()), verbose=False)
    return _DIRECT[name]


def close32(b64, exact, what):
    exact = np.asarray(exact, dtype=np.float64)
    got = f32(b64)
    assert got.shape == exact.ravel().shape, what
    assert np.max(np.abs(got - exact.ravel())) <= 1e-6 * max(float(np.abs(exact).max()), 1e-300), what


def lumped_amounts(nodes, triangles, concentration):
    """The test's own Σ wᵢ cᵢ: each triangle's area (a 2D cross product) shared equally by its three vertices."""
    p = np.asarray(nodes, dtype=np.float64)[np.asarray(triangles)]
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    w = np.bincount(np.asarray(triangles).ravel(), weights=np.repeat(area / 3.0, 3), minlength=len(nodes))
    return np.asarray(concentration, dtype=np.float64) @ w


# --------------------------------------------------------------------------------------------------- the adapter

def test_the_types_route_names_the_species_adapter(client):
    adapters = {a["adapter"]: a for a in client.get("/api/physics2d/types").json()["adapters"]}
    assert adapters["species2d"]["types"] == ["species.transport2d"]
    assert adapters["species2d"]["max_triangles"] == physics2d_species.MAX_TRIANGLES == 40_000


def test_the_page_examples_are_the_shipped_files_and_its_own_filling_tube():
    shipped = json.loads((STATIC / "physics2d-species-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["species_tubular_reactor", "species_channel_stokes_reactor",
                                            "species_tube_filling"]
    for x in shipped[:2]:
        assert x["document"] == example(x["name"])
    fill = shipped[2]["document"]
    # the page's own example: the shipped tube, empty at 0 s, to 120 s; its settings are in its title
    assert fill["study"] == {"type": "transient", "time": {"unit": "s", "values": list(range(0, 121, 10))}}
    assert "12 study intervals of 10 s" in shipped[2]["title"] and "relative tolerance 1e-3" in shipped[2]["title"]
    p, shipped_tube = fill["physics"]["reactor"], tube()["physics"]["reactor"]
    assert {k: v for k, v in p.items() if k not in physics2d_species_transient_keys()} == shipped_tube


def physics2d_species_transient_keys():
    return {"initial_concentration", "time_stepping", "relative_tolerance", "concentration_tolerance"}


#: the filling tube's adaptive steps: 125 accepted and 0 rejected, measured 2027-01-01 (53 and 0 on 2026-12-23, before
#: galerkin bounded every adaptive step by 1/8 of its output interval, MAX_STEP_SHARE: at least 96 steps over the 12
#: intervals of 10 s); a step count, not a wall-clock time, is bounded, so a busy runner does not fail it. The bound was
#: 60 and was raised to 135 by decision on 2027-01-01.
FILLING_MAX_STEPS = 135


def test_the_filling_tube_takes_few_steps_and_fills_up():
    result = direct("filling")
    c = result.arrays()["concentration"]                      # (K, S, N)
    amounts = lumped_amounts(result.mesh.nodes, result.mesh.triangles, c[:, 0])
    steps = result.solved.accepted_steps + result.solved.rejected_steps
    print(f"filling tube: {result.solved.accepted_steps} accepted and {result.solved.rejected_steps} rejected steps; "
          f"amount of A {amounts[1]:.3g} to {amounts[-1]:.3g} mol/m")
    assert steps <= FILLING_MAX_STEPS
    assert np.all(np.diff(amounts) > 0) and amounts[0] == 0.0


# --------------------------------------------------------------------------------------------------- SP1, SP2

@pytest.mark.parametrize("name", ["tube", "channel", "filling"])
def test_sp1_the_route_is_simcase_run(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct(name).arrays().items())}


def test_sp1_the_channel_at_1_mm_is_split():
    result = direct("channel")
    assert result.flow.split_corner_triangles == 1 and len(result.mesh.triangles) == 166


def warnings_of(result):
    """The run's warnings as every 2D record writes them (code, path, message and the document's acknowledgement)."""
    from simcase.studio import run_warnings
    return run_warnings.of(result)


def check_rows(record, s, result):
    rows = record["boundary"]["rows"]
    tags = sorted(result.mesh.boundary_edges)
    assert [r["name"] for r in rows] == [f"{t} · {nm}" for nm in s["species"] for t in tags]
    for r in rows:
        table = s["balance"][r["species"]]
        assert r["diffusive_inflow"] == table["diffusive_inflow"].get(r["boundary"])
        assert r["advective_inflow"] == table["advective_inflow"][r["boundary"]]


def check_mesh(record, a):
    m = record["mesh"]
    assert np.array_equal(f64(m["nodes"]).reshape(-1, 2), a["node_coordinates"])
    assert np.array_equal(u32(m["triangles"]).reshape(-1, 3), a["triangles"])
    if "edges" in a:
        assert np.array_equal(u32(m["edges"]).reshape(-1, 2), a["edges"])


@pytest.mark.parametrize("name", ["tube", "reordered", "channel"])
def test_sp2_a_steady_record_is_the_result(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    result = direct(name)
    a, s = result.arrays(), result.summary()
    check_mesh(record, a)
    species = s["species"]
    fields = {f["name"]: f for f in record["fields"]}
    names = [f"concentration_{nm}" for nm in species] + [f"reaction_rate_{i}" for i in range(len(a["reaction_rate_density"]))]
    names += ["heat_source_density"] if "heat_source_density" in a else []
    names += ["pressure"] if result.flow is not None else []
    assert [f["name"] for f in record["fields"]] == names           # species in the document's order
    assert species == list(CASES[name]()["physics"]["reactor"]["species"])
    assert record["default_field"] == f"concentration_{species[0]}"
    for i, nm in enumerate(species):
        close32(fields[f"concentration_{nm}"]["values"], a["concentration"][i], nm)
    for i, rate in enumerate(a["reaction_rate_density"]):
        close32(fields[f"reaction_rate_{i}"]["values"], rate, i)
    titles = {"tube": ["rate of A → B", "rate of B → C"], "channel": ["rate of A + B → C"]}
    if name in titles:   # each rate is named by its reaction, not by its index
        assert [fields[f"reaction_rate_{i}"]["title"] for i in range(len(a["reaction_rate_density"]))] == titles[name]
    if result.flow is None:
        assert record["vector"] is None and "pressure" not in fields
    else:
        close32(fields["pressure"]["values"], a["pressure"], "pressure")
        assert record["vector"]["interpolation"] == "p2"
        close32(record["vector"]["values"], a["velocity"], "velocity")
    check_rows(record, s, result)
    values = {row[0]: row[1] for row in record["values"]}
    assert values["Newton iterations"] == s["study"]["newton_iterations"]
    assert values["Relative residual (scaled)"] == s["study"]["relative_residual"]
    assert values["Largest cell Péclet number"] == s["maximum_cell_peclet_number"]
    for nm in species:
        assert values[f"Minimum concentration {nm}"] == s["minimum_concentration"][nm]["value"]
        assert values[f"Nodes below 0, {nm}"] == s["negative_node_count"][nm]
        assert values[f"Balance closure {nm}"] == s["balance"][nm]["closure"]
        assert values[f"Production {nm}"] == s["balance"][nm]["production"]
    if result.flow is not None:
        assert values["Flow: net volume flow, share of the largest boundary flow (a report)"] == \
            s["flow"]["net_volume_flow_share"]
        assert values["Flow: largest |div u|·h/U (a report)"] == s["flow"]["maximum_divergence_ratio"]
    assert record["warnings"] == warnings_of(result) and record["history"] is None and "time" not in record


@pytest.mark.parametrize("name", ["filling", "channel_in_time"])
def test_sp2_sp4_a_record_in_time_is_the_result_at_every_kept_instant(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    result = direct(name)
    a, s = result.arrays(), result.summary()
    times, conc = a["time"], a["concentration"]
    species = s["species"]
    check_mesh(record, a)
    # SP4: the kept instants, the first and the last, every state at its own time
    kept = physics2d_species.kept_instants(len(times))
    assert len(kept) <= 101 and kept[0] == 0 and kept[-1] == len(times) - 1 and kept == sorted(set(kept))
    assert record["time"]["values"] == [float(times[k]) for k in kept] and record["time"]["of"] == len(times)
    # no reaction rate in time: they are the last state's only
    assert [f["name"] for f in record["fields"]] == [f"concentration_{nm}" for nm in species] + (
        ["pressure"] if result.flow is not None else [])
    assert set(record["steps"]["fields"]) == {f"concentration_{nm}" for nm in species}
    for j, k in enumerate(kept):
        for i, nm in enumerate(species):
            close32(record["steps"]["fields"][f"concentration_{nm}"][j], conc[k, i], (nm, k))
        values = {row[0]: row[1] for row in record["steps"]["values"][j]}
        st = result.solved.states[k]
        for nm in species:
            assert values[f"Minimum concentration {nm}"] == float(st.minimum_concentration[nm])
            assert values[f"Nodes below 0, {nm}"] == int(st.negative_node_count[nm])
            assert values[f"Balance closure {nm}"] == s["balance"][nm]["closure"]
        assert values["Largest cell Péclet number"] == float(st.maximum_cell_peclet_number)
        assert values["Steps accepted (the run's)"] == s["study"]["accepted_steps"]
        assert values["Steps rejected (the run's)"] == s["study"]["rejected_steps"]
    assert record["values"] == record["steps"]["values"][-1]
    for i, nm in enumerate(species):
        close32(next(f for f in record["fields"] if f["name"] == f"concentration_{nm}")["values"], conc[-1, i], nm)
    if result.flow is not None:              # solved once and steady: the same at every instant (no steps)
        close32(record["vector"]["values"], a["velocity"], "velocity")
        assert "vector" not in record["steps"]
    # the rows: the run's totals, the same at every instant
    check_rows(record, s, result)
    assert "boundary_rows" not in record["steps"] and "over the whole run" in record["boundary"]["note"]
    # the history: Σ w c of each species at every study time, within 1e-12 of the test's own sum
    h = record["history"]
    assert h["x"]["values"] == [float(t) for t in times] and [x["name"] for x in h["series"]] == species
    for i, x in enumerate(h["series"]):
        exact = lumped_amounts(a["node_coordinates"], a["triangles"], conc[:, i, :])
        assert np.max(np.abs(np.asarray(x["values"]) - exact)) <= 1e-12 * max(float(np.abs(exact).max()), 1e-300)
    assert record["warnings"] == warnings_of(result)


def test_sp4_the_rule_of_kept_instants():
    assert physics2d_species.kept_instants(1) == [0]
    assert physics2d_species.kept_instants(101) == list(range(101))
    for n in (102, 150, 401, 20001):
        k = physics2d_species.kept_instants(n)
        assert len(k) == 101 and k[0] == 0 and k[-1] == n - 1
        gaps = np.diff(k)
        assert gaps.max() - gaps.min() <= 1


# --------------------------------------------------------------------------------------------------- SP5

def test_sp5_the_record_bound_is_refused_before_the_solve(monkeypatch):
    """The bound runs in the run's child after meshing and before the solve; here it is asked directly."""
    doc = physics2d_species.read(filling())
    meshed = physics2d_species.mesh(doc)
    assert physics2d_species.bound(doc, meshed) is None
    assert physics2d_species.bound(physics2d_species.read(tube()), physics2d_species.mesh(physics2d_species.read(tube()))) is None
    monkeypatch.setattr(physics2d_child, "RECORD_BYTES", 50_000)
    refusal = physics2d_species.bound(doc, meshed)
    assert refusal["code"] == "E-MESH-COUNT" and refusal["path"] == "study.time.values"
    assert "the record of 13 instants of 3 species" in refusal["detail"] and "from Python and the command line" in refusal["detail"]


@pytest.mark.parametrize("name", ["filling", "channel_in_time"])
def test_sp5_the_estimate_is_at_or_above_the_record_within_2_percent(client, name):
    doc, _status, record = routed(client, name)
    d = physics2d_species.read(copy.deepcopy(doc))
    estimate = physics2d_species.record_size(d, physics2d_species.mesh(d)[0])
    # the run's warnings are not known before the solve, so the estimate leaves them out (the channel in time: five
    # warnings, 4,126 bytes, measured 2027-01-01; three and 978 bytes on 2026-12-24); the route still bounds the whole record
    actual = len(text_of({**record, "warnings": []}))
    print(f"SP5 record size {name}: {actual} bytes without its warnings, estimate {estimate} ({estimate / actual:.4f})")
    assert actual <= physics2d_child.RECORD_BYTES
    assert actual <= estimate <= 1.02 * actual


def test_sp5_the_estimate_before_the_run(client):
    got = client.post("/api/physics2d/check", json={"doc": tube()}).json()
    assert got["ok"] and got["estimated_triangles"] == 2000
    S = physics2d_species
    assert got["estimated_seconds"] == pytest.approx(S.SECONDS_FACTOR * 2000 ** S.SECONDS_POWER)
    got = client.post("/api/physics2d/check", json={"doc": channel()}).json()
    assert got["estimated_seconds"] == pytest.approx(S.SECONDS_FACTOR_FLOW * 160 ** S.SECONDS_POWER_FLOW)
    got = client.post("/api/physics2d/check", json={"doc": filling()}).json()
    assert got["estimated_triangles"] == 320 and got["study_intervals"] == 12 and got["estimate_basis"] == "fast_end"
    # adaptive steps: at least 1 / galerkin's MAX_STEP_SHARE per interval (8), the engine's own bound
    from galerkin.species_transport import MAX_STEP_SHARE
    assert got["least_steps"] == 12 * round(1 / MAX_STEP_SHARE) == 96
    assert got["estimated_seconds"] == pytest.approx(physics2d_species.SECONDS_PER_TRIANGLE_STEP * 320 * 96)
    fixed = filling()
    next(iter(fixed["physics"].values()))["time_stepping"] = "fixed"
    got = client.post("/api/physics2d/check", json={"doc": fixed}).json()
    assert got["least_steps"] == 12 and got["time_stepping"] == "fixed"
    assert got["estimated_seconds"] == pytest.approx(physics2d_species.SECONDS_PER_TRIANGLE_STEP * 320 * 12)


# --------------------------------------------------------------------------------------------------- SP6

def entry(d):
    return d["physics"]["reactor"]


def _wrong_order_unit():
    """The docs' 2A -> B case: n = 2, and a first-order unit."""
    d = tube()
    entry(d)["reactions"] = [{"stoichiometry": {"A": -2, "B": 1}, "forward_rate_constant": "0.6 1/min"}]
    return d


def _pair_in_two_maps():
    d = tube()
    entry(d)["prescribed_concentration"] = {"left": {"A": "1 mol/m^3"}}
    return d


def _transient_key_in_steady():
    d = tube()
    entry(d)["initial_concentration"] = {n: "0 mol/m^3" for n in "ABC"}
    return d


def _missing_initial():
    d = filling()
    del entry(d)["initial_concentration"]["B"]
    return d


def _unknown_boundary():
    d = tube()
    entry(d)["inward_species_flux"] = {"nowhere": {"A": "1 mol/(m^2 s)"}}
    return d


def _flow_and_velocity():
    d = channel()
    entry(d)["advection_velocity"] = ["1 mm/s", "0 mm/s"]
    return d


def _axisymmetric():
    d = tube()
    d["geometry"]["components"]["tube"]["dimension"] = "axisymmetric"
    del d["geometry"]["components"]["tube"]["depth"]
    return d


def _nonpositive_diffusion():
    d = tube()
    entry(d)["species"]["B"]["diffusion_coefficient"] = "0 m^2/s"
    return d


def _reverse_orders_alone():
    d = tube()
    entry(d)["reactions"][0]["reverse_orders"] = {"A": 1}
    return d


REFUSALS = [("order_unit", _wrong_order_unit, "E-UNIT-DIMENSION", "physics.reactor.reactions[0].forward_rate_constant"),
            ("pair_in_two_maps", _pair_in_two_maps, None, None),
            ("transient_key_in_steady", _transient_key_in_steady, None, "physics.reactor.initial_concentration"),
            ("missing_initial", _missing_initial, "E-KEY-MISSING", "physics.reactor.initial_concentration"),
            ("unknown_boundary", _unknown_boundary, None, None),
            ("flow_and_velocity", _flow_and_velocity, None, "physics.reactor.flow"),
            ("axisymmetric", _axisymmetric, None, None),
            ("nonpositive_diffusion", _nonpositive_diffusion, None, None),
            ("reverse_orders_alone", _reverse_orders_alone, None, None)]


@pytest.mark.parametrize("name, build, code, path", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_sp6_refusals_in_the_kinds_words_at_their_paths(client, name, build, code, path):
    doc = build()
    with pytest.raises(simcase.DocumentError) as by_engine:
        Document.from_dict(copy.deepcopy(doc)).validate()
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert answer["ok"] is False, answer
    assert answer["detail"] == str(by_engine.value) and answer["path"] == by_engine.value.path, answer
    assert answer["code"] == by_engine.value.code
    if code is not None:
        assert answer["code"] == code
    if path is not None:
        assert answer["path"] == path
    if name == "order_unit":
        assert "total order n = 2" in answer["detail"] and "second_order_rate_constant" in answer["detail"]


def _not_converging():
    """2A -> B with k = 1e20 m^3/(mol s), no stabilization, on the filling tube in fixed steps of 10 s: the first step's
    line search finds no decrease. (The steady tube with k = 1e12, the case until 2026-12-23, converges with the engine
    of 2026-12-24, and so does every k up to 1e16 steady or adaptive.)"""
    d = filling()
    e = entry(d)
    e["reactions"] = [{"stoichiometry": {"A": -2, "B": 1}, "forward_rate_constant": "1e20 m^3/(mol s)"}]
    e["time_stepping"] = "fixed"
    d["mesh"]["element_size"] = "2.5 mm"
    d["study"]["time"]["values"] = [0, 10]
    return d


def test_sp6_a_solve_that_does_not_converge_is_refused_after_the_run_and_the_earlier_run_stays(client):
    before, kept = route(client, tube())          # a run of its own just before (the shell keeps a few finished runs)
    doc = _not_converging()
    assert client.post("/api/physics2d/check", json={"doc": doc}).json()["ok"] is True
    status, record = route(client, doc)
    with pytest.raises(simcase.DocumentError) as by_engine:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert status["status"] == "failed" and record is None
    error = status["error"]
    assert (error["code"], error["path"], error["detail"]) == ("E-DOMAIN", by_engine.value.path, str(by_engine.value))
    assert "did not converge" in error["detail"]
    again = client.get(f"/api/physics2d/runs/{before['run']}/record").json()
    assert again == kept


# --------------------------------------------------------------------------------------------------- SP7

def test_sp7_cancel_ends_the_child_within_2_s_and_the_next_run_is_sp1(client):
    doc = filling()                      # at the kind's default tolerances: about 35 s, cancelled long before
    for key in ("relative_tolerance", "concentration_tolerance"):
        del entry(doc)[key]
    reply = client.post("/api/physics2d/run", json={"doc": doc})
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while client.get(f"/api/physics2d/runs/{run_id}").json().get("triangles") is None:
        assert time.monotonic() - t0 < 60
        time.sleep(0.02)
    process = physics2d_runs.runs.get(run_id).process
    assert process is not None and process.is_alive()
    cancelled = client.post(f"/api/physics2d/runs/{run_id}/cancel", json={})
    assert cancelled.status_code == 200, cancelled.text
    t1 = time.monotonic()
    while process.is_alive() and time.monotonic() - t1 <= 2.0:
        time.sleep(0.01)
    assert not process.is_alive() and time.monotonic() - t1 <= 2.0
    assert client.get(f"/api/physics2d/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/physics2d/runs/{run_id}/record").status_code != 200
    status, record = route(client, tube())
    assert status["status"] == "done"
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(direct("tube").arrays().items())}


# --------------------------------------------------------------------------------------------------- progress

def test_the_adapters_solve_reports_progress_and_reads_only():
    """The shell's progress channel: ``solve(document, meshed, progress)`` calls it after each accepted step of a study
    in time (the time increasing to ``end_time``), and the result's arrays are ``simcase.run``'s."""
    assert physics2d_species.PROGRESS is True
    doc = physics2d_species.read(filling())
    assert physics2d_species.end_time(doc) == 120.0
    assert physics2d_species.end_time(physics2d_species.read(tube())) is None
    calls = []
    result = physics2d_species.solve(doc, physics2d_species.mesh(doc), progress=lambda t, a, r: calls.append((t, a, r)))
    assert physics2d_species.digests(result) == {k: sha(v) for k, v in sorted(direct("filling").arrays().items())}
    times = [t for t, _a, _r in calls]
    assert all(b > a for a, b in zip(times, times[1:])) and times[-1] == pytest.approx(120.0, rel=1e-14)
    assert [a for _t, a, _r in calls] == list(range(1, result.solved.accepted_steps + 1))
    assert all(isinstance(t, float) for t in times)
    steady = physics2d_species.read(tube())
    physics2d_species.solve(steady, physics2d_species.mesh(steady), progress=lambda *a: pytest.fail("steady progress"))


def test_the_status_route_reports_progress_while_a_run_in_time_runs_and_cancel_ends_it(client):
    """The shell's progress channel (the child's "progress" message beside "meshed"): while the filling tube runs at
    the kind's default tolerances (about 35 s), the status route gives ``progress`` {time, end_time, accepted_steps,
    rejected_steps} and ``elapsed_seconds``; 0 < time <= end_time, and neither the time nor the accepted steps go
    back between polls. Cancel then ends the child within 2 s and keeps no record."""
    doc = filling()
    for key in ("relative_tolerance", "concentration_tolerance"):
        del entry(doc)[key]
    run_id = client.post("/api/physics2d/run", json={"doc": doc}).json()["run"]
    seen, t0 = [], time.monotonic()
    while len(seen) < 3:
        status = client.get(f"/api/physics2d/runs/{run_id}").json()
        assert status["status"] == "running", status
        if "progress" in status and (not seen or status["progress"] != seen[-1][0]):
            seen.append((status["progress"], status["elapsed_seconds"]))
        assert time.monotonic() - t0 < 30, f"no progress in 30 s: {status}"
        time.sleep(0.1)
    for progress, elapsed in seen:
        assert set(progress) == {"time", "end_time", "accepted_steps", "rejected_steps"}, progress
        assert progress["end_time"] == 120.0 and 0 < progress["time"] <= progress["end_time"]
        assert progress["rejected_steps"] >= 0 and elapsed > 0
    for (a, ea), (b, eb) in zip(seen, seen[1:]):
        assert b["time"] >= a["time"] and b["accepted_steps"] >= a["accepted_steps"] and eb >= ea
    assert seen[-1][0]["accepted_steps"] > seen[0][0]["accepted_steps"]
    process = physics2d_runs.runs.get(run_id).process
    assert client.post(f"/api/physics2d/runs/{run_id}/cancel", json={}).status_code == 200
    t1 = time.monotonic()
    while process.is_alive() and time.monotonic() - t1 <= 2.0:
        time.sleep(0.01)
    assert not process.is_alive() and time.monotonic() - t1 <= 2.0
    assert client.get(f"/api/physics2d/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/physics2d/runs/{run_id}/record").status_code != 200


# --------------------------------------------------------------------------------------------------- P7

@pytest.mark.parametrize("name", ["tube", "filling"])
def test_p7_the_record_matches_its_fixture(name):
    import studio_physics2d_species_fixtures as fx
    want = json.loads(fx.record_path(name).read_text(encoding="utf-8"))
    got, _result = fx.fresh(name)
    problems, w64, w32 = fx.compare(got, want)
    size = fx.record_path(name).stat().st_size + fx.mesh_path(name).stat().st_size
    # the adaptive step counts are reported, not compared
    print(f"P7 {name}: float64 {w64:.2e} (limit {fx.F64_TOL:g}), float32 {w32:.2e} (limit {fx.F32_TOL:g}); "
          f"{size} bytes; steps {fx.steps_of(got)} (fixture {fx.steps_of(want)})")
    assert problems == []
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL


def test_p7_the_fixtures_are_under_2_mb():
    import studio_physics2d_species_fixtures as fx
    total = sum(fx.record_path(n).stat().st_size + fx.mesh_path(n).stat().st_size for n in fx.CASES)
    assert total <= fx.MAX_BYTES, total


def test_a_reactions_words_name_its_reactants_and_products():
    from simcase.studio.physics2d_species import reaction_title
    assert reaction_title({"stoichiometry": {"A": -1, "B": 1}}) == "A → B"
    assert reaction_title({"stoichiometry": {"A": -2, "B": -1, "C": 1}, "reverse_rate_constant": "1 1/s"}) == "2 A + B ⇌ C"
    assert reaction_title({"stoichiometry": {"A": -1}}) == "A → ∅"
