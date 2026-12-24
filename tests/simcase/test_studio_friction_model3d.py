# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of a frictional ``mechanics.contact3d`` document and of a ``mechanics.hyperelasticity3d`` document
with a ``model`` (F1), through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation, 2026-12-20; never loosened). rel(a, b) = max|a - b| /
max(max|b|, S), S the reference array's largest absolute entry. Every numeric check is run with
OPENBLAS_NUM_THREADS=1 under OPENBLAS_CORETYPE=Haswell and SkylakeX.

- I2: the four documents of studio_session_fixtures/model3d-friction-model-documents.json (the friction example,
  the same with a pair coefficient, Mooney-Rivlin, Ogden; the screen's setters write them, I1 in
  studio_model3d_friction_model.cjs), and the two model documents at element_order 1: the route's result,
  ``solve_<kind>`` on the kept mesh read back and ``simcase.run`` agree within rel <= 1e-9 per float array, integer
  arrays exactly. I3: the CLI's fields.npz within the same bound. I4: the record equals the one written from the
  direct result; its document is the input; its friction coefficients and model are simcase.run's summary's.
- A1: the engine test's sheared block on a rigid plane, stick (0.99 of the threshold) and slip (1.01, 30 degrees):
  at both load factors the state, the pressure, |t_t|, |s| and u_x of the route's answers against the uniform state,
  rel <= 1e-6. A2: friction 0 at one load factor against the frictionless document, rel <= 1e-6. A3: Mooney-Rivlin
  and Ogden stretched to 1.5 against the principal-stretch laws of the engine test, rel <= 1e-6.
- S1: every step's surface u, contact pressure and state are the result's history; at the last step the mapping
  equals the result's contact arrays. S2: step and mode refusals. R1: the engine's refusals.
"""
import base64
import copy
import functools
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, DocumentError, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import contact_friction3d_runs, heat3d_runs, model3d_api, run_kinds  # noqa: E402

import test_mechanics_contact3d as mc  # noqa: E402
import test_mechanics_hyperelasticity3d as mh  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DOCUMENTS = json.loads((Path(__file__).parent / "studio_session_fixtures" / "model3d-friction-model-documents.json")
                       .read_text(encoding="utf-8"))
WAIT = 600.0
BOUND = 1e-9
CLOSED_FORM = 1e-6
SOLVERS = {"mechanics.contact3d": simcase.solve_contact3d,
           "mechanics.hyperelasticity3d": simcase.solve_hyperelasticity3d}


@pytest.fixture
def client():
    yield TestClient(app_())
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def app_():
    from simcase.studio import app
    return app


def document(name, order=None):
    doc = copy.deepcopy(DOCUMENTS[name])
    if order == 1:
        next(iter(doc["physics"].values())).pop("element_order", None)
    return doc


@functools.lru_cache(maxsize=None)
def whole_run(name, order=None):
    """simcase.run of a document, solved once: I2 compares its arrays, I4 its summary."""
    return run(Document.from_dict(document(name, order)), verbose=False)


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
    return model3d_api.runs.get(run_id)


def counts():
    return model3d_api.jobs.processes_started, sorted(model3d_api.jobs.jobs), sorted(model3d_api.runs.runs)


def rel(a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    scale = max(float(np.max(np.abs(b), initial=0.0)), np.finfo(float).tiny)
    return float(np.max(np.abs(a - b), initial=0.0)) / scale


def compare_arrays(got, want, label):
    assert sorted(got) == sorted(want), label
    worst = 0.0
    for key in want:
        a, b = np.asarray(got[key]), np.asarray(want[key])
        assert a.shape == b.shape, (label, key)
        if b.dtype.kind == "f":
            r = rel(a, b)
            worst = max(worst, r)
            assert r <= BOUND, (label, key, r)
        else:
            assert np.array_equal(a, b), (label, key)
    return worst


def surface(client, run_id, **params):
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params=params)
    assert reply.status_code == 200, reply.text
    return reply.json()


def decoded(answer, width=None):
    a = np.frombuffer(base64.b64decode(answer["values"]), dtype="<f4").astype(np.float64)
    return a.reshape(-1, width) if width else a


def surface_nodes(run_id):
    return np.asarray(held(run_id).kept.surface["surface_nodes"], dtype=np.int64)


# ----------------------------------------------------------------------------- I2-I4

I2_CASES = [("friction", None), ("friction_pair", None), ("mooney_rivlin", None), ("ogden", None),
            ("mooney_rivlin", 1), ("ogden", 1)]


@pytest.mark.parametrize("name, order", I2_CASES, ids=[f"{n}-{o or 'doc'}" for n, o in I2_CASES])
def test_i2_the_route_equals_the_solve_on_the_kept_mesh_and_simcase_run(client, name, order):
    doc = document(name, order)
    run_id = done(client, copy.deepcopy(doc))
    route = held(run_id)
    kind = run_kinds.kind_of(doc)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    direct = SOLVERS[kind](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = whole_run(name, order)
    got = route.result.arrays()
    worst = max(compare_arrays(got, direct.arrays(), f"{name}: solve"), compare_arrays(got, whole.arrays(), f"{name}: run"))
    bits = all(np.asarray(got[k]).tobytes() == np.asarray(whole.arrays()[k]).tobytes() for k in got)
    print(f"I2 {name} {order or ''}: largest rel {worst:.3g}; bit equal to simcase.run: {bits}")


def test_i2_the_friction_document_s_load_factors_resolve_as_the_engine_test_writes_them():
    """The screen writes the load factors as the engine test F-I1 writes them, a tagged array: the same SI values."""
    ours = Document.from_dict(document("friction")).resolved_inputs()
    theirs = Document.from_dict(mc.block(friction_coefficient=0.5, load_factors={"values": mc.PATH})).resolved_inputs()
    pick = lambda inputs: {k: v["value"] for k, v in inputs.items()  # noqa: E731
                           if k.startswith("physics.indent.load_factors") or k.endswith("friction_coefficient")}
    assert pick(ours) == pick(theirs) and pick(ours)


@pytest.mark.parametrize("name", ["friction", "ogden"])
def test_i3_the_cli_writes_the_route_s_arrays(client, name, tmp_path):
    doc = document(name)
    run_id = done(client, copy.deepcopy(doc))
    model = tmp_path / "model.json"
    model.write_text(json.dumps(doc), encoding="utf-8")
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(model), "-o", str(out), "-q"], check=True, cwd=ROOT)
    with np.load(out / "fields.npz") as npz:
        saved = {k: npz[k] for k in held(run_id).result.arrays()}
    print(f"I3 {name}: largest rel {compare_arrays(held(run_id).result.arrays(), saved, name):.3g}")


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


@pytest.mark.parametrize("name, record", [("friction", "mechanics-contact3d-friction-run-v1"),
                                          ("friction_pair", "mechanics-contact3d-friction-run-v1"),
                                          ("mooney_rivlin", "mechanics-hyperelasticity3d-run-v1"),
                                          ("ogden", "mechanics-hyperelasticity3d-run-v1")])
def test_i4_the_record_holds_the_document_s_values(client, name, record):
    doc = document(name)
    run_id = done(client, copy.deepcopy(doc))
    route_record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    runs, route = model3d_api.runs, held(run_id)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    result = SOLVERS[run_kinds.kind_of(doc)](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    direct = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                             status="done", step="done", reused=route.reused, route=route.route, kept=route.kept,
                             unit=route.unit, pm_per_unit=route.pm_per_unit)
    direct.result = result
    direct.values = runs._values(direct, result, route.kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    assert route_record["result"] == record
    assert canonical(route_record) == canonical(runs.record(direct.id))
    assert route_record["document"] == doc
    summary = whole_run(name).summary()
    values = route_record["values"]
    if name.startswith("friction"):
        got = {pair: item["friction_coefficient"]["value"] for pair, item in values["contact"].items()}
        assert got == {pair: item["friction_coefficient"]["value"] for pair, item in summary["contact"].items()}
        assert got == {"ball": 0.5 if name == "friction" else 0.3}
    else:
        assert values["model"] == summary["model"] == next(iter(doc["physics"].values()))["model"]


# ----------------------------------------------------------------------------- A1-A3

@pytest.mark.parametrize("ratio, angle, slipping", [(0.99, 0.0, False), (1.01, 30.0, True)], ids=["stick", "slip"])
def test_a1_the_sheared_block_takes_the_exact_uniform_states(client, ratio, angle, slipping):
    data, d, dt = mc.sheared_block(ratio, angle)
    run_id = done(client, data)
    nodes = surface_nodes(run_id)
    x = np.asarray(held(run_id).result.mesh.nodes)[nodes]
    slave = np.isclose(x[:, 2], 0.0)
    for k, s in enumerate((0.5, 1.0), start=1):
        state = decoded(surface(client, run_id, field="contact_state", step=str(k)))
        assert np.all(state[slave] == (2 if slipping else 1)) and np.all(state[~slave] == 0), k
        eps = -s * mc.FA_DN / mc.FA_H
        pressure = -(mc.FA_LAM + 2 * mc.FA_G) * eps
        slip_total = s * (dt - mc.FA_THRESHOLD) if slipping else 0.0
        tau = mc.FA_G * (s * dt - slip_total) / mc.FA_H
        p = decoded(surface(client, run_id, field="contact_pressure", step=str(k)))[slave]
        t = decoded(surface(client, run_id, field="tangential_traction", step=str(k)))[slave]
        g = decoded(surface(client, run_id, field="slip", step=str(k)))[slave]
        assert rel(p, np.full_like(p, pressure)) <= CLOSED_FORM, (k, rel(p, np.full_like(p, pressure)))
        assert rel(t, np.full_like(t, tau)) <= CLOSED_FORM, (k, rel(t, np.full_like(t, tau)))
        if slipping:
            assert rel(t, np.full_like(t, mc.FA_MU * pressure)) <= CLOSED_FORM
            assert rel(g, np.full_like(g, slip_total)) <= CLOSED_FORM, (k, rel(g, np.full_like(g, slip_total)))
        else:                                   # zero to rounding, on the slip's scale |D_t| (the engine test's)
            assert np.max(g) <= CLOSED_FORM * dt, (k, np.max(g))
        z = x[:, 2] / mc.FA_H
        ux = slip_total * d[0] + z * (s * dt * d[0] - slip_total * d[0])
        got = decoded(surface(client, run_id, field="displacement_x", step=str(k)))
        assert rel(got, ux) <= CLOSED_FORM, (k, rel(got, ux))
        print(f"A1 {'slip' if slipping else 'stick'} step {k}: p {p.min()!r}..{p.max()!r} (ref {pressure!r}); "
              f"|t| {t.min()!r}..{t.max()!r} (ref {tau!r}); |s| max {g.max()!r} (ref {slip_total!r})")


def test_a2_friction_zero_at_one_load_factor_is_the_frictionless_solution(client):
    frictionless = done(client, mc.plane_block())
    zero = mc.plane_block()
    zero["physics"]["indent"].update(friction_coefficient=0, load_factors={"values": [1]})
    frictional = done(client, zero)
    for field in ("displacement", "contact_pressure"):
        a = decoded(surface(client, frictional, field=field))
        b = decoded(surface(client, frictionless, field=field))
        assert rel(a, b) <= CLOSED_FORM, (field, rel(a, b))
    assert client.get(f"/api/model3d/runs/{frictional}/record").json()["result"] == "mechanics-contact3d-friction-run-v1"


@pytest.mark.parametrize("kind", ["mooney_rivlin", "ogden"])
def test_a3_the_models_follow_their_principal_stretch_laws(client, kind):
    law = mh.LAWS[kind]
    data = mh.with_model(mh.unit_material(mh.block(1)), kind)
    run_id = done(client, data)
    b = mh.lateral_of(law, [1.5], 2)
    p, _w = law([1.5, b, b])
    stretch = decoded(surface(client, run_id, field="stretch"))
    ratio = decoded(surface(client, run_id, field="volume_ratio"))
    assert rel(stretch, np.full_like(stretch, 1.5)) <= CLOSED_FORM
    assert rel(ratio, np.full_like(ratio, 1.5 * b * b)) <= CLOSED_FORM
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    reaction = values["reaction_force_by_support"]["left"]["value"][0]
    want = -p[0] * mh.LY * mh.LZ
    assert abs(reaction - want) <= CLOSED_FORM * abs(want), (reaction, want)
    assert values["model"]["type"] == kind
    print(f"A3 {kind}: J {ratio.min()!r} (ref {1.5 * b * b!r}); reaction {reaction!r} (ref {want!r})")


# ----------------------------------------------------------------------------- S1, S2, R1

def test_s1_every_step_s_surface_is_the_result_s_history(client):
    run_id = done(client, document("friction"))
    result = held(run_id).result
    nodes = surface_nodes(run_id)
    n = len(result.history)
    for k in range(1, n + 1):
        u = surface(client, run_id, field="displacement", step=str(k))
        assert (u["step"], u["steps"]) == (k, n)
        assert base64.b64decode(u["values"]) == np.asarray(result.history[k - 1].displacement)[nodes].astype("<f4").tobytes()
        c = contact_friction3d_runs.step_contact(result, k - 1)
        for field, values in (("contact_pressure", c["contact_pressure"]), ("contact_state", c["contact_state"])):
            want = np.zeros(len(result.mesh.nodes))
            np.maximum.at(want, c["contact_node_ids"], np.asarray(values, dtype=np.float64))
            got = base64.b64decode(surface(client, run_id, field=field, step=str(k))["values"])
            assert got == want[nodes].astype("<f4").tobytes(), (field, k)
    last = contact_friction3d_runs.step_contact(result, n - 1)
    arrays = result.contact_arrays()
    for key in ("contact_node_ids", "contact_state", "contact_pressure", "gap", "tangential_traction", "slip"):
        assert np.array_equal(last[key], arrays[key]), key


def test_s2_steps_and_modes(client):
    run_id = done(client, document("friction"))
    for bad in ("0", "6", "1.5", "x"):
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"step": bad})
        assert (reply.status_code, reply.json()) == (400, {"detail": "step: 1 to 5"}), bad
    assert surface(client, run_id, field="stress_xx", step="2")["step"] == 2      # every field at every step
    assert client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": "1"}).json() == {
        "detail": "mode: a mechanics.contact3d run has no modes"}
    frictionless = done(client, mc.plane_block())
    assert client.get(f"/api/model3d/runs/{frictionless}/surface", params={"step": "1"}).json() == {
        "detail": "step: a mechanics.contact3d run has no load steps"}
    csv = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv", params={"field": "slip", "step": "3"})
    assert csv.status_code == 200 and "# load step: 3 of 5 (load factor 0.75)" in csv.text


def engine_refusal(doc):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(copy.deepcopy(doc))
    exc = err.value
    errors = [d for d in exc.diagnostics or [] if d.severity == "error"]
    d = errors[0] if len(errors) == 1 else exc
    return {"detail": d.message, "code": d.code, "path": d.path}


def _changed(name, change):
    doc = document(name)
    change(next(iter(doc["physics"].values())))
    return doc


R1_CASES = {
    "negative coefficient": lambda: _changed("friction", lambda p: p.update(friction_coefficient=-0.1)),
    "load_factors without friction": lambda: _changed("friction", lambda p: p.pop("friction_coefficient")),
    "c01_fraction outside [0, 1]": lambda: _changed("mooney_rivlin", lambda p: p["model"].update(c01_fraction=1.5)),
    "Ogden term with weight x exponent <= 0": lambda: _changed(
        "ogden", lambda p: p["model"]["terms"].__setitem__(0, {"weight": 1, "exponent": -1.3})),
    "7 Ogden terms": lambda: _changed("ogden", lambda p: p["model"].update(terms=[{"weight": 1, "exponent": 2}] * 7)),
    "a key of another model": lambda: _changed("ogden", lambda p: p["model"].update(c01_fraction=0.3)),
}


@pytest.mark.parametrize("case", list(R1_CASES))
def test_r1_the_engine_s_refusals_keep_its_words_and_path(client, case):
    doc = R1_CASES[case]()
    want = engine_refusal(doc)
    before = counts()
    reply = client.post("/api/model3d/run", json={"doc": doc})
    print(f"R1 {case}: {reply.json()}")
    assert reply.status_code == 400 and reply.json() == want
    assert counts() == before


def test_frictional_documents_take_the_variant_row():
    assert run_kinds.for_document(document("friction")) is run_kinds.FRICTION
    assert run_kinds.for_document(document("friction_pair")) is run_kinds.FRICTION
    assert run_kinds.for_document(mc.plane_block()) is run_kinds.RUN_KINDS["mechanics.contact3d"]
    assert len(run_kinds.RUN_KINDS) == 26                    # W1, M2 added the electromagnetic, acoustic, magnetic and piezoelectric kinds; R12 topology; 3D flow two; X1 explicit dynamics; moving conductors


# ----------------------------------------------------------------------------- K7 of the large-sliding kind
#: registered with large sliding in mechanics.contact3d (2026-12-24, amendment 1): the step view shows every row of a
#: large-sliding path, frictionless too (the force and the plate's translation per row, the fields of the chosen row);
#: a test opens the example and reads its rows.
SLIDING_EXAMPLE = ROOT / "examples" / "simcase" / "sliding_block_on_plane.json"
STATIC = Path(contact_friction3d_runs.__file__).resolve().parent / "static"


def _page_table(values, result):
    """The page script's step table (stepHeader, stepRows) of a run's values, in Node."""
    import shutil
    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js is not installed")
    script = ("const N=await import(process.argv[1]);const v=JSON.parse(require('fs').readFileSync(0,'utf8'));"
              "console.log(JSON.stringify({header:N.stepHeader(v.result,v.values),rows:N.stepRows(v.values,v.result)}));")
    done_ = subprocess.run([node, "--input-type=commonjs", "-e", f"(async()=>{{{script}}})()",
                            (STATIC / "workspace-model3d-nonlinear.mjs").as_uri()],
                           input=json.dumps({"values": values, "result": result}), capture_output=True, text=True,
                           encoding="utf-8", timeout=60)
    assert done_.returncode == 0, done_.stderr
    return json.loads(done_.stdout)


@pytest.mark.parametrize("friction", [True, False], ids=["frictional", "frictionless"])
def test_k7_the_step_view_shows_every_row_of_a_large_sliding_path(client, friction):
    doc = json.loads(SLIDING_EXAMPLE.read_text(encoding="utf-8"))
    if not friction:
        doc["physics"]["slide"].pop("friction_coefficient")
    assert run_kinds.for_document(doc) is run_kinds.FRICTION
    run_id = done(client, doc)
    result = held(run_id).result
    status = client.get(f"/api/model3d/runs/{run_id}/record").json()
    values = status["values"]
    want = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert len(values["steps"]) == len(want.engine.steps) == 5
    for k, (row, step) in enumerate(zip(values["steps"], want.engine.steps)):
        c = row["contact"]["base"]
        assert c["contact_force"]["value"] == [float(v) for v in step.contact[0].contact_force]
        assert c["translation"]["value"] == [0.0, 0.0, 3e-06]
        assert row["load_factor"]["value"] == [0, 0.25, 0.5, 0.75, 1][k]
    nodes = surface_nodes(run_id)
    for k in (1, 5):
        u = surface(client, run_id, field="displacement", step=str(k))
        assert base64.b64decode(u["values"]) == np.asarray(want.history[k - 1].displacement)[nodes].astype("<f4").tobytes()
        p = surface(client, run_id, field="contact_pressure", step=str(k))
        c = contact_friction3d_runs.step_contact(result, k - 1)
        expected = np.zeros(len(result.mesh.nodes))
        np.maximum.at(expected, c["contact_node_ids"], c["contact_pressure"])
        assert base64.b64decode(p["values"]) == expected[nodes].astype("<f4").tobytes()
    table = _page_table(values, status["result"])
    assert table["header"][-2:] == ["Contact force", "Rigid translation"]
    assert table["header"][3] == ("Stick / slip nodes" if friction else "Active nodes")
    assert [r[0] for r in table["rows"]] == ["1", "2", "3", "4", "5"]
    assert all(r[-1] == "base (0, 0, 0.000003) m" for r in table["rows"])
