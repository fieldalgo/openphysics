# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of ``mechanics.finite_strain_plasticity3d`` (``finite_plasticity3d_runs``), its load-path curve, a
path that stops, and the page's answers (``workspace-model3d-nonlinear.mjs``, run under node from this test).

Pre-registered (fixed before implementation, 2026-12-22, with amendment 1; never loosened). rel(a, b) = max|a - b| /
max|b|. Run with OPENBLAS_NUM_THREADS=1 under OPENBLAS_CORETYPE=Haswell and SkylakeX.

- A1: the route's result against ``simcase.run`` of the same document (the bar P2, the bar P1, the cavity block, the
  stopping bar: the route's partial against ``simcase.run``'s ``error.partial``): SHA-256 of every array equal.
- A2: the record against the record built from the direct result: equal (run ids excluded).
- A3: ``values.table`` against ``result.table()``; the curve's points (page) against the table's columns: exact.
- A4: the surface at every step of the bar P2 (u, ep, det F) against the history rows: rel <= 1e-6 (float32).
- A5: the fields kept at the last factor only: refused at an earlier step in the END_ONLY words; at the last step
  equal to the result (rel <= 1e-6).
- N1: the numbers the page shows (values, steps, curve dots and axis ends, the stopped line, the warning) against
  the engine values rounded as the page rounds them (ECMAScript toPrecision, written here): equal.
- N2: the shown step: the dot of step k is the current one, the marker is at its x.
- S1: a stopped path: status ``stopped``, never ``done``; the run list's words; the banner's message is the kind's;
  the record has ``complete: false``; reopened from a session it is still stopped; Compare refuses it.
- S2: a complete run has no ``stopped``. S3: a stop before the first converged factor is an ordinary error.
- ST: every reader of a run's status knows every status (server table, page table, the readers driven).
- C2: the default curve x: the first prescribed name with a nonzero value; a zero name is a support.
- F1: ``force_displacement.csv`` from the route equals ``simcase.run``'s file byte for byte (complete and stopped).
- W1: ``W-P1-LOCKING`` in the values, at the tree's element order row; ``accept`` acknowledges it; none at order 2.
- L1: an edit makes the run stale (no longer the kept run of the document); Undo makes it current. L2: a session
  keeps the curve, the tables, the stopped state and the warnings; a step other than the last asks for a recompute.
  L3: the new words in English and Korean, equal key sets, Korean in Hangul.
- E1: the page's edits write the documents this test writes, and they validate. R1: refusals at their field in the
  kind's words, no record. U1: the existing kinds' curves from their own values, unchanged. P: route times.
"""
import copy
import hashlib
import json
import math
import re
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

import galerkin.finite_strain_plasticity3d as engine  # noqa: E402
from simcase import Document, DocumentError, mesh3d_from_arrays, run  # noqa: E402
from simcase.mechanics_nonlinear3d import force_displacement_csv  # noqa: E402
from simcase.studio import app, finite_plasticity3d_runs as fp, heat3d_runs, model3d_api, nonlinear3d_runs  # noqa: E402

import test_mechanics_finite_plasticity3d as kind  # noqa: E402

HERE = Path(__file__).resolve().parent
PAGE = HERE / "studio_finite_plasticity3d_page.mjs"
STATIC = Path(model3d_api.__file__).resolve().parent / "static"
WAIT = 600.0
BUDGET = {"bar": 15.0, "stop": 15.0, "cavity": 90.0}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def page(*calls):
    """The page's answers: each call (module, fn, *args) run under node."""
    body = {"calls": [{"module": c[0], "fn": c[1], "args": list(c[2:])} for c in calls]}
    done = subprocess.run(["node", str(PAGE), STATIC.as_uri() + "/"], input=json.dumps(body), capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    out = json.loads(done.stdout)
    for c, o in zip(calls, out):
        assert "error" not in o, (c[:2], o)
    return [o["value"] for o in out]


def page_error(module, fn, *args):
    body = {"calls": [{"module": module, "fn": fn, "args": list(args)}]}
    done = subprocess.run(["node", str(PAGE), STATIC.as_uri() + "/"], input=json.dumps(body), capture_output=True, text=True, timeout=120)
    return json.loads(done.stdout)[0].get("error")


def sha(a):
    a = np.ascontiguousarray(np.asarray(a))
    return hashlib.sha256(str((a.dtype.str, a.shape)).encode() + a.tobytes()).hexdigest()


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def started(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)
    return run_id, status


def finished(client, doc, want="done"):
    run_id, status = started(client, doc)
    assert status["status"] == want, status
    return run_id


def record(client, run_id):
    reply = client.get(f"/api/model3d/runs/{run_id}/record")
    assert reply.status_code == 200, reply.text
    return reply.json()


def solid(data):
    data = copy.deepcopy(data)
    (entry,) = data["physics"].values()
    data["physics"] = {"solid": entry}
    return data


DOCS = {"bar": lambda: solid(kind.example()), "bar P1": lambda: solid(kind.bar(element_order=1)),
        "cavity": lambda: solid(kind.example(kind.CAVITY)), "stop": lambda: solid(kind.stopping())}


def direct(doc):
    """``simcase.run`` of the document: its result, or the partial of the stop."""
    try:
        return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    except DocumentError as exc:
        assert exc.code == "E-PATH-STOPPED"
        return exc.partial


# ----------------------------------------------------------------------------- ECMAScript numbers, written here

def js_string(x: float) -> str:
    """ECMAScript Number.prototype.toString for a finite double (the shortest digits, its exponent rule)."""
    if x == 0:
        return "0"
    if x < 0:
        return "-" + js_string(-x)
    digits, exponent = _shortest(x)
    k, n = len(digits), exponent                    # x = 0.digits x 10^n
    if k <= n <= 21:
        return digits + "0" * (n - k)
    if 0 < n <= 21:
        return digits[:n] + "." + digits[n:]
    if -6 < n <= 0:
        return "0." + "0" * (-n) + digits
    e = n - 1
    mant = digits[0] + ("." + digits[1:] if k > 1 else "")
    return f"{mant}e{'+' if e > 0 else '-'}{abs(e)}"


def _shortest(x: float):
    text = repr(float(x))
    m = re.fullmatch(r"(\d+)(?:\.(\d*))?(?:e([+-]?\d+))?", text)
    whole, frac, exp = m.group(1), m.group(2) or "", int(m.group(3) or 0)
    digits = (whole + frac).lstrip("0")
    lead = len(whole.lstrip("0")) if whole.strip("0") else -(len(frac) - len(frac.lstrip("0")))
    digits = digits.rstrip("0") or "0"
    return digits, lead + exp


def sig(v, n=6) -> str:
    """The page's ``String(Number(Number(v).toPrecision(n)))``."""
    return js_string(float(f"{float(v):.{n - 1}e}"))


def test_the_ecmascript_rounding_written_here():
    for v, n, want in ((0.110983843, 6, "0.110984"), (120874.52753, 4, "120900"), (1.5e21, 2, "1.5e+21"), (1.00272001, 6, "1.00272"),
                       (0.8317022807896137, 6, "0.831702"), (1.5e-5, 4, "0.000015"), (2.5e-7, 2, "2.5e-7"),
                       (1.0, 6, "1"), (250000000.0, 4, "250000000")):
        assert sig(v, n) == want, (v, n)


# ----------------------------------------------------------------------------- A1, A2, A3, A4, A5

@pytest.mark.parametrize("name", list(DOCS))
def test_a1_the_route_equals_simcase_run(client, name):
    doc = DOCS[name]()
    run_id = finished(client, copy.deepcopy(doc), "stopped" if name == "stop" else "done")
    got = model3d_api.runs.runs[run_id].result.arrays()
    want = direct(doc).arrays()
    assert sorted(got) == sorted(want)
    for key in want:
        assert sha(got[key]) == sha(want[key]), (name, key)


def canonical(rec):
    rec = copy.deepcopy(rec)
    for part in (rec, rec["values"], rec["surface"]):
        part.pop("run", None)
    return json.dumps(rec, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


@pytest.mark.parametrize("name", ["bar", "stop"])
def test_a2_the_record_equals_the_record_of_the_direct_result(client, name):
    doc = DOCS[name]()
    run_id = finished(client, copy.deepcopy(doc), "stopped" if name == "stop" else "done")
    route_record = record(client, run_id)
    runs, route = model3d_api.runs, model3d_api.runs.runs[run_id]
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    try:
        result = fp_solve(doc, mesh)
    except DocumentError as exc:
        result = exc.partial
    mine = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                           status=route.status, step="done", reused=route.reused, route=route.route, kept=route.kept,
                           unit=route.unit, pm_per_unit=route.pm_per_unit, error=route.error)
    mine.result = result
    mine.values = runs._values(mine, result, route.kept)
    with runs.lock:
        runs.runs[mine.id] = mine
    assert route_record["result"] == fp.RECORD
    assert canonical(route_record) == canonical(runs.record(mine.id))


def fp_solve(doc, mesh):
    import simcase
    return simcase.solve_finite_strain_plasticity3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)


def test_a3_the_table_and_the_curve_are_the_kind_s(client):
    doc = DOCS["bar"]()
    run_id = finished(client, copy.deepcopy(doc))
    rec = record(client, run_id)
    rows = direct(doc).table()
    assert rec["values"]["table"]["header"] == rows[0]
    assert rec["values"]["table"]["rows"] == [list(r) for r in rows[1:]]
    columns, = page(("N", "curveColumns", rec))
    by_key = {c["key"]: c for c in columns}
    for j, head in enumerate(rows[0][1:], start=1):
        key = head.rsplit(" (", 1)[0]
        assert by_key[key]["values"] == [r[j] for r in rows[1:]], key
    points, = page(("N", "curvePoints", rec, "right.mean_node_displacement_x", "right.reaction_force_x"))
    j, k = rows[0].index("right.mean_node_displacement_x (m)"), rows[0].index("right.reaction_force_x (N)")
    assert points == [[r[j], r[k]] for r in rows[1:]]


def surface_answer(client, run_id, field, step):
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": field, "step": str(step)})
    assert reply.status_code == 200, reply.text
    return np.frombuffer(__import__("base64").b64decode(reply.json()["values"]), dtype="<f4").astype(np.float64)


def test_a4_every_step_s_surface_is_the_history_row(client):
    run_id = finished(client, DOCS["bar"]())
    held = model3d_api.runs.runs[run_id]
    s, kept = held.result.solid, held.kept
    nodes = kept.surface["surface_nodes"]
    tri = model3d_api.runs._tri_tets(held)
    steps = len(s.load_factor)
    assert steps == 5
    for k in range(1, steps + 1):
        u = surface_answer(client, run_id, "displacement", k).reshape(-1, 3)
        assert rel(u, np.asarray(s.displacement_history)[k - 1][nodes]) <= 1e-6, k
        ep = surface_answer(client, run_id, "equivalent_plastic_strain", k)
        assert rel(ep, np.asarray(s.equivalent_plastic_strain_history)[k - 1][tri]) <= 1e-6, k
        jac = surface_answer(client, run_id, "volume_ratio", k)
        assert rel(jac, np.asarray(s.jacobian_history)[k - 1][tri]) <= 1e-6, k


def test_a5_the_last_factor_fields_are_refused_before_it(client):
    run_id = finished(client, DOCS["bar"]())
    held = model3d_api.runs.runs[run_id]
    tri = model3d_api.runs._tri_tets(held)
    s = held.result.solid
    last = {"von_mises_stress": np.asarray(s.von_mises_stress), "stress_xx": np.asarray(s.cauchy_stress)[:, 0, 0],
            "first_piola_kirchhoff_stress_xy": np.asarray(s.first_piola_kirchhoff_stress)[:, 0, 1],
            "deformation_gradient_zz": np.asarray(s.deformation_gradient)[:, 2, 2],
            "inverse_plastic_right_cauchy_green_xx": np.asarray(s.inverse_plastic_right_cauchy_green)[:, 0, 0]}
    for field, values in last.items():
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": field, "step": "2"})
        assert (reply.status_code, reply.json()) == (400, {"detail": nonlinear3d_runs.END_ONLY.format(field=field,
                                                                                                       count=5)})
        assert rel(surface_answer(client, run_id, field, 5), values[tri]) <= 1e-6, field


# ----------------------------------------------------------------------------- N1, N2

def test_n1_the_numbers_the_page_shows(client):
    doc = DOCS["bar"]()
    run_id = finished(client, copy.deepcopy(doc))
    rec = record(client, run_id)
    v = rec["values"]
    rows, steps, header = page(("N", "nonlinearValueRows", v, rec["document"], rec["result"]),
                               ("N", "stepRows", v, rec["result"]), ("N", "stepHeader", rec["result"]))
    shown = dict((k, w) for k, w in rows)
    assert shown["Complete"] == "yes"
    ep = v["maximum_equivalent_plastic_strain"]
    assert shown["Equivalent plastic strain (max)"] == (f"{sig(ep['value'])} (tetrahedron "
                                                         f"{v['maximum_equivalent_plastic_strain_tetrahedron']}, in "
                                                         f"{v['maximum_equivalent_plastic_strain_region']})")
    assert shown["Volume ratio det F"] == f"{sig(v['minimum_volume_ratio']['value'])} to {sig(v['maximum_volume_ratio']['value'])}"
    assert shown["Element order"] == "2, Mean dilatation on"
    assert header[-2:] == ["Equivalent plastic strain (max)", "Volume ratio det F (min)"]
    for row, step in zip(steps, v["steps"]):
        assert row == [str(step["step"]), sig(step["load_factor"]["value"]), str(step["newton_updates"]),
                       sig(step["maximum_equivalent_plastic_strain"]["value"]), sig(step["minimum_volume_ratio"]["value"])]
    svg, = page(("N", "curveSvg", rec, {"x": "right.mean_node_displacement_x", "y": "right.reaction_force_x", "step": 5}))
    rows_t = v["table"]["rows"]
    j = v["table"]["header"].index("right.mean_node_displacement_x (m)")
    k = v["table"]["header"].index("right.reaction_force_x (N)")
    titles = re.findall(r'data-m3-curve-step="(\d+)"[^>]*><title>([^<]*)</title>', svg)
    assert [int(t[0]) for t in titles] == [1, 2, 3, 4, 5]
    for (step, title), row in zip(titles, rows_t):
        assert title == f"right.reaction_force_x: {sig(row[k])} N at {sig(row[j])} m", step
    ys = [r[k] for r in rows_t]
    assert f">{sig(max(ys), 4)}</text>" in svg and f">{sig(min(ys), 4)}</text>" in svg


def test_n2_the_shown_step_is_one_state(client):
    rec = record(client, finished(client, DOCS["bar"]()))
    x, y = "right.mean_node_displacement_x", "right.reaction_force_x"
    points, = page(("N", "curvePoints", rec, x, y))
    for step in (1, 3, 5):
        svg, = page(("N", "curveSvg", rec, {"x": x, "y": y, "step": step}))
        current = re.findall(r'data-m3-curve-step="(\d+)" aria-current="true"', svg)
        assert current == [str(step)]
        xs = [points[i][0] for i in range(len(points))]
        x0, x1 = min(xs), max(xs)
        mark = float(re.search(r'<line class="m3-graph-mark" x1="([0-9.]+)"', svg).group(1))
        want = 48 + (points[step - 1][0] - x0) / (x1 - x0) * (360 - 48 - 8)
        assert abs(mark - round(want, 1)) < 0.051, step


# ----------------------------------------------------------------------------- S1, S2, S3, ST

def test_s1_a_stopped_path_is_shown_stopped(client):
    doc = DOCS["stop"]()
    run_id = finished(client, copy.deepcopy(doc), "stopped")
    status = client.get(f"/api/model3d/runs/{run_id}").json()
    assert status["status"] == "stopped" and status["has_result"] is True
    assert status["error"]["code"] == "E-PATH-STOPPED" and status["error"]["path"] == "physics.solid.load_factors"
    partial = direct(doc)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    assert status["error"]["message"] == caught.value.diagnostics[0].message
    rec = record(client, run_id)
    assert rec["status"] == "stopped" and rec["values"]["complete"] is False
    at = rec["values"]["stopped"]["at_load_factor"]["value"]
    assert at == float(partial.load_factor[-1])
    stopped, text, rows = page(("N", "stoppedOf", rec), ("N", "stoppedText", {"at": at, "target": 1}),
                               ("M", "treeRows", rec["document"], None, None, None, {"runs": [rec]}))
    assert stopped["at"] == at and stopped["target"] == 1.0
    assert text == f"Stopped at load factor {sig(at)} of 1"
    assert [r["label"] for r in rows if r["key"] == "run:1"] == [f"Run 1 · {text}"]
    words, = page(("N", "compareStopped", rec, rec, 1, 2))
    assert words == f"Compare takes complete runs; run 1 stopped at load factor {sig(at)}."
    # L2: a session keeps it stopped
    text_s, = page(("S", "writeModel3dSession", rec["document"], None, [rec]))
    back, = page(("S", "readModel3dSession", json.loads(text_s)))
    assert back["runs"][0]["status"] == "stopped" and back["runs"][0]["values"]["complete"] is False
    values_only, = page(("R", "valuesOnlyRecord", rec))
    assert values_only["status"] == "stopped" and values_only["error"] == rec["error"]


def test_s2_a_complete_run_is_not_stopped(client):
    rec = record(client, finished(client, DOCS["bar"]()))
    assert "status" not in rec and rec["values"]["complete"] is True and "stopped" not in rec["values"]
    stopped, words = page(("N", "stoppedOf", rec), ("N", "compareStopped", rec, rec, 1, 2))
    assert stopped is None and words is None


class _Stop(Exception):
    pass


def test_s3_a_stop_before_the_first_factor_is_an_error(client, monkeypatch):
    def first(mesh, **kwargs):
        raise engine.FiniteStrainPlasticityConvergenceError("no convergence from load factor 0 towards 0.5",
                                                            load_factor=0.0, displacement=None, residual_history=(),
                                                            result=None)
    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d", first)
    run_id, status = started(client, DOCS["stop"]())
    assert status["status"] == "error" and status["has_result"] is False
    assert status["error"]["code"] == "E-PATH-STOPPED"
    assert "nothing converged, so nothing is kept" in status["error"]["message"]
    assert client.get(f"/api/model3d/runs/{run_id}/record").status_code == 409


def test_st_every_status_reader_knows_every_status(client):
    server = heat3d_runs.RUN_STATUSES
    assert set(server) == {"running", "done", "stopped", "error", "cancelled", "confirm"}   # confirm: 3D flow's long solve
    body = {"calls": [{"module": "N", "const": "RUN_STATUSES"}]}
    out = subprocess.run(["node", str(PAGE), STATIC.as_uri() + "/"], input=json.dumps(body), capture_output=True, text=True, timeout=60)
    page_table = json.loads(out.stdout)[0]["value"]
    assert set(page_table) == set(server)
    for status in server:
        row, srow = page_table[status], server[status]
        assert set(srow) == {"busy", "bucket", "result"} and set(row) == {"poll", "record", "stopped", "failure", "ask", "words"}
        assert row["ask"] == (status == "confirm"), status            # only a long 3D flow solve waits to be asked
        assert row["poll"] == srow["busy"], status                    # the page polls what the server runs
        assert row["record"] == (srow["result"] and status != "running"), status
        assert row["stopped"] == (status == "stopped")
        assert page(("N", "runStatus", status))[0] == row
    assert page_error("N", "runStatus", "paused") == "unknown run status paused"
    with pytest.raises(KeyError):
        heat3d_runs._is("paused", "busy")
    # the server's readers, driven with a run in each status
    runs = model3d_api.runs
    for status in server:
        r = heat3d_runs.Run("h3d-" + "0" * 11 + str(list(server).index(status)), "k", "c", {}, 1.0, status=status)
        with runs.lock:
            runs.runs[r.id] = r
        reply = runs.status(r.id)
        assert reply["has_result"] == server[status]["result"], status
        if not server[status]["busy"]:
            assert runs.cancel(r.id) == {"run": r.id, "status": status, "cancelled": False}
        if server[status]["result"]:
            assert runs.done(r.id) is r
        else:
            with pytest.raises(heat3d_runs.Refused):
                runs.done(r.id)
        with runs.lock:
            del runs.runs[r.id]


# ----------------------------------------------------------------------------- C2, F1

def test_c2_the_default_curve_x(client):
    rec = record(client, finished(client, DOCS["bar"]()))
    zero = copy.deepcopy(rec)
    zero["document"]["physics"]["solid"]["prescribed_displacement"] = {"a": {"x": "0 mm"}, "right": {"x": "20 mm"}}
    allzero = copy.deepcopy(rec)
    allzero["document"]["physics"]["solid"]["prescribed_displacement"] = {"right": {"x": "0 mm"}}
    first, skipped, traction = page(("N", "defaultCurve", rec), ("N", "defaultCurve", zero), ("N", "defaultCurve", allzero))
    assert first == {"x": "right.mean_node_displacement_x", "y": "right.reaction_force_x"}
    assert skipped == first                              # "a" is prescribed to zero: a support, skipped
    assert traction["x"] == "load_factor"
    last = {c: rec["values"]["table"]["rows"][-1][j] for j, c in enumerate(rec["values"]["table"]["header"])}
    biggest = max((c for c in last if c.endswith("(N)")), key=lambda c: abs(last[c]))
    assert traction["y"] == biggest.rsplit(" (", 1)[0]


@pytest.mark.parametrize("name", ["bar", "stop"])
def test_f1_the_curve_s_csv_is_the_kind_s_file(client, name, tmp_path):
    doc = DOCS[name]()
    run_id = finished(client, copy.deepcopy(doc), "stopped" if name == "stop" else "done")
    reply = client.get(f"/api/model3d/runs/{run_id}/export/force_displacement.csv")
    assert reply.status_code == 200
    out = Path(direct(doc).save(tmp_path / "out"))
    assert reply.content == (out / "force_displacement.csv").read_bytes()
    assert reply.content == force_displacement_csv(model3d_api.runs.runs[run_id].result)
    assert reply.content == model3d_api.runs.runs[run_id].result.force_displacement_csv()
    if name == "stop":
        surface = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv",
                             params={"field": "equivalent_plastic_strain", "step": "1"}).text
        assert "# stopped at load factor 0.83" in surface
        assert json.loads(client.get(f"/api/model3d/runs/{run_id}/export/run.json").text)["values"]["complete"] is False


# ----------------------------------------------------------------------------- W1, L1, L2, L3

def test_w1_the_p1_warning_at_the_element_order(client):
    doc = DOCS["bar P1"]()
    assert record(client, finished(client, copy.deepcopy(doc)))["values"]["warnings"] == []          # a uniform state
    doc["physics"]["solid"]["supports"]["left"] = "fixed"
    rec = record(client, finished(client, copy.deepcopy(doc)))
    # its first increment is halved, so its steps are doubted too; they are right within 0.7 %
    warning, steps = sorted(rec["values"]["warnings"], key=lambda w: w["code"], reverse=True)
    assert steps["code"] == "W-LOAD-STEPS"
    with_engine = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    (theirs,) = [d for d in with_engine.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert warning == {"code": "W-P1-LOCKING", "path": "physics.solid.element_order", "message": theirs.message,
                       "acknowledged": None}
    rows, = page(("M", "treeRows", rec["document"], None, None, None, {"runs": [rec]}))
    (order,) = [r for r in rows if r["key"] == "nl:order"]
    assert order["warning"]["message"] == theirs.message and "W-P1-LOCKING" in order["note"]
    accepted = copy.deepcopy(doc)
    accepted["physics"]["solid"]["accept"] = {"W-P1-LOCKING": "only the force is wanted"}
    rec2 = record(client, finished(client, accepted))
    assert {w["code"]: w["acknowledged"] for w in rec2["values"]["warnings"]} == {"W-P1-LOCKING": "only the force is wanted", "W-LOAD-STEPS": None}
    rows2, = page(("M", "treeRows", rec2["document"], None, None, None, {"runs": [rec2]}))
    assert "(acknowledged)" in [r for r in rows2 if r["key"] == "nl:order"][0]["note"]
    assert record(client, finished(client, DOCS["bar"]()))["values"]["warnings"] == []


def test_l1_an_edit_makes_the_run_stale_and_undo_current(client):
    rec = record(client, finished(client, DOCS["bar"]()))
    edited, = page(("N", "setFiniteOrder", rec["document"], "1"))
    kept, stale, back = page(("M", "keptRunFor", rec["document"], [rec]), ("M", "keptRunFor", edited, [rec]),
                             ("M", "keptRunFor", copy.deepcopy(rec["document"]), [rec]))
    assert (kept, stale, back) == (0, -1, 0)
    factors, = page(("N", "setLoadFactors", rec["document"], "0.5, 1"))
    assert page(("M", "keptRunFor", factors, [rec]))[0] == -1


def test_l2_a_session_keeps_the_curve_and_asks_to_recompute_other_steps(client):
    rec = record(client, finished(client, DOCS["bar P1"]()))
    text, = page(("S", "writeModel3dSession", rec["document"], None, [rec]))
    back, = page(("S", "readModel3dSession", json.loads(text)))
    r = back["runs"][0]
    assert r["values"]["table"] == rec["values"]["table"] and r["values"]["warnings"] == rec["values"]["warnings"]
    in_last, in_two, words = page(("N", "inRecord", r, "equivalent_plastic_strain", 5),
                                  ("N", "inRecord", r, "equivalent_plastic_strain", 2),
                                  ("N", "recomputeText", r, "equivalent_plastic_strain"))
    assert (in_last, in_two) == (True, False)
    assert words == "Recompute this run to show Equivalent plastic strain at this load step."


NEW_KEYS = ("finite", "add_finite", "removed_finite", "from_materials_f", "run_finite", "det_f", "element_order",
            "order_default", "mean_dilatation", "curved_faces", "curved_default", "accept", "accepted", "last_only",
            "pk1", "deformation_gradient", "cp_inv", "curve", "curve_mean", "curve_halved", "curve_pick",
            "last_converged", "energy_curve", "stopped", "stopped_at", "stopped_note", "compare_stopped", "warning",
            "cancel_note", "traction_nominal", "kinematic_refused", "export_curve", "complete", "curved_cavities")


def test_l3_the_new_words_in_english_and_korean():
    body = {"calls": [{"module": "N", "const": "STRINGS"}]}
    out = subprocess.run(["node", str(PAGE), STATIC.as_uri() + "/"], input=json.dumps(body), capture_output=True, text=True, timeout=60)
    words = json.loads(out.stdout)[0]["value"]
    assert set(words["en"]) == set(words["ko"])
    for key in NEW_KEYS:
        assert key in words["en"], key
        assert re.search(r"[\uac00-\ud7a3]", words["ko"][key]), key


# ----------------------------------------------------------------------------- E1, R1

def test_e1_the_page_writes_the_documents_this_test_writes():
    base = solid(kind.example())
    del base["physics"]["solid"]
    base["physics"] = {}
    added, = page(("N", "addFinitePlasticity", base))
    assert added["doc"]["physics"] == {"solid": {"type": "mechanics.finite_strain_plasticity3d", "supports": {},
                                                 "load_factors": {"values": [1]}}}
    doc = added["doc"]
    steps = [("setSupport", "left", "roller"), ("setSupport", "bottom", "roller"), ("setSupport", "z0", "roller"),
             ("setPrescribedDisplacement", "right", {"x": "20 mm"}), ("setLoadFactors", "0.25, 0.5, 0.75, 1, 0.99"),
             ("setFiniteOrder", "1"), ("setMeanDilatation", "false"), ("setLockingAccept", "homogeneous"),
             ("setFiniteOrder", ""), ("setMeanDilatation", "")]
    for fn, *args in steps:
        doc, = page(("N", fn, doc, *args))
    mine = solid(kind.example())
    mine["physics"]["solid"].update(accept={"W-P1-LOCKING": "homogeneous"})
    assert doc["physics"] == mine["physics"]
    plastic, = page(("N", "setPlasticProperty", doc, "steel", "isotropic_hardening_modulus", "5 GPa"))
    assert plastic["materials"]["steel"]["isotropic_hardening_modulus"] == "5 GPa"
    Document.from_dict(copy.deepcopy(doc)).validate()
    Document.from_dict(copy.deepcopy(plastic)).validate()
    assert page_error("N", "setPlasticProperty", doc, "steel", "kinematic_hardening_modulus", "5 GPa") == \
        "mechanics.finite_strain_plasticity3d has no kinematic hardening (its finite-strain form is not unique); " \
        "remove it, or use mechanics.plasticity3d"
    assert page_error("N", "setFiniteOrder", doc, "3") == "The element order is 1 or 2."


def _refused(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 400, reply.text
    return reply.json()


R1 = {
    "kinematic hardening": (lambda d: d["materials"]["steel"].update(kinematic_hardening_modulus="5 GPa"),
                            "materials.steel.kinematic_hardening_modulus", "has no kinematic hardening"),
    "gauge pressure": (lambda d: d["physics"]["solid"].update(gauge_pressure={"right": "1 MPa"}),
                       "physics.solid.gauge_pressure", "follows the deforming face"),
    "curved at order 1": (lambda d: d["physics"]["solid"].update(curved_faces=True, element_order=1),
                          "physics.solid.curved_faces", "need element_order 2"),
    "curved without a cavity": (lambda d: d["physics"]["solid"].update(curved_faces=True),
                                "physics.solid.curved_faces", "curves only spherical cavities"),
    "201 load factors": (lambda d: d["physics"]["solid"].update(load_factors={"values": [0.001 * k
                                                                                         for k in range(1, 202)]}),
                         "physics.solid.load_factors", None),
    "no yield stress": (lambda d: d["materials"]["steel"].pop("yield_stress"), "materials.steel.yield_stress", None),
}


@pytest.mark.parametrize("case", list(R1))
def test_r1_refusals_at_their_field_in_the_kind_s_words(client, case, monkeypatch):
    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d",
                        lambda *a, **k: pytest.fail("a solve started"))
    change, path, words = R1[case]
    doc = DOCS["bar"]()
    change(doc)
    before = set(model3d_api.runs.runs)
    answer = _refused(client, doc)
    assert answer.get("path") == path, answer
    if words:
        assert words in answer["detail"]
    assert set(model3d_api.runs.runs) == before


# ----------------------------------------------------------------------------- U1, P

def test_u1_the_existing_kinds_curves_from_their_own_values(client):
    import test_studio_nonlinear3d as n1
    plastic = record(client, finished(client, n1.p2_bar()))
    held = model3d_api.runs.runs[plastic["run"]]
    summary = held.result.summary()["steps"]
    cols, default = page(("N", "curveColumns", plastic), ("N", "defaultCurve", plastic))
    by = {c["key"]: c["values"] for c in cols}
    for name in summary[0]["reaction_force_by_support"]:
        for j, a in enumerate("xyz"):
            assert by[f"{name}.reaction_force_{a}"] == [s["reaction_force_by_support"][name]["values"][j]
                                                        for s in summary], (name, a)
    assert default == {"x": "right.prescribed_displacement_x", "y": "right.reaction_force_x"}
    factors = [float(f) for f in held.result.solid.load_factor]
    assert by["right.prescribed_displacement_x"] == [0.2e-3 * f for f in factors]
    hyper = record(client, finished(client, n1.h2_block()))
    cols_h, default_h = page(("N", "curveColumns", hyper), ("N", "defaultCurve", hyper))
    assert default_h == {"x": "load_factor", "y": "strain_energy"}
    assert [c["key"] for c in cols_h] == ["load_factor", "strain_energy"]


@pytest.mark.parametrize("name, doc", [("bar", lambda: DOCS["bar"]()), ("stop", lambda: DOCS["stop"]()),
                                       ("cavity", lambda: DOCS["cavity"]())])
def test_p_route_times(client, name, doc):
    t0 = time.monotonic()
    finished(client, doc(), "stopped" if name == "stop" else "done")
    seconds = time.monotonic() - t0
    print(f"P {name}: {seconds:.1f} s")
    assert seconds <= BUDGET[name]
