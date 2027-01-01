# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio's multiphysics page runs the 3D chain whose temperature goes back into the electric conduction.

The engine's loop is checked in ``test_multiphysics_chain3d_feedback.py``; here the routes, the job, the reply and the
words of the page are compared with ``simcase.run`` for the same document. Checks fixed before the code:

- SF1: the reply's fields, summaries, loop record and coupling records are those of ``simcase.run``.
- SF2: while a loop goes, the status names the last iteration and its change; the events are the record's, all of them.
- SF3: a stop inside the loop ends the run after the iteration, with nothing kept and no further solve; a stop after the
  loop keeps its physics and its record; a loop that is last and has settled is a whole run; the next run is as if none
  had been stopped. The page says at once that it stops when the iteration ends.
- SF4: a loop that fails is told in the engine's words, with the places on the page that can change; three failures are
  mended by what those places change.
- SF5: the coupling table has the temperature sent by the heat and the one the conductivity was last taken at.
- SF6: the engine's warnings are in the reply and in Messages, letter for letter.
- SF7: the loop record is on the coupling page: iterations, every change, tolerance, and what the change does not say.
- SF8: the evidence fold of such a run has the check of two materials in series (TF13); a one-way chain's does not.
- SF9: a session file holds the run and gives it back; the run computed again matches the stored one.
- SF10: a mesh too large for the page is refused before the first iteration. (Times and memory are measured, not tested.)
"""

import copy
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import simcase
import test_studio_multiphysics_chain3d as chain
from chain3d_feedback_cases import ALPHA, LIMIT, feedback
from simcase import Document, multiphysics

ROOT = Path(__file__).resolve().parents[2]
DRIVER = Path(__file__).resolve().parent / "drivers" / "multiphysics_feedback3d_driver.cjs"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
STEP = {"tolerance": "1e-6 K", "iterations": 60}


def heat_first(tree):
    tree["physics"] = {name: tree["physics"][name] for name in ("heat", "dc", "structure")}
    return tree


DOCUMENTS = {"rising": feedback(alpha=ALPHA, **STEP), "falling": feedback(alpha=-ALPHA, **STEP),
             "box": feedback("meshloom", alpha=ALPHA, tolerance="1e-3 K"), "two": feedback(structure=False, tolerance="1e-4 K", iterations=60),
             "heat_first": heat_first(feedback(**STEP))}


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


@pytest.fixture(scope="module")
def api():
    pytest.importorskip("fastapi")
    from simcase.studio import multiphysics_api
    return multiphysics_api


def engine(tree, **hooks):
    return multiphysics.run(Document.from_dict(copy.deepcopy(tree)), verbose=False, **hooks)


def in_thread(api, tree, jobs=None):
    """A job run in this thread: (jobs, its id)."""
    jobs = jobs or api.Jobs()
    return jobs, jobs.start(copy.deepcopy(tree), [], lambda target, args: target(*args))["job"]


def page(tree, jobs, job, **more):
    if not shutil.which("node"):
        pytest.skip("Node.js runs the page's modules")
    status = jobs.status(job)
    sent = {"document": tree, "order": jobs.get(job)["order"], "events": status["events"], "status": status["status"],
            "error": status["error"], **more}
    done = subprocess.run(["node", str(DRIVER)], input=json.dumps(sent), capture_output=True, text=True, timeout=120,
                          cwd=str(ROOT), env={**os.environ, "OPENPHYSICS_STUDIO_STATIC": str(STATIC)})
    assert done.returncode == 0, done.stderr[-2000:]
    return json.loads(done.stdout)


@pytest.fixture(scope="module")
def falling(api):
    """The bar whose resistivity falls with the temperature: (document, simcase.run's result, jobs, job, reply)."""
    tree = DOCUMENTS["falling"]
    jobs, job = in_thread(api, tree)
    assert jobs.status(job)["status"] == "done", jobs.status(job)["error"]
    return tree, engine(tree), jobs, job, jobs.result(job)


@pytest.mark.parametrize("name", DOCUMENTS)
def test_sf1_the_reply_is_simcase_runs(api, name):
    tree = DOCUMENTS[name]
    result = engine(tree)
    jobs, job = in_thread(api, tree)
    reply = jobs.result(job)
    assert [told for told, seen in chain.check_reply_against(reply, result) if seen] == list(tree["physics"] if name != "heat_first" else ("dc", "heat", "structure"))
    summary = json.loads(json.dumps(result.summary(), default=float))
    for key in ("result", "name", "solve_order", "couplings", "loops", "diagnostics"):
        assert reply[key] == summary[key], key
    (loop,) = reply["loops"]
    assert loop["converged"] is True and loop["iterations"] == len(loop["residuals"]) > 5
    # SF2: the events are the record, and the rows of the page end with it
    events = jobs.status(job)["events"]
    told = [(e["iteration"], e["residual"], e["unit"]) for e in events if e["event"] == "loop_iteration"]
    assert told == [(i, r["value"], r["unit"]) for i, r in enumerate(loop["residuals"], start=1)]


def test_sf1_the_route_runs_it_and_the_check_does_not_refuse_it(client):
    tree = DOCUMENTS["two"]
    checked = client.post("/api/multiphysics/validate", json={"doc": tree}).json()
    assert checked["ok"] is True and checked["run_refusal"] is None
    reply = chain.run_in_studio(client, tree)
    assert reply["loops"][0]["converged"] is True and len(json.dumps(reply)) < 4 * 1024 * 1024


def watched(api, monkeypatch, tree, when, act):
    """A job in this thread; ``act(jobs, job)`` is called when ``when(event)`` is first true, before Studio has the event."""
    jobs, seen, real = api.Jobs(), [], api.multiphysics.run

    def run(doc, verbose=True, *, on_event=None, **hooks):
        def relay(event):
            if not seen and when(event):
                seen.append(act(jobs, next(reversed(jobs.jobs))))
            on_event(event)
        return real(doc, verbose, on_event=relay, **hooks)
    monkeypatch.setattr(api.multiphysics, "run", run)
    _, job = in_thread(api, tree, jobs)
    monkeypatch.undo()
    return jobs, job, seen[0]


def test_sf2_the_iteration_going_on_is_in_the_status_and_on_the_page(api, monkeypatch):
    tree = DOCUMENTS["two"]
    jobs, job, status = watched(api, monkeypatch, tree, lambda e: e["event"] == "loop_iteration" and e["iteration"] == 5,
                                lambda jobs, job: copy.deepcopy(jobs.status(job)))
    assert status["status"] == "running" and status["solving"] == ["dc", "heat"]
    last = status["events"][-1]
    assert last["event"] == "loop_iteration" and last["iteration"] == 4
    assert last["residual"] == jobs.result(job)["loops"][0]["residuals"][3]["value"]
    (row,) = page(tree, jobs, job, events=status["events"], status="running")["rows"]
    assert row["state"] == "solving" and row["text"].startswith("Iteration 4 of up to 60 · max |Δ| ") and row["text"].endswith(" K")


def test_sf3_a_stop_inside_the_loop_ends_after_the_iteration_and_keeps_nothing(api, monkeypatch, falling):
    tree, _, _, _, whole = falling
    jobs, job, said = watched(api, monkeypatch, tree, lambda e: e["event"] == "loop_iteration" and e["iteration"] == 3,
                              lambda jobs, job: jobs.stop(job))
    assert said["stopping"] is True and said["iterating"] is True
    status = jobs.status(job)
    assert status["status"] == "stopped" and status["has_result"] is False and "has_partial" not in status
    assert status["error"] == {"message": "Run stopped. No result was kept."}
    assert [e["iteration"] for e in status["events"] if e["event"] == "loop_iteration"] == [1, 2, 3]
    assert status["events"][-1]["event"] == "loop_iteration"                # nothing was solved after it
    with pytest.raises(api.Refused):
        jobs.result(job)
    shown = page(tree, jobs, job, stop=said)
    assert shown["stop"] == ("Stopping after this iteration finishes. If it settles the loop, what is solved is kept; if not, "
                             "nothing is, because an iteration that has not settled is not a result.")
    assert [(r["state"], r["text"]) for r in shown["rows"]] == [("not-run", "Stopped"), ("not-run", "Not run")]
    _, again = in_thread(api, tree, jobs)                                  # the same server runs it as if none was stopped
    assert chain.without_timing(jobs.result(again)) == chain.without_timing(whole)


def test_sf3_a_stop_after_the_loop_keeps_it_with_its_record(api, monkeypatch, falling):
    tree, _, _, _, whole = falling
    jobs, job, said = watched(api, monkeypatch, tree, lambda e: e == {"event": "physics_started", "physics": "structure"},
                              lambda jobs, job: jobs.stop(job))
    partial = jobs.result(job)
    assert partial["stopped"] == {"solved": ["dc", "heat"], "not_solved": ["structure"]}
    assert partial["loops"] == whole["loops"] and partial["mesh"] == whole["mesh"]
    for name in ("dc", "heat"):
        assert partial["physics"][name]["fields"] == whole["physics"][name]["fields"]
    shown = page(tree, jobs, job, reply=partial)
    assert f"settled in {whole['loops'][0]['iterations']} iterations" in shown["loops"]


def test_sf3_a_stop_while_the_last_iteration_settles_the_loop(api, monkeypatch, falling):
    """With the stress still to solve, the loop is kept; where the loop is last the run is whole."""
    last = falling[4]["loops"][0]["iterations"]
    jobs, job, _ = watched(api, monkeypatch, falling[0], lambda e: e["event"] == "loop_finished", lambda jobs, job: jobs.stop(job))
    assert last == jobs.result(job)["loops"][0]["iterations"] and jobs.result(job)["stopped"]["solved"] == ["dc", "heat"]
    assert jobs.status(job)["events"][-1]["event"] == "loop_finished"      # the stress was not started
    tree = DOCUMENTS["two"]
    jobs, job, _ = watched(api, monkeypatch, tree, lambda e: e["event"] == "loop_finished", lambda jobs, job: jobs.stop(job))
    assert jobs.status(job)["status"] == "done" and "stopped" not in jobs.result(job)


@pytest.mark.parametrize("name, tolerance", [("falling", "1e-3 K"), ("two", "5 mK")])
def test_sf3_a_stop_while_the_iteration_that_settles_is_solved_keeps_it(api, monkeypatch, name, tolerance):
    """The engine reports an iteration before it tests it: one that settles the loop is not thrown away."""
    tree = copy.deepcopy(DOCUMENTS[name])
    tree["study"]["loops"][0]["tolerance"]["value"] = tolerance
    jobs, whole = in_thread(api, tree)
    whole = jobs.result(whole)
    last = whole["loops"][0]["iterations"]
    def at(number):
        return lambda e: e["event"] == "loop_iteration" and e["iteration"] == number
    jobs, job, said = watched(api, monkeypatch, tree, at(last), lambda jobs, job: jobs.stop(job))
    assert said["iterating"] is True
    result = jobs.result(job)
    assert result["loops"] == whole["loops"]
    if name == "two":
        assert jobs.status(job)["status"] == "done" and chain.without_timing(result) == chain.without_timing(whole)
    else:
        assert result["stopped"] == {"solved": ["dc", "heat"], "not_solved": ["structure"]}
        assert jobs.status(job)["events"][-1]["event"] == "loop_finished"
    jobs, job, _ = watched(api, monkeypatch, tree, at(last - 1), lambda jobs, job: jobs.stop(job))
    assert jobs.status(job)["status"] == "stopped" and "has_partial" not in jobs.status(job)


def test_sf3_what_a_stop_is_told_before_the_loop_and_after_the_last_one(api, monkeypatch):
    from simcase.studio import multiphysics_chain3d as chain3d
    tree, said, jobs = DOCUMENTS["two"], {}, api.Jobs()
    def asked(name, real):
        def call(*args):
            out = real(*args)
            said[name] = jobs.stop(next(reversed(jobs.jobs)))
            return out
        return call
    with monkeypatch.context() as patched:                                 # while the mesh is counted
        patched.setattr(chain3d, "loop_mesh_refusal", asked("before", chain3d.loop_mesh_refusal))
        _, job = in_thread(api, tree, jobs)
    assert jobs.status(job)["status"] == "stopped" and "has_partial" not in jobs.status(job)
    assert page(tree, jobs, job, stop=said["before"])["stop"] == (
        "Stopping before the first iteration. Nothing is solved yet, so nothing will be kept.")
    with monkeypatch.context() as patched:                                 # while the reply is made
        patched.setattr(api, "result_payload", asked("after", api.result_payload))
        _, job = in_thread(api, tree, jobs)
    assert jobs.status(job)["status"] == "done"
    assert page(tree, jobs, job, stop=said["after"])["stop"] == (
        "Everything is already solved: the run finishes, and its result is kept.")


def _set(path, value):
    def change(tree):
        *way, last = path
        for key in way:
            tree = tree[key]
        tree[last] = value
    return change


FAILING = {
    "relaxation": (feedback(alpha=ALPHA, volts=0.9, relaxation=1.0, tolerance="1e-6 K", iterations=30, structure=False),
                   _set(("study", "loops", 0, "relaxation"), 0.6), "E-LOOP-DIVERGED"),
    "initial_temperature": (feedback(alpha=-ALPHA, volts=0.28, structure=False, **STEP),
                            _set(("physics", "dc", "initial_temperature"), "300 K"), "E-OUTSIDE-VALID"),
    "potential": (feedback(alpha=-ALPHA, volts=1.05 * LIMIT, structure=False, **STEP),
                  _set(("physics", "dc", "prescribed_electric_potential", "z0"), "0.2 V"), "E-OUTSIDE-VALID"),
}
_set(("physics", "dc", "initial_temperature"), "500 K")(FAILING["initial_temperature"][0])


@pytest.mark.parametrize("name", FAILING)
def test_sf4_a_failed_loop_is_told_in_the_engines_words_and_mended_on_the_page(api, name):
    tree, mend, code = FAILING[name]
    with pytest.raises(Exception) as failed:
        engine(tree)
    words = str(failed.value)
    jobs, job = in_thread(api, tree)
    status = jobs.status(job)
    assert status["status"] == "error" and status["has_result"] is False and "has_partial" not in status
    assert status["error"]["message"] == words and status["error"]["physics"] == ["dc", "heat"]
    assert code in (status["error"].get("code"), *(d["code"] for d in status["error"].get("diagnostics", ())))
    shown = page(tree, jobs, job)
    assert shown["failure"]["text"] == words
    assert [p["node"] for p in shown["failure"]["fixes"]["places"]] == ["loop:0", "physics:dc"]
    told = " ".join([p["words"] for p in shown["failure"]["fixes"]["places"]] + [shown["failure"]["fixes"]["file"]])
    for field in ("relaxation", "iteration limit", "tolerance", "initial temperature", "potentials", "valid.temperature",
                  "conductivity model"):
        assert field in told
    if name == "potential":                                                # above the end of the steady states
        assert "lower the potentials" in words and "no steady state" in words
    mended = copy.deepcopy(tree)
    mend(mended)
    jobs, job = in_thread(api, mended)
    assert jobs.status(job)["status"] == "done", jobs.status(job)["error"]
    assert jobs.result(job)["loops"][0]["converged"] is True


def test_sf4_a_failure_the_engine_has_no_words_for_points_to_no_setting(api, monkeypatch):
    def broken(event):
        raise RuntimeError("a path of the server")
    tree = DOCUMENTS["two"]
    real = api.multiphysics.run
    monkeypatch.setattr(api.multiphysics, "run", lambda doc, verbose=True, *, on_event=None, **hooks: real(
        doc, verbose, on_event=lambda e: on_event(e) if e["event"] != "loop_iteration" else broken(e), **hooks))
    jobs, job = in_thread(api, tree)
    error = jobs.status(job)["error"]
    assert error["physics"] == ["dc", "heat"] and "a path of the server" not in error["message"]
    shown = page(tree, jobs, job)["failure"]
    assert shown["text"] == error["message"] and shown["fixes"] is None


def test_sf4_the_words_of_a_failed_2d_loop_are_as_they_were(api):
    """The page's own sentence stays for the 2D model."""
    tree = json.loads((ROOT / "examples" / "simcase" / "multiphysics_heated_slab.json").read_text(encoding="utf-8"))
    tree["study"] = {"type": "single", "loops": [{"physics": ["heat", "modes"], "max_iterations": 4, "tolerance": {"value": "1e-6 K"}}]}
    jobs = api.Jobs()
    jobs.jobs["x"] = {"status": "error", "events": [], "solving": None, "result": None, "order": [["heat", "modes"]],
                      "error": {"physics": ["heat", "modes"], "code": "E-LOOP-DIVERGED", "message": "the engine's", "residuals": [2.0], "unit": "K"}}
    shown = page(tree, jobs, "x")
    assert " did not settle in 4 iterations." in shown["failure"]["text"] and "the engine's" not in shown["failure"]["text"]
    assert shown["failure"]["fixes"] is None


def test_sf5_sf7_the_coupling_page_has_the_two_temperatures_and_the_loop(falling):
    tree, result, jobs, job, reply = falling
    shown = page(tree, jobs, job, reply=reply)
    used, heat = result.results["dc"].evaluation_temperature, result.results["heat"].temperature
    row = {r["name"]: r for r in shown["check"]["rows"]}["feedback"]
    assert row["sent"] == f"{_js(heat.min())} K to {_js(heat.max())} K · heat: minimum_temperature, maximum_temperature"
    assert row["received"] == f"{_js(used.min())} K to {_js(used.max())} K · dc: the array evaluation_temperature"
    (loop,), html = reply["loops"], shown["check"]["html"]
    assert 0 < np.abs(heat - used).max() <= 1e-6 * (1 + 1e-9)
    assert "the one its last solve used: the loop ended when the heat gave it back within the tolerance" in html
    assert f"settled in {loop['iterations']} iterations" in html and "1e-6 K" in html
    assert html.count("data-residual") == loop["iterations"]
    for number, r in enumerate(loop["residuals"], start=1):
        assert f"<td>{number}</td><td data-residual>{_js(r['value'])} K</td>" in html
    assert "The last change is not the error of the answer." in html
    # a chain without a loop has none of it
    plain = chain.bar()
    jobs, job = _run(jobs, plain)
    alone = page(plain, jobs, job, reply=jobs.result(job))
    assert alone["loops"] == "" and "evaluation_temperature" not in alone["check"]["html"] and "last solve" not in alone["check"]["html"]


def test_a_temperature_that_goes_one_way_into_the_conduction_has_no_loop_to_speak_of(api):
    tree = copy.deepcopy(DOCUMENTS["two"])
    del tree["couplings"]["joule_heat"], tree["study"]
    tree["physics"]["heat"]["prescribed_temperature"]["z1"] = "350 K"
    result = engine(tree)
    jobs, job = in_thread(api, tree)
    reply = jobs.result(job)
    assert reply["loops"] == [] and [name for name, _ in chain.check_reply_against(reply, result)] == ["heat", "dc"]
    html = page(tree, jobs, job, reply=reply)["check"]["html"]
    assert "the array evaluation_temperature" in html and "last solve" not in html and "the loop ended" not in html


def _run(jobs, tree):
    return jobs, jobs.start(copy.deepcopy(tree), [], lambda target, args: target(*args))["job"]


def _js(value):
    """A number as JavaScript writes it: every digit."""
    text = repr(float(value))
    if "e" in text:
        mantissa, exponent = text.split("e")
        power = int(exponent)
        if -7 < power < 0:                                                # JavaScript writes 0.000001 in full
            return np.format_float_positional(float(value), trim="-")
        return f"{mantissa.removesuffix('.0')}e{power:+d}"
    return text.removesuffix(".0")


def test_sf6_the_engines_warnings_are_where_the_pages_warnings_are(api):
    tree = feedback(alpha=-ALPHA, volts=0.97 * LIMIT, structure=False, tolerance="1 K")
    result = engine(tree)
    warned = {d.code: d.message for d in result.doc.diagnostics if d.code in ("W-THERMAL-RUNAWAY", "W-SOURCE-RESOLUTION")}
    assert set(warned) == {"W-THERMAL-RUNAWAY", "W-SOURCE-RESOLUTION"}
    jobs, job = in_thread(api, tree)
    reply = jobs.result(job)
    assert {d["code"]: d["message"] for d in reply["diagnostics"] if d["code"] in warned} == warned
    shown = page(tree, jobs, job, reply=reply)["warnings"]
    for words in warned.values():
        assert words.replace("&", "&amp;").replace("'", "&#39;").replace(">", "&gt;").replace("<", "&lt;") in shown


def test_sf8_the_evidence_of_a_run_with_the_loop_has_its_check(client):
    def told(tree):
        entries = [("entry", f"{name}:{p['type']}") for name, p in tree["physics"].items()]
        joined = [("coupling", ":".join(c[side].split(".")[0] for side in ("from", "to"))) for c in tree["couplings"].values()]
        reply = client.get("/api/evidence", params=[*entries, *joined, ("shape", "tetrahedra"), ("language", "en")])
        assert reply.status_code == 200
        return reply.text
    assert "TF13" in told(DOCUMENTS["rising"]) and "TF13" not in told(chain.bar())


def test_sf9_a_session_file_gives_the_run_back_and_it_computes_again(api, falling):
    tree, _, jobs, job, reply = falling
    jobs, again = _run(jobs, tree)
    session = page(tree, jobs, again, reply=jobs.result(again), stored=reply)["session"]
    assert session == {"version": 8, "same": True, "mismatch": None}
    other = copy.deepcopy(reply)                                           # a changed record is not the run
    other["loops"][0]["residuals"][2]["value"] *= 1.001
    assert page(tree, jobs, again, reply=jobs.result(again), stored=other)["session"]["mismatch"] is not None
    for off, same in ((0.9e-9, True), (1.1e-9, False)):                    # the rounding of a temperature, and no more
        near = copy.deepcopy(reply)
        near["loops"][0]["residuals"][2]["value"] += off
        mismatch = page(tree, jobs, again, reply=jobs.result(again), stored=near)["session"]["mismatch"]
        assert (mismatch is None) is same, off
    short = copy.deepcopy(reply)                                           # a file without one of the changes is refused
    del short["loops"][0]["residuals"][2]
    told = page(tree, jobs, again, reply=short)["session"]["unread"]
    assert "residuals for" in told and told.endswith(f"{reply['loops'][0]['iterations']} iterations.")


def test_sf10_a_mesh_too_large_for_the_page_is_refused_before_the_loop(api, monkeypatch):
    from simcase.studio import multiphysics_chain3d as chain3d
    tree = DOCUMENTS["two"]
    monkeypatch.setattr(chain3d, "size_refusal", lambda tree: None)         # as for a geometry that is only estimated
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 100)
    jobs, job = in_thread(api, tree)
    status = jobs.status(job)
    assert status["status"] == "error" and status["events"] == [] and "100" in status["error"]["message"]
