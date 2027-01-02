# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A large mesh takes tens of seconds inside the mesher (workspace.md, "Run and Stop"). While the meshes of a 3D chain are made, before anything
is solved, a stop ends the run at once, and Studio, the sweep page and the command line name the physics whose mesh is being made.
What a run saves does not change by it."""
import json
import subprocess
import threading
import time
from pathlib import Path

import pytest

import test_multiphysics_refused_before_solving as chains
from simcase import multiphysics, thermal3d
from simcase.cli import main
from test_studio_multiphysics_chain3d import api, bar  # noqa: F401
from test_studio_multiphysics_feedback3d import DOCUMENTS

STATIC = Path(multiphysics.__file__).parent / "studio" / "static"


class Mesher:
    """``thermal3d.build`` that waits inside each mesh until it is let go."""

    def __init__(self, monkeypatch):
        self.real, self.inside, self.go, self.made = thermal3d.build, threading.Event(), threading.Event(), []
        monkeypatch.setattr(thermal3d, "build", self)

    def __call__(self, view):
        self.made.append(view.sole_physics()[0])
        self.inside.set()
        assert self.go.wait(30)
        return self.real(view)


def threaded(jobs, threads):
    def start(target, args):
        threads.append(threading.Thread(target=target, args=args, daemon=True))
        threads[-1].start()
    return lambda tree: jobs.start(tree, [], start)["job"]


def test_a_stop_ends_the_run_while_its_first_mesh_is_made(api, monkeypatch):  # noqa: F811
    mesher, jobs, threads = Mesher(monkeypatch), api.Jobs(), []
    run = threaded(jobs, threads)
    job = run(bar())
    assert mesher.inside.wait(10)
    status = jobs.status(job)
    assert (status["status"], status["preparing"], status["solving"], status["events"]) == ("running", "dc", None, [])
    began = time.monotonic()
    assert jobs.stop(job) == {"job": job, "status": "stopped", "stopping": True, "keeps": True, "preparing": True}
    status = jobs.status(job)
    assert time.monotonic() - began < 2 and threads[0].is_alive()
    assert status["status"] == "stopped" and "preparing" not in status and "has_partial" not in status
    assert status["error"] == {"message": "Run stopped. No result was kept."}
    assert jobs.stop(job)["stopping"] is True                                            # pressed twice
    # the thread that is still in the mesher counts: one more run starts, a third does not
    other = run(bar())
    with pytest.raises(api.Refused, match="still finishing the mesh of a run that was stopped") as refused:
        run(bar())
    assert refused.value.status == 429
    mesher.go.set()
    for thread in threads:
        thread.join(60)
    assert mesher.made == ["dc", "dc", "heat", "structure"]                              # the stopped run made no other mesh
    assert jobs.status(job) == status and not jobs.given_up
    assert jobs.status(other)["status"] == "done"
    assert {e["event"] for e in jobs.status(other)["events"]} == {"physics_started", "physics_finished"}     # what a session file keeps


@pytest.mark.parametrize("listed", [True, False])
def test_a_mesh_that_fails_after_the_stop_changes_nothing(api, monkeypatch, listed):  # noqa: F811
    """A refusal, and in a run that has left the list by then a failure of another kind."""
    mesher, jobs, threads = Mesher(monkeypatch), api.Jobs(), []
    job = threaded(jobs, threads)(bar())
    assert mesher.inside.wait(10)
    jobs.stop(job)
    status = jobs.status(job)
    mesher.real = lambda _view: (_ for _ in ()).throw((ValueError if listed else OSError)("no mesh"))
    if not listed:
        del jobs.jobs[job]
    failed = []
    monkeypatch.setattr(threading, "excepthook", failed.append)
    mesher.go.set()
    threads[0].join(30)
    assert not failed and not jobs.given_up and (jobs.status(job) == status if listed else job not in jobs.jobs)


def test_a_stop_is_heard_before_a_mesh_that_is_made_after_something_began(api):  # noqa: F811
    jobs = api.Jobs()
    jobs.jobs["a"] = {"status": "running", "events": [{"event": "loop_started"}], "stop": True}
    with pytest.raises(api.Stopped):
        jobs._event("a", {"event": "physics_preparing", "physics": "heat"})


def test_the_mesh_that_a_loop_is_counted_on_can_be_stopped_too(api, monkeypatch):  # noqa: F811
    from simcase.studio import multiphysics_chain3d as chain3d
    inside, go, jobs, threads = threading.Event(), threading.Event(), api.Jobs(), []
    monkeypatch.setattr(chain3d, "loop_mesh_refusal", lambda doc: inside.set() or go.wait(30) and None)
    mesher = Mesher(monkeypatch)
    mesher.go.set()
    job = threaded(jobs, threads)(DOCUMENTS["two"])
    assert inside.wait(10) and jobs.status(job)["preparing"] == "dc"
    assert jobs.stop(job)["status"] == "stopped"
    go.set()
    threads[0].join(30)
    assert jobs.status(job)["status"] == "stopped" and mesher.made == []


def node(script, *args):
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script, *args], capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_the_pages_name_the_physics_whose_mesh_is_made():
    from simcase.studio.sweep_runs import Live
    live = Live(None)
    live.event({"event": "point_started", "point": 1})
    live.event({"event": "physics_preparing", "physics": "heat", "point": 1})
    assert live.preparing == "heat" and live.physics == []
    live.event({"event": "physics_started", "physics": "dc", "point": 1})
    assert live.preparing is None and live.physics == ["dc"]
    shown = node(f"""import {{preparingRows}} from {json.dumps((STATIC / 'workspace-multiphysics.mjs').as_uri())};
      import {{runLine}} from {json.dumps((STATIC / 'sweep-model.mjs').as_uri())};
      const rows=[{{group:['dc','heat'],state:'waiting',text:'Waiting'}},{{group:['structure'],state:'waiting',text:'Waiting'}}];
      const run={{status:'running',values:['1 V','2 V'],points:[],now:{{point:1,points:[1],physics:[],preparing:'heat',iteration:null}}}};
      console.log(JSON.stringify([preparingRows(rows,'heat').map(r=>r.text),preparingRows(rows,'structure').map(r=>r.text),
       preparingRows(rows,null)===rows,runLine(run)]));""")
    assert shown[0][0].startswith("Making the mesh of ") and shown[0][1] == "Waiting"
    assert shown[1] == ["Waiting", "Making its mesh…"] and shown[2] is True
    assert shown[3] == "Point 2 of 2 (2 V): making the mesh of heat"


def test_the_command_line_says_it_and_saves_what_it_saved(tmp_path, capsys):
    model = tmp_path / "bars.json"
    model.write_text(json.dumps(chains.two_bars()), encoding="utf-8")
    assert main(["run", str(model), "-o", str(tmp_path / "told")]) == 0
    lines = capsys.readouterr().out.splitlines()
    said = [line for line in lines if line.endswith(": making its mesh")]
    assert said == ["physics dc: making its mesh", "physics heat: making its mesh"]
    assert lines.index(said[1]) < next(i for i, line in enumerate(lines) if line.startswith("physics dc ("))
    assert main(["run", str(model), "-o", str(tmp_path / "quiet"), "--quiet"]) == 0
    assert "making its mesh" not in capsys.readouterr().out
    saved = [p for p in (tmp_path / "told").rglob("*") if p.is_file()]
    assert saved and not any(b"making its mesh" in p.read_bytes() or b"physics_preparing" in p.read_bytes() for p in saved)
