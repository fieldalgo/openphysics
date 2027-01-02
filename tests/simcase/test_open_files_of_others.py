# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A sweep whose files another program has open, and a run whose process ends before it says anything.

Windows refuses to replace, rename or remove a file while a program has it open, and a process that ends while it starts
leaves its pipe open there. ``Opened`` refuses the same calls on every system, and a second writing end keeps a pipe open,
so these cases run on Linux too. ``test_a_path_longer_than_windows_takes`` is the system's own behaviour: it says more on
Windows than elsewhere.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import threading
import time
from decimal import Decimal
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import Document, examples, multiphysics, open_files  # noqa: E402
from simcase.studio import app, sweep_runs  # noqa: E402
from simcase.studio.fit_runs import FitRuns  # noqa: E402
from simcase.studio.fit_runs import Run as FitRun  # noqa: E402
from simcase.studio.frame_runs import FrameRuns  # noqa: E402
from simcase.studio.frame_runs import Run as FrameRun  # noqa: E402
from simcase.studio.heat3d_runs import Heat3DRuns  # noqa: E402
from simcase.studio.heat3d_runs import Run as Heat3DRun  # noqa: E402
from simcase.studio.mesh3d_jobs import Mesh3DJobs  # noqa: E402
from simcase.studio.physics2d_runs import Physics2DRuns  # noqa: E402
from simcase.studio.physics2d_runs import Run as Physics2DRun  # noqa: E402
from simcase.studio.shell_runs import Run as ShellRun  # noqa: E402
from simcase.studio.shell_runs import ShellRuns  # noqa: E402

TIMED = ("summary.json", "log.txt")


class Opened:
    """Files that a program has open: replacing, renaming or removing one, or a folder that holds one, is refused."""

    def __init__(self, monkeypatch):
        self.paths, self.refused = set(), 0
        for name in ("replace", "rename"):
            self._guard(monkeypatch, name, lambda args: [Path(args[0]), Path(args[1])])
        # shutil.rmtree names a file by the open folder that holds it, so the name alone is compared
        self._guard(monkeypatch, "unlink", lambda args: [args[0]])

    def _guard(self, monkeypatch, name, of):
        real = getattr(os, name)

        def call(*args, **more):
            for path in of(args):
                if any(held == path or held.name == path or isinstance(path, Path) and path in held.parents for held in self.paths):
                    self.refused += 1
                    raise PermissionError(13, "the file is open in another program", str(path))
            return real(*args, **more)
        monkeypatch.setattr(os, name, call)

    def for_a_while(self, path, seconds):
        self.paths.add(Path(path))
        threading.Timer(seconds, self.paths.discard, (Path(path),)).start()


@pytest.fixture
def opened(monkeypatch):
    return Opened(monkeypatch)


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setenv(sweep_runs.FOLDER, str(tmp_path / "sweeps"))
    with TestClient(app) as page:
        yield page
    sweep_runs.runs.shutdown()


def sweep(values=("0.05", "0.1", "0.2")):
    tree = examples.document("multiphysics_joule_thermoelastic_strip")
    return {**tree, "mesh": {**tree["mesh"], "element_size": "2 mm"}, "study": {
        "type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.right",
        "values": {"unit": "V", "values": [Decimal(v) for v in values]}}}


def files(folder):
    return {p.relative_to(folder).as_posix(): p for p in folder.rglob("*") if p.is_file()}


def same(one, other):
    a, b = files(one), files(other)
    assert a.keys() == b.keys()
    for name in a:
        if name.endswith(TIMED) or name.endswith(".npz"):            # they hold times; the arrays are compared elsewhere
            continue
        assert a[name].read_bytes() == b[name].read_bytes(), name


# ---- S1, S2: the files of a sweep while it runs

def test_a_reader_does_not_end_the_sweep(opened, tmp_path):
    """Every file of the sweep's folder is open for 0.3 s when a point ends, as Studio's page reads them."""
    def reading(event):
        if event["event"] == "physics_finished":
            for name in ("summary.json", "sweep.csv", "log.txt"):
                opened.for_a_while(tmp_path / "read" / name, 0.3)
    result = multiphysics.run(Document.from_dict(sweep()), verbose=False, on_event=reading, outdir=tmp_path / "read")
    assert opened.refused and [p["status"] for p in result.points] == ["done"] * 3
    multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=tmp_path / "alone")
    same(tmp_path / "read", tmp_path / "alone")


def test_a_table_that_stays_open_is_named_at_the_end(opened, tmp_path):
    """A spreadsheet has sweep.csv open from the first point on: every point is solved and saved first."""
    out, seen = tmp_path / "out", []

    def table(event):
        opened.paths.add(out / "sweep.csv")
        if event["event"] == "point_finished":
            seen.append(json.loads((out / "summary.json").read_text())["study"]["points"][event["point"]]["status"])
    began = time.monotonic()
    with pytest.raises(OSError, match=r"sweep\.csv .*open in another program.*sweep\.csv\.new"):
        multiphysics.run(Document.from_dict(sweep()), verbose=False, on_event=table, outdir=out)
    assert seen == ["done"] * 3 and time.monotonic() - began < 30
    once = len(open_files.WAITS) + 1                     # waited for at the first point and at the end, not at the others
    assert opened.refused == once + 1 + 1 + once + 1     # the last: the files are left as they are when a sweep fails
    points = json.loads((out / "summary.json").read_text())["study"]["points"]
    assert [p["status"] for p in points] == ["done"] * 3 and all((out / f"point_{k:04d}" / "summary.json").is_file() for k in range(3))
    multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=tmp_path / "alone")
    assert (out / "sweep.csv.new").read_bytes() == (tmp_path / "alone" / "sweep.csv").read_bytes()


def test_the_command_line_names_the_open_file_without_a_traceback(opened, tmp_path, capsys):
    from simcase import reader
    from simcase.cli import main
    model, out = tmp_path / "m.json", tmp_path / "out"
    model.write_text(reader.dumps(sweep(("0.05",))), encoding="utf-8")
    opened.paths.add(out / "sweep.csv")
    assert main(["run", str(model), "-o", str(out), "-q"]) == 1
    said = capsys.readouterr().err.strip().splitlines()[-1]
    assert said.startswith("error: sweep.csv in ") and (out / "point_0000" / "summary.json").is_file()


def test_another_failure_to_write_ends_the_sweep_as_it_is(tmp_path, monkeypatch):
    """Only an open file is passed over: a full disk is not."""
    real = os.replace

    def full(new, path):
        if Path(path).name == "sweep.csv":
            raise OSError(28, "No space left on device")
        real(new, path)
    monkeypatch.setattr(os, "replace", full)
    with pytest.raises(OSError, match="No space left") as raised:
        multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=tmp_path / "out")
    assert raised.value.errno == 28


@pytest.mark.parametrize("seconds", [0.3, 60.0])
def test_a_point_whose_folder_is_held(opened, tmp_path, seconds):
    """A scanner looks at a file that was just written. One that does not let go ends the sweep, as before."""
    out = tmp_path / "out"

    def scan(event):
        if event["event"] == "physics_finished" and event["point"] == 1:
            opened.for_a_while(out / "point_0001.partial" / "summary.json", seconds)
    run = lambda: multiphysics.run(Document.from_dict(sweep()), verbose=False, on_event=scan, outdir=out)  # noqa: E731
    if seconds < 1:
        assert [p["status"] for p in run().points] == ["done"] * 3
    else:
        with pytest.raises(PermissionError):
            run()
        assert [p["status"] for p in json.loads((out / "summary.json").read_text())["study"]["points"]] == ["done", "cancelled", "cancelled"]
    assert opened.refused


# ---- a sweep that goes on in the folder of one that was ended

@pytest.mark.parametrize("name", ["point_0001", "point_0001.partial"])
def test_a_sweep_does_not_go_on_over_a_file_that_is_open(opened, tmp_path, name):
    """What a point left is removed before it is solved again: first refused with everything there, then done."""
    doc, out = Document.from_dict(sweep()), tmp_path / "out"

    def end(event):
        if event["event"] == "point_finished":
            raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        multiphysics.run(doc, verbose=False, on_event=end, outdir=out)
    shutil.copytree(out / "point_0000", out / name)
    before = {n: p.read_bytes() for n, p in files(out).items()}
    opened.paths.add(out / name / "summary.json")
    with pytest.raises(OSError, match="point_0001 could not be removed.*open in another program"):
        multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=out, resume=True)
    left = {n: p.read_bytes() for n, p in files(out).items()}
    if name == "point_0001":
        assert left == before
    opened.paths.clear()
    opened.for_a_while(out / name / "summary.json", 0.3)
    result = multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=out, resume=True)
    assert [p["status"] for p in result.points] == ["done"] * 3
    multiphysics.run(Document.from_dict(sweep()), verbose=False, outdir=tmp_path / "alone")
    same(out, tmp_path / "alone")


def test_a_run_ends_while_its_state_is_open(opened, client):
    """``run.json`` is open when a sweep ends: the sweep is over, another can start, and its state is written later."""
    def lives(name):
        folder = kept(name, status="running")
        (folder / "held").write_bytes(b"\1")
        live = sweep_runs.runs.live[name] = sweep_runs.Live(None)
        live.began = True
        return folder, live
    folder, live = lives("sw-20270102000000-0e0e0e")
    opened.paths.add(folder / "run.json")
    sweep_runs.runs._end(folder.name, folder, live, {"status": "done"})
    written = lambda: json.loads((folder / "run.json").read_text("utf-8"))["status"]  # noqa: E731
    told = lambda: client.get("/api/sweep/runs").json()["runs"][0]  # noqa: E731
    assert not sweep_runs.runs.live and told()["status"] == "done" and not told()["here"] and written() == "running"
    opened.paths.clear()
    assert told()["status"] == "done" and written() == "done" and not sweep_runs.runs.ended
    # one that goes on meanwhile, and one that is removed, have no older end
    opened.paths.add(folder / "run.json")
    state = json.loads((folder / "run.json").read_text("utf-8"))
    sweep_runs.runs.ended[folder.name] = state, {**state, "status": "stopped"}
    reply = client.post(f"/api/sweep/runs/{folder.name}/remove")
    assert reply.status_code == 409 and told()["status"] == "stopped"
    opened.paths.clear()
    assert client.post(f"/api/sweep/runs/{folder.name}/remove").json()["removed"] is True and not sweep_runs.runs.ended


def test_an_end_that_is_written_later_does_not_replace_a_newer_one(client):
    """Another server went on with the sweep and ended it before this one could write how its own run had ended."""
    folder = kept("sw-20270102000000-0e1e1e", status="running")
    state = json.loads((folder / "run.json").read_text("utf-8"))
    sweep_runs.runs.ended[folder.name] = state, {**state, "status": "stopped"}
    newer = json.dumps({**state, "status": "done", "seconds": 2.0})
    (folder / "run.json").write_text(newer, encoding="utf-8")
    assert client.get("/api/sweep/runs").json()["runs"][0]["status"] == "done"
    assert (folder / "run.json").read_text("utf-8") == newer and not sweep_runs.runs.ended


def test_studio_does_not_go_on_over_a_file_that_is_open(opened, client, monkeypatch):
    """A run that ended before it wrote its summary: its folder goes whole, or nothing changes and no process starts."""
    folder = kept("sw-20270102000000-0d0d0d", status="stopped", version=sweep_runs.__version__)
    started = []
    monkeypatch.setattr(sweep_runs.runs, "_launch", lambda *a: started.append(a))
    before = {name: p.read_bytes() for name, p in files(folder).items()}
    opened.paths.add(folder / "result" / "point_0000" / "results.png")
    reply = client.post(f"/api/sweep/runs/{folder.name}/resume", json={})
    assert reply.status_code == 409 and "open in another program" in reply.json()["detail"] and not started
    assert {name: p.read_bytes() for name, p in files(folder).items()} == before
    opened.paths = {folder / "run.json"}
    reply = client.post(f"/api/sweep/runs/{folder.name}/resume", json={})
    assert reply.status_code == 409 and "open in another program" in reply.json()["detail"] and not started
    opened.paths.clear()
    assert client.post(f"/api/sweep/runs/{folder.name}/resume", json={}).status_code == 200
    assert len(started) == 1 and not (folder / "result").exists()


# ---- S3, S4, S5: the folders of Studio's sweeps

def kept(name, **state):
    folder = sweep_runs.root() / name
    (folder / "result" / "point_0000").mkdir(parents=True)
    (folder / "held").write_bytes(b"\0")
    (folder / "document.json").write_text("{}", encoding="utf-8")
    (folder / "result" / "point_0000" / "results.png").write_bytes(b"png")
    (folder / "run.json").write_text(json.dumps({"run": name, "name": "", "created": "", "status": "done", "parameter": "",
                                                 "points": ["1 V"], **state}), encoding="utf-8")
    return folder


def test_a_sweep_is_removed_whole_or_not_at_all(opened, client):
    folder = kept("sw-20270102000000-0a0a0a")
    before = {name: p.read_bytes() for name, p in files(folder).items()}
    opened.paths.add(folder / "result" / "point_0000" / "results.png")
    reply = client.post(f"/api/sweep/runs/{folder.name}/remove")
    assert reply.status_code == 409 and "open in another program" in reply.json()["detail"]
    assert {name: p.read_bytes() for name, p in files(folder).items()} == before
    assert [r["run"] for r in client.get("/api/sweep/runs").json()["runs"]] == [folder.name]
    opened.paths.clear()
    assert client.post(f"/api/sweep/runs/{folder.name}/remove").json()["removed"] is True and not folder.exists()
    assert list(sweep_runs.root().iterdir()) == []


def test_an_old_sweep_that_is_open_stays_until_the_next_start(opened, client):
    folders = [kept(f"sw-2027010200000{k}-0b0b0b") for k in range(6)]
    opened.paths.add(folders[0] / "result" / "point_0000" / "results.png")
    sweep_runs.runs._prune(3)
    assert [f.exists() for f in folders] == [True, False, False, True, True, True] and len(files(folders[0])) == 4
    opened.paths.clear()
    sweep_runs.runs._prune(3)
    assert not folders[0].exists()


def test_what_a_removal_left_is_removed_later(opened, client):
    """A file can be opened between the move of a folder and its removal."""
    folder = kept("sw-20270102000000-0c0c0c")
    real = shutil.rmtree
    shutil.rmtree = lambda *a, **k: None
    try:
        client.post(f"/api/sweep/runs/{folder.name}/remove")
    finally:
        shutil.rmtree = real
    assert client.get("/api/sweep/runs").json()["runs"] == [] and len(list(sweep_runs.root().iterdir())) == 1
    sweep_runs.runs._prune(3)
    assert list(sweep_runs.root().iterdir()) == []


def test_a_look_at_a_run_lets_its_lock_go(client, monkeypatch):
    folder = kept("sw-20270102000000-0d0d0d")
    released = []
    real = sweep_runs._unlock
    monkeypatch.setattr(sweep_runs, "_unlock", lambda handle: (released.append(handle.closed), real(handle)))
    assert sweep_runs.held(folder) is False and released == [False]
    with open(folder / "held", "r+b") as handle:
        assert sweep_runs._lock(handle)
        assert sweep_runs.held(folder) is True and len(released) == 1
    monkeypatch.setattr("builtins.open", lambda *a, **k: (_ for _ in ()).throw(PermissionError(13, "pending")))
    assert sweep_runs.held(folder) is True


def test_a_state_that_is_being_replaced_is_read_again(client, monkeypatch):
    """Windows can refuse to open a file in the moment it is replaced: the page must not be told that the run failed."""
    folder = kept("sw-20270102000000-0e0e0e")
    real, left = Path.read_text, [3]

    def read_text(self, *args, **more):
        if self.name == "run.json" and left[0]:
            left[0] -= 1
            raise PermissionError(13, "being replaced", str(self))
        return real(self, *args, **more)
    monkeypatch.setattr(Path, "read_text", read_text)
    assert client.get(f"/api/sweep/runs/{folder.name}").json()["status"] == "done" and not left[0]


def test_the_folder_of_the_sweeps_takes_long_paths_on_windows():
    deep = "\\" + "d" * 160
    assert sweep_runs.long_path(r"C:\Users\a\sweeps", "nt") == r"C:\Users\a\sweeps"
    assert sweep_runs.long_path(r"C:\Users" + deep, "nt") == "\\\\?\\" + r"C:\Users" + deep
    assert sweep_runs.long_path(r"\\server\share" + deep, "nt") == "\\\\?\\UNC\\" + r"server\share" + deep
    assert sweep_runs.long_path("\\\\?\\" + r"C:\sweeps", "nt") == "\\\\?\\" + r"C:\sweeps"
    assert sweep_runs.long_path("/home/a/sweeps", "posix") == "/home/a/sweeps"


def test_a_path_longer_than_windows_takes(client, tmp_path, monkeypatch):
    deep = tmp_path
    while len(str(deep)) < 250:
        deep = deep / ("d" * 40)
    monkeypatch.setenv(sweep_runs.FOLDER, str(deep))
    from simcase import reader
    run = client.post("/api/sweep/run", json={"text": reader.dumps(sweep(("0.05", "0.1")), ensure_ascii=False)})
    assert run.status_code == 200, run.text
    run, end = run.json()["run"], time.monotonic() + 300
    while (now := client.get(f"/api/sweep/runs/{run}").json())["status"] == "running" and time.monotonic() < end:
        time.sleep(0.05)
    assert now["status"] == "done", now
    assert [p["status"] for p in now["points"]] == ["done", "done"]
    assert client.get(f"/api/sweep/runs/{run}/points/1").json()["solve_order"]
    assert client.get(f"/api/sweep/runs/{run}/points/1/files").content[:2] == b"PK"
    assert len(client.get(f"/api/sweep/runs/{run}/result").json()["rows"]) == 2
    assert client.post(f"/api/sweep/runs/{run}/remove").json()["removed"] is True
    assert list(sweep_runs.root().iterdir()) == []


# ---- the same with files that are really open: what a system refuses, and what it does not, is its own

def test_a_table_that_is_really_open(tmp_path):
    """Windows cannot replace it and says so at the end; Linux and macOS replace it under the program that reads it."""
    out, held = tmp_path / "out", []

    def table(event):
        if not held:
            held.append(open(out / "sweep.csv", "rb"))                  # noqa: SIM115 - open until the end of the sweep
    try:
        if os.name == "nt":
            with pytest.raises(OSError, match=r"sweep\.csv .*open in another program"):
                multiphysics.run(Document.from_dict(sweep()), verbose=False, on_event=table, outdir=out)
        else:
            multiphysics.run(Document.from_dict(sweep()), verbose=False, on_event=table, outdir=out)
    finally:
        held[0].close()
    assert [p["status"] for p in json.loads((out / "summary.json").read_text())["study"]["points"]] == ["done"] * 3


def test_a_program_that_reads_the_summary_all_the_time(tmp_path):
    """As a page that asks a hundred times a second would: it sees whole files only, and the sweep does not notice it."""
    out, read, over = tmp_path / "out", [], threading.Event()

    def reading():
        while not over.is_set():
            try:
                with open(out / "summary.json", encoding="utf-8") as f:
                    time.sleep(0.002)
                    read.append(len(json.load(f)["study"]["points"]))
            except OSError:                                             # not there yet, or just being replaced
                pass
            time.sleep(0.008)
    threading.Thread(target=reading, daemon=True).start()
    try:
        values = tuple(str(0.05 + 0.01 * k)[:4] for k in range(8))
        result = multiphysics.run(Document.from_dict(sweep(values)), verbose=False, outdir=out)
    finally:
        over.set()
    assert [p["status"] for p in result.points] == ["done"] * 8 and read and set(read) == {8}


def test_a_sweep_with_a_picture_that_is_really_open_is_removed_whole_or_not_at_all(client):
    folder = kept("sw-20270102000000-0a0a0b")
    with open(folder / "result" / "point_0000" / "results.png", "rb"):
        reply = client.post(f"/api/sweep/runs/{folder.name}/remove")
        if os.name == "nt":
            assert reply.status_code == 409 and len(files(folder)) == 4
        else:
            assert reply.json()["removed"] is True
    if os.name == "nt":
        assert client.post(f"/api/sweep/runs/{folder.name}/remove").json()["removed"] is True
    assert list(sweep_runs.root().iterdir()) == []


# ---- P1: a process that ends before it takes its pipe

def dies(*_arguments):
    """A child that ends at once and says nothing."""
    os._exit(3)


def says(conn, message):
    conn.send(message)
    os._exit(3)


@pytest.mark.parametrize("kind", ["sweep", "fit", "physics2d", "frame", "shell"])
def test_a_process_that_ends_while_it_starts_ends_its_run(kind, client):
    import multiprocessing
    context = multiprocessing.get_context("spawn")
    receive, send = context.Pipe(duplex=False)
    process = context.Process(target=dies, daemon=True)
    process.start()
    if kind == "sweep":
        folder = kept("sw-20270102000000-0f0f0f", status="running")
        live = sweep_runs.runs.live[folder.name] = sweep_runs.Live(process)
        wait, over = (sweep_runs.runs._wait, (folder.name, folder, live, receive)), lambda: not sweep_runs.runs.live
    elif kind == "shell":
        runs, run = ShellRuns(hard_seconds=60.0), ShellRun("r", {})
        run.process, run.pipe, runs.runs["r"] = process, receive, run
        wait, over = (runs._wait, (run,)), lambda: run.status == "failed"
    else:
        runs, run = {"fit": (FitRuns(), FitRun("r", {}, {}, "", "")), "physics2d": (Physics2DRuns(), Physics2DRun("r", "a", {})),
                     "frame": (FrameRuns(), FrameRun("r", {}))}[kind]
        run.process, runs.runs["r"] = process, run
        wait, over = (runs._wait, (run, receive)), lambda: run.status == "failed"
    thread = threading.Thread(target=wait[0], args=wait[1], daemon=True)
    try:
        process.join(60)
        thread.start()                                                  # ``send`` is still open, as on Windows
        thread.join(2)
        assert not thread.is_alive() and over()
    finally:
        send.close()
        thread.join(20)
        sweep_runs.runs.live.clear()


def waits_long(_conn):
    time.sleep(600)


def test_a_process_killed_while_it_starts_ends_its_run():
    """The same without a second writing end: the process is killed before it has taken its own. Only Windows keeps the pipe
    open then."""
    runs, run = Physics2DRuns(), Physics2DRun("r", "a", {})
    receive, send = runs.context.Pipe(duplex=False)
    run.process, runs.runs["r"] = runs.context.Process(target=waits_long, args=(send,), daemon=True), run
    run.process.start()
    send.close()
    run.process.kill()
    thread = threading.Thread(target=runs._wait, args=(run, receive), daemon=True)
    thread.start()
    thread.join(5)
    assert not thread.is_alive() and run.status == "failed"


def test_what_a_process_said_before_its_end_is_not_lost():
    import multiprocessing
    from simcase.studio.child_end import receive as taken
    context = multiprocessing.get_context("spawn")
    receive, send = context.Pipe(duplex=False)
    process = context.Process(target=says, args=(send, ("done", 1)), daemon=True)
    process.start()
    process.join(60)
    try:
        assert taken(receive, process) == ("done", 1)
        with pytest.raises(EOFError):
            taken(receive, process)
    finally:
        send.close()


# ---- C1: a 3D run cancelled before its process starts

@pytest.mark.parametrize("when", ["before the slot", "before the process"])
def test_a_cancel_frees_the_slot_at_every_moment(when, monkeypatch):
    """The slot is free when Cancel replies, and the run does not take it afterwards."""
    from simcase.studio import heat3d_runs
    meshes = Mesh3DJobs()
    runs = Heat3DRuns(meshes)
    name = heat3d_runs.RUN_PREFIX + "0" * 12
    run = Heat3DRun(name, "k", "c", {}, 1.0, unit="m", pm_per_unit=1)
    run.kept, run.step = type("Kept", (), {"mesh_arrays": {}})(), "solve"
    runs.runs[name] = run
    at, go = threading.Event(), threading.Event()

    def pause(*_a, **_k):
        at.set()
        go.wait(20)
    monkeypatch.setattr(heat3d_runs, "_answers", lambda _run: type("A", (), {"child": staticmethod(dies)}))
    monkeypatch.setattr(heat3d_runs, "_child_kind", lambda _doc: type("K", (), {"held_from": None}))
    monkeypatch.setattr(heat3d_runs, "_over", lambda *_a: pause() if when == "before the slot" else None)
    if when == "before the process":
        monkeypatch.setattr(heat3d_runs.np, "savez", pause)
    worker = threading.Thread(target=runs._solve_child, args=(run,), daemon=True)
    worker.start()
    try:
        assert at.wait(20)
        runs.cancel(name)
        assert not meshes.child_running()
        taken, real = [], meshes.claim_slot
        monkeypatch.setattr(meshes, "claim_slot", lambda name: taken.append(name) or real(name))
        if when == "before the process":
            assert meshes.claim_slot("the next run")
        go.set()
        worker.join(20)
        assert taken == (["the next run"] if when == "before the process" else [])            # not even for a moment
        assert meshes.slot == (taken or [None])[0] and run.solve_process is None and runs.solve_processes_started == 0
    finally:
        go.set()
        worker.join(20)


# ---- M1, M2: what the system says of the memory

#: what the process holds before and after a block of 200 MiB, and the most it held
GROWS = """
import numpy as np
from simcase.available_memory import resident_bytes
now, _ = resident_bytes()
block = np.ones(200 * 2 ** 20 // 8)
after, top = resident_bytes()
assert block[-1] == 1
print(now, after, top)
"""


def test_the_memory_of_this_machine_and_process():
    """On Linux, macOS and Windows alike. Elsewhere, and where the system refuses, nothing is known and nothing is decided."""
    from simcase import available_memory as m
    if not (sys.platform.startswith("linux") or sys.platform in ("darwin", "win32")):
        pytest.skip("this system is not asked")
    left, whole = m.available_bytes(), m.physical_bytes()
    assert 0 < left <= whole and whole > 2 ** 30
    now, peak = m.resident_bytes()
    assert 0 < now <= peak < whole
    # in a process of its own: here, what earlier tests left behind may be given back between the two readings
    said = subprocess.run([sys.executable, "-c", GROWS], capture_output=True, text=True, timeout=120)
    assert said.returncode == 0, said.stderr
    now, after, top = map(int, said.stdout.split())
    assert 150e6 < after - now < 300e6 and top >= after > now
    assert sweep_runs.machine()["bounded"] is True                # Studio's page then says what is free, not "start with 2"
    from galerkin._memory import available_memory
    assert 0.7 * m.available_bytes() < available_memory() < 1.4 * m.available_bytes()


def test_the_memory_left_agrees_with_the_system_s_own_tool():
    """macOS's vm_stat, Windows's performance data and Linux's /proc/meminfo, asked at about the same time."""
    import re
    import subprocess
    from simcase.available_memory import available_bytes
    if sys.platform == "darwin":
        said = subprocess.run(["vm_stat"], capture_output=True, text=True, check=True).stdout
        page = int(re.search(r"page size of (\d+)", said)[1])
        # free counts the speculative pages in the kernel's numbers and not in vm_stat's
        pages = [int(re.search(rf"Pages {name}:\s+(\d+)", said)[1]) for name in ("free", "speculative", "inactive")]
        expected = page * sum(pages)
    elif sys.platform == "win32":
        said = subprocess.run(["powershell", "-NoProfile", "-Command", "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"],
                              capture_output=True, text=True, check=True).stdout
        expected = int(said.strip()) * 1024
    else:                                       # Linux: the kernel's number, or less under a control group's limit
        with open("/proc/meminfo", encoding="ascii") as numbers:
            expected = next(int(line.split()[1]) * 1024 for line in numbers if line.startswith("MemAvailable:"))
        assert 0 < available_bytes() < 1.15 * expected
        return
    assert available_bytes() == pytest.approx(expected, rel=0.15)


def test_the_sweep_loads_first_in_a_new_process():
    """A worker starts by loading this module. ``from . import open_files`` there loaded the whole package, which asked
    for the half-loaded module again: no worker started."""
    done = subprocess.run([sys.executable, "-c", "import simcase.multiphysics_sweep"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
