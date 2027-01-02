# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's sweep page (``sweep_runs``) against ``simcase run``. Criteria written before the code (2027-01-01):

DS-1 the folder of a run is that of ``simcase run`` on the same text: the same files, every array, ``model.json`` and
``sweep.csv`` byte for byte, ``summary.json`` and ``log.txt`` but for the times. DS-2 Stop keeps the solved points, leaves no
process and lets the next sweep start. DS-4 after the server is killed the solved points are read and the child is gone.
DS-5 a refused point has its reason and the next one is solved. DS-9 a document that was not edited keeps its bytes, an
edited one passes ``simcase validate`` and differs in its study alone. DS-11 the newest four are kept, a running one is
never removed. DS-3, 6, 7 and 8 are in ``tools/studio_browser/sweep_browser.mjs``.
"""
import io
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
import zipfile
from decimal import Decimal
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import examples, reader  # noqa: E402
from simcase.cli import main as simcase  # noqa: E402
from simcase.studio import app, sweep_runs  # noqa: E402

TIMES = re.compile(r"\d+(?:\.\d+)? ?s\b")


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setenv(sweep_runs.FOLDER, str(tmp_path / "kept"))
    with TestClient(app) as cl:
        yield cl
    sweep_runs.runs.shutdown()


def example(client, name):
    return client.get(f"/api/sweep/examples/{name}").json()["text"]


def swept(name, parameter, unit, values, **changes):
    tree = {**examples.document(name), **changes}
    tree["study"] = {**(tree.get("study") or {}), "type": "sweep", "parameter": parameter, "values": {"unit": unit, "values": values}}
    return reader.dumps(tree, indent=2) + "\n"


def strip(values, element="0.25 mm"):
    return swept("multiphysics_joule_thermoelastic_strip", "physics.dc.prescribed_electric_potential.right", "V", values,
                 mesh={"element_size": element})


def started(client, text):
    reply = client.post("/api/sweep/run", json={"text": text})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


def status(client, run):
    return client.get(f"/api/sweep/runs/{run}").json()


def until(client, run, ready, seconds=300):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        now = status(client, run)
        if ready(now):
            return now
        time.sleep(0.02)
    raise AssertionError(now)


def finished(client, run):
    return until(client, run, lambda s: s["status"] != "running")


def without_times(value):
    if isinstance(value, dict):
        return {k: without_times(v) for k, v in value.items() if k not in ("timing", "timings", "seconds")}
    return [without_times(v) for v in value] if isinstance(value, list) else value


def same_folder(one: Path, other: Path) -> int:
    """Every file of two result folders compared; the number of arrays."""
    names = sorted(p.relative_to(one).as_posix() for p in one.rglob("*") if p.is_file())
    assert names == sorted(p.relative_to(other).as_posix() for p in other.rglob("*") if p.is_file())
    arrays = 0
    for name in names:
        a, b = (one / name), (other / name)
        if name.endswith(".npz"):
            with np.load(a) as x, np.load(b) as y:
                assert x.files == y.files, name
                for key in x.files:
                    if key == "metadata_json":           # the summary again, as text
                        assert without_times(json.loads(str(x[key]))) == without_times(json.loads(str(y[key]))), name
                        continue
                    assert x[key].dtype == y[key].dtype and x[key].shape == y[key].shape and x[key].tobytes() == y[key].tobytes(), (name, key)
                    arrays += 1
        elif name.endswith("summary.json"):
            assert without_times(json.loads(a.read_text())) == without_times(json.loads(b.read_text())), name
        elif name.endswith("log.txt"):
            assert TIMES.sub("T", a.read_text()) == TIMES.sub("T", b.read_text()), name
        else:
            assert a.read_bytes() == b.read_bytes(), name
    return arrays


# ---- DS-1

CASES = {
    "strip": lambda client: strip([0.05, 0.1, 0.2]),
    "bar": lambda client: example(client, "bar"),
    "slab": lambda client: swept("multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K", [310, 330],
                                 mesh={"element_size": "0.04 um"}),
    "component": lambda client: swept("multiphysics_cold_plate3d", 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]',
                                      "m/s", [0.1, 0.2], mesh={"element_size": "1 mm"}),
    "busbar": lambda client: swept("multiphysics_cooled_busbar3d", "physics.current.prescribed_electric_potential.left", "mV", [1, 1.5],
                                   mesh={"element_size": "1 mm"}),
}


@pytest.mark.parametrize("name", CASES)
def test_ds1_the_files_are_those_of_simcase_run(client, tmp_path, name):
    if name in ("component", "busbar", "bar"):
        meshloom = pytest.importorskip("meshloom")
        if not meshloom.kernel_available():
            pytest.skip("meshloom's compiled kernel is not built in this environment")
    text = CASES[name](client)
    run = started(client, text)
    assert finished(client, run)["status"] == "done"
    model = tmp_path / "typed.json"
    model.write_bytes(text.encode("utf-8"))
    assert simcase(["run", str(model), "-o", str(tmp_path / "line"), "--quiet"]) == 0
    folder = Path(os.environ[sweep_runs.FOLDER]) / run / "result"
    assert same_folder(folder, tmp_path / "line") > 10
    reply = client.get(f"/api/sweep/runs/{run}/csv")
    assert reply.content == (tmp_path / "line" / "sweep.csv").read_bytes()
    # what the page is given is what the summary has
    result, summary = client.get(f"/api/sweep/runs/{run}/result").json(), json.loads((folder / "summary.json").read_text())
    for row, point in zip(result["rows"], summary["study"]["points"], strict=True):
        assert [[n, v, u] for (n, u), v in zip(result["columns"], row["numbers"]) if v is not None] == point["summary"]
    packed = zipfile.ZipFile(io.BytesIO(client.get(f"/api/sweep/runs/{run}/points/0/files").content))
    assert packed.testzip() is None
    for entry in packed.namelist():
        assert packed.read(entry) == (folder / entry).read_bytes()
    assert sorted(packed.namelist()) == sorted(p.relative_to(folder).as_posix() for p in (folder / "point_0000").rglob("*") if p.is_file())


# ---- DS-2, DS-4, DS-5, DS-11

def gone(pid) -> bool:
    if os.name == "nt":                                  # there os.kill(pid, 0) asks nothing: it sends Ctrl-C
        import ctypes
        kernel = ctypes.WinDLL("kernel32")
        kernel.OpenProcess.restype = ctypes.c_void_p
        process = kernel.OpenProcess(0x00100000, False, pid)                     # SYNCHRONIZE
        if not process:
            return True
        ended = kernel.WaitForSingleObject(ctypes.c_void_p(process), 0) == 0
        kernel.CloseHandle(ctypes.c_void_p(process))
        return ended
    try:
        os.kill(pid, 0)
    except OSError:
        return True
    try:                                                 # a zombie has ended; nobody has collected it
        return Path(f"/proc/{pid}/stat").read_text().rpartition(")")[2].split()[0] == "Z"
    except OSError:                                      # it was collected since the line above, or there is no /proc
        return Path("/proc").exists()


def test_ds2_a_stop_keeps_the_solved_points(client):
    run = started(client, strip([0.05, 0.1, 0.15, 0.2], "0.02 mm"))
    until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
    process = sweep_runs.runs.live[run].process
    asked = time.monotonic()
    assert client.post(f"/api/sweep/runs/{run}/stop").json()["status"] == "stopped"
    assert time.monotonic() - asked < 5 and not process.is_alive()
    now = status(client, run)
    solved = [p["status"] for p in now["points"]].count("done")
    assert now["status"] == "stopped" and 1 <= solved < 4 and now["now"] is None
    result = client.get(f"/api/sweep/runs/{run}/result").json()
    assert [r["status"] for r in result["rows"]] == ["done"] * solved + ["cancelled"] * (4 - solved)
    folder = Path(os.environ[sweep_runs.FOLDER]) / run / "result"
    assert sorted(p.name for p in folder.glob("point_*")) == [f"point_{k:04d}" for k in range(solved)]
    assert client.get(f"/api/sweep/runs/{run}/points/0").status_code == 200
    assert client.get(f"/api/sweep/runs/{run}/points/3").status_code == 404
    assert client.post(f"/api/sweep/runs/{run}/stop").json()["status"] == "stopped"       # asked twice
    assert finished(client, started(client, strip([0.1])))["status"] == "done"


def test_ds4_a_killed_server_leaves_its_points_and_no_process(client, tmp_path):
    script = tmp_path / "server.py"
    script.write_text(
        "import sys, time\n"
        "if __name__ == '__main__':\n"
        "    from simcase.studio import sweep_runs\n"
        "    run = sweep_runs.runs.start(open(sys.argv[1], encoding='utf-8').read())['run']\n"
        "    print(run, sweep_runs.runs.live[run].process.pid, flush=True)\n"
        "    time.sleep(600)\n", encoding="utf-8")
    (tmp_path / "typed.json").write_text(strip([0.05, 0.1, 0.15, 0.2], "0.02 mm"), encoding="utf-8")
    server = subprocess.Popen([sys.executable, str(script), str(tmp_path / "typed.json")], stdout=subprocess.PIPE, text=True)
    try:
        run, pid = server.stdout.readline().split()
        now = until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
        assert now["status"] == "running" and now["now"] is None        # solved by another server
        assert client.post(f"/api/sweep/runs/{run}/remove").status_code == 409
        server.send_signal(signal.SIGKILL if os.name != "nt" else signal.SIGTERM)
        server.wait(10)
        end = time.monotonic() + 20
        while not gone(int(pid)) and time.monotonic() < end:
            time.sleep(0.05)
        assert gone(int(pid))
    finally:
        server.kill()
        server.stdout.close()
    # a process of several threads is shown as ended (a zombie) before its last thread has closed its files, and the lock
    # of the folder goes with them: some ms, in which the run is still told as running
    now = until(client, run, lambda s: s["status"] != "running", seconds=20)
    solved = [p["status"] for p in now["points"]].count("done")
    assert now["status"] == "interrupted" and 1 <= solved < 4
    assert client.get(f"/api/sweep/runs/{run}/points/0").json()["solve_order"]
    assert client.get("/api/sweep/runs").json()["runs"][0]["status"] == "interrupted"
    assert client.post(f"/api/sweep/runs/{run}/remove").json()["removed"] is True


#: a server whose solve takes ten minutes and says nothing on the way, so its end is not that of a broken pipe
LONG = """
import sys, time
from simcase.studio import sweep_runs
solve = sweep_runs.child

def child(folder, conn, workers=None):
    sweep_runs.multiphysics.run = lambda *given, **named: time.sleep(600)
    solve(folder, conn, workers)

if __name__ == '__main__':
    sweep_runs.child = child
    run = sweep_runs.runs.start(open(sys.argv[1], encoding='utf-8').read())['run']
    while not sweep_runs.held(sweep_runs.root() / run):
        time.sleep(0.01)
    print(run, sweep_runs.runs.live[run].process.pid, flush=True)
    time.sleep(600)
"""


def test_a_sweep_of_another_server_is_never_removed_and_ends_with_its_server(client, tmp_path):
    (tmp_path / "long.py").write_text(LONG, encoding="utf-8")
    (tmp_path / "typed.json").write_text(strip([0.05, 0.1]), encoding="utf-8")
    server = subprocess.Popen([sys.executable, str(tmp_path / "long.py"), str(tmp_path / "typed.json")], stdout=subprocess.PIPE, text=True)
    try:
        run, pid = server.stdout.readline().split()
        for _ in range(50):                              # each look takes the lock for a moment, and gives it back
            assert status(client, run)["status"] == "running"
        sweep_runs.runs._prune(0)
        assert status(client, run)["status"] == "running"
        server.kill()
        server.wait(10)
        end = time.monotonic() + 20
        while not gone(int(pid)) and time.monotonic() < end:
            time.sleep(0.05)
        assert gone(int(pid))
    finally:
        server.kill()
        server.stdout.close()
    old = time.time() - 2 * sweep_runs.STARTING          # it had no result yet: for a minute it may be one that starts
    os.utime(Path(os.environ[sweep_runs.FOLDER]) / run / "held", (old, old))
    # its lock may go some ms after it is shown as ended (see the test above)
    assert until(client, run, lambda s: s["status"] != "running", seconds=20)["status"] == "interrupted"
    sweep_runs.runs._prune(0)
    assert client.get(f"/api/sweep/runs/{run}").status_code == 404


def test_a_run_waits_for_its_lock_while_another_server_looks(tmp_path, monkeypatch):
    (tmp_path / "held").write_bytes(b"\0")
    looking = open(tmp_path / "held", "r+b")             # noqa: SIM115
    assert sweep_runs._lock(looking)
    threading.Timer(0.3, looking.close).start()
    with open(tmp_path / "held", "r+b") as handle:
        sweep_runs._take(handle)
        assert sweep_runs.held(tmp_path)
        monkeypatch.setattr(sweep_runs, "LOOKING", 0.05)
        with open(tmp_path / "held", "r+b") as second, pytest.raises(RuntimeError, match="another process"):
            sweep_runs._take(second)
    assert not sweep_runs.held(tmp_path)


@pytest.mark.parametrize("how", ["its next event", "stop"])
def test_a_sweep_whose_folder_is_removed_ends(client, how):
    """Nobody can read it, and the next sweep does not wait for its end. The process here would take ten minutes."""
    name, context = "sw-20270101000000-0c0c0c", sweep_runs.runs.context
    process = context.Process(target=time.sleep, args=(600,), daemon=True)
    process.start()
    live = sweep_runs.runs.live[name] = sweep_runs.Live(process)
    receive, send = context.Pipe(duplex=False)
    waits = threading.Thread(target=sweep_runs.runs._wait, args=(name, sweep_runs.root() / name, live, receive), daemon=True)
    try:
        waits.start()
        if how == "stop":
            assert client.post(f"/api/sweep/runs/{name}/stop").json()["status"] == "stopped"
            send.close()                                 # as the end of the process does
        else:
            send.send(("event", {"event": "point_started", "point": 1}))
        waits.join(20)                                   # it alone collects the process
        assert not waits.is_alive() and not process.is_alive()
    finally:
        process.kill()
        send.close()
        waits.join(20)
    assert name not in sweep_runs.runs.live


def kept_folder(name, **state):
    folder = Path(os.environ[sweep_runs.FOLDER]) / name
    folder.mkdir(parents=True)
    (folder / "held").write_bytes(b"\0")
    (folder / "run.json").write_text(json.dumps({"run": name, "name": "", "created": "", "status": "running", "parameter": "",
                                                 "points": ["1 V"], **state}), encoding="utf-8")
    return folder


def test_a_sweep_that_has_just_been_started_is_not_called_interrupted(client, monkeypatch):
    """Its process has not taken the lock yet."""
    name = "sw-20270101000000-0a0a0a"
    folder = kept_folder(name)
    assert status(client, name)["status"] == "running"
    assert client.post(f"/api/sweep/runs/{name}/remove").status_code == 409
    with monkeypatch.context() as m:                     # it takes the lock just after this server has looked at it
        m.setattr(sweep_runs, "held", lambda f: (f / "held").write_bytes(b"\1") == 0)
        assert status(client, name)["status"] == "running"
    assert status(client, name)["status"] == "interrupted"       # the lock was taken, and is free: its process is gone
    (folder / "held").write_bytes(b"\0")
    old = time.time() - 2 * sweep_runs.STARTING
    os.utime(folder / "held", (old, old))
    assert status(client, name)["status"] == "interrupted"


def test_the_end_of_a_run_takes_its_half_saved_point_away(client):
    name = "sw-20270101000000-0b0b0b"
    folder = kept_folder(name)
    for point in ("point_0000", "point_0001.partial"):
        (folder / "result" / point).mkdir(parents=True)
    live = sweep_runs.runs.live[name] = sweep_runs.Live(None)
    sweep_runs.runs._end(name, folder, live, {"status": "stopped"})
    assert [p.name for p in (folder / "result").iterdir()] == ["point_0000"] and status(client, name)["status"] == "stopped"


def test_the_points_are_answered_while_one_is_being_renamed(client):
    """A whole point is renamed while the page asks for the run."""
    name = "sw-20270101000000-0d0d0d"
    folder = kept_folder(name)
    (folder / "document.json").write_text("{}", encoding="utf-8")
    saved, whole, summary = (folder / "result" / n for n in ("point_0000.partial", "point_0000", "summary.json"))
    saved.mkdir(parents=True)
    for i in range(40):
        (saved / f"{i}.npz").write_bytes(b"12345")
    summary.write_text(json.dumps({"study": {"points": [], "values": {"unit": "V"}}, "diagnostics": [], "solve_order": []}),
                       encoding="utf-8")
    over = threading.Event()

    def rename():
        while not over.is_set():
            for now, then in ((saved, whole), (whole, saved)):
                try:
                    now.rename(then)
                except OSError:                               # Windows, while the answer looks into it
                    pass

    renames = threading.Thread(target=rename, daemon=True)
    renames.start()
    try:
        answers = {client.get(f"/api/sweep/runs/{name}/result").status_code for _ in range(200)}
    finally:
        over.set()
        renames.join()
    assert answers == {200}
    assert client.get(f"/api/sweep/runs/{name}/result").json()["bytes"] == 40 * 5 + summary.stat().st_size


def test_a_folder_that_is_no_run_is_neither_read_nor_removed(client):
    folder = kept_folder("notes", status="done")
    for reply in (client.get("/api/sweep/runs/notes"), client.get("/api/sweep/runs/notes/result"), client.get("/api/sweep/runs/notes/csv"),
                  client.post("/api/sweep/runs/notes/remove"), client.post("/api/sweep/runs/notes/stop")):
        assert reply.status_code == 404
    assert folder.is_dir() and client.get("/api/sweep/runs").json()["runs"] == []


def test_no_name_leads_out_of_the_folder_of_the_sweeps(client, tmp_path):
    """A complete run beside that folder is found by none of the names that would lead to it."""
    name = "sw-20270101000000-0c0c0c"
    inside, outside = kept_folder(name, status="done"), tmp_path / name
    (inside / "result" / "point_0000").mkdir(parents=True)
    (inside / "result" / "point_0000" / "summary.json").write_text("{}", encoding="utf-8")
    shutil.copytree(inside, outside)
    runs = sweep_runs.runs
    assert runs._folder(name) == inside and runs.point(name, 0) == inside / "result" / "point_0000"
    for named in (f"../{name}", str(outside), f"{name}/../../{name}", f"./{name}", f"{name}/", f"{name}\n", f"..\\{name}", "..", ".", ""):
        with pytest.raises(sweep_runs.Refused):
            runs._folder(named)
        reply = client.get(f"/api/sweep/runs/{quote(named, safe='')}/csv")
        assert reply.status_code == 404, named
    for k in (-1, 1, 10**6):
        with pytest.raises(sweep_runs.Refused):
            runs.point(name, k)


@pytest.mark.parametrize("physics", [[1], 1, "a", None, [[1]], {"a": 1}, {"a": [1]}, {"a": {"type": 5}}, {"a": {"type": [1]}}])
def test_a_document_of_the_wrong_shape_is_refused_in_the_readers_words(client, physics):
    text = json.dumps({**json.loads(strip([0.1])), "physics": physics})
    checked = client.post("/api/sweep/check", json={"text": text})
    assert checked.status_code == 200 and not checked.json()["ok"]
    assert any(d["severity"] == "error" for d in checked.json()["diagnostics"])
    assert client.post("/api/sweep/run", json={"text": text}).status_code == 400


def test_ds5_a_refused_point_says_why_and_the_next_is_solved(client):
    """The cold plate at 50 m/s has no answer on this mesh (the document's page)."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    text = swept("multiphysics_cold_plate3d", 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]', "m/s",
                 [0.2, 50, 0.1], mesh={"element_size": "1 mm"})
    run = started(client, text)
    assert finished(client, run)["status"] == "done"
    rows = client.get(f"/api/sweep/runs/{run}/result").json()["rows"]
    assert [r["status"] for r in rows] == ["done", "refused", "done"]
    assert rows[1]["message"] and rows[1]["numbers"] == [None] * len(rows[1]["numbers"]) and rows[0]["numbers"] != rows[2]["numbers"]


def test_every_point_shows_what_its_solve_was_told(client):
    """A notched bar too coarse for its current, and two bars that touch along an edge, over which the current and the heat
    both pass: each point has the warning of each entry, once."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")

    def box(name, material, x, y, z):
        return {"name": name, "type": "box", "material": material, **{f"{a}{e}": v for a, s in zip("xyz", (x, y, z)) for e, v in zip(("min", "max"), s)}}
    for code, paths, size, element, features in (
            ("W-CURRENT-RESOLUTION", ["mesh.element_size"], (6, 1, 2), "1 mm", [box("bar", "good", (0, 6), (0, 1), (0, 2)), box("cut", None, (2.5, 3.5), (0, 1), (0.4, 2))]),
            ("W-CONTACT-WITHOUT-AREA", ["physics.current.prescribed_electric_potential", "physics.heat"], (2, 2, 0.25), "0.5 mm",
             [box("a", "good", (0, 1), (0, 1), (0, 0.25)), box("b", "good", (1, 2), (1, 2), (0, 0.25))])):
        text = json.dumps({
            "openphysics": "0.3/multiphysics.1", "name": code, "geometry": {"version": 1, "components": {"c": {
                "length_unit": "mm", "dimension": "3d", "background": {"material": None}, "features": features,
                "domain": {f"{a}{e}": v for a, s in zip("xyz", size) for e, v in (("min", 0), ("max", s))}}}},
            "materials": {"good": {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "50 W/(m K)"}},
            "mesh": {"element_size": element},
            "physics": {"current": {"type": "electric.steady3d", "prescribed_electric_potential": {"x0": "10 mV", "x1": "0 V"}},
                        "heat": {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "300 K"}}},
            "couplings": {"heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}},
            "study": {"type": "sweep", "parameter": "physics.current.prescribed_electric_potential.x0", "values": {"unit": "mV", "values": [5, 10]}}})
        run = started(client, text)
        assert finished(client, run)["status"] == "done"
        for k in range(2):
            told = [d for d in client.get(f"/api/sweep/runs/{run}/points/{k}").json()["diagnostics"] if d["code"] == code]
            assert sorted(d["path"] for d in told) == paths, (code, k)
            assert all(d["severity"] == "warning" and d["message"] for d in told), (code, k)


def test_ds5_a_value_the_reader_refuses_is_named_before_anything_is_solved(client):
    checked = client.post("/api/sweep/check", json={"text": swept(
        "multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K", [310, -5, 320])}).json()
    assert checked["ok"] is False
    assert [d["path"] for d in checked["diagnostics"] if d["severity"] == "error"] == ["study.values[1]"]
    assert client.post("/api/sweep/run", json={"text": swept(
        "multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K", [310, -5])}).status_code == 400
    assert client.get("/api/sweep/runs").json()["runs"] == []


def test_ds11_the_newest_four_are_kept_and_one_runs_at_a_time(client):
    ran = []
    for k in range(5):
        ran.append(started(client, strip([0.1 + 0.01 * k])))
        if k == 4:
            assert client.post("/api/sweep/run", json={"text": strip([0.1])}).status_code == 429
            assert client.post(f"/api/sweep/runs/{ran[-1]}/remove").status_code == 409
        finished(client, ran[-1])
        time.sleep(1.05)                                 # the names of the folders count seconds
    assert [r["run"] for r in client.get("/api/sweep/runs").json()["runs"]] == ran[:0:-1]
    assert client.get(f"/api/sweep/runs/{ran[0]}").status_code == 404
    assert client.post(f"/api/sweep/runs/{ran[2]}/remove").json()["removed"] is True
    assert client.get("/api/sweep/runs/..%2f..%2fetc").status_code == 404


# ---- DS-9: the values

def write(client, text, **asked):
    return client.post("/api/sweep/write", json={"text": text, **asked})


def test_ds9_the_values_are_written_into_the_study_alone(client, tmp_path, capsys):
    text = json.dumps({**json.loads(json.dumps(examples.document("multiphysics_joule_thermoelastic_strip"), default=float))})
    text = text.replace('"300 K"', '"3.000e2 K"', 1).replace('"0.1 mm"', '"0.100 mm"')
    parameter = "physics.dc.prescribed_electric_potential.right"
    answer = write(client, text, parameter=parameter, unit="mV", values=["50", "1e2", "0.20e3"]).json()
    assert answer["values"] == ["50", "100", "200"] and answer["check"]["ok"] and answer["check"]["points"] == ["50 mV", "100 mV", "200 mV"]
    before, after = (reader.parse(t.encode())[0] for t in (text, answer["text"]))
    assert after.pop("study") == {"type": "sweep", "parameter": parameter, "values": {"unit": "mV", "values": [50, 100, 200]}}
    before.pop("study", None)
    assert after == before and '"3.000e2 K"' in answer["text"] and '"0.100 mm"' in answer["text"]
    (tmp_path / "saved.json").write_text(answer["text"], encoding="utf-8")
    assert simcase(["validate", str(tmp_path / "saved.json")]) == 0
    capsys.readouterr()


@pytest.mark.parametrize("ends, count, points", [
    (("0.05", "0.2"), 4, ["0.05", "0.1", "0.15", "0.2"]),
    (("0", "1"), 4, ["0", "0.333333333333", "0.666666666667", "1"]),
    (("2e-1", "-0.1"), 2, ["0.2", "-0.1"])])
def test_ds9_a_range_has_both_its_ends_exactly(client, ends, count, points):
    got = write(client, strip([0.1]), parameter="physics.dc.prescribed_electric_potential.right", unit="V",
                **{"from": ends[0], "to": ends[1], "count": count}).json()
    assert got["values"] == points
    values = reader.parse(got["text"].encode())[0]["study"]["values"]["values"]
    assert [Decimal(v) for v in values] == [Decimal(p) for p in points]


def test_ds9_what_cannot_be_swept_is_refused_with_its_place(client):
    parameter = "physics.dc.prescribed_electric_potential.right"
    twice = write(client, strip([0.1]), parameter=parameter, unit="V", values=["0.1", "0.2", "0.10"])
    assert twice.status_code == 400 and twice.json()["index"] == 2 and "the same value" in twice.json()["detail"]
    assert write(client, strip([0.1]), parameter="mesh.element_size", unit="mm", values=["1"]).status_code == 400
    assert write(client, strip([0.1]), parameter=parameter, unit="V", **{"from": "0", "to": "1", "count": 201}).json()["too_many"] is True
    many = client.post("/api/sweep/check", json={"text": strip([k / 1000 for k in range(1, 202)])}).json()
    assert many["ok"] is False and many["too_many"] == {"points": 201, "limit": 200}


def test_the_loops_a_study_accepts_stay(client):
    tree = json.loads(strip([0.1]))
    tree["study"]["loops"] = {"anything": 1}
    got = write(client, json.dumps(tree), parameter="physics.dc.prescribed_electric_potential.right", unit="V", values=["0.1"]).json()
    assert json.loads(got["text"])["study"]["loops"] == {"anything": 1}


def test_every_listed_quantity_is_one_the_engine_sweeps(client):
    from simcase import Document
    bar = examples.document("multiphysics_joule_thermoelastic_bar3d")
    bar["physics"]["heat"]["convection"] = {"top": {"heat_transfer_coefficient": "10 W/(m^2*K)", "ambient_temperature": "300 K"}}
    bar["physics"]["heat"]["radiation"] = {"bottom": {"emissivity": 0.8, "ambient_temperature": "300 K"}}
    Document.from_dict(bar)
    exchanged = {p["path"] for p in sweep_runs.parameters(bar) if "convection" in p["path"] or "radiation" in p["path"]}
    assert exchanged == {f"physics.heat.{p}" for p in (                                       # the page's document says so
        "convection.top.heat_transfer_coefficient", "convection.top.ambient_temperature", "radiation.bottom.emissivity",
        "radiation.bottom.ambient_temperature")}
    listed = 0
    for tree in (bar, *map(examples.document, (
            "multiphysics_heated_slab", "multiphysics_joule_thermoelastic_strip", "multiphysics_joule_thermoelastic_bar3d",
            "multiphysics_cold_plate3d", "multiphysics_cooled_busbar3d"))):
        for p in sweep_runs.parameters(tree):
            number = p["value"].split(" ")[0]
            study = {"type": "sweep", "parameter": p["path"], "values": {"unit": p["unit"], "values": [Decimal(number)]} if p["units"]
                     else [Decimal(number)]}
            assert Document.from_dict({**tree, "study": study}).si["study"]["type"] == "sweep", p
            listed += 1
    assert listed > 30
    paths = [p["path"] for p in sweep_runs.parameters(examples.document("multiphysics_cold_plate3d"))]
    assert 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]' in paths


def test_a_document_this_page_does_not_solve_says_where_to_go(client):
    for name, reason in (("vector_slab_sweep", "modes"), ("gallery_heated_plate", "single")):
        checked = client.post("/api/sweep/check", json={"text": reader.dumps(examples.document(name))}).json()
        assert checked["joined"] == {"ok": False, "reason": reason} and checked["ok"] is False
    assert client.post("/api/sweep/check", json={"text": "{not json"}).status_code == 400
    assert client.post("/api/sweep/check", json={"doc": {}}).status_code == 400
    refused = client.post("/api/multiphysics/validate", json={"doc": json.loads(strip([0.1, 0.2]))}).json()["run_refusal"]
    assert "/sweep" in refused


def test_the_workspace_has_links_to_this_page_and_to_the_fit(client):
    page, words = client.get("/workspace").text, client.get("/workspace-assets/workspace-app.mjs").text
    for path, text in (("/sweep", "Solve at several values ↗"), ("/fit", "Fit document values to measured data ↗")):
        assert f'<a href="{path}" target="_blank" rel="noopener">{text}</a>' in page and f"{path[1:]}:'{text}'" in words
        assert client.get(path).status_code == 200


def test_the_page_loads_only_its_own_files(client):
    page = client.get("/sweep")
    assert page.status_code == 200 and "unsafe-inline" not in page.headers["content-security-policy"]
    assert "<script>" not in page.text and "style=" not in page.text
    for asset in re.findall(r'"(/sweep-assets/[^"]+)"', page.text) + ["/sweep-assets/sweep-model.mjs"]:
        assert client.get(asset).status_code == 200
    assert client.get("/sweep-assets/sweep.html").status_code == 404


def test_the_workspace_names_the_sweep_page_for_every_sweep_of_joined_physics(client):
    for name, parameter, unit in (("multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K"),
                                  ("multiphysics_joule_thermoelastic_bar3d", "physics.dc.prescribed_electric_potential.left", "V"),
                                  ("multiphysics_cold_plate3d", "physics.structure.stress_free_temperature", "K")):
        doc = json.loads(swept(name, parameter, unit, [300, 310]))
        assert "(/sweep)" in client.post("/api/multiphysics/validate", json={"doc": doc}).json()["run_refusal"], name
        doc["study"] = {"type": "single"}
        assert "/sweep" not in (client.post("/api/multiphysics/validate", json={"doc": doc}).json()["run_refusal"] or "")
