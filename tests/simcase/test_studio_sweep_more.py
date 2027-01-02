# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's sweep page: the distributions of a point, going on with a sweep that was ended, several points at once. Criteria
written before the code (2027-01-02): SM-1 to SM-3, SM-5 to SM-7; SM-4 is in ``test_multiphysics_sweep_resume.py`` and, through
the server, here; SM-2 and SM-8 to SM-10 are in ``tools/studio_browser/sweep_browser.mjs``."""
import base64
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from simcase import examples, reader  # noqa: E402
from simcase.studio import sweep_maps, sweep_runs  # noqa: E402

from test_multiphysics_sweep_resume import line, same  # noqa: E402
from test_studio_sweep_page import client, finished, gone, started, status, strip, swept, until  # noqa: E402, F401

SHIPPED = ("multiphysics_heated_slab", "multiphysics_joule_thermoelastic_strip", "multiphysics_joule_thermoelastic_bar3d",
           "multiphysics_cold_plate3d", "multiphysics_cooled_busbar3d")
FIRST = {"multiphysics_heated_slab": ("physics.heat1.prescribed_temperature.top", "K", [310, 330]),
         "multiphysics_joule_thermoelastic_strip": ("physics.dc.prescribed_electric_potential.right", "V", [0.1, 0.2]),
         "multiphysics_joule_thermoelastic_bar3d": ("physics.dc.prescribed_electric_potential.left", "V", [0.05, 0.1]),
         "multiphysics_cold_plate3d": ('physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]', "m/s", [0.1, 0.2]),
         "multiphysics_cooled_busbar3d": ("physics.current.prescribed_electric_potential.left", "mV", [1, 1.5])}


def result(run) -> Path:
    return Path(os.environ[sweep_runs.FOLDER]) / run / "result"


def told(run) -> dict:
    return json.loads((result(run).parent / "run.json").read_text("utf-8"))


def floats(text, kind="<f4"):
    return np.frombuffer(base64.b64decode(text), dtype=kind)


def children(pid) -> list[int]:
    """The processes below ``pid``, from /proc."""
    of = {}
    for p in Path("/proc").iterdir():
        if p.name.isdigit():
            try:
                of.setdefault(int((p / "stat").read_text().rpartition(")")[2].split()[1]), []).append(int(p.name))
            except OSError:
                pass
    out, more = [], [pid]
    while more:
        found = of.get(more.pop(), [])
        out += found
        more += found
    return out


def all_gone(pids, seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end and not all(gone(p) for p in pids):
        time.sleep(0.02)
    return all(gone(p) for p in pids)


# ---- SM-1, SM-3: the distributions

@pytest.mark.parametrize("name", SHIPPED)
def test_sm1_what_is_drawn_is_what_is_stored(client, name):  # noqa: F811
    if name.endswith("3d"):
        meshloom = pytest.importorskip("meshloom")
        if not meshloom.kernel_available():
            pytest.skip("meshloom's compiled kernel is not built in this environment")
    sizes = {"multiphysics_heated_slab": "0.04 um", "multiphysics_cold_plate3d": "1 mm", "multiphysics_cooled_busbar3d": "1 mm"}
    run = started(client, swept(name, *FIRST[name], **({"mesh": {"element_size": sizes[name]}} if name in sizes else {})))
    assert finished(client, run)["status"] == "done"
    maps = client.get(f"/api/sweep/runs/{run}/points/1").json()["maps"]
    assert set(maps) == set(examples.document(name)["physics"])
    for physics, fields in maps.items():
        mesh = client.get(f"/api/sweep/runs/{run}/points/1/mesh/{physics}").json()
        with np.load(result(run) / "point_0001" / physics / "fields.npz") as z:
            stored = {k: z[k] for k in z.files}
        with np.load(result(run) / "point_0000" / physics / "fields.npz") as z:
            other = {k: z[k] for k in z.files}
        nodes, solid = stored["node_coordinates"], "tetrahedra" in stored
        if solid:
            at = floats(mesh["mesh"]["positions"]).reshape(-1, 3)
            where = {tuple(p): i for i, p in enumerate(nodes.astype("<f4"))}
            on = np.array([where[tuple(p)] for p in at])
            triangles = on[np.array(mesh["mesh"]["triangles"])]
            cells = [set(t) for t in stored["tetrahedra"].tolist()]
            # closed, outward, and the whole of the body inside: the volume under the surface is that of the cells
            a, b, c = (nodes[triangles[:, k]] for k in range(3))
            x = nodes[stored["tetrahedra"]]
            volume = np.abs(np.linalg.det(x[:, 1:] - x[:, :1])).sum() / 6
            assert np.einsum("ij,ij->", a, np.cross(b, c)) / 6 == pytest.approx(volume, rel=1e-9)
        else:
            assert np.array_equal(floats(mesh["mesh"]["nodes"], "<f8").reshape(-1, 2), nodes)
            assert np.array_equal(floats(mesh["mesh"]["triangles"], "<u4").reshape(-1, 3), stored["triangles"])
        for field in fields:
            answer = client.get(f"/api/sweep/runs/{run}/points/1/field/{physics}/{field['id']}").json()
            assert answer["mesh"] == mesh["key"]

            def column(arrays):
                values = arrays[field["name"]]
                values = values[0] if field["name"] == "refractive_index" else values[:len(nodes)] if answer["field"]["location"] == "node" else values
                if field["component"] == "magnitude":
                    return np.linalg.norm(values, axis=1)
                if field["component"] is None:
                    return values
                axes = {"x": 0, "y": 1, "z": 2}
                last = field["component"].rpartition("_")[2]
                if values.ndim == 3:
                    return values[:, axes[last[0]], axes[last[1]]]
                return values[:, {"xx": 0, "yy": 1, "xy": 2}[last] if field["name"] == "stress" else axes[last]]
            values, shown = column(stored), floats(answer["field"]["values"])
            ends = [(float(v.min()), float(v.max())) for v in (values, column(other))]
            if not solid:
                assert shown.tobytes() == values.astype("<f4").tobytes()
            elif answer["field"]["location"] == "node":
                assert shown.tobytes() == values[on].astype("<f4").tobytes()
                ends = [(float(v.min()), float(v.max())) for v in (values[on], column(other)[on])]
            else:                                        # each triangle has the value of the cell that it belongs to
                for k in range(0, len(triangles), max(1, len(triangles) // 40)):
                    owner = next(i for i, c in enumerate(cells) if set(triangles[k].tolist()) <= c)
                    assert shown[k] == np.float32(values[owner])
                ends = None
            if ends:
                assert (answer["field"]["surface"]["min"], answer["field"]["surface"]["max"]) == ends[0]
                assert (answer["every"]["min"], answer["every"]["max"]) == (min(e[0] for e in ends), max(e[1] for e in ends))
            assert answer["every"]["points"] == 2


def test_sm1_a_cut_between_regions_is_drawn(client):  # noqa: F811
    """The outline has the edges of the body and those between regions: of the heated guide, the core's four sides."""
    run = started(client, swept("multiphysics_heated_slab", *FIRST["multiphysics_heated_slab"], mesh={"element_size": "0.08 um"}))
    finished(client, run)
    mesh = client.get(f"/api/sweep/runs/{run}/points/0/mesh/modes1").json()["mesh"]
    nodes, edges = floats(mesh["nodes"], "<f8").reshape(-1, 2), floats(mesh["outline"], "<u4").reshape(-1, 2)
    length = np.linalg.norm(nodes[edges[:, 0]] - nodes[edges[:, 1]], axis=1).sum()
    low, high = nodes.min(axis=0), nodes.max(axis=0)
    around = 2 * float((high - low).sum())
    assert length > around * 1.05                        # more than the sides of the window


def test_sm1_what_cannot_be_drawn_says_why(client, monkeypatch):  # noqa: F811
    run = started(client, strip([0.1]))
    finished(client, run)
    at = f"/api/sweep/runs/{run}/points/0"
    for path in ("field/heat/nothing", "field/nothing/temperature", "field/heat/metadata_json", "mesh/nothing", "mesh/..%2f..", "field/heat/..%2f"):
        assert client.get(f"{at}/{path}").status_code == 404, path
    monkeypatch.setattr(sweep_maps, "LIMIT_TRIANGLES", 3)
    sweep_runs.runs.maps._meshes.clear()
    refused = client.get(f"{at}/mesh/heat")
    assert refused.status_code == 404 and refused.json()["reason"] == "too_large" and refused.json()["limit"] == 3


def test_sm3_the_choice_to_keep_the_distributions(client, tmp_path):  # noqa: F811
    text = strip([0.1, 0.2]).replace('"300 K"', '"3.00e2 K"')
    checked = client.post("/api/sweep/check", json={"text": text}).json()
    assert checked["save_fields"] is True
    off = client.post("/api/sweep/write", json={"text": text, "save_fields": False}).json()
    assert off["check"]["save_fields"] is False and off["check"]["ok"]
    before, after = (reader.parse(t.encode())[0] for t in (text, off["text"]))
    assert after.pop("results") == {**(before.pop("results", None) or {}), "save_fields": False} and after == before and '"3.00e2 K"' in off["text"]
    for wrong in (1, "no", None):
        assert client.post("/api/sweep/write", json={"text": text, "save_fields": wrong}).status_code == 400
    kept, bare = started(client, text), None
    finished(client, kept)
    bare = started(client, off["text"])
    finished(client, bare)
    assert not list(result(bare).rglob("*.npz")) and list(result(kept).rglob("*.npz"))
    assert client.get(f"/api/sweep/runs/{bare}/points/0").json()["maps"] == {}
    assert client.get(f"/api/sweep/runs/{bare}/csv").content == client.get(f"/api/sweep/runs/{kept}/csv").content
    sizes = [client.get(f"/api/sweep/runs/{r}/result").json()["bytes"] for r in (kept, bare)]
    assert sizes == [sum(p.stat().st_size for p in result(r).rglob("*") if p.is_file()) for r in (kept, bare)] and sizes[0] > sizes[1]


# ---- SM-4, SM-5: going on

@pytest.mark.parametrize("workers", [None, 2])
def test_sm4_a_stopped_sweep_goes_on_to_what_one_run_gives(client, tmp_path, workers):  # noqa: F811
    if workers and sweep_runs.cores() < workers:
        pytest.skip("one core")
    text = strip([0.05, 0.1, 0.15, 0.2], "0.02 mm")
    run = started(client, text)
    until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
    client.post(f"/api/sweep/runs/{run}/stop")
    now = status(client, run)
    assert now["status"] == "stopped" and now["go_on"] == {"ok": True, "reason": None, "left": [p["status"] for p in now["points"]].count("cancelled")}
    had = {p: p.stat().st_mtime_ns for p in result(run).glob("point_*/**/*") if p.is_file()}
    assert client.post(f"/api/sweep/runs/{run}/resume", json={"workers": workers}).json() == {"run": run, "status": "running"}
    end = finished(client, run)
    assert end["status"] == "done" and end["go_on"] == {"ok": False, "reason": "complete", "left": 0} and end["seconds"] > now["seconds"]
    assert had and had == {p: p.stat().st_mtime_ns for p in had}
    same(result(run), line(tmp_path, text), log=workers is None)
    again = client.post(f"/api/sweep/runs/{run}/resume", json={})
    assert again.status_code == 409 and again.json()["reason"] == "complete"


def test_sm4_a_sweep_whose_server_was_killed_goes_on(client, tmp_path):  # noqa: F811
    text = strip([0.05, 0.1, 0.15, 0.2], "0.02 mm")
    server, run, pid = other_server(tmp_path, text, None)
    try:
        until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
        refused = client.post(f"/api/sweep/runs/{run}/resume", json={})
        assert refused.status_code == 409 and refused.json()["reason"] == "running"
        server.kill()
        server.wait(10)
        assert all_gone([pid], 20)
    finally:
        server.kill()
        server.stdout.close()
    # a process is a zombie once its first thread has ended; the folder's lock goes when the last one has: until then "running"
    assert until(client, run, lambda s: s["status"] != "running", seconds=20)["status"] == "interrupted"
    (result(run) / "point_0003.partial").mkdir()
    client.post(f"/api/sweep/runs/{run}/resume", json={})
    assert finished(client, run)["status"] == "done"
    same(result(run), line(tmp_path, text))


def test_sm4_a_run_that_ended_before_the_engine_wrote_anything_goes_on(client, tmp_path):  # noqa: F811
    text = strip([0.1])
    run = started(client, text)
    finished(client, run)
    import shutil
    shutil.rmtree(result(run))
    result(run).mkdir()
    (result(run).parent / "run.json").write_text(json.dumps({**told(run), "status": "stopped"}), encoding="utf-8")
    client.post(f"/api/sweep/runs/{run}/resume", json={})
    assert finished(client, run)["status"] == "done"
    same(result(run), line(tmp_path, text))


def test_sm4_a_point_that_had_too_little_memory_is_offered_again(client):  # noqa: F811
    from simcase import multiphysics_sweep
    for workers in (1, 2):
        assert sweep_runs.MEMORY in multiphysics_sweep._memory_words(workers)          # the engine's words
    run = started(client, strip([0.1, 0.2]))
    finished(client, run)
    summary = json.loads((result(run) / "summary.json").read_text("utf-8"))
    point = summary["study"]["points"][1]
    for message, left in ((f"x; {multiphysics_sweep._memory_words(2)}", 1), ("the iteration does not converge", 0)):
        summary["study"]["points"][1] = {k: point[k] for k in ("authored", "value", "unit")} | {
            "status": "refused", "code": None, "path": None, "message": message}
        (result(run) / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
        assert status(client, run)["go_on"] == {"ok": bool(left), "reason": None if left else "complete", "left": left}


@pytest.mark.parametrize("how", ["stop", "fail"])
def test_a_run_that_did_not_get_its_folder_touches_nothing_there(client, tmp_path, monkeypatch, how):  # noqa: F811
    """Two servers go on with one sweep at the same moment: the second finds the lock taken by the first one's process."""
    run = started(client, strip([0.05, 0.1, 0.15], "0.02 mm"))
    until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
    client.post(f"/api/sweep/runs/{run}/stop")
    folder = result(run).parent
    (result(run) / "point_0002.partial").mkdir()         # what the other is writing
    with open(folder / "held", "r+b") as other:
        assert sweep_runs._lock(other)
        live = sweep_runs.Live(subprocess.Popen([sys.executable, "-c", ""]))
        live.stopping = how == "stop"
        sweep_runs.runs.live[run] = live
        before = {p: p.read_bytes() for p in folder.rglob("*") if p.is_file() and p.name != "held"}
        sweep_runs.runs._end(run, folder, live, {"status": "failed", "error": {"detail": "another process"}})
        assert run not in sweep_runs.runs.live and (result(run) / "point_0002.partial").is_dir()
        assert before == {p: p.read_bytes() for p in folder.rglob("*") if p.is_file() and p.name != "held"}


def test_sm5_what_cannot_go_on_is_refused_and_left(client):  # noqa: F811
    run = started(client, strip([0.05, 0.1, 0.15], "0.02 mm"))
    until(client, run, lambda s: any(p["status"] == "done" for p in s["points"]))
    assert client.post(f"/api/sweep/runs/{run}/resume", json={}).status_code == 429
    client.post(f"/api/sweep/runs/{run}/stop")
    state = told(run)
    for version in ("0.0.0", None):
        kept = {**state, "version": version}
        (result(run).parent / "run.json").write_text(json.dumps(kept), encoding="utf-8")
        before = {p: p.read_bytes() for p in result(run).parent.rglob("*") if p.is_file()}
        assert {k: status(client, run)["go_on"][k] for k in ("ok", "reason")} == {"ok": False, "reason": "version"}
        refused = client.post(f"/api/sweep/runs/{run}/resume", json={})
        assert refused.status_code == 409 and refused.json()["reason"] == "version" and "another version" in refused.json()["detail"]
        assert before == {p: p.read_bytes() for p in result(run).parent.rglob("*") if p.is_file()}
    (result(run).parent / "run.json").write_text(json.dumps(state), encoding="utf-8")
    (result(run).parent / "document.json").write_text(strip([0.05, 0.1, 0.2], "0.02 mm"), encoding="utf-8")
    before = {p: p.read_bytes() for p in result(run).parent.rglob("*") if p.is_file()}
    refused = client.post(f"/api/sweep/runs/{run}/resume", json={})
    assert refused.status_code == 409 and refused.json()["reason"] == "document" and "two documents" in refused.json()["detail"]
    assert before == {p: p.read_bytes() for p in result(run).parent.rglob("*") if p.is_file()}


# ---- SM-6, SM-7: several at once

@pytest.mark.parametrize("workers", [2, 3])
def test_sm6_several_points_at_once_give_the_same_files(client, tmp_path, workers):  # noqa: F811
    if sweep_runs.cores() < workers:
        pytest.skip("too few cores")
    text = strip([0.05, 0.1, 0.15, 0.2, 0.25])
    reply = client.post("/api/sweep/run", json={"text": text, "workers": workers})
    run = reply.json()["run"]
    now = until(client, run, lambda s: s["status"] != "running" or len(s["now"]["points"]) > 1 or sum(p["status"] == "done" for p in s["points"]) > 3)
    if now["status"] == "running":
        assert now["now"]["workers"] == workers and all(0 <= k < 5 for k in now["now"]["points"])
    assert finished(client, run)["status"] == "done"
    same(result(run), line(tmp_path, text), log=False)


def test_sm7_the_number_of_workers_has_its_limits(client):  # noqa: F811
    machine = client.get("/api/sweep/machine").json()
    assert machine["cores"] >= 1 and machine["disk_bytes"] > 0 and (machine["available_bytes"] is None or machine["available_bytes"] > 0)
    for wrong in (0, -1, 1.5, "2", True, machine["cores"] + 1):
        reply = client.post("/api/sweep/run", json={"text": strip([0.1]), "workers": wrong})
        assert reply.status_code == 400 and "cores" in reply.json()["detail"], wrong
    assert client.get("/api/sweep/runs").json()["runs"] == []


def test_sm7_fewer_workers_are_said(client):  # noqa: F811
    """The event of the engine, as it says it when the memory holds fewer."""
    live = sweep_runs.Live(None, None, 4)
    for event in ({"event": "point_started", "point": 1}, {"event": "point_started", "point": 2}, {"event": "point_finished", "point": 1},
                  {"event": "workers_reduced", "asked": 4, "workers": 2, "peak_bytes": 5, "available_bytes": 11}):
        live.event(event)
    assert live.at_work == [2] and live.reduced == {"asked": 4, "workers": 2, "peak_bytes": 5, "available_bytes": 11}
    live.event({"event": "points_running", "points": [2, 3]})
    assert live.at_work == [2, 3]


SERVER = """
import sys, time
if __name__ == '__main__':
    from simcase.studio import sweep_runs
    workers = int(sys.argv[2]) or None
    run = sweep_runs.runs.start(open(sys.argv[1], encoding='utf-8').read(), workers)['run']
    print(run, sweep_runs.runs.live[run].process.pid, flush=True)
    time.sleep(600)
"""


def other_server(tmp_path, text, workers):
    (tmp_path / "server.py").write_text(SERVER, encoding="utf-8")
    (tmp_path / "given.json").write_text(text, encoding="utf-8", newline="")
    server = subprocess.Popen([sys.executable, str(tmp_path / "server.py"), str(tmp_path / "given.json"), str(workers or 0)],
                              stdout=subprocess.PIPE, text=True)
    run, pid = server.stdout.readline().split()
    return server, run, int(pid)


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="reads /proc")
def test_sm7_a_stop_ends_the_workers_and_leaves_no_half_point(client):  # noqa: F811
    if sweep_runs.cores() < 2:
        pytest.skip("one core")
    run = client.post("/api/sweep/run", json={"text": strip([0.05, 0.1, 0.15, 0.2, 0.25, 0.3], "0.01 mm"), "workers": 2}).json()["run"]
    pid = sweep_runs.runs.live[run].process.pid
    until(client, run, lambda s: s["now"] and len(s["now"]["points"]) == 2)
    below = children(pid)
    assert len(below) >= 2
    asked = time.monotonic()
    assert client.post(f"/api/sweep/runs/{run}/stop").json()["status"] == "stopped"
    assert all_gone([pid, *below], 5 - (time.monotonic() - asked))
    assert not list(result(run).glob("*.partial")) and status(client, run)["status"] == "stopped"
    solved = [k for k, p in enumerate(status(client, run)["points"]) if p["status"] == "done"]
    assert sorted(p.name for p in result(run).glob("point_*")) == [f"point_{k:04d}" for k in solved]


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="reads /proc")
def test_sm7_a_killed_server_leaves_no_worker(client, tmp_path):  # noqa: F811
    if sweep_runs.cores() < 2:
        pytest.skip("one core")
    text = strip([0.05, 0.1, 0.15, 0.2], "0.015 mm")
    server, run, pid = other_server(tmp_path, text, 2)
    try:
        end = time.monotonic() + 60
        while len([p for p in result(run).glob("point_*.partial")]) < 1 or len(children(pid)) < 2:
            assert time.monotonic() < end
            time.sleep(0.01)
        below = children(pid)
        server.send_signal(signal.SIGKILL)
        server.wait(10)
        assert all_gone([pid, *below], 5)
    finally:
        server.kill()
        server.stdout.close()
    # its lock may go some ms after it is shown as ended (test_ds4_a_killed_server_leaves_its_points_and_no_process)
    assert until(client, run, lambda s: s["status"] != "running", seconds=20)["status"] == "interrupted"
    client.post(f"/api/sweep/runs/{run}/resume", json={"workers": 2})
    assert finished(client, run)["status"] == "done"
    assert not list(result(run).glob("*.partial"))
    same(result(run), line(tmp_path, text), log=False)
