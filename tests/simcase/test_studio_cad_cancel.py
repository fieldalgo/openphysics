# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stopping a long CAD request (stage 8): a request the page sends with ``X-CAD-Task`` runs its worker in a
process group of its own, and ``POST /api/model3d/cad/tasks/{task}/cancel`` kills that group, so the request
answers CAD_WORKER ``cancelled`` at once and its slot is free again. A request without the header runs as
before.

The processes here are stand-ins (Python sleeping, with a child of its own), not the CAD worker: what is tested
is the process handling, not what the worker computes. They run on every system: POSIX ends a process group,
Windows a process tree (taskkill /T), and the reply names which (``method``).
"""
import os
import subprocess
import sys
import threading
import time

import pytest
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay



def alive(pid):
    """Whether process ``pid`` still runs (a zombie, killed and not yet reaped, does not)."""
    if os.name == "nt":
        out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True).stdout
        return str(pid) in out.split()
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    try:
        with open(f"/proc/{pid}/stat") as f:
            return f.read().split(")")[-1].split()[0] != "Z"
    except OSError:
        return True


def test_this_system_ends_a_process_with_the_processes_it_started():
    # the systems the platform workflow runs (Linux, macOS, Windows) each have a method that reaches the children
    assert cad_replay.KILL_METHOD == ("process_tree" if os.name == "nt" else "process_group")

SLEEPER = [sys.executable, "-c", "import time; time.sleep(30)"]


def stop_after(task, seconds=0.5):
    """Cancel ``task`` from another thread once its process has started; the replies of cancel, in order."""
    replies = []

    def go():
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            with cad_replay._tasks_lock:
                running = task in cad_replay._tasks
            if running:
                time.sleep(seconds)
                replies.append(cad_replay.cancel(task))
                return
            time.sleep(0.02)

    thread = threading.Thread(target=go)
    thread.start()
    return thread, replies


def test_a_stopped_process_ends_at_once_with_cancelled():
    thread, replies = stop_after("t-1")
    started = time.monotonic()
    with pytest.raises(cad_replay.Cancelled):
        cad_replay.as_task("t-1", cad_replay.run_process, SLEEPER, input=b"", timeout=30, env=os.environ.copy())
    thread.join()
    assert time.monotonic() - started < 5
    assert replies == [{"ok": True, "stopped": True, "method": cad_replay.KILL_METHOD}]
    assert cad_replay._tasks == {} and cad_replay._cancelled_tasks == set()
    # once ended, the task is unknown
    assert cad_replay.cancel("t-1") == {"ok": True, "stopped": False}


def test_the_processes_a_stopped_process_started_are_killed_too(tmp_path):
    pid_file = tmp_path / "child"
    script = ("import subprocess, sys, time; "
              f"p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)']); "
              f"open({str(pid_file)!r}, 'w').write(str(p.pid)); time.sleep(30)")
    thread, _ = stop_after("t-2", seconds=1.0)
    with pytest.raises(cad_replay.Cancelled):
        cad_replay.as_task("t-2", cad_replay.run_process, [sys.executable, "-c", script], input=b"", timeout=30,
                           env=os.environ.copy())
    thread.join()
    child = int(pid_file.read_text())
    deadline = time.monotonic() + 10
    while alive(child):
        if time.monotonic() > deadline:
            pytest.fail("the child of the stopped process still runs")
        time.sleep(0.1)


def test_a_process_that_ends_by_itself_is_not_cancelled_and_its_limit_still_holds():
    done = cad_replay.as_task("t-3", cad_replay.run_process, [sys.executable, "-c", "print('hi')"], input=b"",
                              timeout=30, env=os.environ.copy())
    assert done.stdout.strip() == b"hi" and done.returncode == 0
    with pytest.raises(subprocess.TimeoutExpired):
        cad_replay.as_task("t-4", cad_replay.run_process, SLEEPER, input=b"", timeout=0.5, env=os.environ.copy())
    assert cad_replay._tasks == {}
    with pytest.raises(subprocess.CalledProcessError):
        cad_replay.as_task("t-5", cad_replay.run_process, [sys.executable, "-c", "raise SystemExit(3)"], input=b"",
                           timeout=30, env=os.environ.copy())


def test_an_unknown_or_malformed_task_stops_nothing():
    assert cad_replay.cancel("no-such-task") == {"ok": True, "stopped": False}
    client = TestClient(app)
    assert client.post("/api/model3d/cad/tasks/no-such-task/cancel").json() == {"ok": True, "stopped": False}
    assert client.post("/api/model3d/cad/tasks/" + "a" * 65 + "/cancel").json() == {"ok": True, "stopped": False}
    assert client.post("/api/model3d/cad/tasks/a_b/cancel").json() == {"ok": True, "stopped": False}
    # a malformed id is not a task: the request runs without one
    assert cad_replay.as_task("a b", cad_replay.current_task.get) is None
    assert cad_replay.as_task("a-b", cad_replay.current_task.get) == "a-b"


def test_a_replay_with_a_task_is_stopped_by_the_route_and_frees_its_slot(monkeypatch):
    # the worker's command is a Python sleeper, on every system; the route, the header, the slot and the process
    # handling are Studio's own
    monkeypatch.setattr(cad_replay, "worker_path", lambda: sys.executable)
    real = cad_replay.run_process
    monkeypatch.setattr(cad_replay, "run_process", lambda args, **keys: real(SLEEPER, **keys))
    doc = {"format": "openphysics-cad", "version": 16, "name": "Stop", "unit": "mm", "next_id": 1, "files": [],
           "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
           "studies": []}
    client = TestClient(app)
    replies = []

    def stop():
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline and "r-1" not in cad_replay._tasks:
            time.sleep(0.02)
        time.sleep(0.3)
        replies.append(client.post("/api/model3d/cad/tasks/r-1/cancel").json())

    thread = threading.Thread(target=stop)
    thread.start()
    started = time.monotonic()
    reply = client.post("/api/model3d/cad/replay", json={"doc": doc}, headers={"X-CAD-Task": "r-1"}).json()
    thread.join()
    assert time.monotonic() - started < 5
    assert reply == {"ok": False, "code": "CAD_WORKER", "params": {"reason": "cancelled"}, "refused": "The CAD request was stopped."}
    assert replies == [{"ok": True, "stopped": True, "method": cad_replay.KILL_METHOD}]
    # both slots are free again
    assert cad_replay._slots.acquire(blocking=False) and cad_replay._slots.acquire(blocking=False)
    cad_replay._slots.release()
    cad_replay._slots.release()


def test_a_request_past_its_limit_is_ended_with_its_children_and_answers_timeout(monkeypatch):
    # the limit made short for the test (20 s plus 3 s per MiB in use); the worker's command a sleeper
    monkeypatch.setattr(cad_replay, "worker_path", lambda: sys.executable)
    monkeypatch.setattr(cad_replay, "time_limit", lambda doc: 0.5)
    real = cad_replay.run_process
    monkeypatch.setattr(cad_replay, "run_process", lambda args, **keys: real(SLEEPER, **keys))
    doc = {"format": "openphysics-cad", "version": 16, "name": "Limit", "unit": "mm", "next_id": 1, "files": [],
           "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
           "studies": []}
    started = time.monotonic()
    reply = TestClient(app).post("/api/model3d/cad/replay", json={"doc": doc}, headers={"X-CAD-Task": "l-1"}).json()
    assert time.monotonic() - started < 10
    assert reply == {"ok": False, "code": "CAD_WORKER", "params": {"reason": "timeout"},
                     "refused": "The CAD worker exceeded its time limit."}
    assert cad_replay._tasks == {} and cad_replay._cancelled_tasks == set()
    assert cad_replay._slots.acquire(blocking=False) and cad_replay._slots.acquire(blocking=False)
    cad_replay._slots.release()
    cad_replay._slots.release()
