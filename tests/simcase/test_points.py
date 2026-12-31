# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.run_points: a list of document points in this process or in worker processes.

* Q2 the result list (each summary without its wall-time ``timing`` block, which differs between any
  two runs) is the same for workers None, 1, 2 and 4, failures and their words included.
* Q3 a point that raises fails with its words; a point that ends its worker every time fails after 2
  attempts with the exit code in its words (and, on -9, the out-of-memory words); the others are ok.
* Q4/C4 on_result runs in this process in completion order; an exception it raises stops the pool,
  and no worker is left.
* Q5 each worker runs with the BLAS variables at 1 (and OpenBLAS at 1 thread, where ctypes finds it);
  this process's environment ends as it began.
* Q6 workers are spawned (a module only the caller has loaded is not in them); the callers without an
  importable main file work or are refused at once with words; a script without the main guard is refused with words.
* Q7 memory: a worker's peak does not grow with the points it has run.
* Q8 a workers value that is not a positive integer is refused before any process starts.
"""
from __future__ import annotations

import json
import multiprocessing
import os
import subprocess
import sys
import textwrap
import time
import types
from pathlib import Path

import pytest

from simcase import RunPointsError, run_points, sweep_point

sys.path.insert(0, str(Path(__file__).parent))
from test_optimize import SLAB  # noqa: E402

import points_runners  # noqa: E402  (workers import it by name)

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
FLUX = "physics.heat1.inward_heat_flux.right"


def slab_points(n=8):
    return [sweep_point(SLAB, FLUX, f"{1000 * (i + 1)} W/m^2") for i in range(n)]


def without_timing(results):
    return [{**e, "summary": {k: v for k, v in e["summary"].items() if k != "timing"}} if e["status"] == "ok" else e
            for e in results]


def no_worker_left(timeout=10.0):
    deadline = time.monotonic() + timeout
    while multiprocessing.active_children() and time.monotonic() < deadline:
        time.sleep(0.05)
    return not multiprocessing.active_children()


# ----------------------------------------------------------------------------- Q2

def test_q2_the_results_are_the_same_whatever_the_number_of_workers():
    points = slab_points(30)
    points.append(sweep_point(SLAB, FLUX, "1 K", check=False))                 # the reader refuses it
    points.append({**slab_points(1)[0], "_test": "raise"})                      # its run raises
    runs = {w: without_timing(run_points(points, workers=w, _runner="points_runners:marked"))
            for w in (None, 1, 2, 4)}
    text = {w: json.dumps(r, sort_keys=False) for w, r in runs.items()}
    assert all(text[w] == text[None] for w in text)
    assert [e["status"] for e in runs[None]] == ["ok"] * 30 + ["failed", "failed"]
    assert runs[None][30]["error"].startswith("DocumentError: physics.heat1.inward_heat_flux.right")
    assert runs[None][31]["error"] == "ValueError: this point raises"
    assert [e["index"] for e in runs[4]] == list(range(32))


# ----------------------------------------------------------------------------- Q3

def test_q3_a_point_that_ends_its_worker_every_time_fails_and_the_others_run():
    points = slab_points(6)
    points[2] = {**points[2], "_test": "exit3"}
    t = time.monotonic()
    got = run_points(points, workers=2, _runner="points_runners:marked")
    assert time.monotonic() - t < 120
    assert got[2] == {"index": 2, "status": "failed",
                      "error": "the worker process ended without a result 2 times (exit code 3)"}
    assert [e["status"] for i, e in enumerate(got) if i != 2] == ["ok"] * 5
    assert no_worker_left()


@pytest.mark.skipif(sys.platform == "win32", reason="SIGKILL is POSIX; Windows is tested with exit code 3")
def test_q3_a_worker_killed_by_sigkill_names_memory_and_fewer_workers():
    points = slab_points(3)
    points[1] = {**points[1], "_test": "sigkill"}
    got = run_points(points, workers=2, _runner="points_runners:marked")
    assert got[1]["error"] == ("the worker process ended without a result 2 times (exit code -9); on Linux this is "
                               "usually the out-of-memory killer: run with fewer workers")
    assert got[0]["status"] == got[2]["status"] == "ok"


def test_q3_a_worker_that_ends_once_is_replaced_and_its_point_runs_again(tmp_path, monkeypatch):
    count, kill = tmp_path / "count", tmp_path / "kill"
    monkeypatch.setenv(points_runners.COUNT_FILE, str(count))
    monkeypatch.setenv(points_runners.KILL_FILE, str(kill))
    monkeypatch.setenv(points_runners.KILL_AT, "3")
    points = slab_points(8)
    got = run_points(points, workers=2, _runner="points_runners:counting")
    assert kill.exists()
    assert without_timing(got) == without_timing(run_points(points))
    assert points_runners.runs_counted(count) == 8 + 1          # the ended run, then the 8 that finished


# ----------------------------------------------------------------------------- Q4 / C4: on_result

def test_c4_on_result_runs_here_in_completion_order_and_its_exception_stops_the_pool():
    seen = []

    def on_result(entry):
        seen.append((os.getpid(), entry["index"]))
        if len(seen) == 5:
            raise RuntimeError("stop here")
    with pytest.raises(RuntimeError, match="stop here"):
        run_points(slab_points(20), workers=4, on_result=on_result)
    assert {pid for pid, _ in seen} == {os.getpid()} and len(seen) == 5
    assert no_worker_left()
    order = []
    run_points(slab_points(8), workers=4, on_result=lambda e: order.append(e["index"]))
    assert sorted(order) == list(range(8))


# ----------------------------------------------------------------------------- Q5: threads

def test_q5_each_worker_runs_one_blas_thread_and_this_environment_is_unchanged(monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "3")                  # a value of this process's own
    monkeypatch.delenv("OPENBLAS_NUM_THREADS", raising=False)
    before = dict(os.environ)
    got = run_points(slab_points(4), workers=2, _runner="points_runners:with_process")
    assert dict(os.environ) == before
    for e in got:
        p = e["summary"]["_process"]
        assert p["env"] == {k: "1" for k in p["env"]} and p["pid"] != os.getpid()
        assert p["blas_threads"] in (1, None)
        print(f"Q5: worker {p['pid']}: BLAS variables {p['env']}, OpenBLAS threads {p['blas_threads']}")


# ----------------------------------------------------------------------------- Q6: spawn and callers

def test_q6_workers_are_spawned_not_forked(monkeypatch):
    # a marker of our own: a library may import pytest itself (numpy.testing does from NumPy 2.6 on)
    monkeypatch.setitem(sys.modules, points_runners.PARENT_MARKER, types.ModuleType(points_runners.PARENT_MARKER))
    got = run_points(slab_points(2), workers=2, _runner="points_runners:with_process")
    assert [e["summary"]["_process"]["parent_marker"] for e in got] == [False, False]


SCRIPT = """
import sys
sys.path[:0] = [{here!r}, {support!r}]
from test_optimize import SLAB
from simcase import run_points, sweep_point
def main():
    pts = [sweep_point(SLAB, "physics.heat1.inward_heat_flux.right", f"{{v}} W/m^2") for v in (1000, 2000)]
    got = run_points(pts, workers=2)
    print("OK", [e["status"] for e in got])
"""


def _caller(kind: str, tmp_path):
    body = textwrap.dedent(SCRIPT.format(here=str(HERE), support=str(ROOT / "tests" / "_support")))
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}
    run = lambda argv, **kw: subprocess.run(argv, capture_output=True, text=True, timeout=60, env=env,  # noqa: E731
                                            cwd=tmp_path, **kw)
    if kind == "guarded":
        path = tmp_path / "guarded.py"
        path.write_text(body + "if __name__ == '__main__':\n    main()\n", encoding="utf-8")
        return run([sys.executable, str(path)])
    if kind == "unguarded":
        path = tmp_path / "unguarded.py"
        path.write_text(body + "main()\n", encoding="utf-8")
        return run([sys.executable, str(path)])
    if kind == "dash_c":
        return run([sys.executable, "-c", body + "main()\n"])
    if kind == "stdin":
        return run([sys.executable, "-"], input=body + "main()\n")
    if kind == "interactive":
        code = "import code\ncode.InteractiveInterpreter().runsource(" + repr(body + "main()\n") + ", symbol='exec')\n"
        return run([sys.executable, "-c", code])
    raise ValueError(kind)


@pytest.mark.parametrize("kind", ["guarded", "dash_c", "interactive"])
def test_q6_callers_with_a_guard_or_no_main_file_run(kind, tmp_path):
    p = _caller(kind, tmp_path)
    print(f"Q6 {kind}: exit {p.returncode}; {p.stdout.strip()[-200:]} {p.stderr.strip()[-300:]}")
    assert p.returncode == 0 and "OK ['ok', 'ok']" in p.stdout


@pytest.mark.parametrize("kind, words", [
    ("unguarded", 'if __name__ == "__main__":'),
    ("stdin", "code read from standard input"),
])
def test_q6_callers_a_worker_cannot_follow_are_refused_at_once_with_words(kind, words, tmp_path):
    t = time.monotonic()
    p = _caller(kind, tmp_path)
    print(f"Q6 {kind}: exit {p.returncode} after {time.monotonic() - t:.1f} s; {p.stderr.strip()[-400:]}")
    assert p.returncode != 0 and words in p.stderr and "RunPointsError" in p.stderr


# ----------------------------------------------------------------------------- Q7: memory

@pytest.mark.slow
def test_q7_a_worker_s_peak_memory_does_not_grow_with_its_points():
    peaks = [e["summary"]["_process"]["peak_rss"]
             for e in run_points(slab_points(200), workers=1, _runner="points_runners:with_process")]
    idle = run_points(slab_points(1), workers=1, _runner="points_runners:process_only")[0]["summary"]["_process"]
    print(f"Q7: worker peak RSS after 10 points {peaks[9] / 2**20:.1f} MiB, after 200 {peaks[-1] / 2**20:.1f} MiB; "
          f"a worker that imported and ran nothing {idle['peak_rss'] / 2**20:.1f} MiB")
    assert peaks[-1] <= 1.2 * peaks[9]


# ----------------------------------------------------------------------------- Q8: refusals

@pytest.mark.parametrize("workers", [0, -1, True, 2.5, "4"])
def test_q8_workers_that_is_not_a_positive_integer_is_refused(workers):
    with pytest.raises(RunPointsError, match="workers: must be a positive integer, or None"):
        run_points(slab_points(1), workers=workers)
    assert not multiprocessing.active_children()


def test_no_points_start_no_worker():
    assert run_points([], workers=4) == []
    assert not multiprocessing.active_children()


def test_a_failure_carrying_an_unpicklable_attribute_arrives_as_its_words_only():
    """A DocumentError with a large, unpicklable attribute (a kind's converged part) is a failed point
    with the same words in this process and from a worker; the attribute never crosses the pipe."""
    points = slab_points(3)
    points[1] = {**points[1], "_test": "stopped"}
    serial = run_points(points, _runner="points_runners:stopped")
    parallel = run_points(points, workers=2, _runner="points_runners:stopped")
    want = {"index": 1, "status": "failed",
            "error": "DocumentError: physics.solid: the load path stopped at step 7 of 20 (E-PATH-STOPPED)"}
    assert serial[1] == parallel[1] == want
    assert without_timing(serial) == without_timing(parallel)
    assert no_worker_left()
