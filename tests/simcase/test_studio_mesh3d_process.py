# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D mesh job's child process, driven directly (``mesh3d_jobs.Mesh3DJobs``, no HTTP).

What it checks on every platform (platform-install runs this file on Linux, macOS and Windows):
Cancel terminates the spawn child and removes its temporary directory, keeping nothing; a job in
meshloom's non-return (two boxes inside the background, face to face 6e-8 of the domain diagonal
apart) is still meshing long past twice its estimate and ends within 2 s of Cancel; a finished job
leaves no directory; a server that exits mid-job leaves no child and no directory. It needs no HTTP
client: the routes are tested in test_studio_mesh3d_job.py, and W8 there.
"""
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

import model3d_fixtures as F

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from simcase.studio import mesh3d_jobs  # noqa: E402

meshloom = pytest.importorskip("meshloom")
needs_kernel = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom's compiled kernel is not built")
#: a bound on any wait here, so a broken job fails the test instead of hanging the suite
WAIT = 120.0
#: What the slow_patch test holds whatever the meshloom version, and what geometry_engine3d.md's
#: "Meshing time" says it holds (EN and KO; test_the_meshing_time_docs_state_what_the_slow_patch_test_holds):
#: still meshing past FLAG_FACTOR times its estimate and at least STILL_MESHING_S, then ended by Cancel
#: within CANCEL_WITHIN_S.
FLAG_FACTOR = 2
STILL_MESHING_S = 8.0
CANCEL_WITHIN_S = 2.0


@pytest.fixture
def jobs():
    store = mesh3d_jobs.Mesh3DJobs()
    yield store
    store.shutdown()


def card(size=None):
    doc = json.loads(json.dumps(F.card()))
    if size:
        doc["mesh"]["element_size"] = size
    return doc


def thin_gap():
    """Two boxes inside the background, face to face 6e-8 of the domain diagonal apart, with no facet
    joining the two faces. meshloom refined towards the gap point by point and did not return for
    minutes; it now ends before refinement in a RefineError naming the two faces (its overview's
    limits, "Thin parts of the input"), as it already did for boxes touching the domain's faces."""
    gap = 6e-8 * math.sqrt(10 ** 2 + 10 ** 2 + 2.5 ** 2)
    x = float(f"{5 + gap:.12g}")
    return F.doc([{"name": "a", "type": "box", "xmin": 1, "xmax": 5, "ymin": 1, "ymax": 9, "zmin": 0.5, "zmax": 2,
                   "material": "m1"},
                  {"name": "b", "type": "box", "xmin": x, "xmax": 9, "ymin": 1, "ymax": 9, "zmin": 0.5, "zmax": 2,
                   "material": "m2"}], background="bg", size="2 mm")


def slow_patch():
    """Two boxes whose faces meet over a 0.2 um x 0.2 um patch, 6e-8 of the domain diagonal apart, with no
    facet joining them. The estimate counts no feature this thin (2.72 s), and meshloom's thin-gap check
    estimates fewer points than the cap there (it is low near the cap; its overview's limits), so meshloom
    refines towards the patch for minutes. How it ends if not cancelled depends on the meshloom version: it
    meshed in 114 s on main 1ba1ab0c, and ended in the count refusal (612,598 tetrahedra, over the limit of
    600,000) after 116.6 s on main f3af49fd (geometry_engine3d.md, "Meshing time"). If a later
    meshloom check refuses this input (meshloom overview, Limits, "Thin gaps between facets", which
    names this test), the test needs another input that meshes for minutes."""
    gap = 6e-8 * math.sqrt(10 ** 2 + 10 ** 2 + 2.5 ** 2)
    x = float(f"{5 + gap:.12g}")
    return F.doc([{"name": "a", "type": "box", "xmin": 1, "xmax": 5, "ymin": 1, "ymax": 5, "zmin": 0.5, "zmax": 2,
                   "material": "m1"},
                  {"name": "b", "type": "box", "xmin": x, "xmax": 9, "ymin": 4.9998, "ymax": 9, "zmin": 1.9998,
                   "zmax": 2.5, "material": "m2"}], background="bg", size="2 mm")


def wait(jobs, job, until, limit=WAIT):
    t0 = time.monotonic()
    while True:
        status = jobs.status(job)
        if until(status):
            return status
        assert time.monotonic() - t0 < limit, status
        time.sleep(0.05)


@needs_kernel
def test_cancel_ends_the_child_and_keeps_nothing(jobs):
    reply = jobs.start(card(), None)
    job = jobs.jobs[reply["job"]]
    assert Path(job.tmpdir).is_dir() and Path(job.tmpdir).name.startswith("openphysics-mesh3d-")
    wait(jobs, job.id, lambda s: s["step"] == "meshing")
    t0 = time.monotonic()
    answer = jobs.cancel_job(job.id)
    assert answer == {"job": job.id, "status": "cancelled", "cancelled": True,
                      "message": "Meshing cancelled; nothing kept.", "exited": True}
    assert time.monotonic() - t0 < 2.0
    assert not job.process.is_alive() and job.process.exitcode is not None
    assert not Path(job.tmpdir).exists()
    time.sleep(0.3)                                     # the watcher has ended and kept nothing
    assert jobs.kept == {} and jobs.status(job.id)["status"] == "cancelled"
    with pytest.raises(mesh3d_jobs.Refused) as refused:
        jobs.result(job.id)
    assert refused.value.status == 409


@needs_kernel
def test_a_job_in_meshloom_s_non_return_is_cancellable(jobs):
    """A job that meshes for minutes (slow_patch): still meshing long past twice its estimate, then
    cancelled within 2 s."""
    reply = jobs.start(slow_patch(), None)
    estimate = reply["estimate"]["seconds"]
    assert estimate < 5
    job = jobs.jobs[reply["job"]]
    past = max(STILL_MESHING_S, FLAG_FACTOR * estimate)
    status = wait(jobs, job.id, lambda s: s["step"] == "meshing" and s["elapsed_s"] > past, limit=60)
    assert status["status"] == "running" and status["longer_than_estimate"] is True
    t0 = time.monotonic()
    answer = jobs.cancel_job(job.id)
    took = time.monotonic() - t0
    assert answer["cancelled"] and answer["exited"] and took < CANCEL_WITHIN_S, took
    assert not job.process.is_alive() and not Path(job.tmpdir).exists() and jobs.kept == {}


@needs_kernel
def test_a_thin_gap_ends_at_once_with_meshloom_s_message(jobs):
    """The thin-gap input: the job ends in an error at once, with meshloom's message naming the gap,
    and keeps nothing. (It used to keep a job meshing for minutes; a job that does is now slow_patch.)"""
    reply = jobs.start(thin_gap(), None)
    job = jobs.jobs[reply["job"]]
    status = wait(jobs, job.id, lambda s: s["status"] != "running", limit=60)
    assert status["status"] == "error", status
    message = status["error"]["message"]
    assert "thin gap: facets" in message and "are parallel" in message and "(max_points)" in message, message
    assert not job.process.is_alive() and not Path(job.tmpdir).exists() and jobs.kept == {}


@needs_kernel
def test_a_finished_job_leaves_no_directory(jobs):
    reply = jobs.start(card("1 um"), None)
    job = jobs.jobs[reply["job"]]
    status = wait(jobs, job.id, lambda s: s["status"] != "running")
    assert status["status"] == "done" and status["step"] == "ready", status
    assert not Path(job.tmpdir).exists() and not job.process.is_alive()
    kept = jobs.kept_for(card("1 um"), "stack3d")
    assert kept is not None and len(kept.tetrahedra) == jobs.result(job.id)["stats"]["tetrahedra"]


EXITING = """
import json, sys, time
from pathlib import Path
from simcase.studio import mesh3d_jobs
import model3d_fixtures as F
if __name__ == "__main__":
    doc = F.card()
    doc["mesh"]["element_size"] = "0.3 um"
    jobs = mesh3d_jobs.Mesh3DJobs()
    reply = jobs.start(doc, None)
    while jobs.status(reply["job"])["step"] != "meshing":
        time.sleep(0.05)
    print(json.dumps({"pid": jobs.jobs[reply["job"]].pid}), flush=True)
    sys.exit(0)                                 # leave with the job running
"""


@needs_kernel
def test_a_server_that_exits_leaves_no_child_and_no_directory(tmp_path):
    script = tmp_path / "exiting.py"
    script.write_text(EXITING, encoding="utf-8")
    scratch = tmp_path / "tmp"
    scratch.mkdir()
    env = {**os.environ, "TMPDIR": str(scratch), "TEMP": str(scratch), "TMP": str(scratch),
           "PYTHONPATH": os.pathsep.join([str(Path(F.__file__).parent), *sys.path])}
    done = subprocess.run([sys.executable, str(script)], env=env, capture_output=True, text=True, timeout=WAIT,
                          encoding="utf-8")
    assert done.returncode == 0, done.stderr
    pid = json.loads(done.stdout.strip().splitlines()[-1])["pid"]
    assert [p.name for p in scratch.iterdir() if p.name.startswith("openphysics-mesh3d-")] == []
    t0 = time.monotonic()
    while _process_exists(pid) and time.monotonic() - t0 < 5:
        time.sleep(0.05)
    assert not _process_exists(pid)


def _process_exists(pid: int) -> bool:
    if sys.platform == "win32":
        import ctypes
        handle = ctypes.windll.kernel32.OpenProcess(0x1000, False, pid)     # PROCESS_QUERY_LIMITED_INFORMATION
        if not handle:
            return False
        code = ctypes.c_ulong()
        ctypes.windll.kernel32.GetExitCodeProcess(handle, ctypes.byref(code))
        ctypes.windll.kernel32.CloseHandle(handle)
        return code.value == 259                                         # STILL_ACTIVE
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    if sys.platform.startswith("linux"):
        try:
            return Path(f"/proc/{pid}/stat").read_text(encoding="ascii").rsplit(")", 1)[1].split()[0] != "Z"
        except FileNotFoundError:
            return False
    return True


def test_quality_measure_is_one_for_the_regular_tetrahedron():
    nodes = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1], [0, 0, 0.01]], dtype=float)
    q = mesh3d_jobs._quality(nodes, np.array([[0, 1, 2, 3], [0, 1, 2, 4]]))
    assert q[0] == pytest.approx(1.0, abs=1e-12) and 0 < q[1] < 1


def test_the_child_uses_the_spawn_context_and_temporary_directories():
    jobs = mesh3d_jobs.Mesh3DJobs()
    assert jobs.ctx.get_start_method() == "spawn"
    source = Path(mesh3d_jobs.__file__).read_text(encoding="utf-8")
    assert "get_context(\"spawn\")" in source and "tempfile.mkdtemp(" in source


def test_the_meshing_time_docs_state_what_the_slow_patch_test_holds():
    """geometry_engine3d.md's "Meshing time" promises, for slow_patch, what the test above holds and
    nothing else; its numbers are this file's constants, in EN and KO."""
    assert FLAG_FACTOR == 2, "the pages word the factor as 'twice' and '두 배'"
    root = Path(__file__).resolve().parents[2] / "docs"
    read = lambda p: " ".join((root / p).read_text(encoding="utf-8").split())  # noqa: E731
    en = read("packages/simcase/geometry_engine3d.md")
    ko = read("locales/ko/pages/packages/simcase/geometry_engine3d.md")
    assert f"still meshing past twice its estimate, and at least {STILL_MESHING_S:g} s" in en
    assert f"Cancel ends it within {CANCEL_WITHIN_S:g} s" in en
    assert f"추정의 두 배를 넘고 최소 {STILL_MESHING_S:g} s" in ko
    assert f"Cancel이 {CANCEL_WITHIN_S:g} s 안에" in ko
