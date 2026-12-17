# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``measured`` beside a CAD run record (cad_document_v12.md section 10): the elapsed seconds, the seconds of
each phase in the order the run went through them, and the solve child's own peak memory (null off Linux)."""
import copy
import json
import os
import shutil
import sys
import time
from pathlib import Path

import pytest

from simcase.studio import cad_measured

RECORDS = json.loads((Path(__file__).parent / "cad_study_records.json").read_text())["records"]
KEYS = ["elapsed_s", "phases", "max_rss_mb"]


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass

    def child_running(self):
        return False


def test_the_clock_adds_up_each_phase_in_order(monkeypatch):
    ticks = iter([10.0, 11.5, 12.0, 14.0, 14.5, 20.0])
    monkeypatch.setattr(cad_measured.time, "perf_counter", lambda: next(ticks))
    clock = cad_measured.Clock()                              # 10.0: mesh
    clock.enter("electric")                                   # 11.5
    clock.enter("electric")                                   # no change
    clock.enter("heat")                                       # 12.0
    clock.enter("electric")                                   # 14.0, back again
    clock.enter("heat")                                       # 14.5
    assert clock.stop() == {"mesh": 1.5, "electric": 0.5 + 0.5, "heat": 2.0 + 5.5}  # 20.0
    assert list(clock.phases) == ["mesh", "electric", "heat"]


def test_measured_puts_the_time_before_the_child_into_mesh():
    child = {"phases": {"mesh": 0.25, "heat": 3.0}, "max_rss_mb": 123.456}
    m = cad_measured.measured(100.0, 101.5, child, end=105.0)
    assert list(m) == KEYS and m == {"elapsed_s": 5.0, "phases": {"mesh": 1.75, "heat": 3.0}, "max_rss_mb": 123.5}
    assert cad_measured.measured(0.0, 1.0, None, end=2.0) == {"elapsed_s": 2.0, "phases": {"mesh": 1.0},
                                                               "max_rss_mb": None}


def test_the_peak_memory_is_the_processes_own_on_linux_only(monkeypatch):
    if sys.platform.startswith("linux"):
        assert cad_measured.own_peak_mb() > 10
    monkeypatch.setattr(cad_measured.sys, "platform", "darwin")
    assert cad_measured.own_peak_mb() is None


def test_a_child_does_not_report_its_parents_peak():
    """RUSAGE_SELF of an exec'd child starts at its parent's high-water mark; the child's own VmHWM does not."""
    import subprocess
    if not sys.platform.startswith("linux"):                    # no VmHWM: the child reports nothing
        assert cad_measured.own_peak_mb() is None
        return
    import numpy as np
    held = np.ones(300 * 1024 * 1024 // 8)                    # the parent holds 300 MB
    script = ("import resource; from simcase.studio import cad_measured; "
              "print(cad_measured.own_peak_mb(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)")
    out = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True,
                         env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
    own, inherited = map(float, out.stdout.split())
    assert inherited > 300 > own, (own, inherited)              # the child imports simcase: about 100 MB
    del held


@pytest.fixture
def native():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


def check(measured, phases, elapsed_at_most):
    # cad_document_v14.md section 10: factors, when present, follows max_rss_mb, one entry per phase that factored;
    # cad_stage7d2.md section 5: a run's reuse comes last
    assert list(measured) in (KEYS + ["reuse"], KEYS + ["factors", "reuse"]), measured
    for phase, f in measured.get("factors", {}).items():
        assert phase in phases and phase != "mesh", measured
        assert list(f) == ["count", "max_nnz", "sum_nnz"] and f["count"] >= 1 and 0 < f["max_nnz"] <= f["sum_nnz"], f
    assert list(measured["phases"]) == phases, measured
    assert all(v >= 0 for v in measured["phases"].values())
    # each value is rounded to 1 ms: the phases add up to the elapsed time within their rounding
    assert sum(measured["phases"].values()) <= measured["elapsed_s"] + 0.0005 * len(measured["phases"])
    assert measured["elapsed_s"] <= elapsed_at_most + 0.0005
    if sys.platform.startswith("linux"):
        assert 50 < measured["max_rss_mb"] < 4096, measured     # the solve child's own peak, not the server's
    else:
        assert measured["max_rss_mb"] is None


@pytest.mark.parametrize("name,phases", [("electric", ["mesh", "electric"]), ("transient_heat", ["mesh", "heat"]),
                                         ("joule", ["mesh", "electric", "heat"])])
def test_a_study_run_measures_its_phases(native, name, phases):
    from simcase.studio import cad_study
    r = RECORDS[name]
    start = time.perf_counter()
    out = cad_study.run(copy.deepcopy(r["document"]), r["study"], r["settings"]["h_mm"], jobs=Jobs())
    assert out["ok"], out
    check(out["record"]["measured"], phases, time.perf_counter() - start)
    assert list(out["record"])[-1] == "measured"


def test_the_steady_heat_run_measures_mesh_and_heat(native):
    from simcase.studio import cad_heat
    r = RECORDS["transient_heat"]
    start = time.perf_counter()
    out = cad_heat.run(copy.deepcopy(r["document"]), r["settings"]["h_mm"], jobs=Jobs())
    assert out["ok"], out
    check(out["record"]["measured"], ["mesh", "heat"], time.perf_counter() - start)


def test_a_job_measures_from_its_request(native):
    from simcase.studio import cad_runs
    runs = cad_runs.CadRuns(Jobs())
    r = RECORDS["joule"]
    start = time.perf_counter()
    started = runs.start(copy.deepcopy(r["document"]), r["study"], r["settings"]["h_mm"])
    assert started["ok"], started
    while (view := runs.status(started["run"]))["status"] == "running":
        time.sleep(0.05)
    assert view["status"] == "done", view
    check(view["record"]["measured"], ["mesh", "electric", "heat"], time.perf_counter() - start)
