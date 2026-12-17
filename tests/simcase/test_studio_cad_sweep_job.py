# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A sweep run as a job (cad_document_v12.md sections 9 and 10): the points in the order of their values, a
refused point recorded and the next run, progress, cancelling, mesh reuse, and the cad-sweep-v2 record that
track A's reader (isCadSweepRecord) accepts. Needs the pinned CAD worker and the compiled mesher."""
import copy
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from simcase.studio import cad_runs, cad_sweep

HERE = Path(__file__).parent
RECORDS = json.loads((HERE / "cad_study_records.json").read_text())["records"]


def base_versions(name):
    """The versions of a stored study record, with the worker protocol of this checkout: the stored records
    were made at protocol 8, and model replies are protocol 10 since cad_stage7c.md section 1.1. Every other
    version is compared as stored."""
    from simcase.studio import cad_replay
    return {**RECORDS[name]["versions"], "cad_protocol": cad_replay.PROTOCOL}
STATIC = Path(cad_runs.__file__).parent / "static"    # the installed package's, as run_installed_tests.py needs


@pytest.fixture(autouse=True)
def native():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass

    def child_running(self):
        return False


def sweep_doc(parameter, values, name="electric"):
    r = RECORDS[name]
    doc = copy.deepcopy(r["document"])
    doc["version"] = 12
    doc["studies"].append({"id": "study98", "name": "S", "kind": "sweep", "study": r["study"],
                           "parameter": parameter, "values": values})
    return doc, r["settings"]["h_mm"]


SIGMA = {"kind": "material", "material": "mat90", "key": "electrical_conductivity"}
DEPTH = {"kind": "feature", "feature": "extrude2", "key": "depth"}


def finish(runs, started, timeout=600):
    assert started["ok"], started
    end = time.monotonic() + timeout
    while (view := runs.status(started["run"]))["status"] == "running":
        assert time.monotonic() < end
        time.sleep(0.05)
    return view


def accepted_by_track_a(record):
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed for track A's reader")
    script = ("import(process.argv[1]).then(M=>{const r=JSON.parse(require('fs').readFileSync(0,'utf8'));"
              "process.stdout.write(String(M.isCadSweepRecord(r)))})")
    out = subprocess.run([node, "-e", script, str(STATIC / "workspace-cad-summary.mjs")], input=json.dumps(record),
                         capture_output=True, text=True, check=True)
    return out.stdout == "true"


def test_a_material_sweep_runs_every_point_on_one_mesh():
    doc, h = sweep_doc(SIGMA, [1e6, 2e6, 4e6])
    runs = cad_runs.CadRuns(Jobs())
    view = finish(runs, runs.start(doc, "study98", h))
    assert view["status"] == "done", view
    record = view["record"]
    assert list(record) == ["result", "run", "document", "study", "settings", "versions", "values", "measured"]
    assert (record["result"], record["study"], record["document"], record["settings"]) == \
        ("cad-sweep-v2", "study98", doc, {"h_mm": h})
    points = record["values"]["points"]
    assert [p["status"] for p in points] == ["done"] * 3 and [p["value"] for p in points] == [1e6, 2e6, 4e6]
    assert len({p["mesh_key"] for p in points}) == 1                     # the geometry does not change
    resistance = [dict(p["summary"])["resistance_ohm"] for p in points]
    assert resistance[0] / resistance[1] == pytest.approx(2, rel=1e-9) and resistance[1] / resistance[2] == pytest.approx(2, rel=1e-9)
    assert record["versions"] == base_versions("electric")
    m = record["measured"]
    assert len(m["points"]) == 3 and m["elapsed_s"] >= sum(p["elapsed_s"] for p in m["points"]) - 0.01
    assert accepted_by_track_a(record)
    lines = cad_sweep.sweep_csv(record).splitlines()
    assert lines[0].startswith("value,status,code,resistance_ohm") and len(lines) == 4


def test_a_refused_point_is_recorded_and_the_next_runs(monkeypatch):
    # at 300 MB only the 30000 mm bar's calibrated memory is over (about 374 MB before meshing; the others about
    # 146 MB), and the two runs that solve stay far below the watchdog's 285 MB threshold (their solve children
    # sit at about 120 MB locally and within a few MB of 142.5 MB on CI's runners, where a 150 MB limit refused
    # the first point once)
    from simcase.studio import cad_limits
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "300")
    doc, h = sweep_doc(DEPTH, [10, 20, 30000])
    runs = cad_runs.CadRuns(Jobs())
    record = finish(runs, runs.start(doc, "study98", h))["record"]
    points = record["values"]["points"]
    assert [p["status"] for p in points] == ["done", "done", "refused"], points
    refused = points[2]
    assert list(refused) == ["value", "status", "code", "path", "params"]
    assert (refused["code"], refused["path"], refused["params"]["reason"]) == ("CAD_MESH_LIMIT", None, "memory")
    assert points[0]["mesh_key"] != points[1]["mesh_key"]
    assert points[1]["mesh"]["tetrahedra"] > points[0]["mesh"]["tetrahedra"]
    assert accepted_by_track_a(record)


def test_every_point_refused_still_saves_the_record_with_the_base_versions(monkeypatch):
    from simcase.studio import cad_limits
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "100")                 # below every solve's base: all refused
    doc, h = sweep_doc(SIGMA, [1e6, 2e6])
    runs = cad_runs.CadRuns(Jobs())
    view = finish(runs, runs.start(doc, "study98", h))
    record = view["record"]
    assert [(p["status"], p["code"], p["params"]["reason"]) for p in record["values"]["points"]] == \
        [("refused", "CAD_MESH_LIMIT", "memory")] * 2
    assert record["versions"] == base_versions("electric")          # as a finished point would give
    assert accepted_by_track_a(record)


def test_progress_names_the_point():
    doc, h = sweep_doc(SIGMA, [1e6, 2e6, 4e6, 8e6])
    runs = cad_runs.CadRuns(Jobs())
    started = runs.start(doc, "study98", h)
    seen = set()
    while (view := runs.status(started["run"]))["status"] == "running":
        assert view["points"] == 4 and 0 <= view["point"] < 4
        seen.add(view["point"])
        time.sleep(0.02)
    assert view["status"] == "done" and len(seen) >= 2


def test_cancelling_keeps_the_finished_points():
    doc, h = sweep_doc(SIGMA, [1e6, 2e6, 4e6, 8e6, 16e6, 32e6])
    runs = cad_runs.CadRuns(Jobs())
    started = runs.start(doc, "study98", h)
    while (view := runs.status(started["run"]))["status"] == "running" and view["point"] < 2:
        time.sleep(0.02)
    runs.cancel(started["run"])
    view = finish(runs, started)
    assert view["status"] == "done", view
    statuses = [p["status"] for p in view["record"]["values"]["points"]]
    assert statuses[:2] == ["done", "done"] and statuses[-1] == "cancelled"
    first = statuses.index("cancelled")
    assert set(statuses[first:]) == {"cancelled"} and set(statuses[:first]) == {"done"}
    assert view["record"]["values"]["points"][first] == {"value": [1e6, 2e6, 4e6, 8e6, 16e6, 32e6][first],
                                                         "status": "cancelled"}
    assert accepted_by_track_a(view["record"])


def test_cancelling_before_any_point_finishes_keeps_nothing():
    doc, h = sweep_doc(SIGMA, [1e6, 2e6])
    runs = cad_runs.CadRuns(Jobs())
    started = runs.start(doc, "study98", h)
    runs.cancel(started["run"])
    view = finish(runs, started)
    assert (view["status"], view["code"]) == ("cancelled", "CAD_RUN_CANCELLED"), view


def test_the_sweeps_own_refusals_come_before_any_point():
    doc, h = sweep_doc(SIGMA, [1e6, 2e6])
    runs = cad_runs.CadRuns(Jobs())
    assert runs.start(doc, "study98", -1)["code"] == "CAD_MESH_SIZE"
    bad = copy.deepcopy(doc)
    bad["studies"][-1]["parameter"]["material"] = "mat404"
    out = runs.start(bad, "study98", h)
    assert (out["ok"], out["code"]) == (False, "CAD_ID_UNKNOWN"), out
    assert runs.runs == {}


def test_a_sweep_without_a_base_study_runs_the_steady_heat_route():
    """``study`` left out of the sweep: each point is the steady heat run (cad-steady-heat-v4 versions)."""
    r = RECORDS["transient_heat"]
    doc = copy.deepcopy(r["document"])
    doc["version"] = 12
    doc["studies"].append({"id": "study98", "name": "K", "kind": "sweep",
                           "parameter": {"kind": "material", "material": "mat90", "key": "thermal_conductivity"},
                           "values": [10, 20]})
    runs = cad_runs.CadRuns(Jobs())
    record = finish(runs, runs.start(doc, "study98", r["settings"]["h_mm"]))["record"]
    points = record["values"]["points"]
    assert [p["status"] for p in points] == ["done", "done"], points
    assert "heat_adapter" in record["versions"] and "analysis_adapter" not in record["versions"]
    assert [n for n, _ in points[0]["summary"]][:2] == ["maximum_k", "minimum_k"]
    assert accepted_by_track_a(record)
