# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The time warning of POST /api/model3d/cad/estimate (cad_document_v14.md section 9, "Time warning"): when
the typical time is over the study time limit, the estimate carries ``warning`` ``time_over_limit`` with
``{time_s, limit_s}`` (plus ``iterations`` for a coupled study and ``points`` for a sweep); nothing is refused
for its time and the run still starts. The limit is lowered here so that small runs pass it; the job route's
own time limit is left as it is. Needs the pinned CAD worker and the compiled mesher for the estimates."""
import copy

import pytest

from simcase.studio import cad_runs, cad_study

from test_studio_cad_sweep_job import DEPTH, RECORDS, Jobs, finish, native, sweep_doc  # noqa: F401

KEYS = ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s", "counted", "margin", "time_margin",
        "limits"]


def record_case(name):
    r = RECORDS[name]
    return copy.deepcopy(r["document"]), r.get("study"), r["settings"]["h_mm"]


def limits(time_s):
    return {"tetrahedra": 600000, "memory_mb": 8192.0, "time_s": time_s}


def test_the_warning_follows_the_typical_time_not_the_worst():
    run = dict(ok=True, time_s=900.1, limits=limits(900))
    assert cad_study.time_warning(run) == dict(key="time_over_limit", params=dict(time_s=900.1, limit_s=900))
    assert cad_study.time_warning(dict(run, time_s=900)) is None                       # over, not at
    coupled = dict(ok=True, time_s=800.0, coupling=dict(iterations=8, iterations_worst=20, time_worst_s=2000.0),
                   limits=limits(900))
    assert cad_study.time_warning(coupled) is None                                     # only the worst is over
    coupled["time_s"] = 950.0
    assert cad_study.time_warning(coupled)["params"] == dict(time_s=950.0, limit_s=900, iterations=8)
    assert cad_study.time_warning(dict(ok=False, code="CAD_MESH_LIMIT")) is None


def test_a_sweep_warns_for_exactly_the_points_over_the_limit():
    points = [dict(ok=True, time_s=100.0), dict(ok=True, time_s=901.0),
              dict(ok=False, code="CAD_MESH_LIMIT"), dict(ok=True, time_s=1200.0,
                                                           coupling=dict(iterations=9, iterations_worst=50,
                                                                         time_worst_s=5000.0))]
    sweep = dict(ok=True, points=points, time_s=2201.0, limits=limits(900))
    assert cad_study.time_warning(sweep, [1, 2, 3, 4]) == dict(
        key="time_over_limit", params=dict(time_s=1200.0, limit_s=900, iterations=9, points=[2, 4]))
    sweep["points"] = [dict(ok=True, time_s=500.0), dict(ok=True, time_s=500.0)]
    assert cad_study.time_warning(sweep, [1, 2]) is None                            # the sum has no limit


def test_an_estimate_under_the_limit_carries_no_warning():
    doc, study, h = record_case("electric")
    out = cad_study.estimate(doc, study, h)
    assert list(out) == KEYS and "warning" not in out, out


def test_an_estimate_over_the_limit_carries_the_warning_and_the_run_still_starts(monkeypatch):
    doc, study, h = record_case("electric")
    plain = cad_study.estimate(doc, study, h)
    monkeypatch.setattr(cad_study, "TIME_LIMIT_S", 1)                  # below this run's typical time
    assert plain["time_s"] > 1
    out = cad_study.estimate(doc, study, h)
    assert list(out) == [*KEYS, "warning"], out
    assert out["warning"] == dict(key="time_over_limit", params=dict(time_s=plain["time_s"], limit_s=1))
    runs = cad_runs.CadRuns(Jobs())
    view = finish(runs, runs.start(doc, study, h))
    assert view["status"] == "done" and "record" in view, view


def test_a_sweeps_estimate_names_the_points_over_the_limit(monkeypatch):
    values = [10, 500, 2000, 4000]                                     # depths in mm (a sweep's values increase)
    doc, h = sweep_doc(DEPTH, values)
    plain = cad_study.estimate(doc, "study98", h)
    times = [p["time_s"] for p in plain["points"]]
    assert times[0] < times[1] < times[2] < times[3], times            # a deeper bar has more tetrahedra
    limit = (times[1] + times[2]) / 2                                 # between the 500 mm and 2000 mm bars
    monkeypatch.setattr(cad_study, "TIME_LIMIT_S", limit)
    out = cad_study.estimate(doc, "study98", h)
    assert out["warning"] == dict(key="time_over_limit",
                                  params=dict(time_s=times[3], limit_s=limit, points=[2000, 4000]))
    assert out["time_s"] == plain["time_s"] and "warning" not in plain
