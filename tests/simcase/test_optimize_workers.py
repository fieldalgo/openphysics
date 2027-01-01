# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.optimize with worker processes: SLSQP's gradient points and multi-start.

* R1 optimization.json is byte-identical for workers None, 1, 2 and 4 on: the slab under a lower
  temperature limit, a conductivity target, the cantilever, a 3-variable target at the bounds, a
  budget that ends inside a gradient and a run that fails at a gradient point; COBYLA and Nelder-Mead
  start no worker. Runs the pool made and the search did not ask for are counted outside the report.
* R2 every gradient point is run in the pool.
* R3 multi-start: the same report for any number of workers and any finishing order; start 0 is the
  single search; the optimum is the best feasible point, ties to the lower start; every start failed is
  run_failed, no feasible point is infeasible; the seed decides the starts.
* R4 one pool per call, and no worker left after any ending; R5 a worker that ends; R6 refusals;
  R7 the command line; R8 a SciPy without SLSQP's workers option warns once and runs serially.
"""
from __future__ import annotations

import copy
import json
import os
import sys
import warnings
from pathlib import Path

import pytest

import simcase.optimization as driver
import simcase.points as points_module
from simcase import OptimizationError, optimize

sys.path.insert(0, str(Path(__file__).parent))
import points_runners  # noqa: E402
from test_optimize import BEAM, BEAM_SPEC, FLAT_SLAB, SLAB, length_spec  # noqa: E402
from test_points import no_worker_left  # noqa: E402

D3 = {"variables": [
    {"name": "L", "path": "geometry.parameters.L.value", "lower": "5 mm", "upper": "12 mm", "start": "8 mm"},
    {"name": "T0", "path": "physics.heat1.prescribed_temperature.left", "lower": "290 K", "upper": "310 K",
     "start": "300 K"},
    {"name": "q", "path": "physics.heat1.inward_heat_flux.right", "lower": "5e4 W/m^2", "upper": "1.5e5 W/m^2",
     "start": "1e5 W/m^2"}],
    "objective": {"result": "maximum_temperature", "target": "400 K"}, "method": "SLSQP", "max_evaluations": 60}
K_TARGET = {"variables": [{"name": "k", "path": "physics.heat1.thermal_conductivity", "lower": "10 W/(m K)",
                           "upper": "100 W/(m K)", "start": "50 W/(m K)"}],
            "objective": {"result": "maximum_temperature", "target": "330 K"}, "method": "SLSQP",
            "max_evaluations": 60}
PATHS = {v["name"]: v["path"] for v in D3["variables"]}

CASES = {
    "slab_lower_limit": (lambda: length_spec({"lower": "350 K"}, method="SLSQP", max_evaluations=60), SLAB),
    "conductivity_target": (lambda: copy.deepcopy(K_TARGET), FLAT_SLAB),
    "cantilever": (lambda: dict(copy.deepcopy(BEAM_SPEC), method="SLSQP", max_evaluations=24), BEAM),
    "three_variables_at_bounds": (lambda: copy.deepcopy(D3), SLAB),
    "budget_inside_a_gradient": (lambda: dict(copy.deepcopy(D3), max_evaluations=7), SLAB),
}


def report(spec, model, workers=None):
    r = optimize(spec, model=copy.deepcopy(model), workers=workers)
    return r, json.dumps(r.as_dict(), indent=2, allow_nan=False)


def gradient_points(history) -> list[list[int]]:
    """Each gradient's points, as SciPy's 2-point differences make them: right after their base, one
    coordinate at a time in order, each one difference step (sqrt(eps) = 1.49e-8, scaled) from the base
    in that coordinate only. (An iterate can land a step away from an earlier point by chance, so the
    distance alone does not tell a gradient point.)"""
    d = len(history[0]["scaled"]) if history else 0
    groups, base, group = [], None, []
    for h in history:
        if base is not None and len(group) < d:
            diff = [abs(a - b) for a, b in zip(h["scaled"], base["scaled"])]
            i = len(group)
            if all(x == 0 for k, x in enumerate(diff) if k != i) and 1.40e-8 < diff[i] < 1.60e-8:
                group.append(h["index"])
                continue
        if group:
            groups.append(group)
        base, group = h, []
    if group:
        groups.append(group)
    return groups


# ----------------------------------------------------------------------------- R1, R2

@pytest.mark.slow
@pytest.mark.parametrize("case", list(CASES))
def test_r1_r2_the_report_is_byte_identical_and_the_pool_runs_the_gradients(case):
    make, model = CASES[case]
    serial, text = report(make(), model)
    for workers in (1, 2, 4):
        r, got = report(make(), model, workers)
        assert got == text, (case, workers)
        assert r.unrecorded_runs == 0
        fd = sorted(i for g in gradient_points(r.history) for i in g)
        assert fd and set(fd) <= set(r.from_pool), (case, workers)
        assert 1 <= r.workers_started <= workers
    print(f"R1 {case}: {serial.evaluations} evaluations, {serial.status}; gradient points {len(fd)}, from the "
          f"pool {len(r.from_pool)}")


@pytest.mark.parametrize("method", ["COBYLA", "Nelder-Mead"])
def test_r1_methods_without_gradients_are_identical_and_start_no_worker(method):
    spec = (length_spec({"lower": "350 K"}, method=method, max_evaluations=30) if method == "COBYLA" else
            {"variables": copy.deepcopy(K_TARGET["variables"]), "objective": dict(K_TARGET["objective"]),
             "method": method, "max_evaluations": 30})
    model = SLAB if method == "COBYLA" else FLAT_SLAB
    _, text = report(copy.deepcopy(spec), model)
    r, got = report(copy.deepcopy(spec), model, 4)
    assert got == text and r.workers_started == 0 and r.from_pool == []


def _fail_at_second_gradient(monkeypatch, mode="raise"):
    """Names the second point of D3's second gradient (found in a serial run) for points_runners.fail_at."""
    serial = optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB))
    group = gradient_points(serial.history)[1]
    target = serial.history[group[1]]
    monkeypatch.setenv(points_runners.FAIL_AT, json.dumps([[PATHS[n], t] for n, t in target["texts"].items()]))
    monkeypatch.setenv(points_runners.FAIL_MODE, mode)
    return group, target["index"]


@pytest.mark.slow
def test_r1_a_run_that_fails_at_a_gradient_point_stops_as_the_serial_search(monkeypatch):
    group, failing = _fail_at_second_gradient(monkeypatch)
    with monkeypatch.context() as m:
        m.setattr(driver, "_run_point", points_runners.fail_at)
        serial, text = report(copy.deepcopy(D3), SLAB)
    assert serial.status == "run_failed" and serial.history[-1]["index"] == failing
    monkeypatch.setattr(points_module, "RUNNER", "points_runners:fail_at")
    for workers in (1, 2, 4):
        r, got = report(copy.deepcopy(D3), SLAB, workers)
        assert got == text
        assert r.unrecorded_runs == len(group) - group.index(failing) - 1        # the points after it
        print(f"R1 failure: workers {workers}: {r.unrecorded_runs} unrecorded run(s); {r.report().splitlines()[-1]}")


# ----------------------------------------------------------------------------- R3: multi-start

def multi(spec, count=4, seed=3):
    return {**copy.deepcopy(spec), "starts": {"count": count, "seed": seed}}


@pytest.mark.slow
@pytest.mark.parametrize("case", ["slab_lower_limit", "three_variables_at_bounds"])
def test_r3_multi_start_is_identical_for_any_number_of_workers(case):
    make, model = CASES[case]
    serial, text = report(multi(make()), model)
    for workers in (1, 2, 4):
        assert report(multi(make()), model, workers)[1] == text
    single = optimize(make(), model=copy.deepcopy(model))
    start0 = [{k: v for k, v in h.items() if k != "start"} for h in serial.history if h["start"] == 0]
    assert start0 == single.history
    assert set(single.as_dict()) == {"status", "message", "method", "goal", "evaluations", "optimum", "history",
                                     "scipy"}                                    # no starts key without starts
    sign = -1.0 if serial.goal == "maximize" else 1.0
    feasible = [h for h in serial.history if h["status"] == "ok" and h["feasible"]]
    best = min(feasible, key=lambda h: (sign * h["objective"], h["start"], h["index"]))
    assert (serial.optimum["start"], serial.optimum["index"]) == (best["start"], best["index"])
    assert serial.starts["budget"] == f"budget: 4 starts x {make()['max_evaluations']} = " \
                                      f"{4 * make()['max_evaluations']} runs"
    print(f"R3 {case}: optimum from start {serial.optimum['start']}; {serial.starts['budget']}")


@pytest.mark.slow
def test_r3_the_report_does_not_depend_on_the_order_the_starts_finish(monkeypatch):
    make, model = CASES["three_variables_at_bounds"]
    _, text = report(multi(make()), model)
    monkeypatch.setenv("SIMCASE_POINTS_TEST_STARTS", "4")
    monkeypatch.setattr(driver, "START_RUNNER", "points_runners:start_job_reversed")
    order = []
    real = points_module.WorkerPool.run

    def watched(self, points, max_nodes, finish):
        return real(self, points, max_nodes, lambda e: (order.append(e["index"]), finish(e)))
    monkeypatch.setattr(points_module.WorkerPool, "run", watched)
    assert report(multi(make()), model, 4)[1] == text
    print(f"R3 finishing order: {order}")
    assert order == [3, 2, 1, 0]


def test_the_report_does_not_depend_on_the_threads_of_blas_and_the_runs_keep_theirs(monkeypatch):
    """SLSQP's own small matrices rounded with the number of threads, so a serial search with more than one parted from a worker's in
    the last digits. The model's own runs still use the threads that are set."""
    from galerkin.core import blas_threads
    controls = blas_threads._controls()
    if controls is None:
        pytest.skip("this BLAS does not let its threads be set")
    get, put = controls
    spec = copy.deepcopy(D3)
    start = driver._starts(multi(spec), 3)[2][0]                                # start 1 of the multi-start above
    settings, seen, real, before, found = driver._settings(spec, SLAB), [], driver._run_point, get(), []
    monkeypatch.setattr(driver, "_run_point", lambda *a: seen.append(get()) or real(*a))
    try:
        for threads in (1, 4):
            put(threads)
            seen.clear()
            found.append(json.dumps(driver._search(copy.deepcopy(SLAB), settings, start)["history"]))
            assert set(seen) == {threads} and get() == threads
    finally:
        put(before)
    assert found[0] == found[1]


def test_r3_a_failing_start_ends_alone_and_the_others_finish(monkeypatch):
    spec = multi(length_spec({"lower": "350 K"}, method="SLSQP", max_evaluations=20), count=3, seed=5)
    starts = optimize(copy.deepcopy(spec), model=copy.deepcopy(SLAB)).starts["starts"]
    first_text = optimize({**copy.deepcopy(spec), "starts": {"count": 3, "seed": 5}},
                          model=copy.deepcopy(SLAB)).history
    failing = next(h for h in first_text if h["start"] == 1)                 # start 1's first run
    monkeypatch.setenv(points_runners.FAIL_AT, json.dumps([[PATHS["L"], failing["texts"]["L"]]]))
    with monkeypatch.context() as m:
        m.setattr(driver, "_run_point", points_runners.fail_at)
        serial, text = report(copy.deepcopy(spec), SLAB)
    monkeypatch.setattr(driver, "START_RUNNER", "points_runners:start_job_failing")
    parallel, got = report(copy.deepcopy(spec), SLAB, 3)
    assert got == text
    st = serial.starts["starts"]
    assert st[1]["status"] == "run_failed" and "this point fails" in st[1]["message"]
    assert [x["status"] for x in st][0] == starts[0]["status"] and st[2]["evaluations"] > 1
    assert serial.optimum is not None and serial.optimum["start"] != 1


def test_r3_every_start_failed_and_no_feasible_start(monkeypatch):
    spec = multi(length_spec({"lower": "350 K"}, method="SLSQP", max_evaluations=10), count=2, seed=1)
    monkeypatch.setattr(driver, "_run_point", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no run")))
    r = optimize(copy.deepcopy(spec), model=copy.deepcopy(SLAB))
    assert r.status == "run_failed" and r.message.startswith("start 0: evaluation 0 failed: RuntimeError: no run")
    assert r.optimum is None
    monkeypatch.undo()
    impossible = multi(length_spec({"upper": "200 K"}, method="SLSQP", max_evaluations=10), count=2, seed=1)
    r = optimize(impossible, model=copy.deepcopy(SLAB))
    assert (r.status, r.message, r.optimum) == ("infeasible", "no evaluated point of any start meets the "
                                                              "constraints", None)


def test_r3_the_seed_decides_the_starts():
    spec = length_spec({"lower": "350 K"}, method="SLSQP", max_evaluations=6)
    a = driver._starts(multi(spec, 4, 7), 1)
    assert a == driver._starts(multi(spec, 4, 7), 1) and a != driver._starts(multi(spec, 4, 8), 1)
    assert len(a[2]) == 3 and all(0 < x[0] < 1 for x in a[2])


def test_r3_a_tie_goes_to_the_lower_start():
    # every start ends at the same lower bound of L (an upper temperature limit), so the best objective ties
    spec = multi(length_spec({"upper": "350 K"}, method="SLSQP", max_evaluations=30), count=3, seed=2)
    r = optimize(spec, model=copy.deepcopy(SLAB))
    best = min(h["objective"] for h in r.history if h["status"] == "ok" and h["feasible"])
    tied = sorted({h["start"] for h in r.history if h["status"] == "ok" and h["feasible"] and h["objective"] == best})
    print(f"R3 tie: starts reaching the best objective {tied}; optimum start {r.optimum['start']}")
    assert r.optimum["start"] == tied[0]


# ----------------------------------------------------------------------------- R4, R5

def test_r4_one_pool_per_call_and_no_worker_left_after_any_ending(monkeypatch):
    r = optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB), workers=4)
    assert r.workers_started == 3 and no_worker_left()          # d = 3 points per gradient, started once
    r = optimize(dict(copy.deepcopy(D3), max_evaluations=7), model=copy.deepcopy(SLAB), workers=4)
    assert r.status == "not_converged" and no_worker_left()
    calls = {"n": 0}
    real = driver._scalar

    def interrupted(*a, **k):
        calls["n"] += 1
        if calls["n"] == 12:
            raise KeyboardInterrupt
        return real(*a, **k)
    monkeypatch.setattr(driver, "_scalar", interrupted)
    with pytest.raises(KeyboardInterrupt):
        optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB), workers=4)
    assert no_worker_left()


def test_r4_the_environment_ends_as_it_began():
    before = dict(os.environ)
    optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB), workers=2)
    assert dict(os.environ) == before


def test_r5_a_worker_that_ends_once_changes_nothing(tmp_path, monkeypatch):
    _, text = report(copy.deepcopy(D3), SLAB)
    monkeypatch.setenv(points_runners.COUNT_FILE, str(tmp_path / "count"))
    monkeypatch.setenv(points_runners.KILL_FILE, str(tmp_path / "kill"))
    monkeypatch.setenv(points_runners.KILL_AT, "2")
    monkeypatch.setattr(points_module, "RUNNER", "points_runners:counting")
    r, got = report(copy.deepcopy(D3), SLAB, 2)
    assert (tmp_path / "kill").exists() and got == text


@pytest.mark.slow
def test_r5_a_worker_that_ends_every_time_fails_the_point_as_a_raising_run(monkeypatch):
    _, failing = _fail_at_second_gradient(monkeypatch, mode="exit3")
    monkeypatch.setattr(points_module, "RUNNER", "points_runners:fail_at")
    r = optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB), workers=2)
    assert r.status == "run_failed" and r.history[-1]["index"] == failing
    assert r.history[-1]["error"] == "the worker process ended without a result 2 times (exit code 3)"
    assert no_worker_left()


# ----------------------------------------------------------------------------- R6, R7, R8

@pytest.mark.parametrize("workers", [0, -2, True, 1.5, "2"])
def test_r6_workers_that_is_not_a_positive_integer_is_refused(workers):
    with pytest.raises(OptimizationError, match="workers: must be a positive integer, or None"):
        optimize(copy.deepcopy(D3), model=copy.deepcopy(SLAB), workers=workers)


@pytest.mark.parametrize("starts, words", [
    ([4], "starts: must be an object"),
    ({"count": 0, "seed": 1}, "starts.count: must be an integer from 1 to 64"),
    ({"count": 65, "seed": 1}, "starts.count: must be an integer from 1 to 64"),
    ({"count": 2, "seed": -1}, "starts.seed: must be a non-negative integer"),
    ({"count": 2, "seed": True}, "starts.seed: must be a non-negative integer"),
    ({"count": 2, "seed": 1, "method": "lhs"}, "starts: has unknown keys ['method']"),
])
def test_r6_a_starts_block_the_driver_cannot_run_is_refused_before_any_run(starts, words, monkeypatch):
    monkeypatch.setattr(driver, "_run_point", lambda *a, **k: pytest.fail("a run started"))
    with pytest.raises(OptimizationError, match=words.replace("[", r"\[").replace("]", r"\]")):
        optimize({**copy.deepcopy(D3), "starts": starts}, model=copy.deepcopy(SLAB))


def test_r7_the_command_line_takes_workers(tmp_path):
    from test_uncertainty_documents import _cli
    (tmp_path / "slab.json").write_text(json.dumps(SLAB), encoding="utf-8")
    (tmp_path / "spec.json").write_text(json.dumps({"model": "slab.json", **D3}), encoding="utf-8")
    one = _cli("optimize", "spec.json", "-o", "one", cwd=tmp_path)
    two = _cli("optimize", "spec.json", "-o", "two", "--workers", "2", cwd=tmp_path)
    assert one.returncode == two.returncode == 0, two.stderr
    assert (tmp_path / "one" / "optimization.json").read_bytes() == (tmp_path / "two" / "optimization.json").read_bytes()
    multi_spec = {"model": "slab.json", **multi(D3, 2, 1)}
    (tmp_path / "multi.json").write_text(json.dumps(multi_spec), encoding="utf-8")
    m = _cli("optimize", "multi.json", "--workers", "2", cwd=tmp_path)
    assert m.stdout.splitlines()[0] == "budget: 2 starts x 60 = 120 runs"
    usage = _cli("optimize", "--help", cwd=tmp_path)
    assert "--workers" in usage.stdout


def test_r8_a_scipy_without_the_workers_option_warns_once_and_runs_serially(monkeypatch):
    _, text = report(copy.deepcopy(D3), SLAB)
    monkeypatch.setattr(driver, "_slsqp_takes_workers", lambda: False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r, got = report(copy.deepcopy(D3), SLAB, 4)
    ours = [w for w in caught if "workers option" in str(w.message)]
    assert len(ours) == 1 and "SciPy" in str(ours[0].message) and "one at a time" in str(ours[0].message)
    assert got == text and r.workers_started == 0
