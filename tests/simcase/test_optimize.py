# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Design optimization (simcase.optimize): closed-form optima, reproducibility, refusals and failures.

The validation cases:

* a heat slab whose version 1 geometry has ``xmax = L`` (k = 50 W/(m K), 300 K on the left,
  1e5 W/m^2 inward on the right), where P1 is exact, so T_max = 300 K + qL/k holds to rounding:
  minimizing L under T_max <= 350 K ends at the lower bound (T_max grows with L); minimizing L
  under T_max >= 350 K and maximizing L under T_max <= 350 K both give L = k (50 K) / q = 25 mm;
* the same slab with fixed L = 10 mm and a conductivity variable whose target T_max = 330 K gives
  k = qL / (30 K) = 33.33 W/(m K);
* a plane-stress cantilever (L = 100 mm, E = 200 GPa, nu = 0.3, top traction -1e5 Pa) whose
  thickness is minimized under a 0.6 mm deflection limit: within 1 % of Euler-Bernoulli's
  (3 p L^4 / (2 E delta))^(1/3) = 5 mm, and within 1e-3 of Brent's root of the same finite-element
  model's deflection.
"""

from __future__ import annotations

import copy
import functools
import json
import os
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

import simcase.optimization as driver
from simcase import DocumentError, OptimizationError, OptimizationResult, optimize, registry, sweep_point

SLAB = {
    "openphysics": "0.3", "name": "slab",
    "geometry": {"version": 1, "parameters": {"L": {"value": "10 mm"}}, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": "L", "ymin": 0, "ymax": 5},
        "background": {"material": "steel"}}}},
    "materials": {"steel": {"thermal_conductivity": "50 W/(m K)"}},
    "physics": {"heat1": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K"},
                          "inward_heat_flux": {"right": "1e5 W/m^2"}}},
    "mesh": {"element_size": "1 mm"},
}
FLAT_SLAB = {
    "openphysics": "0.3", "name": "slab",
    "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 5}},
    "materials": {},
    "physics": {"heat1": {"type": "thermal.steady2d", "thermal_conductivity": "50 W/(m K)",
                          "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"right": "1e5 W/m^2"}}},
    "mesh": {"subdivision_count": [10, 2]},
}
BEAM = {
    "openphysics": "0.3", "name": "cantilever",
    "geometry": {"version": 1, "parameters": {"thk": {"value": "5 mm"}}, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None,
        "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": "thk"}, "background": {"material": "steel"}}}},
    "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
    "physics": {"beam": {"type": "mechanics.elasticity2d", "plane": "stress",
                         "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                         "traction": {"top": ["0 Pa", "-1e5 Pa"]}}},
    "mesh": {"element_size": "0.5 mm"},
}
L_VAR = {"name": "L", "path": "geometry.parameters.L.value", "lower": "1 mm", "upper": "50 mm", "start": "10 mm"}
L_STAR = 0.025                                    # k (350 K - 300 K) / q, in m
K_STAR = 1e5 * 0.01 / 30                          # q L / (330 K - 300 K), in W/(m K)
H_EB = (3 * 1e5 * 0.1 ** 4 / (2 * 200e9 * 0.6e-3)) ** (1 / 3)      # Euler-Bernoulli, m


def length_spec(constraint: dict, goal="minimize", method="COBYLA", variable=None, **extra) -> dict:
    return {"variables": [dict(variable or L_VAR)], "objective": {"variable": "L", "goal": goal},
            "constraints": [{"result": "maximum_temperature", **constraint}], "method": method, **extra}


BEAM_SPEC = {"variables": [{"name": "thk", "path": "geometry.parameters.thk.value", "lower": "2 mm",
                            "upper": "10 mm", "start": "8 mm"}],
             "objective": {"variable": "thk"},
             "constraints": [{"result": "balance.maximum_displacement", "upper": "0.6 mm"}],
             "max_evaluations": 80}


def bits(result: OptimizationResult) -> list:
    """Every number of the history as float hex, and every text, in order."""
    out = []
    for h in result.history:
        out.append((h["index"], h["status"], tuple(float(x).hex() for x in h["scaled"]),
                    tuple((k, float(v).hex()) for k, v in h["variables"].items()), tuple(h["texts"].items()),
                    None if h["objective"] is None else float(h["objective"]).hex(),
                    tuple((k, float(v).hex()) for k, v in h["constraints"].items())))
    return out


@pytest.fixture
def runs(monkeypatch):
    """Counts the runs the driver starts."""
    count = {"n": 0}
    real = driver._run_point

    def counted(point, *args):
        count["n"] += 1
        return real(point, *args)
    monkeypatch.setattr(driver, "_run_point", counted)
    return count


# -- the exact slab ---------------------------------------------------------------------------------

@pytest.mark.parametrize("method", ["COBYLA", "SLSQP"])
def test_minimizing_length_under_an_upper_temperature_limit_ends_at_the_lower_bound(method):
    result = optimize(length_spec({"upper": "350 K"}, method=method, max_evaluations=60), model=SLAB)
    assert result.status == "converged", result.message
    assert abs(result.optimum["variables"]["L"] / 0.001 - 1) <= 1e-4
    assert result.optimum["constraints"]["constraints[0]"] <= 350 + 1e-6
    assert result.evaluations <= 60


@pytest.mark.parametrize("method", ["COBYLA", "SLSQP"])
def test_minimizing_length_under_a_lower_temperature_limit_gives_the_closed_form(method):
    result = optimize(length_spec({"lower": "350 K"}, method=method, max_evaluations=60), model=SLAB)
    assert result.status == "converged", result.message
    assert abs(result.optimum["variables"]["L"] / L_STAR - 1) <= 1e-4
    assert result.optimum["constraints"]["constraints[0]"] >= 350 - 1e-6
    assert result.optimum["texts"]["L"].endswith(" mm")


def test_maximizing_length_under_an_upper_temperature_limit_gives_the_closed_form():
    result = optimize(length_spec({"upper": "350 K"}, goal="maximize", max_evaluations=60), model=SLAB)
    assert result.status == "converged" and result.goal == "maximize"
    assert abs(result.optimum["variables"]["L"] / L_STAR - 1) <= 1e-4
    assert result.optimum["constraints"]["constraints[0]"] <= 350 + 1e-6


@pytest.mark.parametrize("method", ["Nelder-Mead", "COBYLA"])
def test_a_conductivity_target_gives_the_closed_form(method):
    spec = {"variables": [{"name": "k", "path": "physics.heat1.thermal_conductivity", "lower": "10 W/(m K)",
                           "upper": "200 W/(m K)", "start": "50 W/(m K)"}],
            "objective": {"result": "maximum_temperature", "target": "330 K"}, "method": method}
    result = optimize(spec, model=FLAT_SLAB)
    assert result.status == "converged", result.message
    assert abs(result.optimum["variables"]["k"] / K_STAR - 1) <= 1e-4
    assert abs(result.optimum["objective"] - 330) <= 330 * 1e-4


# -- the cantilever --------------------------------------------------------------------------------

def _deflection(thickness_m: float) -> float:
    text = f"{thickness_m * 1e3!r} mm"
    summary = driver._run_point(sweep_point(BEAM, "geometry.parameters.thk.value", text))
    return summary["balance"]["maximum_displacement"]["value"]


@functools.lru_cache(maxsize=None)
def cantilever():
    """The cantilever's optimization, run once for its closed form and as the first of the two reruns below."""
    return optimize(BEAM_SPEC, model=BEAM)


def test_the_cantilever_thickness_at_a_deflection_limit():
    result = cantilever()
    assert result.status == "converged", result.message
    assert result.evaluations <= 80
    thickness = result.optimum["variables"]["thk"]
    assert abs(thickness / H_EB - 1) <= 1e-2                                 # beam theory: model tolerance
    root = brentq(lambda h: _deflection(h) - 0.6e-3, 4.9e-3, 5.1e-3, xtol=1e-9)
    assert abs(thickness / root - 1) <= 1e-3                                 # the same discrete model
    assert result.optimum["constraints"]["constraints[0]"] <= 0.6e-3 * (1 + 1e-6)


# -- mm against m, and reproducibility -------------------------------------------------------------

@pytest.mark.parametrize("constraint", [{"upper": "350 K"}, {"lower": "350 K"}])
def test_bounds_in_m_give_the_same_history_bit_for_bit(constraint):
    in_mm = optimize(length_spec(constraint, max_evaluations=60), model=SLAB)
    in_m = optimize(length_spec(constraint, max_evaluations=60, variable={
        **L_VAR, "lower": "0.001 m", "upper": "0.05 m", "start": "0.01 m"}), model=SLAB)
    strip = [(b[0], b[1], b[2], b[3], b[5], b[6]) for b in bits(in_mm)]        # texts differ by unit only
    assert strip == [(b[0], b[1], b[2], b[3], b[5], b[6]) for b in bits(in_m)]
    assert in_mm.evaluations == in_m.evaluations and in_mm.status == in_m.status


_FRESH = """
import json, sys
sys.path[:0] = [sys.argv[1]]
import test_optimize as t
from simcase import optimize
which = sys.argv[2]
result = optimize(t.length_spec({"upper": "350 K"}, max_evaluations=60), model=t.SLAB) if which == "slab" \\
    else optimize(t.BEAM_SPEC, model=t.BEAM)
print(json.dumps(t.bits(result)))
"""


@pytest.mark.parametrize("which", ["slab", "beam"])
def test_a_rerun_and_a_fresh_process_give_the_same_history_bits(which, tmp_path):
    def once():
        if which == "slab":
            return optimize(length_spec({"upper": "350 K"}, max_evaluations=60), model=SLAB)
        return optimize(BEAM_SPEC, model=BEAM)
    first, second = bits(once() if which == "slab" else cantilever()), bits(once())
    assert first == second
    child = subprocess.run([sys.executable, "-c", _FRESH, str(Path(__file__).parent), which], capture_output=True,
                           text=True, encoding="utf-8", cwd=tmp_path, timeout=900)
    assert child.returncode == 0, child.stderr
    assert json.loads(json.dumps(first)) == json.loads(child.stdout)


def test_the_driver_uses_no_randomness():
    state, py_state = np.random.get_state(), random.getstate()
    optimize(length_spec({"lower": "350 K"}, method="SLSQP", max_evaluations=60), model=SLAB)
    after = np.random.get_state()
    assert state[0] == after[0] and np.array_equal(state[1], after[1]) and state[2:] == after[2:]
    assert random.getstate() == py_state


# -- refusals before any run -----------------------------------------------------------------------

REFUSED = {
    "missing upper": (length_spec({"upper": "350 K"}, variable={k: v for k, v in L_VAR.items() if k != "upper"}),
                      "variables[0].upper: is missing"),
    "infinite upper": (length_spec({"upper": "350 K"}, variable={**L_VAR, "upper": "inf mm"}), "variables[0].upper"),
    "unit of another quantity": (length_spec({"upper": "350 K"}, variable={**L_VAR, "lower": "1 K", "upper": "5 K",
                                                                            "start": "2 K"}), "E-UNIT-DIMENSION"),
    "two units": (length_spec({"upper": "350 K"}, variable={**L_VAR, "upper": "0.05 m"}), "write both bounds in one"),
    "lower above upper": (length_spec({"upper": "350 K"}, variable={**L_VAR, "lower": "60 mm"}), "must be below"),
    "start out of bounds": (length_spec({"upper": "350 K"}, variable={**L_VAR, "start": "60 mm"}), "is outside"),
    "unknown method": (length_spec({"upper": "350 K"}, method="BFGS"), "'BFGS' is not one of"),
    "Nelder-Mead with a constraint": (length_spec({"upper": "350 K"}, method="Nelder-Mead"), "takes no constraints"),
    "flat domain path": (length_spec({"upper": "350 K"}, variable={**L_VAR, "path": "geometry.components.c.domain.xmax"}),
                         "is not a value that can be swept"),
    "path that names nothing": (length_spec({"upper": "350 K"}, variable={**L_VAR, "path": "physics.nope.k"}),
                                "names nothing"),
    "objective of no variable": ({**length_spec({"upper": "350 K"}), "objective": {"variable": "W"}}, "is not one of"),
    "duplicate variable": ({**length_spec({"upper": "350 K"}), "variables": [L_VAR, L_VAR]}, "repeats"),
    "one geometry parameter as two variables": (
        {**length_spec({"upper": "350 K"}), "variables": [L_VAR, {**L_VAR, "name": "M"}]},
        "variables[1].path: variable 'M' and variable 'L' name the same value of the model"),
    "one physics value as two variables, written in two ways": (
        {**length_spec({"upper": "350 K"}), "variables": [L_VAR, *(
            {"name": n, "path": p, "lower": "290 K", "upper": "310 K"} for n, p in (
                ("a", "physics.heat1.prescribed_temperature.left"), ("b", 'physics.heat1["prescribed_temperature"].left')))]},
        "variables[2].path: variable 'b' and variable 'a' name the same value of the model"),
    "unknown spec key": ({**length_spec({"upper": "350 K"}), "seed": 1}, "unknown keys ['seed']"),
    "zero budget": (length_spec({"upper": "350 K"}, max_evaluations=0), "max_evaluations"),
}


@pytest.mark.parametrize("name", sorted(REFUSED))
def test_a_spec_the_driver_cannot_run_is_refused_before_any_run(name, runs):
    spec, words = REFUSED[name]
    with pytest.raises(OptimizationError) as caught:
        optimize(copy.deepcopy(spec), model=SLAB)
    assert words in str(caught.value)
    assert isinstance(caught.value, DocumentError)
    assert runs["n"] == 0


@pytest.mark.parametrize("path,words", [("mesh", "is not one scalar value"),
                                        ("field_shapes.temperature", "is not one scalar value"),
                                        ("maximum_temperatur", "is not in the run's summary.json")])
def test_a_result_path_that_is_no_scalar_is_refused_at_the_first_run(path, words, runs):
    spec = {"variables": [L_VAR], "objective": {"result": path}}
    with pytest.raises(OptimizationError, match=words):
        optimize(spec, model=SLAB)
    assert runs["n"] == 1


def test_a_constraint_in_another_unit_is_refused_at_the_first_run(runs):
    with pytest.raises(OptimizationError, match="is not a quantity in 'K'"):
        optimize(length_spec({"upper": "350 Pa"}), model=SLAB)
    assert runs["n"] == 1


# -- failing runs and an exhausted budget ----------------------------------------------------------

def test_a_design_point_the_reader_refuses_stops_with_run_failed():
    spec = length_spec({"lower": "350 K"}, variable={**L_VAR, "lower": "-20 mm"})
    spec["objective"] = {"variable": "L", "goal": "minimize"}
    spec["constraints"] = []
    result = optimize(spec, model=SLAB)
    assert result.status == "run_failed"
    failed = [h for h in result.history if h["status"] == "failed"]
    assert len(failed) == 1 and failed[0] is result.history[-1]
    assert failed[0]["error"].startswith(("DocumentError", "GeometryError", "ValueError"))
    assert f"evaluation {failed[0]['index']} failed" in result.message
    assert float(failed[0]["texts"]["L"].split()[0]) <= 0
    assert "failed:" in result.report()


@pytest.fixture
def failing_kind(monkeypatch):
    """A test-only kind whose run raises RuntimeError above 400 K and otherwise saves its temperature."""
    registry.kinds()                                    # the providers load first
    monkeypatch.setattr(registry, "_KINDS", dict(registry._KINDS))

    class Result:
        def __init__(self, t):
            self.t = t

        def save(self, out):
            out = Path(out)
            out.mkdir(parents=True, exist_ok=True)
            (out / "summary.json").write_text(json.dumps({"temperature": {"value": self.t, "unit": "K"}}),
                                              encoding="utf-8")

    def run(doc, verbose=True):
        t = next(iter(doc.si["physics"].values()))["temperature"]
        if t > 400:
            raise RuntimeError(f"the test solver diverged at {t} K")
        return Result(t)

    slots = ({"pattern": "physics.*{test.fails}.type", "kind": "enum", "values": ["test.fails"], "required": True},
             {"pattern": "physics.*{test.fails}.temperature", "kind": "quantity", "quantity": "temperature",
              "forms": ["BC"]},
             {"pattern": "study", "kind": "override", "default": {"type": "single"},
              "default_reason": "structural default of test.fails"})
    registry.register(registry.PhysicsKind(
        name="test.fails", types=frozenset({"test.fails"}), precedence=90, validate=lambda doc: None, run=run,
        summary=lambda doc: "test.fails", result_types=(Result,), slots=slots))
    return {"openphysics": "0.3", "geometry": {"length_unit": "m", "depth": None,
                                                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
            "physics": {"p": {"type": "test.fails", "temperature": "300 K"}}}


def test_a_runner_that_raises_stops_with_run_failed(failing_kind):
    spec = {"variables": [{"name": "T", "path": "physics.p.temperature", "lower": "300 K", "upper": "500 K",
                           "start": "300 K"}], "objective": {"result": "temperature", "goal": "maximize"}}
    result = optimize(spec, model=failing_kind)
    assert result.status == "run_failed"
    assert result.history[-1]["error"].startswith("RuntimeError: the test solver diverged at")
    assert [h["status"] for h in result.history[:-1]] == ["ok"] * (result.evaluations - 1)
    assert result.optimum is not None and result.optimum["variables"]["T"] <= 400


def test_a_spent_budget_is_not_converged_with_the_best_point_so_far():
    result = optimize(length_spec({"lower": "350 K"}, max_evaluations=3), model=SLAB)
    assert result.status == "not_converged" and result.evaluations == 3
    assert "budget of 3 runs" in result.message
    feasible = [h for h in result.history if h["feasible"]]
    if feasible:
        assert result.optimum["index"] == min(feasible, key=lambda h: h["objective"])["index"]
    else:
        assert result.optimum is None


def test_scipy_reporting_no_success_is_not_converged(monkeypatch):
    from scipy import optimize as scipy_optimize
    real = scipy_optimize.minimize

    def unsuccessful(*args, **kwargs):
        found = real(*args, **kwargs)
        found.success, found.message, found.status = False, "Positive directional derivative for linesearch", 8
        return found
    monkeypatch.setattr(scipy_optimize, "minimize", unsuccessful)
    result = optimize(length_spec({"lower": "350 K"}, method="SLSQP"), model=SLAB)
    assert result.status == "not_converged"
    assert result.message == "scipy SLSQP: Positive directional derivative for linesearch"


# -- the command line, saving, and the MCP tool ----------------------------------------------------

def _workspace(tmp_path, spec, model=SLAB, name="spec.json"):
    (tmp_path / "slab.json").write_text(json.dumps(model), encoding="utf-8")
    (tmp_path / name).write_text(json.dumps({"model": "slab.json", **spec}), encoding="utf-8")
    return tmp_path / name


def _cli(cwd, *argv):
    return subprocess.run([sys.executable, "-X", "utf8", "-P", "-m", "simcase", *argv], capture_output=True,
                          text=True, encoding="utf-8", cwd=cwd, timeout=900)


def test_the_command_line_gives_the_python_result(tmp_path):
    spec = length_spec({"lower": "350 K"}, max_evaluations=60)
    path = _workspace(tmp_path, spec)
    python = optimize(path)
    as_json = _cli(tmp_path, "optimize", "--json", "spec.json", "-o", "out")
    assert as_json.returncode == 0, as_json.stderr
    printed = json.loads(as_json.stdout)
    assert printed == json.loads(json.dumps(python.as_dict()))
    saved = json.loads((tmp_path / "out" / "optimization.json").read_text(encoding="utf-8"))
    assert saved == printed
    model = json.loads((tmp_path / "out" / "model.json").read_text(encoding="utf-8"))
    assert model["geometry"]["parameters"]["L"]["value"] == python.optimum["texts"]["L"]
    text = _cli(tmp_path, "optimize", "spec.json")
    assert text.returncode == 0 and text.stdout == python.report() + "\n"
    assert text.stdout.startswith(f"optimization converged after {python.evaluations} evaluation(s) (COBYLA, minimize)")


def test_the_command_line_exit_codes(tmp_path):
    _workspace(tmp_path, length_spec({"lower": "350 K"}, max_evaluations=2), name="budget.json")
    _workspace(tmp_path, length_spec({"upper": "350 K"}, method="BFGS"), name="refused.json")
    budget, refused = _cli(tmp_path, "optimize", "budget.json"), _cli(tmp_path, "optimize", "refused.json")
    assert budget.returncode == 1 and "optimization not_converged after 2 evaluation(s)" in budget.stdout
    assert refused.returncode == 2 and refused.stderr.startswith("error: method: 'BFGS' is not one of")


def test_the_mcp_tool_refuses_a_spec_whose_model_leaves_the_root(tmp_path):
    from simcase.mcp_server import Workspace
    root = tmp_path / "root"
    root.mkdir()
    (tmp_path / "slab.json").write_text(json.dumps(SLAB), encoding="utf-8")
    (root / "escape.json").write_text(json.dumps({"model": "../slab.json", **length_spec({"upper": "350 K"})}),
                                      encoding="utf-8")
    (root / "absolute.json").write_text(json.dumps({"model": str(tmp_path / "slab.json"),
                                                    **length_spec({"upper": "350 K"})}), encoding="utf-8")
    server = Workspace(root)
    escape = server.call("simcase_optimize", {"spec": "escape.json"})
    assert escape.refusal and "outside the workspace root" in escape.refusal and escape.pid is None
    absolute = server.call("simcase_optimize", {"spec": "absolute.json"})
    assert absolute.refusal and "must be relative to the spec" in absolute.refusal and absolute.pid is None
    outside = server.call("simcase_optimize", {"spec": "../slab.json"})
    assert outside.refusal and "outside the workspace root" in outside.refusal


def test_the_public_names():
    import simcase
    assert {"optimize", "OptimizationResult", "OptimizationError"} <= set(simcase.__all__)
    assert optimize is driver.optimize and simcase.optimize is driver.optimize
    assert driver.METHODS == ("COBYLA", "SLSQP", "Nelder-Mead")


# -- the node limit of a design point (follow-up registration, item 2) -------------------------------

TINY_L = dict(L_VAR, lower="1e-6 mm", start="1e-6 mm")
K_SPEC_FOR_LIMITS = {"variables": [{"name": "k", "path": "physics.heat1.thermal_conductivity",
                                    "lower": "10 W/(m K)", "upper": "200 W/(m K)", "start": "50 W/(m K)"}],
                     "objective": {"result": "maximum_temperature", "target": "330 K"}, "max_evaluations": 2}
O1_CHILD = """
import json, sys, time
sys.path[:0] = sys.argv[1:]
import test_optimize as t
from simcase import optimize
start = time.perf_counter()
result = optimize(t.length_spec({"upper": "350 K"}, variable=t.TINY_L), model=t.SLAB)
print(json.dumps({"status": result.status, "history": result.history, "wall": time.perf_counter() - start}))
"""


@pytest.mark.slow
def test_o1_a_vanishing_width_is_refused_by_the_node_limit():
    """O1: a 1e-6 mm wide slab with 1 mm elements would need far more boundary vertices than the default node
    limit, which ends that point with MeshLimitError within 120 s. It took 23 to 137 s while meshine filled the limit
    round by round, and a fraction of a second since meshine refuses a region too narrow for it at once. A child process
    with a 300 s timeout turns a regression into a failure instead of a hang."""
    here = str(Path(__file__).resolve().parent)
    child = subprocess.run([sys.executable, "-c", O1_CHILD, here, *sys.path], capture_output=True, text=True,
                           timeout=300, check=False)
    assert child.returncode == 0, child.stderr[-2000:]
    out = json.loads(child.stdout.strip().splitlines()[-1])
    assert out["status"] == "run_failed"
    assert len(out["history"]) == 1
    assert "MeshLimitError" in out["history"][0]["error"]
    assert f"max_nodes={driver.MAX_NODES}" in out["history"][0]["error"]
    assert out["wall"] <= 120


@pytest.mark.parametrize("value", [0, -5, 2.0, True, "50000"])
def test_o3_max_nodes_is_checked_before_any_run(value, runs):
    with pytest.raises(OptimizationError, match="max_nodes"):
        optimize(length_spec({"upper": "350 K"}, max_nodes=value), model=SLAB)
    assert runs["n"] == 0


def test_o3_the_limit_reaches_region_models_only(monkeypatch):
    seen = []
    from simcase import runner
    real = runner.run

    def spy(doc, *args, **kwargs):
        seen.append(kwargs.get("max_nodes"))
        return real(doc, *args, **kwargs)
    monkeypatch.setattr("simcase.run", spy)
    optimize(length_spec({"upper": "350 K"}, max_evaluations=2), model=SLAB)
    optimize(length_spec({"upper": "350 K"}, max_evaluations=2, max_nodes=None), model=SLAB)
    optimize(length_spec({"upper": "350 K"}, max_evaluations=2, max_nodes=1234), model=SLAB)
    optimize(K_SPEC_FOR_LIMITS, model=FLAT_SLAB)
    assert seen[:2] == [driver.MAX_NODES] * 2
    assert seen[2:4] == [None, None]
    assert seen[4:6] == [1234, 1234]
    assert set(seen[6:]) == {None}


# -- names that hold dots: a boundary such as ``via.z1`` in a variable's path and in a result's path

WIRE = {
    "openphysics": "0.3", "name": "wire",
    "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": -2, "xmax": 2, "ymin": -2, "ymax": 2, "zmin": 0, "zmax": 10},
        "background": {"material": None},
        "features": [{"name": "core", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 10,
                      "material": "copper"}]}}},
    "materials": {"copper": {"electrical_conductivity": "50 MS/m", "thermal_conductivity": "400 W/(m K)"}},
    "physics": {"j": {"type": "joule.steady3d",
                      "prescribed_electric_potential": {"core.bottom": "0 V", "core.top": "1 mV"},
                      "prescribed_temperature": {"core.bottom": "300 K"}}},
    "mesh": {"element_size": "1 mm"},
}


@pytest.mark.parametrize("path", ["physics.j.prescribed_electric_potential.core.top",
                                  'physics.j.prescribed_electric_potential["core.top"]'])
def test_a_boundary_name_with_dots_is_a_variable_and_a_result(path, monkeypatch):
    """The voltage that drives 7.5 A through a wire of 0.2 mOhm, 1.5 mV: ``core.top`` in both paths. The run is a
    stand-in that applies Ohm's law to the document it is given (a 3D run needs meshloom)."""
    def ohm(point, *_args, **_kw):
        volts = float(point["physics"]["j"]["prescribed_electric_potential"]["core.top"].split()[0]) * 1e-3
        return {"balance": {"inward_current": {"core.top": {"value": volts / 2e-4, "unit": "A"}}}}

    monkeypatch.setattr(driver, "_run_point", ohm)
    spec = {"variables": [{"name": "V", "path": path, "lower": "0.5 mV", "upper": "3 mV"}],
            "objective": {"result": "balance.inward_current.core.top", "target": "7.5 A"}, "max_evaluations": 60}
    result = optimize(spec, model=copy.deepcopy(WIRE))
    assert result.status == "converged"
    assert abs(float(result.optimum["texts"]["V"].split()[0]) - 1.5) < 1e-2


def test_a_result_path_takes_names_with_dots():
    summary = {"a": {"via.z1": {"value": 2.0, "unit": "A"}, "via": {"x": {"value": 3.0, "unit": "A"}}}, "n": 4}
    assert driver._scalar(summary, "a.via.z1", "w") == (2.0, "A")
    assert driver._scalar(summary, "a.via.x", "w") == (3.0, "A")
    assert driver._scalar(summary, "n", "w") == (4.0, "1")
    for path in ("a.via.z2", "a.via.z1.more", "b", "n.x"):
        with pytest.raises(OptimizationError, match="is not in the run's summary.json"):
            driver._scalar(summary, path, "w")
