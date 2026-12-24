# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady 3D heat with ``preconditioner="amg"``: smoothed-aggregation AMG from the optional PyAMG.

Preregistered criteria (fixed before results):

- (a) against the exact solution of the assembled system, the gates of the diagonal iteration:
  G1 max|T - T_exact| <= 1e-10 of the largest increment; G2 the max-norm nodal residual <= 1e-12 of
  the throughput; G3 relative_conservation_residual <= 1e-11; G4 each boundary group's heat rate
  within 1e-10 of the throughput of the direct solve's; accepted without the direct call.
- (b) determinism: two fresh processes with one BLAS/OpenMP thread give the same iteration and
  correction counts and bitwise the same temperature; the setup draws no random number (the global
  NumPy random state is unchanged by a solve).
- (e) without PyAMG, ``preconditioner="amg"`` raises an ImportError naming ``galerkin[amg]``, and the
  default path never imports PyAMG.
- the keyword is validated, and changes nothing at or below 10,000 free unknowns.
"""
import json
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

import galerkin._spd_solve as spd
from galerkin._amg import AMGUnavailableError
import galerkin.thermal3d as thermal3d
from galerkin.thermal3d import solve_steady_heat_3d

from test_thermal3d_iterative_solve import N, direct_solve, exact_temperature, problem

pyamg = pytest.importorskip("pyamg")


def _counted(monkeypatch):
    seen = {"direct": 0, "iterated": 0, "counts": {}}
    direct, iterate = thermal3d._solve_dirichlet, spd.iterate_dirichlet

    def direct_call(*args):
        seen["direct"] += 1
        return direct(*args)

    def iteration(K, f, dirichlet, *, correction_limit, counts=None, preconditioner="diagonal"):
        seen["iterated"] += 1
        seen["preconditioner"] = preconditioner
        return iterate(K, f, dirichlet, correction_limit=correction_limit, counts=seen["counts"],
                       preconditioner=preconditioner)
    monkeypatch.setattr(thermal3d, "_solve_dirichlet", direct_call)
    monkeypatch.setattr(spd, "iterate_dirichlet", iteration)
    return seen


def test_a_amg_above_the_threshold_meets_the_iteration_gates(monkeypatch):
    mesh, keywords, groups = problem(N + 1)
    exact = exact_temperature(mesh, keywords)
    reference = direct_solve(mesh, keywords)
    seen = _counted(monkeypatch)
    result = solve_steady_heat_3d(mesh, preconditioner="amg", **keywords)
    assert (seen["direct"], seen["iterated"], seen["preconditioner"]) == (0, 1, "amg")
    counts = seen["counts"]
    assert counts["preconditioner"] == "amg" and counts["levels"] >= 2
    increment = float(np.max(np.abs(exact - 300.0)))
    error = float(np.max(np.abs(result.temperature - exact))) / increment
    print("AMG-GATES", json.dumps({"error": error, **counts}))
    assert error <= 1e-10                                                                     # G1
    free = np.setdiff1d(np.arange(mesh.num_nodes), result.prescribed_node_ids)
    throughput = float(np.abs(result.generated_heat_rate).sum() + np.abs(result.reaction_heat_rate).sum())
    assert np.max(np.abs(result.residual_heat_rate[free])) <= 1e-12 * throughput                # G2
    assert result.relative_conservation_residual <= 1e-11                                     # G3
    for nodes in groups.values():                                                             # G4
        assert abs(float(result.reaction_heat_rate[nodes].sum())
                   - float(reference.reaction_heat_rate[nodes].sum())) <= 1e-10 * throughput


def test_amg_takes_fewer_iterations_than_the_diagonal_here(monkeypatch):
    """Recorded: the iteration and correction counts of both preconditioners on the same system."""
    mesh, keywords, _ = problem(N + 1)
    results = {}
    for name in ("diagonal", "amg"):
        seen = _counted(monkeypatch)
        solve_steady_heat_3d(mesh, preconditioner=name, **keywords)
        results[name] = dict(seen["counts"])
        monkeypatch.undo()
    print("ITERATIONS", json.dumps(results))
    assert results["amg"]["iterations"] < results["diagonal"]["iterations"]


def _child_env(**extra):
    """The child imports the same packages as this process (its sys.path), whatever is installed."""
    return dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), **extra)


def test_default_is_unchanged_bit_for_bit_and_never_imports_pyamg():
    code = textwrap.dedent("""
        import sys, numpy as np
        sys.path[:0] = [p for p in sys.argv[1:]]
        from test_thermal3d_iterative_solve import N, problem
        from galerkin.thermal3d import solve_steady_heat_3d
        mesh, keywords, _ = problem(N + 1)
        a = solve_steady_heat_3d(mesh, **keywords)
        b = solve_steady_heat_3d(mesh, preconditioner="diagonal", **keywords)
        assert a.temperature.tobytes() == b.temperature.tobytes()
        assert "pyamg" not in sys.modules, "the default path imported pyamg"
        print("ok")
    """)
    here = os.path.dirname(__file__)
    out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                         capture_output=True, text=True, env=_child_env(), timeout=600)
    assert out.returncode == 0 and out.stdout.strip().endswith("ok"), out.stderr[-2000:]


@pytest.mark.parametrize("value", ["AMG", "jacobi", None, 1])
def test_the_keyword_is_validated(value):
    mesh, keywords, _ = problem(N + 1)
    with pytest.raises(ValueError, match='"diagonal" or "amg"'):
        solve_steady_heat_3d(mesh, preconditioner=value, **keywords)


def test_at_or_below_the_threshold_amg_changes_nothing():
    mesh, keywords, _ = problem(N)
    a = solve_steady_heat_3d(mesh, **keywords)
    b = solve_steady_heat_3d(mesh, preconditioner="amg", **keywords)
    assert a.temperature.tobytes() == b.temperature.tobytes()


def test_e_without_pyamg_the_error_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "pyamg", None)          # import pyamg raises ImportError
    mesh, keywords, _ = problem(N + 1)
    with pytest.raises(AMGUnavailableError, match=r'^preconditioner="amg" needs PyAMG.*galerkin\[amg\]'):
        solve_steady_heat_3d(mesh, preconditioner="amg", **keywords)


def test_b_the_setup_draws_no_random_number():
    mesh, keywords, _ = problem(N + 1)
    before = np.random.get_state()
    solve_steady_heat_3d(mesh, preconditioner="amg", **keywords)
    after = np.random.get_state()
    assert before[0] == after[0] and np.array_equal(before[1], after[1]) and before[2:] == after[2:]


def test_b_two_fresh_single_thread_processes_agree_bitwise():
    code = textwrap.dedent("""
        import sys, hashlib, json
        sys.path[:0] = [p for p in sys.argv[1:]]
        import galerkin._spd_solve as spd
        from test_thermal3d_iterative_solve import N, problem
        from galerkin.thermal3d import solve_steady_heat_3d
        counts = {}
        original = spd.iterate_dirichlet
        def spy(*a, **k):
            k["counts"] = counts
            return original(*a, **k)
        spd.iterate_dirichlet = spy
        mesh, keywords, _ = problem(N + 1)
        r = solve_steady_heat_3d(mesh, preconditioner="amg", **keywords)
        print(json.dumps({"sha": hashlib.sha256(r.temperature.tobytes()).hexdigest(),
                          "iterations": counts["iterations"], "corrections": counts["corrections"]}))
    """)
    here = os.path.dirname(__file__)
    env = _child_env(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []
    for _ in range(2):
        out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                             capture_output=True, text=True, env=env, timeout=600)
        assert out.returncode == 0, out.stderr[-2000:]
        runs.append(json.loads(out.stdout.strip().splitlines()[-1]))
    print("DETERMINISM", json.dumps(runs))
    assert runs[0] == runs[1]


def _live_conductivity(monkeypatch, keywords):
    """Make the conductivity read as live and hand the live entry's NumPy solve straight back."""
    marker = keywords["thermal_conductivity"]
    monkeypatch.setattr(thermal3d, "_live_leaves", lambda value: ["live"] if value is marker else [])
    monkeypatch.setattr(thermal3d, "_solve_live", lambda mesh, *, solve, **data: solve(mesh, **data))


@pytest.mark.parametrize("value", ["diagonal", "amg"])
def test_the_live_dispatch_passes_the_keyword_on(monkeypatch, value):
    # JAX or PyTorch data reach the NumPy solve through galerkin._thermal3d_live; the keyword goes with them
    mesh, keywords, _ = problem(N + 1)
    _live_conductivity(monkeypatch, keywords)
    seen = {}
    monkeypatch.setattr(thermal3d, "_solve_steady_heat_3d", lambda mesh, **inputs: seen.update(inputs) or "solved")
    assert solve_steady_heat_3d(mesh, preconditioner=value, **keywords) == "solved"
    assert seen["preconditioner"] == value and seen["iterate"] is True


def test_the_live_dispatch_validates_the_keyword(monkeypatch):
    mesh, keywords, _ = problem(N + 1)
    _live_conductivity(monkeypatch, keywords)
    with pytest.raises(ValueError, match='"diagonal" or "amg"'):
        solve_steady_heat_3d(mesh, preconditioner="jacobi", **keywords)
