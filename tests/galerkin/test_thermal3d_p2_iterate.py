# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) steady 3D heat with ``preconditioner``: the P1 iteration above 10,000 free dofs.

``galerkin._thermal3d_p2.solve_steady_heat(..., preconditioner=None)`` (the default) keeps the direct
solve at every size. "diagonal" or "amg" solve a system of more than 10,000 free dofs by
``galerkin._spd_solve.iterate_dirichlet``, accepted by a correction of at most 1e-10 of the largest
unknown; a result that is not accepted, or that the residual or balance check refuses, goes to the
direct solve.

Preregistered criteria (fixed before results), checked here at the CI size (the harmonic field of
test_thermal3d_p2_order.py on the 12 x 12 x 12 Kuhn mesh: 12,167 free dofs); the ladder is measured
separately:

- (a) against the exact solution of the assembled system: G1 max|T - T_exact| <= 1e-10 of the largest
  increment; G2 the max-norm free residual <= 1e-12 of the throughput; G3 balance_error <= 1e-11;
  G4 the reaction sums over z0's and z1's dofs within 1e-10 of the throughput of the direct solve's;
  (a') accepted without a direct call;
- (b) two fresh single-thread processes give the same bytes and counts with "amg";
- (c) the keyword omitted gives the bytes of None, and the default never imports pyamg;
- (e) other values raise ValueError; "amg" without PyAMG raises an ImportError naming galerkin[amg];
  refusals keep their exception and words with every value; at or below 10,000 free dofs the keyword
  changes nothing, bit for bit.
"""
import json
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

import galerkin._spd_solve as spd
import galerkin._thermal3d_p2 as p2
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

from test_thermal3d_iterative_solve import exact_solution
from test_thermal3d_p2_order import exact

N_CI = 12                      # (2 n - 1)^3 = 12,167 free dofs, above the threshold
N_BELOW = 11                   # 9,261 free dofs


def harmonic(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    space = QuadraticMesh3D(mesh)
    dofs = np.unique(space.lift_faces(mesh.boundary_faces()))
    prescribed = {int(d): float(v) for d, v in zip(dofs, exact(space.nodes[dofs]))}
    return mesh, space, {"thermal_conductivity": 1.0, "prescribed_temperature": prescribed}


def _spied(monkeypatch, record_systems=False):
    seen = {"direct": 0, "iterated": 0, "counts": [], "systems": []}
    direct, iterate = p2._solve_dirichlet, spd.iterate_dirichlet

    def direct_call(*args):
        seen["direct"] += 1
        return direct(*args)

    def iteration(K, f, dirichlet, *, correction_limit, counts=None, preconditioner="diagonal"):
        seen["iterated"] += 1
        counts = {}
        if record_systems:
            seen["systems"].append((K.copy(), f.copy(), dict(dirichlet)))
        V = iterate(K, f, dirichlet, correction_limit=correction_limit, counts=counts, preconditioner=preconditioner)
        seen["counts"].append(counts)
        seen["returned"] = None if V is None else V.copy()
        return V
    monkeypatch.setattr(p2, "_solve_dirichlet", direct_call)
    monkeypatch.setattr(spd, "iterate_dirichlet", iteration)
    return seen


def _exact_increment(system):
    K, f, dirichlet = system
    fixed = np.array(sorted(dirichlet))
    free = np.setdiff1d(np.arange(K.shape[0]), fixed)
    V = np.zeros(K.shape[0])
    V[fixed] = [dirichlet[i] for i in fixed]
    rows = K.tocsr()[free]
    V[free] = exact_solution(rows[:, free], f[free] - rows[:, fixed] @ V[fixed])
    return V


@pytest.mark.parametrize("value", ["AMG", "jacobi", 1, True])
def test_e_the_keyword_is_validated(value):
    mesh, _, keywords = harmonic(2)
    with pytest.raises(ValueError, match='None, "diagonal" or "amg"'):
        p2.solve_steady_heat(mesh, preconditioner=value, **keywords)


def test_e_without_pyamg_the_error_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "pyamg", None)
    mesh, _, keywords = harmonic(2)
    with pytest.raises(ImportError, match=r"galerkin\[amg\]"):
        p2.solve_steady_heat(mesh, preconditioner="amg", **keywords)


@pytest.mark.parametrize("value", ["diagonal", "amg"])
def test_e_at_or_below_the_threshold_the_keyword_changes_nothing(value, monkeypatch):
    pytest.importorskip("pyamg")
    mesh, space, keywords = harmonic(N_BELOW)
    assert len(np.setdiff1d(np.arange(space.num_nodes), list(keywords["prescribed_temperature"]))) <= spd.ITERATIVE_ABOVE
    a = p2.solve_steady_heat(mesh, **keywords)
    seen = _spied(monkeypatch)
    b = p2.solve_steady_heat(mesh, preconditioner=value, **keywords)
    assert seen["iterated"] == 0 and seen["direct"] == 1
    assert a.full_temperature.tobytes() == b.full_temperature.tobytes()
    assert a.full_reaction_heat_rate.tobytes() == b.full_reaction_heat_rate.tobytes()


@pytest.mark.parametrize("value", ["diagonal", "amg"])
def test_a_above_the_threshold_the_iteration_meets_the_gates(value, monkeypatch):
    if value == "amg":
        pytest.importorskip("pyamg")
    mesh, space, keywords = harmonic(N_CI)
    reference = p2.solve_steady_heat(mesh, **keywords)                       # the direct solve (None)
    seen = _spied(monkeypatch, record_systems=True)
    result = p2.solve_steady_heat(mesh, preconditioner=value, **keywords)
    assert (seen["iterated"], seen["direct"]) == (1, 0)                       # (a') no fallback
    counts = seen["counts"][0]
    assert counts["unknowns"] == (2 * N_CI - 1) ** 3 and 1 <= counts["corrections"] <= 2
    exact_increment = _exact_increment(seen["systems"][0])
    increment = float(np.max(np.abs(exact_increment)))
    # in the solver's variable, the rise above the reference: the iterate against the exact solution
    error = float(np.max(np.abs(seen["returned"] - exact_increment))) / increment
    print("P2-ITERATE", value, json.dumps({"G1": error, **counts}))
    assert error <= 1e-10                                                                         # G1
    free = np.setdiff1d(np.arange(space.num_nodes), result.prescribed_dofs)
    # the returned temperature is that iterate plus the one reference of this single-region body
    assert np.ptp((result.full_temperature - seen["returned"])[free]) <= 1e-12 * float(np.max(result.full_temperature))
    throughput = float(np.abs(result.full_generated_heat_rate).sum() + np.abs(result.full_reaction_heat_rate).sum())
    assert np.max(np.abs(result.full_residual_heat_rate[free])) <= 1e-12 * throughput            # G2
    assert result.relative_conservation_residual <= 1e-11                                         # G3
    for tag in ("z0", "z1"):                                                                      # G4
        dofs = np.unique(space.lift_faces(mesh.tagged_faces[tag]))
        assert abs(float(result.full_reaction_heat_rate[dofs].sum())
                   - float(reference.full_reaction_heat_rate[dofs].sum())) <= 1e-10 * throughput


def _child_env(**extra):
    return dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), **extra)


def test_c_the_default_is_none_and_never_imports_pyamg():
    code = textwrap.dedent("""
        import sys
        sys.path[:0] = sys.argv[1:]
        import galerkin._thermal3d_p2 as p2
        from test_thermal3d_p2_iterate import harmonic
        mesh, _, keywords = harmonic(4)
        a = p2.solve_steady_heat(mesh, **keywords)
        b = p2.solve_steady_heat(mesh, preconditioner=None, **keywords)
        assert a.full_temperature.tobytes() == b.full_temperature.tobytes()
        assert "pyamg" not in sys.modules, "the default path imported pyamg"
        print("ok")
    """)
    here = os.path.dirname(__file__)
    out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                         capture_output=True, text=True, env=_child_env(), timeout=600)
    assert out.returncode == 0 and out.stdout.strip().endswith("ok"), out.stderr[-2000:]


def test_b_two_fresh_single_thread_processes_agree_bitwise():
    pytest.importorskip("pyamg")
    code = textwrap.dedent("""
        import sys, hashlib, json
        sys.path[:0] = sys.argv[1:]
        import galerkin._spd_solve as spd
        import galerkin._thermal3d_p2 as p2
        from test_thermal3d_p2_iterate import N_CI, harmonic
        counts = []
        original = spd.iterate_dirichlet
        def spy(*a, **k):
            k["counts"] = c = {}
            counts.append(c)
            return original(*a, **k)
        spd.iterate_dirichlet = spy
        mesh, _, keywords = harmonic(N_CI)
        r = p2.solve_steady_heat(mesh, preconditioner="amg", **keywords)
        print(json.dumps({"sha": hashlib.sha256(r.full_temperature.tobytes()).hexdigest(), "counts": counts}))
    """)
    here = os.path.dirname(__file__)
    env = _child_env(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []
    for _ in range(2):
        out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                             capture_output=True, text=True, env=env, timeout=900)
        assert out.returncode == 0, out.stderr[-2000:]
        runs.append(json.loads(out.stdout.strip().splitlines()[-1]))
    print("P2-DETERMINISM", json.dumps(runs))
    assert runs[0] == runs[1]


def _refusal(call):
    try:
        call()
    except Exception as exc:                       # noqa: BLE001 -- the refusal itself is compared
        return type(exc), str(exc)
    return None


def test_e_refusals_keep_their_class_and_words_with_every_value():
    pytest.importorskip("pyamg")
    mesh, _, keywords = harmonic(N_CI)
    cases = {
        "text": {**keywords, "thermal_conductivity": "1 W/(m K)"},
        "huge source above the threshold": {**keywords, "thermal_conductivity": 1e308, "heat_source_density": 1e308},
        "nan conductivity": {**keywords, "thermal_conductivity": float("nan")},
    }
    for name, arguments in cases.items():
        want = _refusal(lambda: p2.solve_steady_heat(mesh, **arguments))
        assert want is not None, name
        for value in ("diagonal", "amg"):
            got = _refusal(lambda: p2.solve_steady_heat(mesh, preconditioner=value, **arguments))
            assert got == want, (name, value, got, want)
    want = _refusal(lambda: p2.solve_steady_heat(object(), **keywords))
    for value in ("diagonal", "amg"):
        assert _refusal(lambda: p2.solve_steady_heat(object(), preconditioner=value, **keywords)) == want
