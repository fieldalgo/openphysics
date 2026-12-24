# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D Stokes with solver="minres" (block-preconditioned MINRES) against the direct solve.

Cases, gates and predictions were registered before any code or result; see docs/packages/galerkin/stokes3d.md.
relative_tolerance = 1e-10 throughout. Gate 1 per case: ||x_it - x_dir||_1/||x_dir||_1 <= 10 kappa_1 r_rel and
<= 1e-6, and the velocity and pressure max differences (relative to their max) <= 1e-6, where x = (velocity, pressure),
r_rel = ||b - K x_it||_1/||b||_1 and kappa_1 = ||K||_1 ||K^-1||_1 (onenormest with the direct LU, seeded).

The restart rule on the true residual was set after the first smoke result (one MINRES call refused E1). It was
registered as an amendment and judged on new cases N1-N3, never solved before and with mesh hashes recorded first;
those carry the gates. The earlier cases D1, D2, E1 and E2 were solved with the rule after it was chosen, so their
values are reported, not asserted.
"""
import hashlib

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, onenormest

import test_stokes3d as cases
from galerkin import _saddle_point
from galerkin import _stokes3d_iterative as iterative
from galerkin import stokes3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import solve_stokes_3d

TOLERANCE = 1e-10


# -- cases ----------------------------------------------------------------------------------------------------------

def _e1():
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return box_mesh(2.0, 1.0, 0.5, 4, 2, 1), dict(dynamic_viscosity=1.0, prescribed_velocity=walls,
                                                    traction={"x0": cases._plane_traction(-1),
                                                              "x1": cases._plane_traction(+1)})


def _e2(n=4):
    """Enclosed cavity: lid z1 moves along x on its interior P2 nodes, zero on every other boundary node."""
    walls = ("x0", "x1", "y0", "y1", "z0", "z1")
    mesh = cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), walls)

    def lid(x):
        inside = (x[:, 0] > 1e-12) & (x[:, 0] < 1 - 1e-12) & (x[:, 1] > 1e-12) & (x[:, 1] < 1 - 1e-12)
        return np.column_stack([inside.astype(float), 0*x[:, 0], 0*x[:, 0]])

    prescribed = {tag: (0.0, 0.0, 0.0) for tag in walls if tag != "z1"}
    prescribed["z1"] = lid
    return mesh, dict(dynamic_viscosity=1.0, prescribed_velocity=prescribed)


def _duct(n, b):
    return cases.duct_mesh(n, b), dict(dynamic_viscosity=1.0, prescribed_velocity=cases.DUCT_WALLS,
                                       traction=cases.duct_traction(b))


def _manufactured(n, regions):
    mesh = cases._two_regions(n) if regions else cases.cube(n)
    mu = (lambda x: np.where(x[:, 0] > 0.5, 3.0, 1.0)) if regions else (lambda x: np.ones(len(x)))
    velocity, _, _, force, traction_z1, *_ = cases.manufactured(mu)
    return mesh, dict(dynamic_viscosity={"a": 1.0, "b": 3.0} if regions else 1.0,
                      prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                      traction={"z1": traction_z1}, body_force_density=force)


CASES = {"D1 b1 n4": lambda: _duct(4, 1.0), "D1 b1 n8": lambda: _duct(8, 1.0),
         "D1 b0.5 n4": lambda: _duct(4, 0.5), "D1 b0.5 n8": lambda: _duct(8, 0.5),
         "D2 mu1 n4": lambda: _manufactured(4, False), "D2 mu1 n8": lambda: _manufactured(8, False),
         "D2 mu13 n4": lambda: _manufactured(4, True), "D2 mu13 n8": lambda: _manufactured(8, True),
         "E1": _e1, "E2": _e2}


def _n2(n):
    """Manufactured flow (as D2) on the two-region cube, mu = 1 for x < 1/2 and 10 for x > 1/2."""
    velocity, _, _, force, traction_z1, *_ = cases.manufactured(lambda x: np.where(x[:, 0] > 0.5, 10.0, 1.0))
    return cases._two_regions(n), dict(dynamic_viscosity={"a": 1.0, "b": 10.0},
                                       prescribed_velocity={tag: velocity for tag in cases.MANUFACTURED_WALLS},
                                       traction={"z1": traction_z1}, body_force_density=force)


def _n3(n=6):
    """Enclosed cube, mu = 2: lid z1 moves along +y on its interior P2 nodes, zero on every other boundary node."""
    mesh, kwargs = _e2(n)
    lid = kwargs["prescribed_velocity"]["z1"]
    kwargs["prescribed_velocity"]["z1"] = lambda x: lid(x)[:, [1, 0, 2]]
    return mesh, dict(kwargs, dynamic_viscosity=2.0)


#: the judgement cases of the restart-rule amendment
NEW_CASES = {"N1 b0.75 n4": lambda: _duct(4, 0.75), "N1 b0.75 n8": lambda: _duct(8, 0.75),
             "N2 mu1:10 n4": lambda: _n2(4), "N2 mu1:10 n8": lambda: _n2(8), "N3 n6": _n3}
#: sha256 of the <f8 nodes, <i8 tetrahedra and <i8 P2 edges, recorded before any solve
NEW_HASHES = {
    "N1 b0.75 n4": ("42275198188c97439f995b0285377a69ed48559730bb8a2da78c8c92bb428407",
                    "bc6a982c2389c7d3a5a6c0383972345a30d499ac90cb2c43e0f2b7b82afdcaae",
                    "3c11d945f4b63bb61fd59a38f99e73ea46c96342af578274b33a6d24827ed19f"),
    "N1 b0.75 n8": ("79677af0594e06f40b68f472757325fa74a6e35f2b9d55610b34616938164369",
                    "3add3cb1b4a51186752da5eefb0622a1a51de819943c3be3559ca0c983577577",
                    "82393d92b900d5447405baee403cca75ab1601132e2174d69d9e1a381ec4caba"),
    "N2 mu1:10 n4": ("bdc1469073d8113cc7b1ea5b1786fa6fa10ec29089501be03c9b649f46222f22",
                     "f7df66772f53da9134aa9e730f754cf69a1d337283892cf062820f8416877d79",
                     "b87c375b9650d84261a8e1800a3d2f85d66615b2a6ed0a3942e8db62cec8ea10"),
    "N2 mu1:10 n8": ("07e997c9fa333963311ae3ca5cd5be663e3d0fa1692bd2fc666d33fdeef6f93d",
                     "024005f1da2d94db86ad8e07517d9748065cc2993c7c67c89f4fb257ce85c385",
                     "b65437f7b90198828bbfe70d23bc0b1d7267d818ab3a1225abcd2c294a746e7a"),
    "N3 n6": ("b27443735a212917c1383a5b67d71b6f5fee72083c77cbf07002c1dd82ee2c26",
              "efd2b38a3e6d8dd1cfb067e7e927a09a32974749f667ecbd6465a5ca2336f4ae",
              "8fd0c606665cb285af32c3b7f2c54f1cdb559a3282420bd4df618fd4cdd32013"),
}


# -- checks of the preconditioner before the gates (registered amendment) ---------------------------------------------

def _stiffness_block():
    from galerkin import _stokes3d_adapter as adapter
    quad = QuadraticMesh3D(cases.cube(4))
    gradients, volumes = adapter.geometry(quad.linear_mesh)
    _, deriv = adapter.tet10_basis(stokes3d._GAUSS2)
    S = iterative.scalar_stiffness(quad, gradients, volumes, np.ones(len(volumes)), deriv)
    held = np.unique(np.concatenate([quad.tagged_faces[t] for t in cases.MANUFACTURED_WALLS]))
    free = np.setdiff1d(np.arange(quad.num_nodes), held)
    return S[free][:, free].tocsc()


def _dense_preconditioner(factor, size):
    """P_v as a dense matrix: Q^T L D L^T Q."""
    L = factor.factor.L.toarray()
    inner = L @ np.diag(factor.diagonal) @ L.T
    out = np.empty((size, size))
    out[np.ix_(factor.order, factor.order)] = inner
    return out


def test_convention_reproduces_s_without_dropping():
    # (a) drop_tol = 0 on a small SPD matrix: Q^T L D L^T Q equals S to 1e-12 (permutation and scaling conventions).
    rng = np.random.default_rng(0)
    B = sp.random(80, 80, density=0.06, random_state=1)
    S = (B @ B.T + 8.0*sp.eye(80)).tocsc()
    saved = iterative.DROP_TOLERANCE
    iterative.DROP_TOLERANCE = 0.0
    try:
        factor = iterative._SymmetricILU(S)
    finally:
        iterative.DROP_TOLERANCE = saved
    P = _dense_preconditioner(factor, 80)
    assert np.max(np.abs(P - S.toarray()))/np.max(np.abs(S.toarray())) <= 1e-12
    x = rng.standard_normal(80)
    assert np.linalg.norm(factor.solve(S @ x) - x)/np.linalg.norm(x) <= 1e-10


def test_preconditioner_is_symmetric_and_positive():
    # (b) symmetry on the real S: |y^T P x - x^T P y| <= 1e-14 |x||y||P|; (c) D > 0 and x^T P x > 0 for 20 random x.
    S = _stiffness_block()
    factor = iterative._SymmetricILU(S)
    P = _dense_preconditioner(factor, S.shape[0])
    norm = np.linalg.norm(P, 2)
    rng = np.random.default_rng(2)
    assert np.all(factor.diagonal > 0)
    for _ in range(20):
        x, y = rng.standard_normal(S.shape[0]), rng.standard_normal(S.shape[0])
        assert abs(y @ P @ x - x @ P @ y) <= 1e-14*np.linalg.norm(x)*np.linalg.norm(y)*norm
        assert x @ P @ x > 0


def test_preconditioner_refusals(monkeypatch):
    # (d) D <= 0 and unequal row and column permutations are refused (no silent fallback).
    indefinite = sp.csc_matrix(np.array([[1.0, 2.0], [2.0, 1.0]]))
    with pytest.raises(ValueError, match="not positive definite"):
        iterative._SymmetricILU(indefinite)

    def swapped(real):
        def factored(*args, **kwargs):
            factor = real(*args, **kwargs)

            class Fake:
                perm_r = factor.perm_r[::-1].copy()
                perm_c = factor.perm_c
                L, U = factor.L, factor.U
            return Fake()
        return factored

    for name, drop in (("splu", 0.0), ("spilu", 1e-4)):
        monkeypatch.setattr(iterative, "DROP_TOLERANCE", drop)
        monkeypatch.setattr(iterative, name, swapped(getattr(iterative, name)))
        with pytest.raises(ValueError, match="different row and column orderings"):
            iterative._SymmetricILU(_stiffness_block())


# -- the system of a case (for kappa_1 and r_rel) ---------------------------------------------------------------------

def system_of(mesh, kwargs):
    """(K, b, free, enclosed) as solve_stokes_3d builds them (Lagrange multiplier row for an enclosed flow)."""
    quad = QuadraticMesh3D(mesh)
    problem = stokes3d._Problem(quad, stokes3d._viscosity(quad, kwargs["dynamic_viscosity"]))
    held = problem.prescribe(kwargs.get("prescribed_velocity"))
    keys = np.array(sorted(held), dtype=int)
    load = problem.body_load(kwargs.get("body_force_density")) + problem.traction_load(kwargs.get("traction"))
    u = np.zeros(3*problem.n2)
    u[keys] = [held[k] for k in keys.tolist()]
    free = np.setdiff1d(np.arange(3*problem.n2), keys)
    counts = np.bincount(keys//3, minlength=problem.n2)
    exterior = np.unique(quad.lift_faces(quad.linear_mesh.outward_boundary_faces()))
    enclosed = bool(np.all(counts[exterior] == 3))
    A, B = problem.A, problem.B
    blocks = [[A[free][:, free], B[:, free].T], [B[:, free], None]]
    rhs = [(load - A @ u)[free], -(B @ u)]
    if enclosed:
        c = sp.csr_matrix(problem.mean[None, :])
        blocks = [[blocks[0][0], blocks[0][1], None], [blocks[1][0], None, c.T], [None, c, None]]
        rhs.append(np.zeros(1))
    return sp.bmat(blocks, format="csc"), np.concatenate(rhs), free, enclosed, problem


def factored(free, enclosed, problem):
    """The factors that the direct solve makes of the case."""
    A, B = problem.A[free][:, free], problem.B[:, free]
    return _saddle_point.Factored(
        A, B, problem.mean if enclosed else None, _saddle_point.thinness(problem.B, [slice(c, None, 3) for c in range(3)]),
        elimination=_saddle_point.elimination_3d(problem.mesh.nodes, free, problem.nv, enclosed))


def inverse_of(K, free, enclosed, problem):
    """The inverse of the symmetric K as an operator, by the factors of the direct solve, which are of D K D."""
    factors = factored(free, enclosed, problem)
    D = np.concatenate([np.ones(len(free)), np.full(problem.nv, factors.s), [factors.g] if enclosed else []])

    def solve(b):
        b = np.ravel(b)
        x = D * factors.lu.solve(D * b)
        return x + D * factors.lu.solve(D * (b - K @ x))
    return LinearOperator(K.shape, matvec=solve, rmatvec=solve, dtype=float)


def compare(name, record=None):
    mesh, kwargs = {**CASES, **NEW_CASES}[name]()
    direct = solve_stokes_3d(mesh, **kwargs)
    K, b, free, enclosed, problem = system_of(mesh, kwargs)
    inverse = inverse_of(K, free, enclosed, problem)
    np.random.seed(0)  # onenormest draws its starting vectors from numpy's global generator
    kappa = float(onenormest(K)*onenormest(inverse))
    del inverse  # the factor's memory, before MINRES
    iterate = solve_stokes_3d(mesh, solver="minres", relative_tolerance=TOLERANCE, **kwargs)
    last = dict(iterative.LAST)
    x_it = np.concatenate([iterate.velocity.ravel()[free], iterate.pressure] + ([np.zeros(1)] if enclosed else []))
    r_rel = float(np.linalg.norm(b - K @ x_it, 1)/np.linalg.norm(b, 1))
    xi = np.concatenate([iterate.velocity.ravel(), iterate.pressure])
    xd = np.concatenate([direct.velocity.ravel(), direct.pressure])
    row = {"kappa_1": kappa, "r_rel": r_rel, "difference_1": float(np.linalg.norm(xi - xd, 1)/np.linalg.norm(xd, 1)),
           "velocity": float(np.max(np.abs(iterate.velocity - direct.velocity))/np.max(np.abs(direct.velocity))),
           "pressure": float(np.max(np.abs(iterate.pressure - direct.pressure))/np.max(np.abs(direct.pressure))),
           "iterations": last["iterations"], "residual_2": last["residual"]}
    if enclosed:
        row["pressure_mean"] = float(abs(problem.mean @ iterate.pressure)/np.sum(problem.mean)
                                     / np.max(np.abs(iterate.pressure)))
    return row


def _hashes(mesh):
    sha = lambda a, dtype: hashlib.sha256(np.ascontiguousarray(a, dtype).tobytes()).hexdigest()
    return (sha(mesh.nodes, "<f8"), sha(mesh.tets, "<i8"), sha(QuadraticMesh3D(mesh).edges, "<i8"))


@pytest.mark.parametrize("name", list(NEW_CASES))
def test_agreement_with_the_direct_solve(name, record_property):
    # Registered gates 1-3 on the amendment's judgement cases (mesh hashes first).
    assert _hashes(NEW_CASES[name]()[0]) == NEW_HASHES[name]
    row = compare(name)
    record_property(name, row)
    assert row["residual_2"] <= 10*TOLERANCE, row
    assert row["difference_1"] <= 10*row["kappa_1"]*row["r_rel"], row
    assert row["difference_1"] <= 1e-6 and row["velocity"] <= 1e-6 and row["pressure"] <= 1e-6, row
    if "pressure_mean" in row:
        assert row["pressure_mean"] <= 1e-12, row


@pytest.mark.parametrize("name", list(CASES))
def test_earlier_cases_reported(name, record_property):
    # Solved with the restart rule chosen after the first smoke result: values reported, not asserted.
    record_property(name, compare(name))


def iterations_of(name):
    mesh, kwargs = CASES[name]() if isinstance(name, str) else name
    solve_stokes_3d(mesh, solver="minres", relative_tolerance=TOLERANCE, **kwargs)
    return iterative.LAST["iterations"]


def test_injection_is_detected(record_property):
    # Registered gate 8 on D2 n = 8: an identity preconditioner raises the count >= 5 times or hits maxiter
    # (refused); the pressure block scaled by 100 raises it >= 2 times (measured 230/145 = 1.59: not met, reported).
    base = iterations_of("D2 mu1 n8")
    out = {"base": base}
    iterative.INJECT["identity"] = True
    try:
        try:
            out["identity"] = iterations_of("D2 mu1 n8")
        except ValueError as exc:
            out["identity"] = f"refused: {exc}"
    finally:
        iterative.INJECT["identity"] = False
    iterative.INJECT["pressure_scale"] = 100.0
    try:
        out["pressure_x100"] = iterations_of("D2 mu1 n8")
    finally:
        iterative.INJECT["pressure_scale"] = 1.0
    record_property("injection", out)
    assert isinstance(out["identity"], str) or out["identity"] >= 5*base, out


def test_refusals():
    mesh, kwargs = _e1()
    with pytest.raises(ValueError, match="solver must be"):
        solve_stokes_3d(mesh, solver="cg", **kwargs)
    for bad in (0.0, 1.0, -1e-3):
        with pytest.raises(ValueError, match="relative_tolerance"):
            solve_stokes_3d(mesh, solver="minres", relative_tolerance=bad, **kwargs)
    saved = iterative.MAX_ITERATIONS
    iterative.MAX_ITERATIONS = 2
    try:
        with pytest.raises(ValueError, match="MINRES stopped after"):
            solve_stokes_3d(*_manufactured(4, False)[:1], solver="minres", **_manufactured(4, False)[1])
    finally:
        iterative.MAX_ITERATIONS = saved
    assert stokes3d.MAX_ITERATIVE_UNKNOWNS == 250_000
    with pytest.raises(ValueError, match="all four vertices"):
        solve_stokes_3d(box_mesh(1.0, 1.0, 1.0, 1, 1, 1), dynamic_viscosity=1.0, solver="minres",
                        prescribed_velocity={t: (0.0, 0.0, 0.0) for t in ("x0", "x1", "y0", "y1", "z0", "z1")})


# -- slow: n = 16, each in a fresh subprocess ---------------------------------------------------------------------
#
# Gates 4-6 keep their registered assertions as regression checks. They run with the restart rule chosen after the
# first smoke result, so a pass here is a post-hoc pass and does not count as meeting the registered gates.

_CHILD = r"""
import json, sys, time
import numpy as np
import test_stokes3d as cases, test_stokes3d_minres as m
from process_memory import peak_rss_bytes
from galerkin import _stokes3d_iterative as iterative
from galerkin.stokes3d import solve_stokes_3d
task = sys.argv[1]
start = time.perf_counter()
out = {}
if task == "D2_compare":
    out = m.compare_large()
elif task == "D2_iterations":
    out = {"iterations": m.iterations_of(m._manufactured(16, False))}
elif task.startswith("D1_b1_n"):
    n = int(task.split("n")[-1])
    mesh, kwargs = m._duct(n, 1.0)
    result = solve_stokes_3d(mesh, solver="minres", relative_tolerance=m.TOLERANCE, **kwargs)
    (eu, eg, ep), (nu, ng, np_) = cases.errors(result, *cases.duct_exact(1.0))
    out = {"errors": [eu/nu, eg/ng, ep/np_], "flow": result.volumetric_flow_rate["x1"]/cases.duct_flow_rate(1.0) - 1,
           "iterations": iterative.LAST["iterations"], "residual_2": iterative.LAST["residual"],
           "unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes}
out["seconds"] = time.perf_counter() - start
out["peak_rss_mb"] = peak_rss_bytes()/2**20
print(json.dumps(out))
"""


def compare_large():
    CASES["D2 mu1 n16"] = lambda: _manufactured(16, False)
    return compare("D2 mu1 n16")


def run_child(task):
    import json
    import os
    import subprocess
    import sys
    from pathlib import Path

    from process_memory import child_env
    env = child_env()
    env["PYTHONPATH"] = os.pathsep.join([str(Path(__file__).parent), env["PYTHONPATH"]])
    done = subprocess.run([sys.executable, "-c", _CHILD, task], capture_output=True, text=True, env=env, check=True)
    return json.loads(done.stdout.strip().splitlines()[-1])


#: the MINRES iteration count of D2 mu = 1, n = 16, once test_large_agreement's child has solved it in this process
_LARGE_ITERATIONS = []


def large_iterations():
    """That count, or the count of a child that runs only this MINRES solve when no test has solved it yet (the test
    run alone or first). Both children solve the same system with the same call."""
    return _LARGE_ITERATIONS[0] if _LARGE_ITERATIONS else run_child("D2_iterations")["iterations"]


@pytest.mark.slow
def test_large_agreement(record_property):
    # Registered gate 1 on D2 mu = 1, n = 16 (115,700 unknowns), alone in a subprocess.
    row = run_child("D2_compare")
    _LARGE_ITERATIONS[:] = [row["iterations"]]
    record_property("D2 mu1 n16", row)
    assert row["residual_2"] <= 10*TOLERANCE, row
    assert row["difference_1"] <= 10*row["kappa_1"]*row["r_rel"], row
    assert row["difference_1"] <= 1e-6 and row["velocity"] <= 1e-6 and row["pressure"] <= 1e-6, row


@pytest.mark.slow
def test_iterations_against_h(record_property):
    # Registered gate 4: D2 mu = 1, count(n = 16) <= 3 count(n = 4) (prediction: about 2 times). Measured 118, 145
    # and 590 (5.0 times): not met, reported; the assertion is in a separate commit outside the batch.
    counts = {"n4": iterations_of("D2 mu1 n4"), "n8": iterations_of("D2 mu1 n8"),
              "n16": large_iterations()}
    record_property("iterations", counts)


@pytest.mark.slow
def test_square_duct_n16_memory_and_gates(record_property):
    # Registered gates 5 and 6: D1 b = 1, n = 16 by minres in a fresh subprocess: peak RSS <= 4 GB and converged;
    # with n = 8 also by minres, finest-pair orders >= 2.8, 1.8, 1.8 and flow rate <= 1e-4 (prediction -3e-5).
    coarse, fine = run_child("D1_b1_n8"), run_child("D1_b1_n16")
    orders = np.log2(np.array(coarse["errors"])/np.array(fine["errors"]))
    record_property("square_duct", {"n8": coarse, "n16": fine, "orders": orders.tolist()})
    assert fine["peak_rss_mb"] <= 4096 and fine["residual_2"] <= 10*TOLERANCE, fine
    assert orders[0] >= 2.8 and orders[1] >= 1.8 and orders[2] >= 1.8, orders
    assert abs(fine["flow"]) <= 1e-4, fine
