# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D Stokes with solver="minres-amg" (MINRES with one PyAMG V-cycle per velocity component) against the direct solve.

Registered before the code (S1, S4 and the refusals; the iteration growth S2, the 1 M-unknown size S3 and the memory
S5 are study runs reported in docs/packages/galerkin/stokes3d.md). relative_tolerance = 1e-10. S1, per case, the gate 1
of the MINRES section: ||x_it - x_dir||_1/||x_dir||_1 <= 10 kappa_1 r_rel and <= 1e-6, velocity and pressure max
differences <= 1e-6 of their max, true residual <= 1e-9, and an enclosed flow's pressure mean <= 1e-12 max |p|.
Cases N1-N3 are those of test_stokes3d_minres.py; N4 (duct b = 0.6, mu = 3, the b = 0.6 closed-form tractions of the
mu = 1 duct) is new. S4: the identity preconditioner hook raises the N1 n = 8 count at least 5 times.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import LinearOperator, onenormest, splu

import test_stokes3d as cases
import test_stokes3d_minres as minres_cases
from galerkin import _amg
from galerkin import _stokes3d_iterative as iterative
from galerkin import stokes3d
from galerkin.stokes3d import solve_stokes_3d

pytest.importorskip("pyamg")

TOLERANCE = 1e-10


def _n4():
    return cases.duct_mesh(6, 0.6), dict(dynamic_viscosity=3.0, prescribed_velocity=cases.DUCT_WALLS,
                                         traction=cases.duct_traction(0.6))


CASES = {**minres_cases.NEW_CASES, "N4 b0.6 mu3 n6": _n4}


def _compare(name):
    mesh, kwargs = CASES[name]()
    direct = solve_stokes_3d(mesh, **kwargs)
    iterate = solve_stokes_3d(mesh, solver="minres-amg", relative_tolerance=TOLERANCE, **kwargs)
    last = dict(iterative.LAST)
    K, b, free, enclosed, problem = minres_cases.system_of(mesh, kwargs)
    lu = splu(K)
    inverse = LinearOperator(K.shape, matvec=lu.solve, rmatvec=lambda y: lu.solve(y, trans="T"), dtype=float)
    np.random.seed(0)  # onenormest draws its starting vectors from numpy's global generator
    kappa = float(onenormest(K)*onenormest(inverse))
    x_it = np.concatenate([iterate.velocity.ravel()[free], iterate.pressure] + ([np.zeros(1)] if enclosed else []))
    r_rel = float(np.linalg.norm(b - K @ x_it, 1)/np.linalg.norm(b, 1))
    xi = np.concatenate([iterate.velocity.ravel(), iterate.pressure])
    xd = np.concatenate([direct.velocity.ravel(), direct.pressure])
    row = {"kappa_1": kappa, "r_rel": r_rel, "difference_1": float(np.linalg.norm(xi - xd, 1)/np.linalg.norm(xd, 1)),
           "velocity": float(np.max(np.abs(iterate.velocity - direct.velocity))/np.max(np.abs(direct.velocity))),
           "pressure": float(np.max(np.abs(iterate.pressure - direct.pressure))/np.max(np.abs(direct.pressure))),
           "iterations": last["iterations"], "residual_2": last["residual"], "levels": last["factors"]}
    if enclosed:
        row["pressure_mean"] = float(abs(problem.mean @ iterate.pressure)/np.sum(problem.mean)
                                     / np.max(np.abs(iterate.pressure)))
    return row


@pytest.mark.parametrize("name", list(CASES))
def test_s1_agreement_with_the_direct_solve(name, record_property):
    if name in minres_cases.NEW_HASHES:
        assert minres_cases._hashes(CASES[name]()[0]) == minres_cases.NEW_HASHES[name]
    row = _compare(name)
    record_property(name, row)
    assert row["residual_2"] <= 10*TOLERANCE, row
    assert row["difference_1"] <= 10*row["kappa_1"]*row["r_rel"], row
    assert row["difference_1"] <= 1e-6, row
    assert row["velocity"] <= 1e-6 and row["pressure"] <= 1e-6, row
    if "pressure_mean" in row:
        assert row["pressure_mean"] <= 1e-12, row


def test_s4_identity_preconditioner_needs_many_more_iterations(monkeypatch, record_property):
    mesh, kwargs = CASES["N1 b0.75 n8"]()
    solve_stokes_3d(mesh, solver="minres-amg", relative_tolerance=TOLERANCE, **kwargs)
    amg = iterative.LAST["iterations"]
    monkeypatch.setitem(iterative.INJECT, "identity", True)
    try:
        solve_stokes_3d(mesh, solver="minres-amg", relative_tolerance=TOLERANCE, **kwargs)
    except ValueError:
        pass                                            # the cap reached: refused, counts as at least 5 times
    identity = iterative.LAST["iterations"]
    record_property("s4", {"amg": amg, "identity": identity})
    assert identity >= 5*amg or identity >= iterative.MAX_ITERATIONS, (amg, identity)


def test_amg_block_is_a_symmetric_positive_v_cycle():
    # The velocity block must be symmetric positive definite for MINRES: y.P x = x.P y and x.P x > 0.
    S = minres_cases._stiffness_block()
    block = iterative._AMGBlock(S)
    rng = np.random.default_rng(3)
    for _ in range(10):
        x, y = rng.standard_normal(S.shape[0]), rng.standard_normal(S.shape[0])
        px, py = block.solve(x), block.solve(y)
        assert abs(y @ px - x @ py) <= 1e-12*np.linalg.norm(px)*np.linalg.norm(y)
        assert x @ px > 0


def test_minres_amg_refusals(monkeypatch):
    mesh, kwargs = CASES["N1 b0.75 n4"]()
    monkeypatch.setattr(stokes3d, "MAX_AMG_UNKNOWNS", 100)
    with pytest.raises(ValueError, match="above the minres-amg limit of 100"):
        solve_stokes_3d(mesh, solver="minres-amg", **kwargs)
    monkeypatch.undo()
    with pytest.raises(ValueError, match="'direct', 'minres' or 'minres-amg'"):
        solve_stokes_3d(mesh, solver="amg", **kwargs)

    def missing(option='preconditioner="amg"'):
        raise _amg.AMGUnavailableError(f'{option} needs PyAMG, an optional dependency: pip install "galerkin[amg]"')

    monkeypatch.setattr(_amg, "require", missing)
    with pytest.raises(_amg.AMGUnavailableError, match='solver="minres-amg"'):
        solve_stokes_3d(mesh, solver="minres-amg", **kwargs)


def test_minres_amg_is_opt_in_and_minres_keeps_its_factor():
    mesh, kwargs = CASES["N1 b0.75 n4"]()
    solve_stokes_3d(mesh, solver="minres", relative_tolerance=TOLERANCE, **kwargs)
    nnz_s, nnz_l = iterative.LAST["factors"][0]
    assert nnz_l > nnz_s                                     # an L factor, not AMG levels
    solve_stokes_3d(mesh, solver="minres-amg", relative_tolerance=TOLERANCE, **kwargs)
    assert all(levels < 20 for _, levels in iterative.LAST["factors"])
