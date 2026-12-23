# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: what the arc-length path says about its branch and its cost.

- The engine counts its factorizations of the tangent (LU of K, LDLᵀ of its symmetric part): a deterministic cost.
- Above the dense limit the negative-eigenvalue count is taken among the 12 eigenvalues nearest 0: when all are
  negative it is not determined (-1, flagged), never a number (N1).
"""
import numpy as np
import pytest
import scipy.linalg as la

from galerkin import _frame3d_nonlinear as nl
from galerkin.frame3d import solve_frame_3d_nonlinear
from test_frame3d_nonlinear_control import shallow_arch


def _arch_path(**arc):
    nodes, members, held, force, crown = shallow_arch(chords=8)
    return solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                    arc_length={"max_steps": 12, **arc})


def test_the_engine_counts_its_factorizations_of_the_tangent(monkeypatch):
    calls = []
    lu, ldl = la.lu_factor, la.ldl
    monkeypatch.setattr(nl.la, "lu_factor", lambda *a, **k: calls.append("lu") or lu(*a, **k))
    monkeypatch.setattr(nl.la, "ldl", lambda *a, **k: calls.append("ldl") or ldl(*a, **k))
    before = nl.factorization_count()
    _arch_path()
    first = nl.factorization_count() - before
    assert first == len(calls) > 0 and {"lu", "ldl"} <= set(calls)
    before = nl.factorization_count()
    _arch_path()
    assert nl.factorization_count() - before == first                  # deterministic


def _symmetric(negatives, n=200, seed=3):
    """A symmetric n × n matrix with ``negatives`` negative eigenvalues (-0.2 … -0.01, nearest 0) and the rest in
    1 … 2."""
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    w = np.r_[-np.linspace(0.2, 0.01, negatives), np.linspace(1.0, 2.0, n - negatives)]
    return (q * w) @ q.T


def test_a_count_above_the_dense_limit_is_not_determined_when_every_eigenvalue_taken_is_negative():
    """N1: above the dense limit (lowered here) the count is taken among the 12 eigenvalues nearest 0; with more than
    12 negative ones it is not determined (-1), never a number."""
    assert nl.inertia(_symmetric(20)) == 20                                       # dense LDLᵀ
    assert nl.inertia(_symmetric(20), dense_limit=10) == -1
    assert nl.inertia(_symmetric(13), dense_limit=10) == -1


@pytest.mark.parametrize("negatives", [0, 1, 3])
def test_a_count_above_the_dense_limit_with_few_negative_eigenvalues_equals_the_dense_count(negatives):
    k = _symmetric(negatives)
    assert nl.inertia(k, dense_limit=10) == nl.inertia(k) == negatives


def test_a_path_counted_above_the_dense_limit_keeps_the_dense_counts(monkeypatch):
    """N1 on a path: with the count taken by eigsh (the dense limit lowered for the count only, so the path is the
    same), every state keeps the dense count and is marked determined."""
    dense = _arch_path(max_steps=40)
    monkeypatch.setattr(nl, "inertia", lambda k, dense_limit=None, _f=nl.inertia: _f(k, dense_limit=10))
    sparse = _arch_path(max_steps=40)
    assert np.array_equal(sparse.load_factor, dense.load_factor)
    assert np.array_equal(sparse.negative_eigenvalue_count, dense.negative_eigenvalue_count)
    assert dense.negative_eigenvalue_count.max() >= 1                              # the path passes a limit point
    assert sparse.negative_eigenvalue_count_determined.all() and dense.negative_eigenvalue_count_determined.all()


def test_an_undetermined_count_is_minus_one_with_its_flag_and_det_k_still_marks_critical_points(monkeypatch):
    monkeypatch.setattr(nl, "inertia", lambda k, dense_limit=None: -1)
    r = _arch_path(max_steps=40)
    assert set(r.negative_eigenvalue_count) == {-1} and not r.negative_eigenvalue_count_determined.any()
    assert len(r.critical_points) >= 1                                             # from the sign of det K
