# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: what the arc-length path says about its branch and its cost.

- The engine counts its factorizations of the tangent (LU of K, LDLᵀ of its symmetric part): a deterministic cost.
- Above the dense limit the negative-eigenvalue count is verified by Lanczos (method B of the sparse count): with
  more than 12 negative eigenvalues it is still the count; an undetermined count (-1, flagged) is never a number (N1).
- R2: an arc-length step that turns by more than BRANCH_ANGLE from the previous one, or whose corrector moved the
  predictor by more than BRANCH_CORRECTOR ds, is tested for branch continuity (a state near the middle of its
  chord); a failed step is repeated at half the arc length, and at the minimum arc length it warns.
"""
import math
import warnings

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


def test_a_count_above_the_dense_limit_with_more_negative_eigenvalues_than_the_first_set_is_the_count():
    """N1, then the sparse count's method B: above the dense limit (lowered here) the 12 eigenvalues nearest 0 were
    all negative and the count was not determined (-1); the verified Lanczos count takes more until the most
    negative one is reached, and gives the count."""
    assert nl.inertia(_symmetric(20)) == 20                                       # dense LDLᵀ
    assert nl.inertia(_symmetric(20), dense_limit=10) == 20
    assert nl.inertia(_symmetric(13), dense_limit=10) == 13


@pytest.mark.parametrize("negatives", [0, 1, 3])
def test_a_count_above_the_dense_limit_with_few_negative_eigenvalues_equals_the_dense_count(negatives):
    k = _symmetric(negatives)
    assert nl.inertia(k, dense_limit=10) == nl.inertia(k) == negatives


def test_a_path_counted_above_the_dense_limit_keeps_the_dense_counts(monkeypatch):
    """N1 on a path: with the count taken by eigsh (the dense limit lowered for the count only, so the path is the
    same), every state keeps the dense count and is marked determined."""
    dense = _arch_path(max_steps=40)
    monkeypatch.setattr(nl, "inertia", lambda k, dense_limit=None, sign=None, _f=nl.inertia: _f(k, dense_limit=10, sign=sign))
    sparse = _arch_path(max_steps=40)
    assert np.array_equal(sparse.load_factor, dense.load_factor)
    assert np.array_equal(sparse.negative_eigenvalue_count, dense.negative_eigenvalue_count)
    assert dense.negative_eigenvalue_count.max() >= 1                              # the path passes a limit point
    assert sparse.negative_eigenvalue_count_determined.all() and dense.negative_eigenvalue_count_determined.all()


def test_an_undetermined_count_is_minus_one_with_its_flag_and_det_k_still_marks_critical_points(monkeypatch):
    monkeypatch.setattr(nl, "inertia", lambda k, dense_limit=None, sign=None: -1)
    r = _arch_path(max_steps=40)
    assert set(r.negative_eigenvalue_count) == {-1} and not r.negative_eigenvalue_count_determined.any()
    assert len(r.critical_points) >= 1                                             # from the sign of det K


def _fixed_arch(step, **switch):
    """The 20-chord shallow arch with 12 kN at the crown (1e-3 of it sideways) to λ = 1 by fixed steps."""
    nodes, members, held, _force, crown = shallow_arch()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return solve_frame_3d_nonlinear(nodes, members, held=held, force={crown: (12.0, -1.2e4, 0.0)},
                                        control="arc_length",
                                        arc_length=dict(initial=step, minimum=step, maximum=step, stop_load_factor=1.0,
                                                        max_steps=300))


def test_the_registered_branch_test_values():
    """α and β chosen on the development sweep (fewest factorizations meeting D1-D3), θ as registered."""
    assert (nl.BRANCH_ANGLE, nl.BRANCH_CORRECTOR, nl.BRANCH_MIDPOINT) == (math.radians(30.0), 0.5, 0.25)


def test_a_step_that_fails_the_branch_test_is_repeated_at_half_the_arc_length(monkeypatch):
    plain = _arch_path(max_steps=2)
    calls = []

    def due(system, c, ds, previous):
        calls.append(ds)
        return len(calls) == 1                                       # test the first step only

    monkeypatch.setattr(nl, "_branch_test_due", due)
    monkeypatch.setattr(nl, "_continuous", lambda *a: False)          # and let it fail
    r = _arch_path(max_steps=2)
    assert calls[1] == pytest.approx(0.5 * calls[0], rel=1e-12)       # the step was taken again at half ds
    assert 0 < r.load_factor[1] < plain.load_factor[1]                    # a shorter first step
    assert not r.warnings


def test_at_the_minimum_arc_length_a_failed_branch_test_warns_and_leaves_the_states(monkeypatch):
    """Fixed 30 mm steps on the 20-chord arch: the step after state 33 (λ -2.10 to -2.2) fails the test where it
    cannot be shortened; it warns, and the states are those of the path without the test."""
    r = _fixed_arch(0.03)
    (unsure,) = [w for w in r.warnings if "(the branch-continuity test failed)" in w]
    assert unsure.startswith("arc-length step 34 between load factors -2.10")
    monkeypatch.setattr(nl, "BRANCH_ANGLE", math.pi)
    monkeypatch.setattr(nl, "BRANCH_CORRECTOR", math.inf)
    off = _fixed_arch(0.03)
    assert not [w for w in off.warnings if "branch-continuity" in w]
    assert np.array_equal(r.load_factor, off.load_factor) and np.array_equal(r.displacement, off.displacement)

