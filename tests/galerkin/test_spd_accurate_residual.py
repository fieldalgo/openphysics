# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elastic iteration's corrections from a residual computed as if in twice the working precision.

``galerkin._spd_solve.accurate_residual`` gives ``b - A x`` with each product split exactly (Dekker) and each
row summed by Sum2 (Ogita, Rump and Oishi 2005). Its error bound is checked against exact rational arithmetic.
``_iterate(..., accurate_rounds=k)`` takes up to k such corrections, only after the ordinary ones did not meet the
correction test. The chains below are stiff in the way order 2 elastic systems are: with an exact preconditioner,
the ordinary corrections stall at the rounding of the working-precision residual, about 1e-9 of the largest unknown,
above the 1e-10 test. The test set:

- R1 the residual is within Sum2's bound of the exact one (exact rationals), on rows scaled over 1e17;
- R2 a system the ordinary corrections accept gives the same bits with and without the accurate rounds;
- R3 a stalled system: refused without them, accepted with two, within 1e-15 of the exact solution;
- R4 RepeatedSolve takes them: the stalled system is iterated and nothing is factored;
- R5 the heat solve's iterate_dirichlet takes none (its results are unchanged).
"""
from fractions import Fraction

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from galerkin import _spd_solve as spd

EPS = 2.0 ** -53


def chain(n, contrast, seed=0):
    """A chain of springs held at both ends, every other spring ``contrast`` times stiffer."""
    k = np.where(np.arange(n + 1) % 2 == 0, 1.0, contrast) * np.random.default_rng(seed).uniform(0.5, 1.5, n + 1)
    return sp.diags([-k[1:-1], k[:-1] + k[1:], -k[1:-1]], [-1, 0, 1], format="csr")


def exact_preconditioner(A):
    def build(matrix_exponent):
        scaled = A.copy()
        scaled.data = np.ldexp(scaled.data, -matrix_exponent)
        return spla.splu(scaled.tocsc()).solve, 1
    return build


def exact_solution(A, b):
    """SuperLU refined with the accurate residual until the refinement stops changing it."""
    lu = spla.splu(A.tocsc())
    x = lu.solve(b)
    for _ in range(6):
        x = x + lu.solve(spd.accurate_residual(A, x, b))
    return x


def test_r1_the_residual_is_within_its_bound_of_the_exact_one():
    rng = np.random.default_rng(3)
    n = 40
    for trial in range(3):
        A = (sp.random(n, n, 0.25, random_state=trial, format="csr") + sp.eye(n)).tocsr()
        A.data *= np.exp(rng.uniform(-20, 20, A.nnz))
        x = rng.standard_normal(n) * np.exp(rng.uniform(-5, 5, n))
        b = A @ x                                          # the residual cancels to rounding level
        r = spd.accurate_residual(A, x, b)
        for i in range(n):
            terms = [Fraction(b[i])] + [-Fraction(A.data[k]) * Fraction(x[A.indices[k]])
                                         for k in range(A.indptr[i], A.indptr[i + 1])]
            exact = sum(terms)
            m = 2 * len(terms)                             # each product is two terms after splitting
            gamma = m * EPS / (1 - m * EPS)
            bound = EPS * abs(float(exact)) + gamma ** 2 * float(sum(abs(t) for t in terms))
            assert abs(Fraction(r[i]) - exact) <= Fraction(bound)


def test_r2_a_result_the_ordinary_correction_accepts_is_unchanged():
    A, b = chain(200, 1e2), np.ones(200)        # accepted at 3e-12 on every processor kernel tried; the limit is 1e-10
    plain, extra = {}, {}
    x0 = spd._iterate(A, b, 1e-10, plain, exact_preconditioner(A))
    x3 = spd._iterate(A, b, 1e-10, extra, exact_preconditioner(A), accurate_rounds=3)
    assert x0 is not None and x0.tobytes() == x3.tobytes()
    assert "accurate" not in extra and plain["corrections"] == extra["corrections"] == 1


@pytest.mark.parametrize("n, contrast", [(1000, 1e4), (2000, 1e3), (400, 1e5)])
def test_r3_a_stalled_system_is_accepted_after_accurate_corrections(n, contrast):
    A, b = chain(n, contrast), np.ones(n)
    plain, extra = {}, {}
    assert spd._iterate(A, b, 1e-10, plain, exact_preconditioner(A)) is None
    assert plain["corrections"] == spd.CORRECTION_ROUNDS and plain["last_correction"] > 1e-10
    x = spd._iterate(A, b, 1e-10, extra, exact_preconditioner(A), accurate_rounds=spd.ACCURATE_ROUNDS)
    assert x is not None and extra["accurate"] == 2 and extra["last_correction"] <= 1e-15
    reference = exact_solution(A, b)
    assert np.abs(x - reference).max() <= 1e-15 * np.abs(reference).max()


def test_r4_the_elastic_repeated_solve_takes_the_accurate_corrections():
    A, b = chain(1000, 1e4), np.ones(1000)
    built = []
    repeated = spd.RepeatedSolve(A, lambda: built.append(1) or spla.splu(A.tocsc()), correction_limit=1e-10,
                                 preconditioner=exact_preconditioner(A))
    x = repeated.solve(b)
    assert (repeated.iterated, repeated.factorizations, built) == (1, 0, [])
    assert repeated.last["accurate"] == 2
    assert spd.residual_measure(A, x, b, np.arange(1000)) <= spd.RESIDUAL_LIMIT


def test_r5_the_heat_iteration_takes_no_accurate_correction(monkeypatch):
    seen = []
    inner = spd._iterate
    monkeypatch.setattr(spd, "_iterate", lambda *a, **k: seen.append(k.get("accurate_rounds", 0)) or inner(*a, **k))
    A = (sp.diags([-np.ones(29), 2.0 * np.ones(30), -np.ones(29)], [-1, 0, 1]) * 1.0).tocsr()
    K = sp.block_diag([sp.csr_matrix([[1.0]]), A, sp.csr_matrix([[1.0]])]).tocsr()
    spd.iterate_dirichlet(K, np.ones(32), {0: 0.0, 31: 0.0}, correction_limit=1e-10)
    assert seen == [0]
