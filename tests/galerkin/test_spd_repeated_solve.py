# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin._spd_solve.RepeatedSolve``: one operator, several right-hand sides, one direct factorization at most.

Each right-hand side is solved by the iteration that the steady 3D heat solve uses (its branches are
pinned in ``test_thermal3d_iterative_solve.py``) and checked by its max-norm residual. The caller's
factorization is built once, at the first of: an iteration that is not accepted, the summed
iterations above the budget ``iteration_cap(n) * n // 10,000`` (looked at before a solve starts), or
``use_direct()``; from then on it solves every right-hand side. Small matrices only; a counted
stand-in takes the place of the factorization.
"""
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._spd_solve as spd


def chain(n=60):
    return sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csc")


class Direct:
    """Counts how often the factorization is built and used."""

    def __init__(self, matrix):
        self.matrix, self.built, self.solved = matrix, 0, 0

    def __call__(self):
        self.built += 1
        factor = spla.splu(self.matrix)
        return type("Factor", (), {"solve": lambda _, b: self._solve(factor, b)})()

    def _solve(self, factor, b):
        self.solved += 1
        return factor.solve(b)


def solver(matrix=None):
    matrix = chain() if matrix is None else matrix
    direct = Direct(matrix)
    repeated = spd.RepeatedSolve(matrix, direct, correction_limit=1e-10)
    assert repeated.budget == spd.iteration_cap(matrix.shape[0]) * matrix.shape[0] // spd.ITERATIVE_ABOVE
    repeated.budget = 10 ** 9                 # the budget is sized for more than 10,000 unknowns; its own test sets it
    return repeated, direct


def test_accepted_right_hand_sides_build_no_factorization():
    repeated, direct = solver()
    for scale in (1.0, 3.0, 1e-11):
        b = scale * np.linspace(1.0, 2.0, 60)
        x = repeated.solve(b)
        np.testing.assert_allclose(repeated.matrix @ x, b, rtol=0, atol=1e-12 * abs(b).max() * 60 ** 2)
    assert (repeated.iterated, repeated.factorizations, direct.built, direct.solved) == (3, 0, 0, 0)
    assert repeated.iterations > 0 and 1 <= repeated.last["corrections"] <= 2


def test_the_first_iteration_that_is_not_accepted_builds_the_factorization_for_good(monkeypatch):
    repeated, direct = solver()
    b = np.linspace(1.0, 2.0, 60)
    first = repeated.solve(b)
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)            # the next solve cannot converge
    second = repeated.solve(2.0 * b)
    monkeypatch.undo()                                                # the iteration could converge again; it is not asked
    third = repeated.solve(b)
    assert (repeated.iterated, repeated.factorizations, direct.built, direct.solved) == (1, 1, 1, 2)
    exact = spla.splu(repeated.matrix.tocsc())
    assert second.tobytes() == exact.solve(2.0 * b).tobytes() and third.tobytes() == exact.solve(b).tobytes()
    assert first.tobytes() != third.tobytes()                         # the same load, by the two paths


def test_the_budget_is_looked_at_before_a_solve_starts(monkeypatch):
    repeated, direct = solver()
    b = np.linspace(1.0, 2.0, 60)
    repeated.solve(b)
    one = repeated.iterations
    repeated.budget = 2 * one - 1                                     # room for a second solve to start, not a third
    repeated.solve(b)
    assert (repeated.iterations, repeated.iterated, direct.built) == (2 * one, 2, 0)
    repeated.solve(b)
    assert (repeated.iterations, repeated.iterated, direct.built, direct.solved) == (2 * one, 2, 1, 1)
    at_budget, _ = solver()
    at_budget.budget = one                                            # "exceeding": equal to the budget still iterates
    at_budget.solve(b), at_budget.solve(b)
    assert at_budget.iterated == 2


def test_use_direct_builds_once_and_ends_the_iteration():
    repeated, direct = solver()
    assert repeated.use_direct() is repeated.use_direct()
    repeated.solve(np.ones(60))
    assert (repeated.iterated, repeated.iterations, repeated.factorizations, direct.built, direct.solved) == (0, 0, 1, 1, 1)


def test_an_iterated_vector_above_the_residual_limit_goes_to_the_factorization(monkeypatch):
    repeated, direct = solver()
    inner = spd._iterate
    monkeypatch.setattr(spd, "_iterate", lambda *args, **kw: inner(*args, **kw) * (1.0 + 1e-6))  # a stand-in: off by 1e-6
    b = np.ones(60)
    x = repeated.solve(b)
    assert (repeated.iterated, direct.built) == (0, 1)
    assert x.tobytes() == spla.splu(repeated.matrix.tocsc()).solve(b).tobytes()


def test_right_hand_sides_that_are_zero_or_not_finite():
    repeated, direct = solver()
    assert np.array_equal(repeated.solve(np.zeros(60)), np.zeros(60))
    assert (repeated.iterated, repeated.iterations, direct.built) == (1, 0, 0)
    bad = np.ones(60)
    bad[7] = np.nan
    assert np.isnan(repeated.solve(bad)).any()                        # whatever the factorization returns
    assert (repeated.iterated, direct.built) == (1, 1)


@pytest.mark.parametrize("scale,entered", [(2.0 ** -961, False), (2.0 ** -960, True)])
def test_a_diagonal_below_the_floor_is_not_iterated(scale, entered):
    matrix = sp.csc_array(sp.diags_array(np.array([1.0, 2.0, 4.0, 8.0])) * scale)        # powers of two: exact
    repeated, direct = solver(matrix)
    x = repeated.solve(np.array([1.0, 2.0, 4.0, 8.0]) * scale)
    assert np.array_equal(x, np.ones(4))
    assert (repeated.iterated, direct.built) == ((1, 0) if entered else (0, 1))


def test_an_iterated_vector_between_the_residual_limit_and_a_hundred_times_it_is_not_accepted(monkeypatch):
    repeated, direct = solver()
    b = np.ones(60)
    exact = spla.splu(repeated.matrix.tocsc()).solve(b)
    everywhere = np.arange(60)
    scale = float(np.max(abs(repeated.matrix) @ np.abs(exact) + np.abs(b)))
    off = exact * (1.0 + 1e-11 * scale)                                # residual 1e-11 scale: a measure of about 1e-11
    measure = spd.residual_measure(repeated.matrix, off, b, everywhere)
    assert spd.RESIDUAL_LIMIT == 1e-12 and 2e-12 < measure < 5e-11
    monkeypatch.setattr(spd, "_iterate", lambda *args, **kw: off.copy())  # a stand-in for an "accepted" iteration
    x = repeated.solve(b)
    assert (repeated.iterated, direct.built) == (0, 1) and x.tobytes() == exact.tobytes()


def test_a_factorization_that_raises_is_attempted_once(monkeypatch):
    attempts = []

    def refuses():
        attempts.append(1)
        raise ValueError("singular")
    repeated = spd.RepeatedSolve(chain(), refuses, correction_limit=1e-10)
    repeated.budget = 10 ** 9
    b = np.ones(60)
    repeated.solve(b)                                                  # accepted: nothing is factored
    monkeypatch.setattr(spd, "iteration_cap", lambda n: 3)
    for _ in range(3):
        with pytest.raises(ValueError, match="^singular$"):
            repeated.solve(b)
    with pytest.raises(ValueError, match="^singular$"):
        repeated.use_direct()
    assert attempts == [1] and repeated.factorizations == 0 and repeated.iterated == 1
    monkeypatch.undo()                                                 # the iteration could converge again; it is not asked
    with pytest.raises(ValueError, match="^singular$"):
        repeated.solve(b)
    assert attempts == [1] and repeated.iterated == 1


@pytest.mark.parametrize("exponent,accepted", [(-40, True), (-37, False)])
def test_the_residual_limit_from_both_sides(monkeypatch, exponent, accepted):
    """The identity with a right-hand side of ones and the stand-in vector 1 + 2^k: the residual is 2^k
    and the measure 2^k / (2 + 2^k), 4.5e-13 for k = -40 and 3.6e-12 for k = -37, a factor of about
    three inside and outside 1e-12. Every number involved is a sum or product of powers of two that is
    exact in double precision, and the one division is correctly rounded: the same in every setting."""
    matrix = sp.csc_array(sp.eye_array(4))
    repeated, direct = solver(matrix)
    b = np.ones(4)
    off = b + 2.0 ** exponent
    measure = spd.residual_measure(repeated.matrix, off, b, np.arange(4))
    assert measure == 2.0 ** exponent / (2.0 + 2.0 ** exponent) and (measure <= 1e-12) == accepted
    monkeypatch.setattr(spd, "_iterate", lambda *args, **kw: off.copy())
    x = repeated.solve(b)
    assert (repeated.iterated, direct.built) == ((1, 0) if accepted else (0, 1))
    assert np.array_equal(x, off if accepted else b)


def test_the_early_stop_is_three_fifths_of_the_cap():
    assert [spd.first_solve_limit(cap) for cap in (1, 3, 5, 2_403, 2_647)] == [1, 1, 3, 1_441, 1_588]


@pytest.mark.parametrize("preconditioner", [None, "own"])
def test_the_early_stop_ends_only_a_first_solve_past_its_limit(monkeypatch, preconditioner):
    """The limit put at, and one below, what the first solve needs: the same bits, or the factorization there."""
    matrix, b, solves = chain(), np.linspace(1.0, 2.0, 60), []
    options = {} if preconditioner is None else {
        "preconditioner": lambda matrix_exponent: (lambda r: r / 2.0 ** (1 - matrix_exponent), 1)}
    inner = spd.pcg

    def counted(*args):
        out = inner(*args)
        solves.append(out[2])
        return out
    monkeypatch.setattr(spd, "pcg", counted)

    def solve(stop_early):
        solves.clear()
        direct = Direct(matrix)
        repeated = spd.RepeatedSolve(matrix, direct, correction_limit=1e-10, stop_early=stop_early, **options)
        repeated.budget = 10 ** 9
        return repeated.solve(b), repeated, direct
    x, _, _ = solve(False)
    needed = solves[0]
    assert len(solves) >= 2 and needed > 3
    monkeypatch.setattr(spd, "first_solve_limit", lambda cap: needed)
    at, repeated, direct = solve(True)
    assert at.tobytes() == x.tobytes() and (repeated.iterated, direct.built) == (1, 0)
    monkeypatch.setattr(spd, "first_solve_limit", lambda cap: needed - 1)
    below, repeated, direct = solve(True)
    assert (repeated.iterated, repeated.iterations, solves, direct.built) == (0, needed - 1, [needed - 1], 1)
    assert below.tobytes() == spla.splu(matrix.tocsc()).solve(b).tobytes()
    without, repeated, direct = solve(False)                           # not asked for: the limit is not looked at
    assert without.tobytes() == x.tobytes() and (repeated.iterated, direct.built) == (1, 0)
