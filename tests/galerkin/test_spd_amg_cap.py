# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elastic AMG iteration's own cap (``galerkin._spd_solve.amg_iteration_cap``): ``iteration_cap(n)``, at most
``AMG_ITERATION_CAP`` = 2,500. An AMG iteration costs far more than a diagonal one, so the diagonal's cap
(ceil(100 n^(1/3)), 5,994 at 215,000 unknowns) let a system that is not accepted run past a run's time limit
before saying so. ``RepeatedSolve(cap=...)`` carries it; without ``cap`` nothing changes.
"""
import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin._spd_solve as spd


def chain(n=60):
    return sp.diags_array([-np.ones(n - 1), 2.0 * np.ones(n), -np.ones(n - 1)], offsets=[-1, 0, 1], format="csc")


class Direct:
    def __init__(self, matrix):
        self.matrix, self.built = matrix, 0

    def __call__(self):
        self.built += 1
        return spla.splu(self.matrix)


def test_the_amg_cap_is_the_iteration_cap_at_most_2500():
    assert spd.AMG_ITERATION_CAP == 2_500
    assert spd.iteration_cap(15_625) == 2_500 and spd.iteration_cap(15_624) == 2_500
    for n in (10_001, 12_000, 15_624, 15_625):
        assert spd.amg_iteration_cap(n) == spd.iteration_cap(n)
    for n in (15_626, 215_313, 973_038, 10 ** 7):
        assert spd.amg_iteration_cap(n) == 2_500 < spd.iteration_cap(n)
    # the largest total of an accepted AMG solve measured on the CAD path, 701 over two right-hand sides (a
    # 629,364-unknown NIST part), is at most half of the first solve's limit under stop_early
    assert 2 * 701 <= spd.first_solve_limit(spd.AMG_ITERATION_CAP) == 1_500


def test_a_repeated_solve_without_a_cap_is_unchanged():
    matrix = chain()
    repeated = spd.RepeatedSolve(matrix, Direct(matrix), correction_limit=1e-10)
    assert repeated.cap is None
    assert repeated.budget == spd.iteration_cap(60) * 60 // spd.ITERATIVE_ABOVE


@pytest.mark.parametrize("preconditioner", [None, "own"])
def test_a_given_cap_bounds_each_iteration_and_its_budget(preconditioner):
    """The cap put at, and one below, what the solve needs in all: the same bits, or the factorization there."""
    matrix, b = chain(), np.linspace(1.0, 2.0, 60)
    options = {} if preconditioner is None else {
        "preconditioner": lambda matrix_exponent: (lambda r: r / 2.0 ** (1 - matrix_exponent), 1)}

    def solve(cap):
        direct = Direct(matrix)
        repeated = spd.RepeatedSolve(matrix, direct, correction_limit=1e-10, cap=cap, **options)
        if cap is not None:
            assert repeated.budget == cap * 60 // spd.ITERATIVE_ABOVE
        repeated.budget = 10 ** 9                 # sized for more than 10,000 unknowns; not what is tested here
        return repeated.solve(b), repeated, direct
    x, repeated, direct = solve(None)
    needed = repeated.iterations
    assert (repeated.iterated, direct.built) == (1, 0) and needed > 3
    at, repeated, direct = solve(needed)
    assert at.tobytes() == x.tobytes() and (repeated.iterated, repeated.iterations, direct.built) == (1, needed, 0)
    below, repeated, direct = solve(needed - 1)
    assert (repeated.iterated, direct.built) == (0, 1) and repeated.iterations <= needed - 1
    assert below.tobytes() == spla.splu(matrix.tocsc()).solve(b).tobytes()


def test_the_elastic_amg_iteration_takes_the_amg_cap(monkeypatch):
    pytest.importorskip("pyamg")
    from test_elasticity3d_iterative_solve import cube, strain_of
    mesh, _, build = cube(16, preconditioner="amg")
    system = build()
    unknowns = system.factor.unknowns
    assert unknowns > spd.ITERATIVE_ABOVE and system.factor.cap == spd.amg_iteration_cap(unknowns)
    assert cube(16)[2]().factor.cap is None                       # the diagonal iteration keeps its cap
    system.fields(strain_of(mesh))
    assert system.factor.iterated >= 1 and system.factor.factorizations == 0
    # a cap below what the system needs: without the factorization the solve is refused, with it it is factored
    monkeypatch.setattr(spd, "AMG_ITERATION_CAP", 3)
    starved = cube(16, preconditioner="amg", direct_fallback=False)[2]()
    assert starved.factor.cap == 3
    with pytest.raises(ValueError, match="direct_fallback is off"):
        starved.fields(strain_of(mesh))
    factored = cube(16, preconditioner="amg")[2]()
    factored.fields(strain_of(mesh))
    assert factored.factor.factorizations == 1 and factored.factor.iterated == 0
