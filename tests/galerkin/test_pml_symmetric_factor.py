"""The symmetric factor of the mode search with coordinate factors (PML, bend), and its ways back to SciPy's default
factor (registered 2026-12-23). Each way back must give the default search's numbers bit for bit."""

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import galerkin._waveguide_kernels as kernels
from galerkin._waveguide_kernels import solve_modes
from test_waveguide_static_roots import K0, N_TARGET, slab


def _search():
    mesh, eps, walls, coords = slab()
    n, _, et, ez = solve_modes(mesh, eps, K0, N_TARGET, num_modes=4, pec_nodes=walls, coordinate_factors=coords.factors)
    return n, et, ez


@pytest.fixture
def default():
    """The search with the default factor only."""
    with pytest.MonkeyPatch.context() as patch:
        factor = kernels._factor
        patch.setattr(kernels, "_factor", lambda matrix, symmetric=False: factor(matrix))
        return _search()


def _identical(a, b):
    return all(np.array_equal(x, y) for x, y in zip(a, b))


def test_the_symmetric_search_agrees_with_the_default_one(default, monkeypatch):
    used, factor = [], kernels._factor

    def spy(matrix, symmetric=False):
        lu, taken = factor(matrix, symmetric)
        used.append(taken)
        return lu, taken
    monkeypatch.setattr(kernels, "_factor", spy)
    new = _search()
    assert used == [True, True]                                          # the shifted matrix and the nodal block
    assert len(new[0]) == len(default[0])
    assert np.max(np.abs(new[0] - default[0]) / np.abs(default[0])) <= 1e-10


@pytest.mark.parametrize("fault", ["singular", "check solve", "nonfinite", "pairs"])
def test_each_way_back_gives_the_default_search(default, fault, monkeypatch):
    class Bad:
        def __init__(self, lu):
            self.lu = lu

        def solve(self, b):
            x = self.lu.solve(b)
            return x * np.nan if fault == "nonfinite" else x * (1 + 1e-6 * np.cos(np.arange(len(x))))

    def bad(matrix, **options):
        if not options:
            return splu(matrix)
        if fault == "singular":
            raise RuntimeError("Factor is exactly singular")
        return Bad(splu(matrix, **options))
    monkeypatch.setattr(kernels.spla, "splu", bad)
    if fault == "pairs":                                                  # the check solve lets the bad factor through
        monkeypatch.setattr(kernels, "SYMMETRIC_BACKWARD_ERROR", np.inf)
    assert _identical(_search(), default)


def test_an_asymmetric_matrix_gets_the_default_factor():
    matrix = sp.csc_array(np.array([[4.0, 1.0], [1.0 + 1e-9, 3.0]], dtype=complex))
    assert kernels._factor(matrix, True)[1] is False
    assert kernels._factor(((matrix + matrix.T) / 2).tocsc(), True)[1] is True


def test_an_unstable_diagonal_pivot_is_caught_by_the_check_solve():
    # the threshold of a hundredth keeps small pivots; growth over many steps is what the check solve is for
    rng = np.random.default_rng(4)
    grew = 0
    for _ in range(200):
        a = rng.normal(size=(30, 30)) + 1j * rng.normal(size=(30, 30))
        a = a + a.T
        np.fill_diagonal(a, 0.011 * np.abs(a).max(axis=0) * np.exp(1j * rng.uniform(0, 6, 30)))
        matrix = sp.csc_array(a)
        lu, taken = kernels._factor(matrix, True)
        grew += not taken
        assert kernels._check_solve(matrix, lu) <= 1e-12
    assert grew < 200


def test_a_search_without_coordinate_factors_keeps_the_default_factor(monkeypatch):
    seen = []

    def spy(matrix, **options):
        seen.append(options)
        return splu(matrix, **options)
    monkeypatch.setattr(kernels.spla, "splu", spy)
    mesh, eps, walls, _ = slab()
    solve_modes(mesh, eps, K0, N_TARGET, num_modes=2, pec_nodes=walls)
    assert seen and all(options == {} for options in seen)
