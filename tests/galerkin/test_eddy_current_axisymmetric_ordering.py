"""The symmetric ordering of the axisymmetric eddy-current factor (galerkin.eddy_current_axisymmetric._solve_block)
against SciPy's default ordering and partial pivoting, and its way back to them (registered 2026-12-23)."""

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import eddy_current_axisymmetric_cases as cases
import galerkin.eddy_current_axisymmetric as ec


@pytest.fixture
def factors(monkeypatch):
    """The options of every factor made in the module."""
    seen = []

    def spy(matrix, **options):
        seen.append(options.get("permc_spec", "default"))
        return splu(matrix, **options)
    monkeypatch.setattr(ec, "splu", spy)
    return seen


@pytest.mark.parametrize("mu_r", [1.0, 1e3])
@pytest.mark.parametrize("frequency", [0.0, 50.0, 1e5])
def test_potentials_and_impedance_agree_with_the_default_ordering(factors, frequency, mu_r):
    mesh = cases.plate_mesh(1e-3, 0, thickness=1e-3, box=40e-3)
    problem = ec.Problem(mesh, {"coil": 0.0, "plate": cases.PLATE_SIGMA, "air": 0.0},
                         {"coil": 1.0, "plate": mu_r, "air": 1.0}, {"coil": ("coil", cases.COIL["turns"])}, {"box": 0.0})
    omega, free = 2*np.pi*frequency, problem.free
    new = problem.unit_potentials(omega)
    assert factors == ["MMD_AT_PLUS_A"]
    operator = problem.system.K if omega == 0 else problem.system.K + 1j*omega*problem.mass
    old = np.zeros_like(new)
    old[free] = splu(operator[free][:, free].tocsc()).solve(problem.loads[free].astype(new.dtype))
    assert np.max(np.abs(new - old)) <= 1e-12*np.max(np.abs(old))
    assert abs(problem.loads.T @ (new - old)).max() <= 1e-12*abs(problem.loads.T @ old).max()


def _block(pivot):
    matrix = np.array([[pivot, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 3.0]], dtype=complex)
    return sp.csc_matrix(matrix), np.array([[1.0], [2.0], [0.7]], dtype=complex)


@pytest.mark.parametrize("pivot", [1e-14, 1e-9])
def test_a_weak_pivot_goes_back_to_partial_pivoting(factors, pivot):
    block, rhs = _block(pivot)
    x = ec._solve_block(block, rhs)
    assert factors == ["MMD_AT_PLUS_A", "default"]
    assert np.array_equal(x, splu(block).solve(rhs))


def test_a_zero_diagonal_is_solved_accurately(factors):
    # SuperLU takes another pivot by itself where the diagonal is exactly zero
    block, rhs = _block(0.0)
    assert np.allclose(block @ ec._solve_block(block, rhs), rhs, rtol=1e-14, atol=0)


def test_a_factor_reported_singular_goes_back_to_partial_pivoting(monkeypatch):
    def refuse_symmetric(matrix, **options):
        if options:
            raise RuntimeError("Factor is exactly singular")
        return splu(matrix)
    monkeypatch.setattr(ec, "splu", refuse_symmetric)
    block, rhs = _block(2.0)
    assert np.array_equal(ec._solve_block(block, rhs), splu(block).solve(rhs))


def test_a_singular_block_is_still_refused_by_superlu(factors):
    with pytest.raises(RuntimeError, match="singular"):
        ec._solve_block(sp.csc_matrix(np.ones((2, 2), dtype=complex)), np.array([[1.0], [2.0]], dtype=complex))
    assert factors[-1] == "default"


@pytest.mark.skipif(np.finfo(np.longdouble).eps >= np.finfo(float).eps, reason="no extended precision on this platform")
def test_the_solution_is_refined_in_extended_precision(factors):
    """At relative permeability 100 either ordering alone leaves errors up to 1e-11 (measured 2026-12-23)."""
    mesh = cases.cylinder_mesh(0.3e-3, 1)
    problem = ec.Problem(mesh, {"cylinder": cases.SIGMA, "gap": 0.0, "coil": 0.0, "outside": 0.0},
                         {"cylinder": 100.0, "gap": 1.0, "coil": 1.0, "outside": 1.0}, {"coil": ("coil", 1.0)}, {})
    omega, free = 2*np.pi*cases.frequency_for(0.3e-3, mu_r=100.0), problem.free
    block = (problem.system.K + 1j*omega*problem.mass)[free][:, free].tocsc()
    rhs = problem.loads[free].astype(complex)
    x, lu, extended = ec._solve_block(block, rhs), splu(block), block.astype(np.clongdouble)
    exact = lu.solve(rhs)
    for _ in range(6):
        exact = exact + lu.solve((rhs - extended @ exact).astype(complex))
    assert np.max(np.abs(x - exact)) <= 1e-14*np.max(np.abs(exact))
    assert factors == ["MMD_AT_PLUS_A"]
