"""The 2D convection matrix kept between a residual and the next system (galerkin._navier_stokes_common.oseen):
the kept matrix is returned only for the same velocity and density, and equals a fresh assembly bit for bit."""

import numpy as np

import galerkin._navier_stokes_common as common
import stokes_cases as sc


def _problem(density=2.0):
    walls = {k: (0.0, 0.0) for k in ("bottom", "right", "top", "left")}
    return common.NavierStokes(sc.box_mesh(1.0, 1.0, 4, 4), density, 1.0, walls, None, None)


def _same(a, b):
    return all(np.array_equal(getattr(a, k), getattr(b, k)) for k in ("data", "indices", "indptr"))


def test_the_same_velocity_reuses_the_matrix_and_another_does_not():
    problem = _problem()
    u, v = np.random.default_rng(1).normal(size=(2, 2 * problem.n2))
    first = problem.oseen(u)
    assert problem.oseen(u.copy()) is first
    assert _same(problem.oseen(v), _problem().oseen(v))
    assert _same(problem.oseen(u), first)


def test_a_velocity_changed_in_place_is_assembled_again():
    problem = _problem()
    u = np.random.default_rng(2).normal(size=2 * problem.n2)
    problem.oseen(u)
    u[3] += 1.0
    assert _same(problem.oseen(u), _problem().oseen(u))


def test_a_new_density_is_assembled_again():
    problem = _problem()
    u = np.random.default_rng(3).normal(size=2 * problem.n2)
    problem.oseen(u)
    problem.weights_rho = _problem(5.0).weights_rho                      # as galerkin.level_set's set_phase does
    assert _same(problem.oseen(u), _problem(5.0).oseen(u))
