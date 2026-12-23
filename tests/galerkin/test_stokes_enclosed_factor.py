"""The factorization of enclosed 2D flows (galerkin._saddle_point._EnclosedFactor): the zero-mean pressure condition
is solved apart from the sparse LU. Each check compares it with the LU of the whole system, multiplier row included."""

import numpy as np
import pytest
from scipy.sparse.linalg import splu

import galerkin._saddle_point as common
import stokes_cases as sc
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.stokes import solve_stokes

WALLS = ("bottom", "right", "top", "left")


def _whole(system, first_pressure, mean, ordering):
    return splu(system, permc_spec=ordering)


def _cavity(n=12, axisymmetric=False):
    walls = {k: (0.0, 0.0) for k in WALLS}
    if axisymmetric:                                                   # the left side is the axis r = 0
        walls.pop("left")
    walls["top"] = lambda x, y: np.stack([4 * x * (1 - x), 0 * x], -1)
    force = (lambda x, y: np.stack([np.sin(3 * y), x * x], -1))
    return dict(mesh=sc.box_mesh(1.0, 1.0, n, n), dynamic_viscosity=0.1, prescribed_velocity=walls,
                body_force_density=force, **({"coordinate_system": "axisymmetric"} if axisymmetric else {}))


def _both(monkeypatch, solve):
    new = solve()
    monkeypatch.setattr(common, "_EnclosedFactor", _whole)
    return new, solve()


def _spread(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(np.asarray(b))))


@pytest.mark.parametrize("axisymmetric", [False, True])
def test_stokes_agrees_with_the_factor_of_the_whole_system(monkeypatch, axisymmetric):
    case = _cavity(axisymmetric=axisymmetric)
    mesh = case.pop("mesh")
    new, old = _both(monkeypatch, lambda: solve_stokes(mesh, **case))
    assert _spread(new.velocity, old.velocity) <= 1e-12
    assert _spread(new.pressure, old.pressure) <= 1e-11


def test_navier_stokes_agrees_with_the_factor_of_the_whole_system(monkeypatch):
    case = _cavity()
    mesh = case.pop("mesh")
    new, old = _both(monkeypatch, lambda: solve_navier_stokes(mesh, mass_density=20.0, **case))
    assert _spread(new.velocity, old.velocity) <= 1e-12
    assert _spread(new.pressure, old.pressure) <= 1e-11


def test_one_application_solves_the_whole_system(monkeypatch):
    # a right-hand side with a net source and a nonzero mean, which no flow has: the multiplier and the shift both work
    seen = []

    class Spy(common._EnclosedFactor):
        def __init__(self, system, first_pressure, mean, ordering):
            super().__init__(system, first_pressure, mean, ordering)
            seen.append((system, self))

    monkeypatch.setattr(common, "_EnclosedFactor", Spy)
    case = _cavity()
    solve_stokes(case.pop("mesh"), **case)
    system, factor = seen[0]
    b = np.random.default_rng(3).normal(size=system.shape[0])
    x = factor.solve(b)
    assert np.max(np.abs(system @ x - b)) <= 1e-10 * np.max(abs(system) @ np.abs(x) + np.abs(b))
    assert abs(x[-1]) > 1e-3
    whole = splu(system, permc_spec="COLAMD")
    assert factor.lu.L.nnz + factor.lu.U.nnz < whole.L.nnz + whole.U.nnz


def test_a_flow_with_an_open_boundary_does_not_use_it(monkeypatch):
    def refuse(*args):
        raise AssertionError("an open flow must keep the plain LU")

    monkeypatch.setattr(common, "_EnclosedFactor", refuse)
    case = _cavity()
    case["prescribed_velocity"].pop("right")
    solve_stokes(case.pop("mesh"), **case)
