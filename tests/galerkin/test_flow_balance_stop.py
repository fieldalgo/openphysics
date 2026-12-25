# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One Newton solve more where a converged flow step or a steady species solve leaves the balance of the whole body open by more
than 1e-10 of its largest term (criteria registered 2026-12-24, before the code). The examples are judged in
tests/simcase/test_transient_flow.py (C5) and tests/simcase/test_species_transport2d_balance.py."""
import warnings

import numpy as np
import pytest

from galerkin import _flow_residual, _transient_flow
from galerkin import transient_navier_stokes3d as flow3d
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.transient_navier_stokes import OpenBalanceWarning, solve_transient_navier_stokes


def driven(dimension, density):
    """A flow started from rest by a moving lid and a body force, both ends open: ``(result, the imbalance of every step)``, formed from the result."""
    time = np.linspace(0.0, 0.5, 6)
    zero, force = (0.0,)*dimension, (1.0,) + (0.0,)*(dimension - 1)
    data = dict(mass_density=density, dynamic_viscosity=0.01, time=time, body_force_density=force)
    if dimension == 2:
        mesh, walls = rectangle_mesh(2.0, 1.0, 8, 4), {"bottom": zero, "top": lambda x, y, t: np.stack([x, 0*x], axis=-1)}
        result = solve_transient_navier_stokes(mesh, initial_velocity=lambda x, y: np.zeros(x.shape + (2,)), prescribed_velocity=walls, **data)
        problem = _transient_flow.Transient(mesh, density, 0.01, walls, None, force, 0.0)
        flat = result.velocity.transpose(0, 2, 1).reshape(len(time), -1)
        fixed = np.concatenate([np.array(sorted(problem.fixed)), np.array(sorted(problem.fixed)) + problem.n2])
        mass, oseen, add = problem.M, problem.oseen, lambda rows: rows.reshape(2, -1).sum(axis=1)
    else:
        mesh = box_mesh(2.0, 1.0, 1.0, 4, 2, 2)
        walls = {"z0": zero, "z1": lambda p, t: p[..., :1]*np.array([1.0, 0.5, 0.0])}
        result = flow3d.solve_transient_navier_stokes_3d(mesh, initial_velocity=lambda p: 0*p, prescribed_velocity=walls, **data)
        problem = flow3d._Transient(result.mesh, density, 0.01, walls, None, force, 0.0)
        flat, fixed = result.velocity.reshape(len(time), -1), problem.setup.keys
        mass, oseen, add = problem.M, problem.system.oseen, lambda rows: rows.reshape(-1, 3).sum(axis=0)
    left, dt = [], time[1] - time[0]
    for k in range(1, len(time)):
        problem.at_time(time[k])
        load = problem.load if dimension == 2 else problem.setup.load
        coefficient = (1.0 if k == 1 else 1.5)/dt
        history = mass @ (flat[0] if k == 1 else 2.0*flat[k - 1] - 0.5*flat[k - 2])/dt
        rows = problem.momentum(flat[k], result.pressure[k - 1], coefficient, history)
        rows = rows if dimension == 2 else rows[0]
        held = np.zeros(len(rows))
        held[fixed] = rows[fixed]
        terms = [held, load, coefficient*(mass @ flat[k]) - history, oseen(flat[k]) @ flat[k]]
        left.append(np.max(np.abs(add(rows - held)))/max(np.max(np.abs(add(term))) for term in terms))
    return result, np.array(left)


@pytest.mark.parametrize("dimension", [2, 3])
def test_an_open_balance_takes_one_solve_more_at_most(dimension, monkeypatch):
    result, left = driven(dimension, 1e-3)
    monkeypatch.setattr(_flow_residual, "BALANCE", np.inf)
    before, open_ = driven(dimension, 1e-3)
    assert open_.max() > 1e-10 >= left.max()
    assert before.iteration_count < result.iteration_count <= before.iteration_count + np.sum(open_ > 1e-10)
    assert np.max(np.abs(result.velocity - before.velocity)) <= 1e-8*np.max(np.abs(before.velocity))


@pytest.mark.parametrize("dimension", [2, 3])
def test_a_run_whose_balance_holds_is_the_same_bit_for_bit(dimension, monkeypatch):
    result, left = driven(dimension, 1e-2)
    monkeypatch.setattr(_flow_residual, "BALANCE", np.inf)
    before, _left = driven(dimension, 1e-2)
    assert left.max() <= 1e-10 and result.iteration_count == before.iteration_count
    assert np.array_equal(result.velocity, before.velocity) and np.array_equal(result.pressure, before.pressure)
    assert result.newton_residuals == before.newton_residuals


def test_a_further_solve_that_fails_or_does_not_help_leaves_the_state():
    left = iter([1e-9, 2e-9])
    assert _flow_residual.balanced("state", lambda state: "further", lambda state: True, lambda: next(left), True) == ("state", 1, 1e-9)

    for error in (ValueError, RuntimeError, MemoryError):
        def fails(state, error=error):
            raise error
        assert _flow_residual.balanced("state", fails, lambda state: True, lambda: 1e-9, True) == ("state", 1, 1e-9)
        assert _flow_residual.balanced("state", fails, lambda state: True, lambda: 1e-9, False) == ("state", 0, 1e-9)


@pytest.mark.parametrize("dimension", [2, 3])
def test_a_balance_that_stays_open_is_told_once(dimension, monkeypatch):
    """Where one solve more does not close the balance, the converged answer comes back and says so."""
    with monkeypatch.context() as patch:
        patch.setattr(_flow_residual, "BALANCE", np.inf)
        before, _left = driven(dimension, 1e-2)
    monkeypatch.setattr(_flow_residual, "imbalance", lambda *args: 2e-7)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result, _left = driven(dimension, 1e-2)
    found = [w for w in caught if w.category is OpenBalanceWarning]
    assert len(found) == 1 and "up to 2.0e-07 of its largest term, in 5 of 5 time steps (first step 1)" in str(found[0].message)
    assert found[0].filename == __file__
    assert np.array_equal(result.velocity, before.velocity)


def test_a_closed_balance_says_nothing():
    with warnings.catch_warnings():
        warnings.simplefilter("error", OpenBalanceWarning)
        for density in (1e-3, 1e-2):
            driven(2, density)
        _flow_residual.warn_open([0.0, 1e-10])
