# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elimination order of the 3D Taylor-Hood direct solves (galerkin._saddle_point.Elimination) against partial pivoting.

The bound of 1e-10 on the agreement was registered before any answer was compared.
"""
import warnings

import numpy as np
import pytest

import test_stokes3d_minres as cases
from galerkin import _saddle_point
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes3d import solve_stokes_3d

AGREEMENT = 1e-10
FIELDS = ("velocity", "pressure")


def _partial(monkeypatch, solve):
    with monkeypatch.context() as patch:
        patch.setattr(_saddle_point.Elimination, "pays", lambda self, matrix: False)
        return solve()


def _spread(a, b):
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


@pytest.mark.parametrize("name", ["D1 b1 n4", "D2 mu13 n4", "E1", "E2"])
def test_stokes_agrees_with_partial_pivoting(name, monkeypatch):
    mesh, kwargs = cases.CASES[name]()
    new = solve_stokes_3d(mesh, **kwargs)
    old = _partial(monkeypatch, lambda: solve_stokes_3d(mesh, **kwargs))
    for field in FIELDS:
        assert _spread(getattr(new, field), getattr(old, field)) <= AGREEMENT, field


@pytest.mark.parametrize("name", ["D1 b1 n4", "E2"])
def test_navier_stokes_agrees_and_makes_its_order_once(name, monkeypatch):
    mesh, kwargs = cases.CASES[name]()
    kwargs["mass_density"] = 20.0
    made, order = [], _saddle_point.nested_dissection
    monkeypatch.setattr(_saddle_point, "nested_dissection", lambda *a, **k: made.append(1) or order(*a, **k))
    new = solve_navier_stokes_3d(mesh, **kwargs)
    assert made == [1] and new.iteration_count >= 2
    old = _partial(monkeypatch, lambda: solve_navier_stokes_3d(mesh, **kwargs))
    assert new.iteration_count == old.iteration_count
    for field in FIELDS:
        assert _spread(getattr(new, field), getattr(old, field)) <= AGREEMENT, field


@pytest.mark.parametrize("name", ["D2 mu13 n4", "E2"])
def test_no_row_is_exchanged_and_the_factor_is_smaller(name):
    mesh, kwargs = cases.CASES[name]()
    factors = cases.factored(*cases.system_of(mesh, kwargs)[2:])
    inner, elimination, system = factors.lu.lu if factors.gauge else factors.lu, factors.elimination, factors.system
    assert factors.dissected
    assert np.array_equal(inner.lu.perm_r, inner.lu.perm_c)
    assert np.array_equal(np.sort(elimination.order), np.arange(system.shape[0] - 2 * factors.gauge))
    assert inner.nnz < _saddle_point.splu(system, permc_spec="COLAMD").nnz


class _Wrong:
    """A factor of the wrong matrix."""
    def __init__(self, lu):
        self.lu = lu

    def solve(self, b, trans="N"):
        return 3.0 * self.lu.solve(b, trans)


@pytest.mark.parametrize("failure", ["singular", "wrong"])
@pytest.mark.parametrize("name", ["D1 b1 n4", "E2"])
def test_a_failed_factor_leaves_the_solve_to_partial_pivoting(name, failure, monkeypatch, caplog):
    mesh, kwargs = cases.CASES[name]()
    calls = [lambda: solve_stokes_3d(mesh, **kwargs), lambda: solve_navier_stokes_3d(mesh, mass_density=1.0, **kwargs)]
    old = [_partial(monkeypatch, call) for call in calls]

    def splu(matrix, _real=_saddle_point.splu, **options):
        if options["permc_spec"] != "NATURAL":
            return _real(matrix, **options)
        if failure == "singular":
            raise RuntimeError("Factor is exactly singular")
        return _Wrong(_real(matrix, **options))
    monkeypatch.setattr(_saddle_point, "splu", splu)
    for call, before in zip(calls, old):
        caplog.clear()
        with warnings.catch_warnings(), caplog.at_level("INFO", logger="galerkin"):
            warnings.filterwarnings("error", "(?s).*partial pivoting")            # a right answer is not warned of
            after = call()
        assert sum("partial pivoting" in r.getMessage() for r in caplog.records) == 1
        for field in FIELDS:
            assert np.array_equal(getattr(after, field), getattr(before, field)), field
