# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Where 3D elasticity takes the factor by dense fronts (``galerkin.core.cholesky``)."""
import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import QuadraticMesh3D
from galerkin import _elasticity3d as e3
from galerkin.core.cholesky import CholeskyFactor, NotPositive
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3)


def held(mesh):
    return {(int(i), axis): 0.0 for i in np.flatnonzero(np.asarray(mesh.nodes)[:, 2] < 1e-12) for axis in range(3)}


def slender(cells=4):
    """A ten-node block that reaches 4 times its thickness, so that it is factored at construction."""
    mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 4.0, cells, cells, 4 * cells))
    return mesh, dict(prescribed_displacement=held(mesh), body_force_density=(1e4, 0.0, 0.0), **STEEL)


def test_elasticity_takes_it_from_the_limit_on(monkeypatch):
    mesh, given = slender()
    made, fronts, superlu = [], e3.CholeskyFactor, e3.splu
    monkeypatch.setattr(e3, "CholeskyFactor", lambda *a: made.append("fronts") or fronts(*a))
    monkeypatch.setattr(e3, "splu", lambda *a, **k: made.append("superlu") or superlu(*a, **k))
    solve_elasticity_3d(mesh, **given)
    assert made == ["superlu"]                                                        # a small section: the bits of before
    before = solve_elasticity_3d(mesh, **given).displacement
    monkeypatch.setattr(e3, "FRONTS_COUPLINGS", 0)
    made.clear()
    after = solve_elasticity_3d(mesh, **given).displacement
    assert made == ["fronts"] and np.abs(after - before).max() <= 1e-10 * np.abs(before).max()


def test_a_pivot_that_is_not_positive_leaves_the_matrix_to_superlu(monkeypatch):
    mesh, given = slender(2)
    before = solve_elasticity_3d(mesh, **given).displacement
    monkeypatch.setattr(e3, "FRONTS_COUPLINGS", 0)

    def fails(*_a):
        raise NotPositive("a pivot")
    monkeypatch.setattr(e3, "CholeskyFactor", fails)
    assert np.array_equal(solve_elasticity_3d(mesh, **given).displacement, before)
    singular = sp.csc_matrix(np.zeros((6, 6)))
    monkeypatch.setattr(e3, "CholeskyFactor", CholeskyFactor)
    with pytest.raises(ValueError, match="singular supported elastic system"):
        e3.factor_operator(singular, points=np.arange(18.0).reshape(6, 3), groups=np.arange(6))
