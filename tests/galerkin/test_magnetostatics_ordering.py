# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The symmetric ordering and the refinement step of 2D linear magnetostatics (galerkin.core.solve.RefinedFactor)."""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin.core import solve as core_solve
from galerkin.magnetostatics import solve_magnetostatics
from galerkin.mesh import rectangle_mesh

SPD = {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}


def _solve(axisymmetric, order):
    mesh = rectangle_mesh(1.0, 0.9, 20, 18)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    mesh.regions = (np.abs(centre - 0.5) < 0.2).all(axis=1).astype(int)
    mesh.region_names = ["air", "iron"]
    options = {"coordinate_system": "axisymmetric"} if axisymmetric else {}
    return solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "iron": 1e3}, current_density=1e6,
                                prescribed_magnetic_vector_potential={"right": 0.0}, element_order=order, **options)


def _watch(monkeypatch, answer=lambda options: options):
    seen = []

    def factor(matrix, **options):
        seen.append(options)
        return splu(matrix, **answer(options))
    monkeypatch.setattr(core_solve, "splu", factor)
    return seen


@pytest.mark.parametrize("axisymmetric", [False, True])
@pytest.mark.parametrize("order", [1, 2])
def test_the_potential_agrees_with_the_default_ordering(axisymmetric, order, monkeypatch):
    seen = _watch(monkeypatch, lambda options: {})
    before = _solve(axisymmetric, order).magnetic_vector_potential
    monkeypatch.undo()
    after = _solve(axisymmetric, order).magnetic_vector_potential
    assert seen == [SPD]
    assert np.max(np.abs(after - before)) <= 1e-10*np.max(np.abs(before))


def test_an_exactly_singular_factor_goes_back_to_the_default_ordering(monkeypatch):
    def singular(options):
        if "options" in options:
            raise RuntimeError("Factor is exactly singular")
        return options
    seen = _watch(monkeypatch, singular)
    assert np.isfinite(_solve(False, 1).magnetic_vector_potential).all()
    assert seen == [SPD, {"permc_spec": "COLAMD"}]


def test_a_refined_solve_removes_the_error_of_its_factor():
    """A factor of a slightly different matrix: one step leaves the square of its error."""
    n = 50
    matrix = sp.diags_array([np.full(n - 1, -1.0), np.full(n, 2.5), np.full(n - 1, -1.0)], offsets=[-1, 0, 1]).tocsc()
    exact = np.cos(np.arange(n))
    rough = splu((1.001*matrix).tocsc())
    plain = np.max(np.abs(rough.solve(matrix @ exact) - exact))
    refined = np.max(np.abs(core_solve.RefinedFactor(rough, matrix).solve(matrix @ exact) - exact))
    assert plain > 5e-4 and refined < 2e-6
