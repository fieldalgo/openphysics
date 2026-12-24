# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warning of ``solve_hyperelastic_3d`` for an equilibrium that a body would leave, and the count behind it."""
import warnings

import numpy as np
import pytest
from scipy import sparse

from galerkin import QuadraticMesh3D, _inertia
from galerkin import hyperelasticity3d as hyper
from galerkin.mesh3d import box_mesh


def _pressed_column(press, *, length=3.0, cells=(2, 2, 6), **options):
    """A square column (1 m) between two plates that hold its ends, one of them moved by ``press`` times its length."""
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, length, *cells))
    z = np.asarray(mesh.nodes)[:, 2]
    held = {(int(n), c): 0.0 for n in np.flatnonzero((z < 1e-12) | (z > length - 1e-12)) for c in range(3)}
    held.update({(int(n), 2): -press*length for n in np.flatnonzero(z > length - 1e-12)})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solved = hyper.solve_neo_hookean_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=held,
                                            load_steps=4, **options)
    return solved, [w for w in caught if issubclass(w.category, hyper.UnstableEquilibriumWarning)]


def test_a_column_pressed_past_its_buckling_load_is_told_and_its_answer_kept():
    """The lowest eigenvalue of the tangent passes zero at 28.887 % (dense eigenvalues, bisection)."""
    below, told = _pressed_column(0.28)
    assert (below.unstable_modes, told) == (0, [])
    above, told = _pressed_column(0.30)
    assert above.unstable_modes == 2 and len(told) == 1 and "2 independent small motions lower" in str(told[0].message)
    unchecked, told = _pressed_column(0.30, check_stability=False)
    assert unchecked.unstable_modes is None and not told
    for name in ("displacement", "cauchy_stress", "reaction_force", "strain_energy_history"):
        np.testing.assert_array_equal(getattr(above, name), getattr(unchecked, name))


def test_a_slender_column_is_told_from_eulers_load_on():
    """Held at both ends, a square bar buckles at the strain pi^2 h^2 / (3 L^2); shear and the mesh move it by a few percent."""
    euler = np.pi**2/3/12**2
    for part, unstable in ((0.85, False), (1.15, True)):
        solved, told = _pressed_column(part*euler, length=12.0, cells=(1, 1, 12))
        assert (solved.unstable_modes > 0) is unstable is bool(told)


def test_the_count_is_that_of_the_eigenvalues():
    rng = np.random.default_rng(3)
    for n in (1, 7, 60, 200):
        a = sparse.random(n, n, min(1.0, 4/n), random_state=rng, data_rvs=rng.standard_normal)
        a = (a + a.T + sparse.diags(rng.normal(0.5, 1.0, n))).tocsc()
        expected = int((np.linalg.eigvalsh(a.toarray()) < 0).sum())
        assert _inertia.negative_eigenvalues(a) == expected
        assert _inertia.negative_eigenvalues(a, rng.permutation(n)) == expected
    assert _inertia.negative_eigenvalues(sparse.csc_matrix((0, 0))) == 0


def test_a_matrix_singular_but_for_rounding_is_not_called_indefinite():
    n = 50
    chain = sparse.diags([-np.ones(n - 1), np.r_[1.0, np.full(n - 2, 2.0), 1.0], -np.ones(n - 1)], [-1, 0, 1]).tocsc()
    for change in (0.0, -1e-13, 1e-13):
        assert _inertia.negative_eigenvalues(chain + change*sparse.eye(n, format="csc")) == 0
    assert _inertia.negative_eigenvalues(chain - 1e-6*sparse.eye(n, format="csc")) == 1


def test_a_count_without_the_memory_or_the_accuracy_is_none(monkeypatch):
    # without pivoting by size the first pivot, 1e-14, ruins the factor
    assert _inertia.negative_eigenvalues(sparse.csc_matrix([[1e-14, 1.0], [1.0, 1.0]]), np.arange(2)) is None
    monkeypatch.setattr(_inertia, "_room", lambda size: False)
    assert _inertia.negative_eigenvalues(sparse.eye(4, format="csc")) is None
    solved, told = _pressed_column(0.30)
    assert solved.unstable_modes is None and not told


def test_check_stability_is_true_or_false():
    with pytest.raises(ValueError, match="check_stability must be True or False"):
        _pressed_column(0.1, check_stability="no")
