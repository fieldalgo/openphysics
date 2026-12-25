# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warning of ``solve_finite_strain_j2_plasticity_3d`` for a path past a load at which the body can take another shape."""
import warnings

import numpy as np
import pytest

from galerkin import QuadraticMesh3D, _inertia
from galerkin import finite_strain_plasticity3d as engine
from galerkin.mesh3d import box_mesh


def _pressed_column(press, *, length=12.0, cells=(2, 2, 10), steps=4, hardening=0.25, yield_stress=0.003, **options):
    """A square column (1 m, E = 1 Pa) between two plates that hold its ends, shortened by ``press`` times its length."""
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, length, *cells, diagonals="alternating"))
    z = np.asarray(mesh.nodes)[:, 2]
    held = {(int(n), c): 0.0 for n in np.flatnonzero((z < 1e-12) | (z > length - 1e-12)) for c in range(3)}
    held.update({(int(n), 2): -press*length for n in np.flatnonzero(z > length - 1e-12)})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solved = engine.solve_finite_strain_j2_plasticity_3d(
            mesh, youngs_modulus=1.0, poisson_ratio=0.3, yield_stress=yield_stress, isotropic_hardening_modulus=hardening,
            prescribed_displacement=held, load_factors=[(k + 1)/steps for k in range(steps)], **options)
    return solved, [w for w in caught if issubclass(w.category, engine.PlasticBifurcationWarning)]


def test_a_column_is_told_from_the_tangent_modulus_load_on():
    """Shanley's load of a column held at both ends: the stress pi^2 E_t h^2 / (3 L^2), E_t = E H / (E + H). It is a fifth of Euler's.
    Ten elements along the column put it 15 to 30 % higher, 40 put it 9 % higher; a bar 18 times as long as thick then 4 %."""
    tangent = 0.25/1.25
    critical = np.pi**2*tangent/3/12**2
    strain = lambda stress: 0.003 + (stress - 0.003)/tangent                              # noqa: E731
    below, told = _pressed_column(strain(0.9*critical))
    assert (below.bifurcation_modes, below.bifurcation_unknown, told) == (0, "", [])
    above, told = _pressed_column(strain(1.3*critical))
    assert above.bifurcation_modes == 2 and len(told) == 1 and told[0].filename == __file__
    assert "2 independent small motions are" in str(told[0].message)
    assert "First solve with twice as many load factors" in str(told[0].message)
    unchecked, told = _pressed_column(strain(1.3*critical), check_bifurcation=False)
    assert unchecked.bifurcation_modes is None and unchecked.bifurcation_unknown == "check_bifurcation is False" and not told
    for name in ("displacement", "cauchy_stress", "reaction_force_history", "point_equivalent_plastic_strain"):
        np.testing.assert_array_equal(getattr(above, name), getattr(unchecked, name))


def test_large_steps_do_not_make_a_bifurcation():
    """The tangent of the last step itself is too soft when the step is large: with two steps it has a negative eigenvalue here."""
    for steps in (2, 8):
        solved, told = _pressed_column(0.05, length=4.0, cells=(1, 1, 6), hardening=0.005, yield_stress=0.00125, steps=steps)
        assert solved.bifurcation_modes == 0 and not told


def test_a_check_that_cannot_be_made_says_why(monkeypatch):
    monkeypatch.setattr(_inertia, "_room", lambda size: False)
    solved, told = _pressed_column(0.02, cells=(1, 1, 6), steps=2)
    assert (solved.bifurcation_modes, solved.bifurcation_unknown, told) == (None, _inertia.MEMORY, [])
    with pytest.raises(ValueError, match="check_bifurcation must be True or False"):
        _pressed_column(0.02, check_bifurcation="no")
