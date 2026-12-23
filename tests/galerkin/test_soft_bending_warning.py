# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warning for the mean dilatation in bending with fewer than three ten-node tetrahedra across the thickness."""
import warnings

import numpy as np
import pytest

from galerkin import finite_strain_plasticity3d as solver
from galerkin.finite_strain_plasticity3d import SoftBendingWarning, solve_finite_strain_j2_plasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

ELASTIC, YIELDING = 1e13, 2.5e8


def box(length, width, height, cells, order=2):
    mesh = box_mesh(length, width, height, *cells)
    return QuadraticMesh3D(mesh) if order == 2 else mesh


def on(mesh, axis, value):
    return np.flatnonzero(np.abs(mesh.nodes[:, axis] - value) < 1e-12 * np.ptp(mesh.nodes))


def fixed(nodes, values=(0.0, 0.0, 0.0)):
    return {(int(i), c): v for i in nodes for c, v in enumerate(values) if v is not None}


def soft(mesh, held, *, yield_stress=ELASTIC, factors=(1.0,), **options):
    """(the messages of the warning, the result)."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_finite_strain_j2_plasticity_3d(
            mesh, youngs_modulus=2.1e11, poisson_ratio=0.3, yield_stress=yield_stress, isotropic_hardening_modulus=1e9,
            prescribed_displacement=held, load_factors=list(factors), **options)
    return [str(w.message) for w in caught if w.category is SoftBendingWarning], result


def cantilever(across, scale=1.0, order=2):
    mesh = box(scale, 0.1 * scale, 0.1 * scale, (10 * max(across, 1), across, across), order)
    return mesh, fixed(on(mesh, 0, 0.0))


@pytest.mark.parametrize("across, warned", [(1, True), (2, True), (3, False), (4, False)])
def test_elastic_bending(across, warned):
    # a shorter bar with three and four elements, for time
    mesh = box(1.0 if across < 3 else 0.4, 0.1, 0.1, ((10 if across < 3 else 4) * across, across, across))
    messages, _ = soft(mesh, fixed(on(mesh, 0, 0.0)), body_force_density=[0.0, 0.0, -1e4])
    assert len(messages) == warned
    if warned:
        assert f"with {across} elements across its thickness of 0.1 m" in messages[0]
        assert "72 %" in messages[0] and "mean_dilatation=False" in messages[0]


@pytest.mark.parametrize("across", [1, 2])
def test_bending_that_yields(across):
    mesh = box(0.5, 0.1, 0.1, (5 * across, across, across))
    held = fixed(on(mesh, 0, 0.0)) | {(int(i), 2): -0.02 for i in on(mesh, 0, 0.5)}
    messages, result = soft(mesh, held, yield_stress=YIELDING, factors=(0.25, 0.5, 0.75, 1.0))
    assert len(messages) == 1 and result.equivalent_plastic_strain.max() > 1e-3


def test_a_plate_held_on_two_sides():
    mesh = box(1.0, 0.5, 0.05, (8, 4, 1))
    held = fixed(np.concatenate([on(mesh, 0, 0.0), on(mesh, 0, 1.0)]))
    messages, _ = soft(mesh, held, body_force_density=[0.0, 0.0, -1e5])
    assert len(messages) == 1 and "along z" in messages[0]


@pytest.mark.parametrize("ends", ["free to contract", "clamped"])
@pytest.mark.parametrize("yield_stress, stretch, factors", [
    (ELASTIC, 1e-4, (1.0,)), (YIELDING, 0.05, (0.25, 0.5, 0.75, 1.0)), (YIELDING, 0.3, tuple(np.linspace(0.05, 1, 20)))])
def test_tension_is_not_bending(ends, yield_stress, stretch, factors):
    mesh, held = cantilever(1)
    tip = on(mesh, 0, 1.0)
    if ends == "clamped":
        held |= fixed(tip, (stretch, 0.0, 0.0))
    else:
        held = (fixed(on(mesh, 0, 0.0), (0.0, None, None)) | fixed(on(mesh, 1, 0.0), (None, 0.0, None))
                | fixed(on(mesh, 2, 0.0), (None, None, 0.0)) | fixed(tip, (stretch, None, None)))
    assert soft(mesh, held, yield_stress=yield_stress, factors=factors)[0] == []


@pytest.mark.parametrize("motion", [(0.0, 0.0, -0.01), (0.01, 0.0, 0.0)])
def test_a_block_has_no_thickness(motion):
    mesh = box(1.0, 1.0, 1.0, (1, 1, 1))
    assert soft(mesh, fixed(on(mesh, 2, 0.0)) | fixed(on(mesh, 2, 1.0), motion))[0] == []


def test_without_the_mean_dilatation():
    mesh, held = cantilever(1)
    assert soft(mesh, held, body_force_density=[0.0, 0.0, -1e4], mean_dilatation=False)[0] == []
    linear, held = cantilever(1, order=1)
    assert soft(linear, held, body_force_density=[0.0, 0.0, -1e4])[0] == []


def test_the_unit_and_the_answer_do_not_change(monkeypatch):
    mesh, held = cantilever(1)
    messages, result = soft(mesh, held, body_force_density=[0.0, 0.0, -1e4])
    small, small_held = cantilever(1, scale=1e-3)
    assert len(soft(small, small_held, body_force_density=[0.0, 0.0, -1e7])[0]) == len(messages) == 1
    monkeypatch.setattr(solver, "_warn_soft_bending", lambda *a: None)
    silent, again = soft(mesh, held, body_force_density=[0.0, 0.0, -1e4])
    assert silent == []
    for name in ("displacement", "cauchy_stress", "equivalent_plastic_strain", "reaction_force"):
        assert getattr(again, name).tobytes() == getattr(result, name).tobytes()
