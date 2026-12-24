# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct Stokes solves refuse an answer whose velocity does not conserve mass.

The system is factored without scaling, so with a large viscosity over the mesh size the continuity rows drown in
the rounding of the momentum rows. The acceptance test used one scale for both, passed such answers, and
solve_stokes and solve_stokes_3d returned velocities that were wrong by factors. Each equation now has its own
scale. Checked: the velocity of the same creeping flow at every viscosity is right or the solve is refused, the
advice in the message works, and flows that are easy to refuse by mistake (at rest under gravity, a large contrast
of viscosities) still pass.
"""
import numpy as np
import pytest

import stokes_cases as cases
from test_stokes3d import split_locked
from galerkin import _stokes3d_dissection
from galerkin.mesh import Mesh
from galerkin.mesh3d import box_mesh
from galerkin.stokes import solve_stokes
from galerkin.stokes3d import solve_stokes_3d

WALLS = {"bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0), "top": (0.0, 0.0)}


def _cavity(length, viscosity):
    lid = lambda x, y: np.stack([4 * x / length * (1 - x / length), 0 * x], axis=-1)                # noqa: E731
    return solve_stokes(cases.box_mesh(length, length, 8, 8), dynamic_viscosity=viscosity,
                        prescribed_velocity={**WALLS, "top": lid}).velocity


def _box(length, viscosity):
    tags = ("x0", "x1", "y0", "y1", "z0", "z1")

    def lid(p):
        x, y, z = p.T / length
        return np.stack([np.where(y > 1 - 1e-9, 16 * x * (1 - x) * z * (1 - z), 0.0), 0 * x, 0 * x], axis=-1)

    return solve_stokes_3d(split_locked(box_mesh(length, length, length, 2, 2, 2), tags), dynamic_viscosity=viscosity,
                           prescribed_velocity={t: lid for t in tags}).velocity


SCALES = [(1.0, 10.0**k) for k in (-15, -6, 6, 9, 12, 13, 14, 15, 16, 18)] + [(1e-6, 1e10), (1e6, 1e21)]


@pytest.mark.parametrize("solve", [_cavity, _box])
def test_a_wrong_velocity_is_refused(solve, monkeypatch):
    """With partial pivoting, which the 3D solve uses only when its factor with diagonal pivots fails."""
    monkeypatch.setattr(_stokes3d_dissection, "solve", lambda *args: (None, None))
    reference, accepted, refused = solve(1.0, 1.0), 0, 0
    for length, viscosity in SCALES:
        try:
            velocity = solve(length, viscosity)
        except ValueError as error:
            assert "continuity equation" in str(error)
            refused += 1
            continue
        accepted += 1
        assert np.max(np.abs(velocity - reference)) <= 1e-9, (length, viscosity)
    assert accepted >= 4 and refused >= 4


def test_diagonal_pivots_solve_every_scale():
    """Diagonal pivots do not depend on the scale of the equations, so the 3D solve needs no advice here."""
    reference = _box(1.0, 1.0)
    for length, viscosity in SCALES:
        assert np.max(np.abs(_box(length, viscosity) - reference)) <= 1e-9, (length, viscosity)


def test_the_advice_in_the_message_works():
    """Which of these solves are refused depends on the rounding of the BLAS kernel: (1e6, 1e21) is solved, and right,
    on some. Every refusal gives the advice, and the advice brings the right velocity."""
    reference, refused = _cavity(1.0, 1.0), 0
    for length, viscosity in [(1.0, 10.0**k) for k in range(15, 22)] + [(1e6, 1e21)]:
        try:
            velocity = _cavity(length, viscosity)
        except ValueError as error:
            assert "Divide the viscosity" in str(error)
            refused += 1
            velocity = _cavity(length, viscosity / (viscosity / length))        # brings it near 1 Pa s/m
        assert np.max(np.abs(velocity - reference)) <= 1e-12, (length, viscosity)
    assert refused >= 1


@pytest.mark.parametrize("viscosity", [1e-6, 1e-3, 1.0, 1e6])
def test_a_fluid_at_rest_under_gravity_passes(viscosity):
    result = solve_stokes(cases.box_mesh(1.0, 1.0, 8, 8), dynamic_viscosity=viscosity, prescribed_velocity=WALLS,
                          body_force_density=(0.0, -9810.0))
    assert np.max(np.abs(result.velocity)) <= 1e-12 * 9810.0 / viscosity
    assert np.isclose(np.ptp(result.pressure), 9810.0, rtol=1e-10)


@pytest.mark.parametrize("contrast", [1e3, 1e6, 1e9])
def test_two_layers_of_very_different_viscosity_pass(contrast):
    """Couette flow of two layers: the shear stress is the same in both."""
    mesh = cases.box_mesh(1.0, 1.0, 8, 8)
    upper = (np.asarray(mesh.nodes)[mesh.triangles].mean(axis=1)[:, 1] > 0.5).astype(int)
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, upper, ["lower", "upper"])
    middle = 1 / (1 + contrast)                                  # the speed between a stiff lower and a thin upper layer
    profile = lambda x, y: np.stack([np.where(y < 0.5, 2 * y * middle,                              # noqa: E731
                                              middle + (2 * y - 1) * (1 - middle)), 0 * x], axis=-1)
    result = solve_stokes(mesh, dynamic_viscosity={"lower": contrast, "upper": 1.0},
                          prescribed_velocity={t: profile for t in WALLS})
    nodes = np.asarray(mesh.nodes)
    assert np.max(np.abs(result.velocity[:len(nodes)] - profile(nodes[:, 0], nodes[:, 1]))) <= 1e-9
