# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Effective-operator reuse and resolution of inertial rigid motions."""
from unittest.mock import patch

import numpy as np
import pytest

from galerkin import structural_transient3d as transient
from galerkin.mesh3d import Mesh3D, box_mesh
from test_structural_harmonic3d import oscillator


@pytest.mark.parametrize("perturb", [False, True])
def test_si_time_grid_uses_actual_intervals_and_reuses_uniform_factor(oscillator, perturb):
    mesh, properties = oscillator
    properties = dict(properties, youngs_modulus=3e9)
    times = np.linspace(0., .006, 601)
    if perturb:
        times[230] += 2e-6
    initial = np.zeros_like(mesh.nodes)
    initial[1, 0] = 1e-4
    with patch.object(transient, "splu", wraps=transient.splu) as lu:
        result = transient.solve_structural_transient_3d(
            mesh, **properties, time=times, initial_displacement=initial,
            sample_indices=(0, 229, 230, 231, 401, 600))
        if perturb:
            assert lu.call_count > 2
        else:
            assert lu.call_count == 2  # initial mass and one effective operator
    # For a single oscillator, each true half-angle increment is
    # atan(omega*dt/2) under average-acceleration Newmark.
    omega = np.sqrt(10 * properties["youngs_modulus"] / properties["mass_density"])
    angle = np.r_[0., np.cumsum(2 * np.arctan(.5 * omega * np.diff(times)))]
    expected = initial[1, 0] * np.cos(angle[list(result.sample_indices)])
    np.testing.assert_allclose(result.displacement[:, 1, 0], expected, atol=2e-15, rtol=0.)


@pytest.mark.parametrize("ordering", [None, "MMD_AT_PLUS_A", "COLAMD"])
def test_extremely_stiff_free_body_retains_spin_and_uniform_acceleration(ordering, monkeypatch):
    if ordering is not None:
        # An alternative elimination order, here with partial pivoting, exposes leakage into stiff modes.
        original_lu = transient.splu
        monkeypatch.setattr(transient, "splu", lambda matrix, **options: original_lu(matrix, permc_spec=ordering))
    box = box_mesh(1., 1., 1., 2, 2, 2)
    # Dyadic skew coordinates and angular velocity give exactly representable
    # initial nodal motion while exercising a non-Cartesian rigid-mode basis.
    skew = np.array([[1., .25, 0.], [.375, 1., .125], [0., .25, 1.]])
    mesh = Mesh3D(box.nodes @ skew, box.tets.copy(), tagged_faces=box.tagged_faces)
    initial_v = np.cross([.125, -.25, .5], mesh.nodes - .5) + [1., -2., .5]
    time = np.linspace(0., 1., 9)
    applied = np.array([.5, .75, -.25])
    alpha = .75
    result = transient.solve_structural_transient_3d(
        mesh, youngs_modulus=1e22, poisson_ratio=.2, mass_density=2.,
        time=time, prescribed_displacement={}, initial_velocity=initial_v,
        mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=.5,
        body_force_density=2 * applied)
    velocity = initial_v.copy()
    displacement = np.zeros_like(velocity)
    np.testing.assert_allclose(result.acceleration[0], applied - alpha * velocity, atol=5e-12, rtol=0.)
    for i, dt in enumerate(np.diff(time), 1):
        midpoint = (velocity + .5 * dt * applied) / (1. + .5 * dt * alpha)
        displacement += dt * midpoint
        velocity = 2 * midpoint - velocity
        np.testing.assert_allclose(result.displacement[i], displacement, atol=5e-13, rtol=0.)
        np.testing.assert_allclose(result.velocity[i], velocity, atol=5e-13, rtol=0.)
        np.testing.assert_allclose(result.acceleration[i], applied - alpha * velocity, atol=5e-12, rtol=0.)
    np.testing.assert_allclose(result.stress, 0., atol=3e-12)
    np.testing.assert_array_equal(result.reaction_force, 0.)


@pytest.mark.parametrize("node, axis", [(13, 1), (24, 2), (0, 0)])
def test_stiffness_damping_resolves_tiny_nodal_velocity_on_a_rigid_spin(node, axis):
    box = box_mesh(.0625, .03125, .015625, 2, 2, 2)
    skew = np.array([[1., .25, -.125], [.0625, 1., .125], [.0625, -.125, 1.]])
    mesh = Mesh3D(box.nodes @ skew.T, box.tets.copy(), tagged_faces=box.tagged_faces)
    spin = np.cross([1/64, -1/128, 3/256], mesh.nodes) + [1/2048, -1/1024, 3/2048]
    perturbation = np.zeros_like(spin)
    # Include an interior DOF, a rotation pilot and the centering node.
    perturbation[node, axis] = 2.**-50
    options = dict(youngs_modulus=2.05e21, poisson_ratio=.25, mass_density=2700.,
                   prescribed_displacement={}, time=[0.], mass_proportional_damping_coefficient=.7,
                   stiffness_proportional_damping_coefficient=1.7e-4)
    elastic = transient.solve_structural_transient_3d(mesh, **options, initial_velocity=perturbation)
    mixed = transient.solve_structural_transient_3d(mesh, **options, initial_velocity=spin + perturbation)
    # Finite stiffness damping amplifies the small elastic perturbation while
    # only mass damping acts on the exactly representable rigid motion.
    expected = elastic.acceleration[0] - .7 * spin
    assert np.max(np.abs(elastic.acceleration)) > 1000.
    np.testing.assert_allclose(mixed.acceleration[0], expected, atol=1e-9, rtol=1e-12)


@pytest.mark.parametrize("held, ordering", [(True, "MMD_AT_PLUS_A"), (False, "COLAMD")])
def test_a_body_with_a_free_rigid_motion_keeps_the_column_ordering(monkeypatch, held, ordering):
    """Its rigid coordinates make dense rows, which fill more in the symmetric ordering."""
    from galerkin import structural_transient3d as module
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    fixed = {(int(node), axis): 0.0 for node in np.unique(mesh.tagged_faces["x0"]) for axis in range(3)} if held else {}
    seen, original = [], module.splu
    monkeypatch.setattr(module, "splu", lambda matrix, **options: seen.append(options) or original(matrix, **options))
    module.solve_structural_transient_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.3, mass_density=1000.0,
                                         time=np.linspace(0.0, 1e-3, 3), prescribed_displacement=fixed,
                                         body_force_density=(1.0, 0.0, 0.0))
    assert seen and all(options["permc_spec"] == ordering for options in seen)
