# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Compare steady periodic motion in the time and frequency domains on the same solid."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.structural_transient3d import solve_structural_transient_3d


@pytest.mark.parametrize("frequency_ratio", [0.7, 1.15])
def test_transient_response_converges_to_complex_harmonic_solution(frequency_ratio):
    mesh = box_mesh(.12, .018, .012, 5, 2, 1)
    held = {(int(i), a): 0. for i in mesh.boundary["x0"] for a in range(3)}
    material = dict(youngs_modulus=70e9, poisson_ratio=.22, mass_density=2700., prescribed_displacement=held)
    mode = solve_structural_modes_3d(mesh, **material, mode_count=1)
    frequency = frequency_ratio * mode.frequency[0]
    omega = 2 * np.pi * frequency
    damping = dict(mass_proportional_damping_coefficient=25., stiffness_proportional_damping_coefficient=2e-5)
    body = np.array([0.0, 1.2e4j, -1.5e4])
    end = np.array([30., -40.j, 350. + 200.j])
    harmonic = solve_structural_harmonic_3d(
        mesh, **material, **damping, frequency=[frequency], body_force_density=body, traction={"x1": end},
    )
    u = harmonic.displacement[0]
    # Under exp(-i omega t), the initial velocity is +omega times the imaginary part.
    exact_fields = (u, -1j * omega * u, harmonic.stress[0], harmonic.reaction_force[0])
    errors = []
    for count in (48, 96, 192):
        times = np.linspace(0., 1. / frequency, count + 1)
        indices = np.arange(0, count + 1, count // 12)
        result = solve_structural_transient_3d(
            mesh, **material, **damping, time=times, sample_indices=indices,
            initial_displacement=u.real, initial_velocity=omega*u.imag,
            body_force_density=np.real(np.exp(-1j*omega*times[:, None]) * body),
            traction={"x1": lambda t: np.real(end * np.exp(-1j*omega*t))},
        )
        histories = (result.displacement, result.velocity, result.stress, result.reaction_force)
        phase = np.exp(-1j * omega * times[indices])
        relative_errors = []
        for history, phasor in zip(histories, exact_fields):
            reference = np.real(phase.reshape((-1,) + (1,) * phasor.ndim) * phasor)
            relative_errors.append(np.linalg.norm(history-reference) / np.linalg.norm(reference))
        errors.append(relative_errors)
        balance = result.kinetic_energy + result.strain_energy + result.dissipated_energy - result.external_work
        np.testing.assert_allclose(balance, balance[0], rtol=1e-9, atol=0.)
    errors = np.array(errors)
    assert np.all(errors[1:] < .44 * errors[:-1]), errors
    assert np.max(errors[-1]) < .002, errors
