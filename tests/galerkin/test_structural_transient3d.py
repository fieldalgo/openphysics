# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form displacement, force and energy references for structural time histories."""
import numpy as np
import pytest

import galerkin.structural_transient3d as transient
from galerkin.mesh3d import box_mesh
from galerkin.structural_transient3d import solve_structural_transient_3d
from test_structural_harmonic3d import fixed, oscillator


# N_1 = x in the unit right tetrahedron (E=8 Pa, nu=0, rho=3 kg/m³).
# The free x coordinate at node 1 has K11=EV, M11=rho V/10, M1j=rho V/20.
VOLUME = 1/6
STIFFNESS = 8 * VOLUME
MASS = 3 * VOLUME / 10
OMEGA = np.sqrt(STIFFNESS / MASS)


def initial_coordinate(value):
    field = np.zeros((4, 3))
    field[1, 0] = value
    return field


def alternating_grid(duration, count):
    # Alternating intervals of unequal length retain the same pattern upon refinement.
    grid = np.arange(count + 1, dtype=float)
    grid[1::2] -= 0.4
    return grid * (duration/count)


@pytest.mark.parametrize(("alpha", "beta"), [(0., 0.), (0.25, 0.015)])
def test_free_vibration_phase_and_decay_on_variable_time_steps(oscillator, alpha, beta):
    mesh, properties = oscillator
    u0, v0 = 0.002, -0.009
    decay = (alpha*MASS + beta*STIFFNESS)/(2*MASS)
    omega_d = np.sqrt(OMEGA**2 - decay**2)
    duration = 4*np.pi / omega_d  # two damped periods
    phase_errors, amplitude_errors = [], []
    for count in (48, 96, 192):
        t = alternating_grid(duration, count)
        state = solve_structural_transient_3d(
            mesh, **properties, time=t, initial_displacement=initial_coordinate(u0),
            initial_velocity=initial_coordinate(v0), mass_proportional_damping_coefficient=alpha,
            stiffness_proportional_damping_coefficient=beta,
        )
        u, v = state.displacement[:, 1, 0], state.velocity[:, 1, 0]
        # For u'' + 2 delta u' + omega² u = 0, this quadrature component
        # turns the exact solution into a rotation with radius exp(-delta*t).
        coordinate = u + 1j * (v + decay*u)/omega_d
        phase = np.unwrap(np.angle(coordinate / coordinate[0]))
        phase_errors.append(np.max(np.abs(phase + omega_d*t)))
        amplitude = np.abs(coordinate / coordinate[0])
        amplitude_errors.append(np.max(np.abs(amplitude / np.exp(-decay*t) - 1)))
        np.testing.assert_allclose(state.acceleration[:, 1, 0], -2*decay*v - OMEGA**2*u, atol=2e-12)
        energy = state.kinetic_energy + state.strain_energy
        np.testing.assert_allclose(energy + state.dissipated_energy, energy[0], rtol=8e-12)
        np.testing.assert_array_equal(state.external_work, 0.)
    assert np.all(np.array(phase_errors[1:]) < 0.27*np.array(phase_errors[:-1])), phase_errors
    assert phase_errors[-1] < 0.011
    if alpha == beta == 0:
        assert max(amplitude_errors) < 2e-12
    else:
        assert np.all(np.array(amplitude_errors[1:]) < 0.27*np.array(amplitude_errors[:-1])), amplitude_errors
        assert amplitude_errors[-1] < 0.0015


@pytest.mark.parametrize(("alpha", "beta", "ratio"), [(0., 0., 0.72), (0.25, 0.015, 1.28)])
def test_harmonic_drive_recovers_exact_steady_amplitude_and_phase(oscillator, alpha, beta, ratio):
    mesh, properties = oscillator
    omega, load = OMEGA*ratio, 0.002
    real = STIFFNESS - MASS*omega**2
    imag = omega*(alpha*MASS + beta*STIFFNESS)
    # q=A*cos(omega*t)+B*sin(omega*t) solves m q''+c q'+k q=load*cos(omega*t).
    cosine, sine = load * np.array([real, imag]) / (real**2 + imag**2)
    exact_amplitude, exact_lag = np.hypot(cosine, sine), np.arctan2(sine, cosine)
    errors = []
    for count in (64, 128, 256):
        t = alternating_grid(4*np.pi/omega, count)
        # Uniform volume force contributes (V/4)*b_x to the sole free node.
        body = (4*load/VOLUME * np.cos(omega*t))[:, None] * [1., 0., 0.]
        state = solve_structural_transient_3d(
            mesh, **properties, time=t, initial_displacement=initial_coordinate(cosine),
            initial_velocity=initial_coordinate(omega*sine), body_force_density=body,
            mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta,
        )
        basis = np.column_stack((np.cos(omega*t), np.sin(omega*t)))
        u = state.displacement[:, 1, 0]
        a, b = np.linalg.lstsq(basis, u, rcond=None)[0]
        lag = np.arctan2(b, a)
        errors.append([abs(np.hypot(a, b)/exact_amplitude - 1), abs(lag - exact_lag),
                       np.max(abs(u - basis @ [cosine, sine])) / exact_amplitude])
    errors = np.array(errors)
    assert np.all(errors[1:] < 0.28*errors[:-1]), errors
    assert np.all(errors[-1] < 0.003), errors


def test_loading_and_release_support_reactions_and_sampled_energy(oscillator):
    mesh, properties = oscillator
    t = np.array([0.10, 0.12, 0.15, 0.21, 0.24, 0.28, 0.32, 0.39, 0.54, 0.68])
    # A body-force pulse followed by a triangular face-traction pulse and free ringdown.
    body = np.array([0., 0.5, 1., 0.4, 0., 0., 0., 0., 0., 0.])[:, None] * [1., -2., 3.]
    face = np.array([0., 0., 0., 0.5, 1., 0.5, 0., 0., 0., 0.])[:, None] * [-2., 0.5, 0.25]
    calls = []

    def traction(time):
        calls.append(time)
        return face[np.searchsorted(t, time)]

    alpha, beta = 0.3, 0.012
    damping = alpha*MASS + beta*STIFFNESS
    options = dict(time=t, initial_displacement=initial_coordinate(0.0015), initial_velocity=initial_coordinate(0.003),
                   body_force_density=body, traction={"base": traction}, mass_proportional_damping_coefficient=alpha,
                   stiffness_proportional_damping_coefficient=beta)
    state = solve_structural_transient_3d(mesh, **properties, **options)
    np.testing.assert_array_equal(calls, t)
    loads = np.repeat((VOLUME/4 * body)[:, None, :], 4, axis=1)
    loads[:, [0, 1, 2]] += (0.5/3 * face)[:, None, :]
    np.testing.assert_allclose(state.applied_force, loads, atol=1e-15)
    q, v, a = (getattr(state, name)[:, 1, 0] for name in ("displacement", "velocity", "acceleration"))
    assert q[0] == 0.0015 and v[0] == 0.003
    np.testing.assert_allclose(MASS*a + damping*v + STIFFNESS*q, loads[:, 1, 0], atol=1e-13)
    stress = np.zeros((len(t), 1, 3, 3))
    stress[:, 0, 0, 0] = properties["youngs_modulus"] * q
    np.testing.assert_allclose(state.stress, stress, atol=1e-15)
    # Mj1=rho V/20 on the three held x coordinates. Only N0 has a negative x gradient.
    reactions = -loads
    reactions[:, [0, 2, 3], 0] += (0.5*MASS*(a + alpha*v))[:, None]
    reactions[:, 0, 0] -= STIFFNESS*(q + beta*v)
    reactions[:, 1, 0] = 0
    np.testing.assert_allclose(state.reaction_force, reactions, atol=1e-13)
    np.testing.assert_allclose(state.kinetic_energy, 0.5*MASS*v**2, rtol=1e-13)
    np.testing.assert_allclose(state.strain_energy, 0.5*STIFFNESS*q**2, rtol=1e-13)
    mean_load = (loads[1:, 1, 0] + loads[:-1, 1, 0])/2
    mean_velocity = (v[1:] + v[:-1])/2
    work = np.r_[0., np.cumsum(mean_load*np.diff(q))]
    lost = np.r_[0., np.cumsum(np.diff(t)*damping*mean_velocity**2)]
    np.testing.assert_allclose(state.external_work, work, rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(state.dissipated_energy, lost, rtol=1e-12, atol=1e-15)
    energy = state.kinetic_energy + state.strain_energy
    np.testing.assert_allclose(energy - energy[0], work - lost, atol=1e-14)
    assert energy[-1] < energy[-3] and lost[-1] > lost[-2]
    # Omit initial time, the force peaks, and the last time. History accumulation
    # still covers all input intervals preceding each retained state.
    indices = (1, 5, 8)
    calls.clear()
    sample = solve_structural_transient_3d(mesh, **properties, **options, sample_indices=indices)
    np.testing.assert_array_equal(calls, t)
    assert sample.sample_indices == indices
    for name in ("time", "displacement", "velocity", "acceleration", "stress", "applied_force", "reaction_force",
                 "strain_energy", "kinetic_energy", "external_work", "dissipated_energy"):
        np.testing.assert_array_equal(getattr(sample, name), getattr(state, name)[list(indices)])


def test_triangle_pulse_rings_down_with_exact_release_energy(oscillator):
    mesh, properties = oscillator
    rise, peak = 0.125, 0.002  # time to peak and peak generalized force at the free node

    def pulse(t):
        # Each of the triangular face's three vertices receives one sixth of the traction.
        return [6*peak*max(1 - abs(t/rise - 1), 0), 0., 0.]

    errors = []
    for count in (64, 128, 256):
        t = np.arange(count+1)/count
        state = solve_structural_transient_3d(mesh, **properties, time=t, traction={"base": pulse})
        # Duhamel solution for a triangular force: three delayed ramps with weights 1, -2, 1.
        s = np.maximum(t[:, None] - [0, rise, 2*rise], 0.)
        weights = np.array([1., -2., 1.]) * peak/(STIFFNESS*rise)
        q = (s - np.sin(OMEGA*s)/OMEGA) @ weights
        v = (1 - np.cos(OMEGA*s)) @ weights
        release = np.flatnonzero(t == 2*rise)[0]
        exact_energy = 0.5*(MASS*v[release]**2 + STIFFNESS*q[release]**2)
        energy = state.kinetic_energy + state.strain_energy
        errors.append([np.max(np.abs(state.displacement[:, 1, 0] - q))/np.max(np.abs(q)),
                       abs(energy[release]/exact_energy - 1)])
        np.testing.assert_allclose(energy[release:], state.external_work[release], rtol=3e-12)
    errors = np.array(errors)
    assert np.all(errors[1:] < 0.27*errors[:-1]), errors
    assert np.all(errors[-1] < 4e-4), errors


def test_free_rigid_translation_under_constant_acceleration(oscillator):
    mesh, properties = oscillator
    properties["prescribed_displacement"] = {}
    u0, v0, a = np.array([0.1, -0.02, 0.15]), np.array([0.3, 0.1, -0.2]), np.array([-0.1, 0.2, 0.5])
    t = np.array([-0.125, 0., 0.03, 0.14, 0.29])
    dt = (t - t[0])[:, None, None]
    state = solve_structural_transient_3d(
        mesh, **properties, time=t, initial_displacement=np.tile(u0, (4, 1)), initial_velocity=np.tile(v0, (4, 1)),
        body_force_density=properties["mass_density"]*a, stiffness_proportional_damping_coefficient=0.12,
    )
    for exact, actual in ((u0 + dt*v0 + dt**2*a/2, state.displacement), (v0 + dt*a, state.velocity),
                          (a, state.acceleration)):
        np.testing.assert_allclose(actual, np.broadcast_to(exact, actual.shape), rtol=1e-12, atol=2e-14)
    np.testing.assert_array_equal(state.reaction_force, 0.)
    np.testing.assert_allclose(state.stress, 0., atol=1e-13)


def test_reuses_mass_and_effective_factorizations_on_repeated_step_sizes(oscillator, monkeypatch):
    mesh, properties = oscillator
    factorizations = []
    original = transient.splu

    def count(matrix, *args, **kwargs):
        factorizations.append(matrix.shape)
        return original(matrix, *args, **kwargs)

    monkeypatch.setattr(transient, "splu", count)
    t = np.r_[0., np.cumsum(np.tile([1/64, 1/32], 8))]
    state = solve_structural_transient_3d(mesh, **properties, time=t, initial_velocity=initial_coordinate(0.01),
                                         sample_indices=[len(t)-1])
    assert state.kinetic_energy[0] + state.strain_energy[0] == pytest.approx(0.5*MASS*0.01**2)
    assert len(factorizations) == 3  # initial M and the two distinct effective operators


@pytest.mark.parametrize("time", [[0.], [0.125, 0.25, 0.375]])
def test_fully_prescribed_solid_reacts_to_instantaneous_body_force(oscillator, time):
    mesh, properties = oscillator
    properties["prescribed_displacement"] = fixed(range(4))
    body = np.asarray(time)[:, None] * [1., 2., -3.] + [1., -1., 1.]
    state = solve_structural_transient_3d(mesh, **properties, time=time, body_force_density=body)
    np.testing.assert_allclose(state.reaction_force, np.tile((-body*VOLUME/4)[:, None, :], (1, 4, 1)), atol=1e-16)
    for name in ("displacement", "velocity", "acceleration", "stress", "strain_energy", "kinetic_energy",
                 "dissipated_energy", "external_work"):
        np.testing.assert_array_equal(getattr(state, name), 0.)


def test_transient_axial_standing_wave_converges_to_continuum():
    # A laterally guided unit rod with nu=0 has u_x=A sin(pi*x/2) cos(omega*t);
    # the left end is fixed and the right end has zero axial traction.
    amplitude, young, density = 0.002, 16., 1.
    wave_number = np.pi/2
    omega = wave_number * np.sqrt(young/density)
    t = np.arange(193)/512
    errors = []
    for n in (1, 2, 4):
        mesh = box_mesh(1., 0.25, 0.25, 4*n, n, n)
        held = fixed(range(mesh.num_nodes), axes=(1, 2)) | fixed(mesh.boundary["x0"], axes=(0,))
        x = mesh.nodes[:, 0]
        spatial = amplitude*np.sin(wave_number*x)
        state = solve_structural_transient_3d(
            mesh, youngs_modulus=young, poisson_ratio=0., mass_density=density, time=t,
            prescribed_displacement=held, initial_displacement=spatial[:, None]*[1., 0., 0.],
            sample_indices=[len(t) - 1],
        )
        ux = spatial * np.cos(omega*t[-1])
        centroid = x[mesh.tets].mean(axis=1)
        stress = young*amplitude*wave_number*np.cos(wave_number*centroid)*np.cos(omega*t[-1])
        errors.append([np.linalg.norm(state.displacement[0, :, 0] - ux)/np.linalg.norm(ux),
                       np.linalg.norm(state.stress[0, :, 0, 0] - stress)/np.linalg.norm(stress)])
    errors = np.array(errors)
    assert np.all(errors[1:] < [0.55, 0.70]*errors[:-1]), errors
    assert np.all(errors[-1] < [0.008, 0.045]), errors


@pytest.mark.parametrize("override", [
    {"time": []}, {"time": [0., 0.2, 0.1]}, {"time": [0., 0.]}, {"time": [0., np.nan]},
    {"initial_displacement": 0.1}, {"initial_velocity": np.full((4, 3), np.nan)},
    {"initial_displacement": np.ones((4, 3))}, {"initial_velocity": np.ones((4, 3))},
    {"prescribed_displacement": {(0, 2): 0.1}}, {"body_force_density": np.zeros((3, 3))},
    {"traction": {"base": lambda t: [1., np.inf, 0.]}}, {"mass_proportional_damping_coefficient": -0.5},
    {"sample_indices": [0, 0]}, {"sample_indices": [3]}, {"sample_indices": [True]},
])
def test_rejects_invalid_time_initial_state_loads_and_samples(oscillator, override):
    mesh, properties = oscillator
    with pytest.raises(ValueError):
        solve_structural_transient_3d(mesh, **(properties | {"time": [0., 0.1]} | override))
