# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear and angular impulse on separate solids in reference coordinates."""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, OUTWARD_FACES
from galerkin.structural_transient3d import solve_structural_transient_3d


DENSITY = {"loaded": 1.5, "drifting": 4.25}
ORIGIN = np.array([-0.15, 0.3, -0.2])
RISE = np.array([0.003, -0.001, 0.002])  # Pa
OSCILLATION = np.array([-0.001, 0.002, 0.0015])  # Pa
PULSE_TIME = 0.5  # s


@pytest.fixture
def bodies():
    corners = np.array([[0., 0., 0.], [0.75, 0.125, 0.125], [0.125, 0.625, 0.], [0.125, 0.125, 0.5]])
    loaded = np.vstack([corners, corners.mean(axis=0)])
    drifting = loaded @ [[0.85, 0.15, 0.], [0., 1.1, -0.125], [0.125, 0., 0.9]] + [1.3, -0.45, 0.7]
    tets = np.column_stack((np.full(4, 4), OUTWARD_FACES))
    faces = {"pulse": OUTWARD_FACES[[0]], "sides": OUTWARD_FACES[1:], "free": 5 + OUTWARD_FACES}
    mesh = Mesh3D(np.vstack([loaded, drifting]), np.vstack([tets, tets+5]), regions=np.repeat([0, 1], 4),
                  region_names=["loaded", "drifting"], tagged_faces=faces)
    # The unloaded body has independent rigid translation and infinitesimal rotation.
    drift = np.array([0.012, -0.009, 0.005])
    rotation = np.array([0.021, -0.015, 0.012])
    v0 = np.zeros_like(mesh.nodes)
    v0[5:] = drift + np.cross(rotation, drifting - drifting[4])
    options = dict(youngs_modulus={"loaded": 40., "drifting": 150.}, poisson_ratio={"loaded": 0.2, "drifting": 0.3},
                   mass_density=DENSITY, initial_velocity=v0, traction={"pulse": pulse})
    return mesh, options, drift, rotation


def pulse(t):
    phase = 2*np.pi*t/PULSE_TIME
    return RISE*(1 - np.cos(phase))/2 + OSCILLATION*np.sin(phase) if t < PULSE_TIME else np.zeros(3)


def loaded_face(mesh):
    vertices = mesh.nodes[mesh.tagged_faces["pulse"][0]]
    area = np.linalg.norm(np.cross(vertices[1]-vertices[0], vertices[2]-vertices[0]))/2
    return area, vertices.mean(axis=0)


def exact_pulse_integrals(time):
    # One and two integrations of the traction. After pulse release the center
    # of mass travels at constant velocity and angular momentum stays fixed.
    w = 2*np.pi/PULSE_TIME
    t = np.minimum(time, PULSE_TIME)[:, None]
    impulse = RISE/2*(t - np.sin(w*t)/w) + OSCILLATION*(1 - np.cos(w*t))/w
    displacement = RISE/2*(t**2/2 + (np.cos(w*t)-1)/w**2) + OSCILLATION*(t/w - np.sin(w*t)/w**2)
    return impulse, displacement + (time[:, None] - t)*impulse


def volume_integrals(mesh, region, field, about):
    # Equal weights at four symmetric tetrahedral points integrate degree two
    # exactly, including (x-origin) cross the linearly interpolated velocity.
    low = (5 - np.sqrt(5.))/20
    bary = np.full((4, 4), low) + np.eye(4)*(1 - 4*low)
    tets = mesh.tets[mesh.regions == region]
    corners = mesh.nodes[tets]
    mass = DENSITY[mesh.region_names[region]] * np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1]))/6
    points = bary @ corners
    values = np.einsum("qi,stij->stqj", bary, field[:, tets])
    first = np.einsum("t,stqj->sj", mass/4, values)
    angular = np.einsum("t,stqj->sj", mass/4, np.cross(points - about, values))
    return first, angular, mass.sum()


def cumulative_impulse(time, endpoint_force):
    increments = np.diff(time)[:, None] * (endpoint_force[1:] + endpoint_force[:-1])/2
    return np.vstack([np.zeros(3), np.cumsum(increments, axis=0)])


def max_norm(value):
    return np.max(np.linalg.norm(value, axis=-1))


def test_free_solids_conserve_individual_momenta_and_converge_to_exact_impulse(bodies):
    mesh, options, drift, rotation = bodies
    area, centroid = loaded_face(mesh)
    arm = centroid - ORIGIN
    errors = []
    for count in (32, 64, 128):
        time = np.arange(count+1, dtype=float)
        time[1::2] -= 0.375
        time /= count
        state = solve_structural_transient_3d(mesh, **options, prescribed_displacement={}, time=time)
        linear, angular, mass = volume_integrals(mesh, 0, state.velocity, ORIGIN)
        mass_displacement, _, _ = volume_integrals(mesh, 0, state.displacement, ORIGIN)
        force = area*np.array([pulse(t) for t in time])
        applied = cumulative_impulse(time, force)
        torque = np.cross(arm, applied)
        # Internal forces cancel in each body for translation and rotation, even during vibration.
        np.testing.assert_allclose(linear, applied, atol=2e-13*max_norm(applied), rtol=0.)
        np.testing.assert_allclose(angular, torque, atol=2e-13*max_norm(torque), rtol=0.)
        np.testing.assert_array_equal(state.reaction_force, 0.)
        assert max_norm(state.stress[time > PULSE_TIME, :4]) > 1e-5
        exact, double_integral = exact_pulse_integrals(time)
        expected = area*exact
        expected_angular = np.cross(arm, expected)
        expected_drift = area*double_integral/mass
        errors.append([max_norm(linear-expected)/max_norm(expected),
                       max_norm(angular-expected_angular)/max_norm(expected_angular),
                       max_norm(mass_displacement/mass-expected_drift)/max_norm(expected_drift)])

        other_p, other_h, other_mass = volume_integrals(mesh, 1, state.velocity, ORIGIN)
        center = mesh.nodes[9]
        r = mesh.nodes[5:9] - center
        # A uniform solid tetrahedron has mass covariance M/20 * sum r_i r_i^T.
        covariance = other_mass/20 * r.T @ r
        inertia = np.trace(covariance)*np.eye(3) - covariance
        p0 = other_mass*drift
        h0 = np.cross(center - ORIGIN, p0) + inertia @ rotation
        # Each update and per-element momentum sum contribute floating-point error.
        # Scale the drift allowance by the number of steps and actual initial momentum.
        roundoff = 64*count*np.finfo(float).eps
        assert max_norm(other_p-p0) <= roundoff*np.linalg.norm(p0)
        assert max_norm(other_h-h0) <= roundoff*np.linalg.norm(h0)
        expected_u = time[:, None, None] * options["initial_velocity"][None, 5:]
        np.testing.assert_allclose(state.displacement[:, 5:], expected_u, atol=1e-14, rtol=2e-12)
        np.testing.assert_allclose(state.stress[:, 4:], 0., atol=2e-13)
    errors = np.asarray(errors)
    assert np.all(errors[1:] < 0.27*errors[:-1]), errors
    assert np.all(errors[-1] < 0.002), errors


def test_eccentric_support_impulse_and_moment_balance_the_loaded_body(bodies):
    mesh, options, _, _ = bodies
    held = {(node, axis): 0. for node in (0, 1, 2) for axis in range(3)}
    time = np.arange(65)/64
    state = solve_structural_transient_3d(mesh, **options, prescribed_displacement=held, time=time)
    p, h, _ = volume_integrals(mesh, 0, state.velocity, ORIGIN)
    area, centroid = loaded_face(mesh)
    applied = area*np.array([pulse(t) for t in time])
    reaction = state.reaction_force[:, :5]
    moment = np.cross(centroid - ORIGIN, applied) + np.cross(mesh.nodes[:5] - ORIGIN, reaction).sum(axis=1)
    impulse = cumulative_impulse(time, applied + reaction.sum(axis=1))
    angular_impulse = cumulative_impulse(time, moment)
    assert max_norm(state.reaction_force[:, :5].sum(axis=1)) > 1e-4
    np.testing.assert_allclose(p, impulse, atol=2e-13*max_norm(impulse), rtol=0.)
    np.testing.assert_allclose(h, angular_impulse, atol=2e-13*max_norm(angular_impulse), rtol=0.)
