# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.prestressed_harmonic3d. The criteria were fixed before the first comparison (2026-12-23).

The reference is the pinned Timoshenko beam of prestressed_cases.py under an axial force, driven by an even lateral load:
a sine series whose 2 x 2 block at each half wave is that beam's, solved with the load on its right. A loss in the
material makes E and G complex and leaves the axial force real.
"""
import numpy as np
import pytest

import buckling3d_cases as C
import prestressed_cases as P
from galerkin import buckling3d
from galerkin.mesh3d import box_mesh
from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d

SLENDER = 20
LENGTH = P.B * SLENDER
BUCKLING = C.engesser(SLENDER, "pinned-pinned")
LINE_LOAD = 100.0                                            # N/m


def beam_middle(omega, force, alpha=0.0, beta=0.0):
    """The deflection (m, exp(-i omega t)) at the middle of the reference beam under LINE_LOAD."""
    loss, total = 1 - 1j * omega * beta, 0.0
    young, shear = P.E * loss, C.KAPPA * C.G * P.AREA * loss
    inertia = omega ** 2 + 1j * omega * alpha
    for n in range(1, 200, 2):
        q = n * np.pi / LENGTH
        block = np.array([[(shear + force) * q * q - P.RHO * P.AREA * inertia, -shear * q],
                          [-shear * q, shear + young * P.INERTIA * (1 + force / (P.E * P.AREA)) * q * q
                           - P.RHO * P.INERTIA * inertia]])
        total += np.linalg.solve(block, [4 * LINE_LOAD / (n * np.pi), 0])[0] * np.sin(n * np.pi / 2)
    return total


def bar(n, ratio, frequency, order=2, **damping):
    """(mesh, result, middle node) of the pinned bar under ratio x BUCKLING, shaken along x."""
    mesh = box_mesh(P.B, P.B, LENGTH, n, n, SLENDER * n)
    mesh = mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)
    pinned, free = P.bar_supports(mesh.nodes, LENGTH)
    s = ratio * BUCKLING / P.AREA
    result = solve_prestressed_harmonic_3d(
        mesh, prescribed_displacement=pinned, prestress_displacement=free, frequency=frequency,
        static_load={"traction": {"z1": (0, 0, s), "z0": (0, 0, -s)}}, body_force_density=(LINE_LOAD / P.AREA, 0, 0),
        **P.STEEL, **damping)
    return mesh, result, C.at(mesh.nodes, P.B / 2, P.B / 2, LENGTH / 2, LENGTH)


DAMPING = {"mass": dict(alpha=200.0), "stiffness": dict(beta=2e-5)}
NAMES = {"alpha": "mass_proportional_damping_coefficient", "beta": "stiffness_proportional_damping_coefficient"}


def deviation(n, ratio, kind):
    """(amplitude ratio - 1, phase difference in degrees) at 0, 0.5, 0.9, 1.1 and 2 times the first frequency."""
    damping = DAMPING[kind]
    omega = np.sqrt(P.beam_omega2(SLENDER, 1, ratio * BUCKLING)) * np.array([0, 0.5, 0.9, 1.1, 2.0])
    _, result, middle = bar(n, ratio, omega / (2 * np.pi), **{NAMES[k]: v for k, v in damping.items()})
    want = np.array([beam_middle(w, ratio * BUCKLING, **damping) for w in omega])
    got = result.displacement[:, middle, 0] / want
    print(n, ratio, kind, np.abs(got) - 1, np.degrees(np.angle(got)))
    return np.abs(got) - 1, np.degrees(np.angle(got))


@pytest.mark.parametrize("kind", DAMPING)
@pytest.mark.parametrize("ratio", [2.0, 0.0, -0.5, -0.9])
def test_a_loaded_bar_answers_as_the_beam(ratio, kind):
    """On the middle mesh, two elements across. One element across, tried first, leaves 5.8 % at 0.9 of the buckling
    load near the resonance, where 0.6 % in the frequency squared is ten times that in the amplitude."""
    size, phase = deviation(2, ratio, kind)
    assert np.abs(size).max() <= 0.02 and np.abs(phase).max() <= 2


@pytest.mark.slow
@pytest.mark.parametrize("kind", DAMPING)
@pytest.mark.parametrize("ratio", [2.0, 0.0, -0.5, -0.9])
def test_a_loaded_bar_converges(ratio, kind):
    sizes = [np.abs(deviation(n, ratio, kind)[0]).max() for n in (1, 2, 4)]
    assert sizes[-1] <= 0.02 and (sizes[2] < sizes[1] < sizes[0] or abs(sizes[2] - sizes[1]) < abs(sizes[1] - sizes[0]))


def test_without_a_static_load_it_is_the_structural_harmonic_solve():
    mesh = box_mesh(P.B, P.B, 5 * P.B, 2, 2, 10)
    held = {(int(i), c): 0.0 for i in C.on_plane(mesh.nodes, 2, 0.0, LENGTH) for c in range(3)}
    given = dict(P.STEEL, prescribed_displacement=held, frequency=[0.0, 1e3, 3e4], body_force_density=(1e5, 2e4j, 0),
                 traction={"z1": (1e6, 0, -2e6j)}, mass_proportional_damping_coefficient=30.0,
                 stiffness_proportional_damping_coefficient=1e-7)
    want = solve_structural_harmonic_3d(mesh, **given)
    for static in (None, {}, {"body_force_density": (0, 0, 0)}):
        got = solve_prestressed_harmonic_3d(mesh, static_load=static, **given)
        for name in ("displacement", "stress", "reaction_force"):
            a, b = getattr(got, name), getattr(want, name)
            assert np.abs(a - b).max() <= 1e-10 * np.abs(b).max(), name
        assert not got.static_stress.any() and not got.static_displacement.any() and got.unstable_static_modes == 0


@pytest.mark.parametrize("order", [1, 2])
def test_work_forces_and_stress_of_a_damped_response(order):
    """The work of the load over a cycle is what damping takes; the reactions and loads move the mass; the stress is that
    of the displacement, without the static one."""
    mesh = box_mesh(P.B, P.B, 4 * P.B, 1, 1, 4)
    mesh = mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)
    held = {(int(i), c): 0.0 for i in C.on_plane(mesh.nodes, 2, 0.0, LENGTH) for c in range(3)}
    alpha, beta, hz = 300.0, 1e-6, np.array([2e3, 4.7e3])
    result = solve_prestressed_harmonic_3d(
        mesh, **P.STEEL, prescribed_displacement=held, frequency=hz, static_load={"traction": {"z1": (0, 0, -2e9)}},
        traction={"z1": (1e6, 5e5j, 0)}, mass_proportional_damping_coefficient=alpha,
        stiffness_proportional_damping_coefficient=beta)
    from galerkin import _pencil3d
    stiffness = buckling3d.elastic_stiffness(mesh, P.E, P.NU)
    mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, P.RHO))
    faces = mesh.tagged_faces["z1"]
    share, force = P.AREA / len(faces) / 3, np.zeros((mesh.num_nodes, 3), dtype=complex)
    np.add.at(force, faces[:, -3:], share * np.array([1e6, 5e5j, 0]))              # the mid-edge nodes at order 2
    for j, omega in enumerate(2 * np.pi * hz):
        u = result.displacement[j].ravel()
        given = 0.5 * np.real(np.vdot(force.ravel(), -1j * omega * u))
        taken = 0.5 * omega ** 2 * np.real(alpha * np.vdot(u, mass @ u) + beta * np.vdot(u, stiffness @ u))
        assert given > 0 and abs(given / taken - 1) <= 1e-9
        moved = ((-omega ** 2 - 1j * omega * alpha) * (mass @ u)).reshape(-1, 3).sum(axis=0)
        total = (result.reaction_force[j] + force).sum(axis=0)
        assert np.abs(total - moved).max() <= 1e-9 * np.abs(force.sum(axis=0)).max()
    # the mean gradient of a straight-sided element is linear in its displacement: u at corners, or over its faces
    corners = mesh.nodes[mesh.tets[:, :4]]
    for t in (0, 7):
        jacobian = np.linalg.inv((corners[t, 1:] - corners[t, 0]).T)
        gradients = np.vstack([-jacobian.sum(axis=0), jacobian])
        u = result.displacement[1][mesh.tets[t]]
        if order == 1:
            gradient = np.einsum("ai,aj->ij", u, gradients)
        else:                                               # at the centroid d N_mid / d L = 1/4 each, d N_corner / d L = 0
            edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
            gradient = sum(np.outer(u[4 + e], gradients[a] + gradients[b]) for e, (a, b) in enumerate(edges))
        strain = (gradient + gradient.T) / 2
        lame, shear = P.E * P.NU / ((1 + P.NU) * (1 - 2 * P.NU)), P.E / 2 / (1 + P.NU)
        want = lame * np.trace(strain) * np.eye(3) + 2 * shear * strain
        assert np.abs(result.stress[1, t] - want).max() <= 1e-9 * np.abs(want).max()
    assert np.abs(result.static_stress[:, 2, 2]).max() > 1e9


def test_a_resonance_stands_at_the_loaded_frequency():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(P.B, 1.4 * P.B, 6 * P.B, 1, 1, 6))
    ends = [C.on_plane(mesh.nodes, 2, z, LENGTH) for z in (0.0, 6 * P.B)]
    both, one = ({(int(i), c): 0.0 for i in np.concatenate(k) for c in range(3)} for k in (ends, ends[:1]))
    given = dict(P.STEEL, prescribed_displacement=both, prestress_displacement=one)
    pull = {"traction": {"z1": (0, 0, 2e9)}}
    loaded = solve_prestressed_modes_3d(mesh, **given, **pull).frequency[0]
    free = solve_prestressed_modes_3d(mesh, **given).frequency[0]
    assert loaded > 1.05 * free
    hz = np.concatenate([loaded * np.linspace(0.97, 1.03, 61), [free]])
    result = solve_prestressed_harmonic_3d(mesh, frequency=hz, static_load=pull, body_force_density=(1e5, 1e5, 0),
                                           mass_proportional_damping_coefficient=2 * 0.005 * 2 * np.pi * loaded, **given)
    size = np.linalg.norm(result.displacement, axis=2).max(axis=1)
    top = int(size[:-1].argmax())
    assert abs(hz[top] / loaded - 1) <= 1e-3 and size[-1] < size[top] / 5
    assert np.all(np.diff(size[:top + 1]) > 0) and np.all(np.diff(size[top:-1]) < 0)
    with pytest.raises(ValueError, match="singular"):
        solve_prestressed_harmonic_3d(mesh, frequency=[_resonance(mesh, given, pull)], static_load=pull,
                                      body_force_density=(1e5, 0, 0), **given)


def _resonance(mesh, given, pull):
    return float(solve_prestressed_modes_3d(mesh, **given, **pull).frequency[0])


def test_the_static_state_is_judged_on_both_supports():
    mesh = box_mesh(P.B, P.B, 10 * P.B, 1, 1, 10)
    ends = [C.on_plane(mesh.nodes, 2, z, LENGTH) for z in (0.0, 10 * P.B)]
    both, one = ({(int(i), c): 0.0 for i in np.concatenate(k) for c in range(3)} for k in (ends, ends[:1]))
    given = dict(P.STEEL, prescribed_displacement=both, prestress_displacement=one, frequency=[100.0],
                 body_force_density=(1e5, 0, 0))
    push = {"traction": {"z1": (0, 0, -1.0)}}
    material = {k: v for k, v in P.STEEL.items() if k != "mass_density"}
    alone = buckling3d.solve_linear_buckling_3d(mesh, **material, prescribed_displacement=one, **push).load_factor[0]
    held = buckling3d.solve_linear_buckling_3d(mesh, **material, prescribed_displacement=both, prestress_displacement=one,
                                               **push).load_factor[0]

    def pushed(load):
        return solve_prestressed_harmonic_3d(mesh, static_load={"traction": {"z1": (0, 0, -load)}}, **given)
    assert pushed(0.99 * alone).unstable_static_modes == 0 and pushed(1.01 * alone).unstable_static_modes >= 1
    with pytest.raises(ValueError, match="at or above the buckling load"):
        pushed(1.01 * held)


@pytest.mark.parametrize("change, said", [
    (dict(static_load={"pressure": 1.0}), "static_load is a mapping"), (dict(static_load=[1]), "static_load is a mapping"),
    (dict(static_load={"stress_free_temperature": 300.0}), "need a temperature"), (dict(frequency=[]), "nonempty"),
    (dict(frequency=[-1.0]), "nonnegative"), (dict(traction={"lid": (0, 0, 1)}), "lid"),
    (dict(traction=(0, 0, 1)), "traction must map"), (dict(body_force_density=(1, 2)), "three components"),
    (dict(traction={"z1": lambda x: x}), "callbacks"), (dict(mass_proportional_damping_coefficient=-1.0), "nonnegative"),
    (dict(prescribed_displacement={(0, 0): 0.0}), "unconstrained rigid-body modes")])
@pytest.mark.parametrize("order", [1, 2])
def test_refusals(order, change, said):
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    mesh = mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)
    held = {(int(i), c): 0.0 for i in C.on_plane(mesh.nodes, 2, 0.0, 1.0) for c in range(3)}
    given = {**P.STEEL, "prescribed_displacement": held, "frequency": [1.0], "traction": {"z1": (0, 0, 1)}, **change}
    with pytest.raises(ValueError, match=said):
        solve_prestressed_harmonic_3d(mesh, **given)
