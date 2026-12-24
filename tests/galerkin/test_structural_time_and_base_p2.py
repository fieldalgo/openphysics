# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient response, response spectrum and random vibration on ten-node tetrahedra (gates T1 to T3, R1, R2,
registered 2026-12-23 before the code).

- T1: undamped step load: kinetic + strain energy = external work, 1e-10.
- T2: the first period at 40 steps a period against the first ten-node mode, 1 %. The average-acceleration rule turns
  omega into omega_d with tan(omega_d dt / 2) = omega dt / 2; the comparison undoes that, not a fit.
- T3: with damping the motion settles to the static ten-node solution, 1e-6 of max |u|.
- R1: frequencies, effective masses, peak and RMS displacements against a hand superposition of the ten-node modes, 1e-8.
- R2: the effective masses of all modes sum to the free mass r^T M_f M_ff^-1 M_f^T r, 1e-8.
"""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.response_spectrum3d import DesignSpectrum, cqc_correlation, solve_response_spectrum_3d
from galerkin.structural_transient3d import solve_structural_transient_3d

ELASTIC = dict(youngs_modulus=70e9, poisson_ratio=0.33)
RHO = 2700.0
LOADS = dict(body_force_density=[2e3, -1e3, 3e4], traction={"z1": [0.0, 40.0, -1e3]})


def held(mesh, axis, value, components=(0, 1, 2)):
    nodes = np.flatnonzero(np.abs(mesh.nodes[:, axis] - value) < 1e-12)
    return {(int(n), c): 0.0 for n in nodes for c in components}


@pytest.fixture(scope="module")
def plate():
    mesh = QuadraticMesh3D(box_mesh(0.1, 0.02, 0.005, 8, 2, 1))
    supports = {**held(mesh, 1, 0.0, (1,)), **held(mesh, 0, 0.0)}
    assert any(node >= mesh.linear_mesh.num_nodes for node, _ in supports)          # mid-edge nodes are held
    first = float(solve_prestressed_modes_3d(mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports).frequency[0])
    return mesh, supports, first


def test_t1_t2_energy_and_period(plate):
    mesh, supports, first = plate
    step = 1 / (40 * first)
    time = step * np.arange(6 * 40 + 1)
    found = solve_structural_transient_3d(mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports, time=time,
                                          traction={"z1": [0.0, 0.0, -1e3]})
    work = found.external_work
    balance = np.abs(found.kinetic_energy + found.strain_energy - work).max() / np.abs(work).max()
    print(f"T1 {balance:.3g}")
    assert balance <= 1e-10 and np.all(found.dissipated_energy == 0)
    tip = found.displacement[:, int(np.argmin(np.linalg.norm(mesh.nodes - [0.1, 0.02, 0.005], axis=1))), 2]
    # the motion is about the static deflection: the period from the crossings of its mean, a least-squares line
    signal = tip - (tip.max() + tip.min()) / 2
    at = np.flatnonzero(np.sign(signal[:-1]) != np.sign(signal[1:]))
    crossing = time[at] + step * signal[at] / (signal[at] - signal[at + 1])
    seen = np.pi / np.polyfit(np.arange(len(crossing)), crossing, 1)[0]                                   # omega_d
    frequency = 2 / step * np.tan(seen * step / 2) / (2 * np.pi)
    print(f"T2 {frequency:.4f} Hz against {first:.4f} Hz ({frequency / first - 1:.3%}); before undoing the rule {seen / 2 / np.pi:.4f}")
    assert abs(frequency / first - 1) <= 0.01


def test_t3_a_damped_motion_settles_to_the_static_solution():
    """A coarse body: the rule damps a mode only when the step resolves it, so the highest one sets the step."""
    mesh = QuadraticMesh3D(box_mesh(0.1, 0.05, 0.05, 2, 1, 1))
    supports = {**held(mesh, 1, 0.0, (1,)), **held(mesh, 0, 0.0)}
    assert any(node >= mesh.linear_mesh.num_nodes for node, _ in supports)
    common = dict(**ELASTIC, prescribed_displacement=supports)
    count = 3 * mesh.num_nodes - len(supports)
    omega = 2 * np.pi * solve_prestressed_modes_3d(mesh, **common, mass_density=RHO, mode_count=count).frequency
    step, alpha = 2 / omega[-1], 2 * omega[0]                                # critical damping of the lowest mode
    steps = int(np.ceil(60 / alpha / step))
    static = solve_elasticity_3d(mesh, **common, **LOADS)
    found = solve_structural_transient_3d(mesh, **common, mass_density=RHO, time=step * np.arange(steps + 1), sample_indices=[steps],
                                          mass_proportional_damping_coefficient=alpha, **LOADS)
    for name in ("displacement", "stress", "reaction_force"):
        a, b = getattr(found, name)[0], getattr(static, name)
        error = np.abs(a - b).max() / np.abs(b).max()
        print(f"T3 {name}, {steps} steps: {error:.3g}")
        assert error <= 1e-6


def test_callable_and_varying_loads_have_the_quadratic_shares():
    mesh = QuadraticMesh3D(box_mesh(0.1, 0.02, 0.02, 2, 1, 1))
    common = dict(**ELASTIC, mass_density=RHO, prescribed_displacement=held(mesh, 0, 0.0), time=np.arange(4) * 1e-5)
    body, face = np.array([1e4, 0.0, -2e4]), np.array([0.0, 3e3, 0.0])
    constant = solve_structural_transient_3d(mesh, **common, body_force_density=body, traction={"x1": face})
    varying = solve_structural_transient_3d(mesh, **common, body_force_density=np.tile(body, (4, 1)), traction={"x1": lambda t: face})
    assert np.allclose(varying.applied_force, constant.applied_force, rtol=1e-14, atol=0)
    total = body * 0.1 * 0.02 * 0.02 + face * 0.02 * 0.02
    assert np.allclose(constant.applied_force.sum(axis=1), total, rtol=1e-12, atol=1e-15)
    corners = constant.applied_force[0, :mesh.linear_mesh.num_nodes]
    assert np.all(corners[:, 1] == 0) and corners[0, 0] < 0                        # a face loads mid-edges only
    with pytest.raises(ValueError, match="on linear tetrahedra"):
        constant.section_resultant(sample_index=0, position=[0.05, 0, 0], outward_normal=[1, 0, 0])


@pytest.fixture(scope="module")
def block():
    """A small clamped block, its base direction, all its modes and the mass that they carry."""
    mesh = QuadraticMesh3D(box_mesh(0.1, 0.02, 0.012, 2, 1, 1))
    supports = held(mesh, 0, 0.0)
    count = 3 * mesh.num_nodes - len(supports)
    modes = solve_prestressed_modes_3d(mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports, mode_count=count)
    # the consistent mass from its definition: int N_a N_b dV with a rule exact for degree 4
    from galerkin._quadratic_bulk3d import tet10_basis
    from galerkin.buckling3d import RULE14
    shape = tet10_basis(RULE14[0])[0]
    local = np.einsum("t,q,qa,qb->tab", RHO * mesh.linear_mesh.volumes(), RULE14[1], shape, shape)
    mass = np.zeros((mesh.num_nodes, mesh.num_nodes))
    np.add.at(mass, (np.repeat(mesh.tets[:, :, None], 10, axis=2), np.repeat(mesh.tets[:, None, :], 10, axis=1)), local)
    direction = np.array([0.0, 0.6, 0.8])
    shapes, load = modes.mass_normalized_displacement, np.outer(mass.sum(axis=1), direction)
    return mesh, supports, modes.frequency, shapes, np.einsum("mni,ni->m", shapes, load), direction, mass, load


def test_r2_all_modes_carry_the_free_mass(block):
    mesh, supports, frequency, _shapes, gamma, direction, mass, load = block
    free = np.setdiff1d(np.arange(3 * mesh.num_nodes), [3 * n + c for n, c in supports])
    full = np.kron(mass, np.eye(3))[np.ix_(free, free)]
    wanted = load.ravel()[free] @ np.linalg.solve(full, load.ravel()[free])
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1.0, 1e9], spectral_acceleration=[10.0, 10.0])
    found = solve_response_spectrum_3d(mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports, spectrum=spectrum,
                                       excitation_direction=direction, mode_count=len(free))
    errors = [found.effective_mass.sum() / wanted - 1, found.all_mode_effective_mass / wanted - 1,
              found.total_mass / (RHO * 0.1 * 0.02 * 0.012) - 1, np.sum(gamma ** 2) / wanted - 1]
    print("R2", errors)
    assert np.abs(errors).max() <= 1e-8


def test_r1_response_spectrum_against_a_hand_superposition(block):
    mesh, supports, frequency, shapes, gamma, direction, _mass, _load = block
    n, damping = 5, 0.03
    knots, values = np.array([1.0, 1e3, 1e4, 1e6]), np.array([2.0, 30.0, 12.0, 4.0])
    found = solve_response_spectrum_3d(
        mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports, excitation_direction=2 * direction, mode_count=n,
        spectrum=DesignSpectrum(modal_damping_ratio=damping, frequency=knots, spectral_acceleration=values))
    acceleration = np.exp(np.interp(np.log(frequency[:n]), np.log(knots), np.log(values)))
    modal = shapes[:n] * (gamma[:n] * acceleration / (2 * np.pi * frequency[:n]) ** 2)[:, None, None]
    rho = cqc_correlation(frequency=frequency[:n], modal_damping_ratio=damping)
    peak = np.sqrt(np.einsum("ij,inc,jnc->nc", rho, modal, modal))
    errors = [np.abs(found.natural_frequency / frequency[:n] - 1).max(),
              np.abs(found.effective_mass - gamma[:n] ** 2).max() / np.max(gamma[:n] ** 2),
              np.abs(found.displacement - peak).max() / peak.max()]
    print("R1 spectrum", errors)
    assert max(errors) <= 1e-8


def test_r1_random_vibration_against_a_hand_superposition(block):
    mesh, supports, frequency, shapes, gamma, direction, _mass, _load = block
    n, ratio = 4, 0.02
    grid = np.geomspace(0.2 * frequency[0], 1.5 * frequency[n - 1], 400)
    density = 3.0 * np.ones_like(grid)
    tip = int(np.argmax(mesh.nodes.sum(axis=1)))
    found = solve_random_vibration_3d(
        mesh, **ELASTIC, mass_density=RHO, prescribed_displacement=supports, excitation_direction=direction, frequency=grid,
        base_acceleration_spectral_density=density, mode_count=n, modal_damping_ratio=ratio,
        points_per_half_power_bandwidth=None, response_nodes=[tip])
    w, w0 = 2 * np.pi * grid, 2 * np.pi * frequency[:n, None]
    q = -gamma[:n, None] / (w0 ** 2 - w ** 2 - 2j * ratio * w0 * w)
    square = np.trapezoid(np.abs(np.einsum("mnc,mf->ncf", shapes[:n], q)) ** 2 * density, grid, axis=2)
    error = np.abs(found.rms_displacement - np.sqrt(square)).max() / np.sqrt(square).max()
    print("R1 random", error, np.abs(found.natural_frequency / frequency[:n] - 1).max())
    assert error <= 1e-8 and np.abs(found.natural_frequency / frequency[:n] - 1).max() <= 1e-8
