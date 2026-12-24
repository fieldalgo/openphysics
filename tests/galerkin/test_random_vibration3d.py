# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Random base vibration of supported 3D solids against closed forms and the harmonic solver.

The checks R1-R7 and R9 were registered before the solver was first measured; their
thresholds are not tuned to the results. References are independent of galerkin's
assembly: closed-form tetrahedron matrices written here, Miles' equation, adaptive
quadrature of closed-form single-mode integrands, and a direct call of the harmonic
solver with the equivalent inertial load.
"""
import numpy as np
import pytest
from scipy import integrate, linalg

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin import random_vibration3d
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import solve_structural_modes_3d

LENGTH, WIDTH, THICKNESS = .12, .018, .012
YOUNG, DENSITY = 70e9, 2700.
G = 9.80665


def clamp(nodes):
    return {(node, axis): 0.0 for node in nodes for axis in range(3)}


def cantilever(nx, ny, nz):
    return box_mesh(LENGTH, WIDTH, THICKNESS, nx, ny, nz)


# ---- closed-form P1 tetrahedron (independent of galerkin's assembly) -----------------------------------------------

def tetra_matrices(points, young, poisson, density):
    """12 x 12 stiffness and consistent mass of one linear tetrahedron, node-major xyz order."""
    coordinates = np.hstack([np.ones((4, 1)), points])
    volume = abs(np.linalg.det(coordinates)) / 6
    gradients = np.linalg.inv(coordinates)[1:].T              # (4 nodes, 3) gradients of the barycentrics
    strain = np.zeros((6, 12))
    for a, (gx, gy, gz) in enumerate(gradients):
        strain[:, 3 * a:3 * a + 3] = [[gx, 0, 0], [0, gy, 0], [0, 0, gz], [gy, gx, 0], [0, gz, gy], [gz, 0, gx]]
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    elastic = np.zeros((6, 6))
    elastic[:3, :3] = lam
    elastic[:3, :3] += 2 * mu * np.eye(3)
    elastic[3:, 3:] = mu * np.eye(3)
    stiffness = volume * strain.T @ elastic @ strain
    scalar = density * volume / 20 * (np.ones((4, 4)) + np.eye(4))
    return stiffness, np.kron(scalar, np.eye(3)), strain, elastic


def voigt_to_tensor(voigt):
    xx, yy, zz, xy, yz, zx = voigt
    return np.array([[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]])


def assembled_mass(mesh, density):
    """Global consistent vector mass from the closed-form element mass above."""
    size = 3 * mesh.num_nodes
    mass = np.zeros((size, size))
    for tet in mesh.tets:
        _, element, _, _ = tetra_matrices(mesh.nodes[tet], 1., 0., density)
        dofs = (3 * tet[:, None] + np.arange(3)).ravel()
        mass[np.ix_(dofs, dofs)] += element
    return mass


def single_tetra(free_components):
    nodes = np.array([[0., 0., 0.], [.10, .01, 0.], [.02, .09, .01], [.03, .02, .08]])
    mesh = Mesh3D(nodes, np.array([[0, 1, 2, 3]]))
    fixed = {(n, a): 0. for n in range(3) for a in range(3)}
    fixed.update({(3, a): 0. for a in range(3) if a not in free_components})
    return mesh, fixed


def trapezoid(values, grid):
    weights = np.zeros_like(grid)
    weights[:-1] += np.diff(grid) / 2
    weights[1:] += np.diff(grid) / 2
    return np.tensordot(weights, values, axes=(0, 0))


def relative(value, reference):
    return float(np.max(np.abs(np.asarray(value) - reference)) / np.max(np.abs(reference)))


def field_normalized(value, reference):
    """Largest difference over each frequency's field divided by that field's largest reference value."""
    axes = tuple(range(1, np.ndim(reference)))
    return float(np.max(np.max(np.abs(value - reference), axis=axes) / np.max(np.abs(reference), axis=axes)))


# ---- R1 modal single degree of freedom: Miles' equation and quadrature -------------------------------------------

def _first_mode_response(points=8, mesh=None):
    mesh = cantilever(32, 4, 4) if mesh is None else mesh
    supports = clamp(mesh.boundary["x0"])
    first = solve_structural_modes_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
                                      prescribed_displacement=supports).frequency[0]
    band = np.array([first / 100, first * 100])
    result = solve_random_vibration_3d(
        mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY, prescribed_displacement=supports,
        excitation_direction=(0., 0., 1.), frequency=band, base_acceleration_spectral_density=[1., 1.],
        mode_count=1, modal_damping_ratio=.02, points_per_half_power_bandwidth=points)
    return mesh, band, result


def _single_mode_quadrature(natural, ratio, band, numerator=lambda omega, d: 1 / d):
    omega_n = 2 * np.pi * natural

    def integrand(f):
        omega = 2 * np.pi * f
        d = omega_n ** 2 - omega ** 2 - 2j * ratio * omega_n * omega
        return abs(numerator(omega, d)) ** 2

    pieces = [(band[0], natural), (natural, band[1])]
    return sum(integrate.quad(integrand, a, b, epsabs=0, epsrel=1e-12, limit=500)[0] for a, b in pieces)


def test_r1_first_mode_tip_rms_matches_miles_and_quadrature():
    mesh, band, result = _first_mode_response()
    natural, ratio, gamma = result.natural_frequency[0], .02, result.participation_factor[0]
    shape = solve_structural_modes_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
                                      prescribed_displacement=clamp(mesh.boundary["x0"])).mass_normalized_displacement
    tip = mesh.boundary["x1"]
    factor = np.abs(shape[0, tip, 2] * gamma)
    miles = factor * np.sqrt(1. / (64 * np.pi ** 3 * natural ** 3 * ratio))
    quadrature = factor * np.sqrt(_single_mode_quadrature(natural, ratio, band))
    ours = result.rms_displacement[tip, 2]
    r1a, r1b = relative(ours, miles), relative(ours, quadrature)
    print(f"R1a rel vs Miles {r1a:.3e}; R1b rel vs quadrature {r1b:.3e}; f1 {natural:.4f} Hz")
    assert r1a <= 1e-3
    assert r1b <= 1e-5


def test_r1c_one_degree_of_freedom_tetrahedron_absolute_acceleration():
    mesh, fixed = single_tetra(free_components=(2,))
    young, poisson, density, ratio = 2e9, .3, 1500., .03
    stiffness, mass, _, _ = tetra_matrices(mesh.nodes, young, poisson, density)
    k, m = stiffness[11, 11], mass[11, 11]
    p = mass[11, 2::3].sum() / m                              # (M r)_f / M_ff, r = z at every node
    natural = np.sqrt(k / m) / (2 * np.pi)
    band = np.array([natural / 10, natural * 10])
    result = solve_random_vibration_3d(
        mesh, youngs_modulus=young, poisson_ratio=poisson, mass_density=density, prescribed_displacement=fixed,
        excitation_direction=(0., 0., 1.), frequency=band, base_acceleration_spectral_density=[1., 1.],
        mode_count=1, modal_damping_ratio=ratio)
    displacement = np.sqrt(_single_mode_quadrature(natural, ratio, band, lambda omega, d: p / d))
    acceleration = np.sqrt(_single_mode_quadrature(natural, ratio, band, lambda omega, d: 1 + p * omega ** 2 / d))
    rel_u = relative(result.rms_displacement[3, 2], displacement)
    rel_a = relative(result.rms_acceleration[3, 2], acceleration)
    print(f"R1c p {p:.6f}; rel displacement {rel_u:.3e}; rel absolute acceleration {rel_a:.3e}")
    assert abs(p - 2.5) < 1e-12
    assert rel_u <= 1e-5 and rel_a <= 1e-5


# ---- R2 exact two degrees of freedom -------------------------------------------------------------------------------

def test_r2_two_degree_of_freedom_tetrahedron_is_exact():
    mesh, fixed = single_tetra(free_components=(0, 2))
    young, poisson, density, alpha, beta = 2e9, .3, 1500., 40., 3e-6
    stiffness, mass, strain, elastic = tetra_matrices(mesh.nodes, young, poisson, density)
    free = [9, 11]
    direction = np.array([1., 0., 1.]) / np.sqrt(2)
    influence = np.tile(direction, 4)
    load = (mass @ influence)[free]
    k, m = stiffness[np.ix_(free, free)], mass[np.ix_(free, free)]
    eigenvalues = linalg.eigh(k, m, eigvals_only=True)
    natural = np.sqrt(eigenvalues) / (2 * np.pi)
    grid = np.geomspace(natural[0] / 5, natural[1] * 5, 400)
    knots = np.array([grid[0], natural[0] * 2, grid[-1]])
    psd_knots = np.array([.3, 2., .05])
    result = solve_random_vibration_3d(
        mesh, youngs_modulus=young, poisson_ratio=poisson, mass_density=density, prescribed_displacement=fixed,
        excitation_direction=(1., 0., 1.), frequency=knots, base_acceleration_spectral_density=psd_knots,
        mode_count=2, mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta,
        points_per_half_power_bandwidth=None, response_nodes=[3], response_elements=[0])
    # The breakpoints themselves are the grid when points_per_half_power_bandwidth is None; repeat on the fine grid.
    psd = np.exp(np.interp(np.log(grid), np.log(knots), np.log(psd_knots)))
    fine = solve_random_vibration_3d(
        mesh, youngs_modulus=young, poisson_ratio=poisson, mass_density=density, prescribed_displacement=fixed,
        excitation_direction=(1., 0., 1.), frequency=grid, base_acceleration_spectral_density=psd,
        mode_count=2, mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta,
        points_per_half_power_bandwidth=None, response_nodes=[3], response_elements=[0])
    assert np.array_equal(result.frequency, knots) and np.array_equal(fine.frequency, grid)

    u_psd, a_psd, s_psd = (np.zeros((grid.size, 3)), np.zeros((grid.size, 3)), np.zeros((grid.size, 3, 3)))
    for j, f in enumerate(grid):
        omega = 2 * np.pi * f
        u = np.zeros(12, dtype=complex)
        u[free] = np.linalg.solve(k - omega ** 2 * m - 1j * omega * (alpha * m + beta * k), -load)
        u_psd[j] = np.abs(u[9:]) ** 2 * psd[j]
        a_psd[j] = np.abs(direction - omega ** 2 * u[9:]) ** 2 * psd[j]
        s_psd[j] = np.abs(voigt_to_tensor(elastic @ strain @ u)) ** 2 * psd[j]
    checks = {
        "natural frequency": relative(fine.natural_frequency, natural),
        "displacement PSD": field_normalized(fine.displacement_spectral_density[:, 0], u_psd),
        "acceleration PSD": field_normalized(fine.acceleration_spectral_density[:, 0], a_psd),
        "stress PSD": field_normalized(fine.stress_spectral_density[:, 0], s_psd),
        "displacement RMS": relative(fine.rms_displacement[3], np.sqrt(trapezoid(u_psd, grid))),
        "acceleration RMS": relative(fine.rms_acceleration[3], np.sqrt(trapezoid(a_psd, grid))),
        "stress RMS": relative(fine.rms_stress[0], np.sqrt(trapezoid(s_psd, grid))),
        "effective mass sum": relative(fine.effective_mass.sum(), load @ np.linalg.solve(m, load)),
    }
    print("R2", {name: f"{value:.2e}" for name, value in checks.items()})
    assert checks.pop("natural frequency") <= 1e-12
    assert checks.pop("effective mass sum") <= 1e-12
    assert max(checks.values()) <= 1e-10, checks
    omega_n = 2 * np.pi * natural
    np.testing.assert_allclose(fine.modal_damping_ratio, alpha / (2 * omega_n) + beta * omega_n / 2, rtol=1e-12)


# ---- R3 the harmonic solver with the equivalent inertial load; R4a effective mass sum ----------------------------

def _rayleigh_box():
    mesh = cantilever(8, 1, 1)
    return mesh, dict(youngs_modulus=YOUNG, poisson_ratio=.3, mass_density=DENSITY,
                      prescribed_displacement=clamp(mesh.boundary["x0"]))


def test_r3_full_basis_equals_harmonic_response_to_inertial_load():
    mesh, material = _rayleigh_box()
    alpha, beta = 20., 2e-6
    direction = np.array([.3, -.5, .8]) / np.linalg.norm([.3, -.5, .8])
    natural = solve_structural_modes_3d(mesh, mode_count=96, **material).frequency
    grid = np.unique(np.concatenate([np.geomspace(.2 * natural[0], 1.2 * natural[-1], 60), natural[:3]]))
    psd = 1 + 3 * np.sin(np.arange(grid.size)) ** 2              # any positive spectrum given at the grid points
    result = solve_random_vibration_3d(
        mesh, excitation_direction=(.3, -.5, .8), frequency=grid, base_acceleration_spectral_density=psd,
        mode_count=96, mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta,
        points_per_half_power_bandwidth=None, response_nodes=np.arange(mesh.num_nodes),
        response_elements=np.arange(mesh.num_tets), **material)
    harmonic = solve_structural_harmonic_3d(
        mesh, frequency=grid, body_force_density=tuple(-DENSITY * direction),
        mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta, **material)
    omega2 = (2 * np.pi * grid) ** 2
    u_psd = np.abs(harmonic.displacement) ** 2 * psd[:, None, None]
    a_psd = np.abs(direction - omega2[:, None, None] * harmonic.displacement) ** 2 * psd[:, None, None]
    s_psd = np.abs(harmonic.stress) ** 2 * psd[:, None, None, None]
    checks = {
        "displacement PSD": field_normalized(result.displacement_spectral_density, u_psd),
        "acceleration PSD": field_normalized(result.acceleration_spectral_density, a_psd),
        "stress PSD": field_normalized(result.stress_spectral_density, s_psd),
        "displacement RMS": relative(result.rms_displacement, np.sqrt(trapezoid(u_psd, grid))),
        "acceleration RMS": relative(result.rms_acceleration, np.sqrt(trapezoid(a_psd, grid))),
        "stress RMS": relative(result.rms_stress, np.sqrt(trapezoid(s_psd, grid))),
    }
    print("R3", {name: f"{value:.2e}" for name, value in checks.items()})
    assert max(checks.values()) <= 1e-8, checks


def test_r3_reported_truncation_of_ten_modes():
    """Reported, not gated: what ten modes miss below half the tenth frequency."""
    mesh = cantilever(32, 4, 4)
    material = dict(youngs_modulus=YOUNG, poisson_ratio=.3, mass_density=DENSITY,
                    prescribed_displacement=clamp(mesh.boundary["x0"]))
    direction = np.array([.3, -.5, .8]) / np.linalg.norm([.3, -.5, .8])
    natural = solve_structural_modes_3d(mesh, mode_count=10, **material).frequency
    grid = np.geomspace(.2 * natural[0], .5 * natural[-1], 40)
    tip = mesh.boundary["x1"]
    result = solve_random_vibration_3d(
        mesh, excitation_direction=(.3, -.5, .8), frequency=grid, base_acceleration_spectral_density=np.ones_like(grid),
        mode_count=10, mass_proportional_damping_coefficient=20., stiffness_proportional_damping_coefficient=2e-6,
        points_per_half_power_bandwidth=None, response_nodes=tip, **material)
    harmonic = solve_structural_harmonic_3d(
        mesh, frequency=grid, body_force_density=tuple(-DENSITY * direction),
        mass_proportional_damping_coefficient=20., stiffness_proportional_damping_coefficient=2e-6, **material)
    reference = np.abs(harmonic.displacement[:, tip]) ** 2
    print(f"R3 reported: ten-mode tip displacement PSD, field-normalized rel "
          f"{field_normalized(result.displacement_spectral_density, reference):.3e}; "
          f"effective mass captured {result.effective_mass.sum() / result.all_mode_effective_mass:.6f}")


@pytest.mark.parametrize("axis", range(3))
def test_r4a_full_basis_effective_masses_sum_to_the_all_mode_limit(axis):
    mesh, material = _rayleigh_box()
    direction = np.eye(3)[axis]
    result = solve_random_vibration_3d(
        mesh, excitation_direction=direction, frequency=[10., 1e5], base_acceleration_spectral_density=[1., 1.],
        mode_count=96, modal_damping_ratio=.05, points_per_half_power_bandwidth=None, **material)
    mass = assembled_mass(mesh, DENSITY)
    fixed = (3 * mesh.boundary["x0"][:, None] + np.arange(3)).ravel()
    free = np.setdiff1d(np.arange(mass.shape[0]), fixed)
    load = (mass @ np.tile(direction, mesh.num_nodes))[free]
    limit = load @ linalg.solve(mass[np.ix_(free, free)], load, assume_a="pos")
    rel = relative(result.effective_mass.sum(), limit)
    print(f"R4a axis {axis}: rel {rel:.2e}; engine limit rel {relative(result.all_mode_effective_mass, limit):.2e}")
    assert rel <= 1e-10
    assert relative(result.all_mode_effective_mass, limit) <= 1e-10


def test_r4b_all_mode_effective_mass_approaches_the_body_mass():
    volume = LENGTH * WIDTH * THICKNESS
    deficits, sizes = [], []
    for n in (1, 2, 4, 8):
        mesh = cantilever(8 * n, n, n)
        result = solve_random_vibration_3d(
            mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
            prescribed_displacement=clamp(mesh.boundary["x0"]), excitation_direction=(0., 0., 1.),
            frequency=[10., 1e4], base_acceleration_spectral_density=[1., 1.], mode_count=1,
            modal_damping_ratio=.02, points_per_half_power_bandwidth=None)
        assert relative(result.total_mass, DENSITY * volume) <= 1e-12
        deficits.append(1 - result.all_mode_effective_mass / (DENSITY * volume))
        sizes.append(LENGTH / (8 * n))
    order = np.log(deficits[-2] / deficits[-1]) / np.log(sizes[-2] / sizes[-1])
    print(f"R4b deficits {[f'{d:.4e}' for d in deficits]}; last observed order {order:.3f}")
    assert np.all(np.diff(deficits) < 0)
    assert order >= .9


# ---- R4c and R5 first mode against Euler-Bernoulli ----------------------------------------------------------------

@pytest.mark.slow
def test_r4c_r5_first_mode_participation_and_tip_rms_converge_to_beam_theory():
    ratio, band = .02, [10., 1e4]
    beam_frequency = 685.43
    beam_rms = 1.5660 * np.sqrt(1. / (64 * np.pi ** 3 * beam_frequency ** 3 * ratio))
    fractions, tips, rms = [], [], []
    for n in (2, 4, 6, 9):
        mesh = cantilever(8 * n, n, n)
        supports = clamp(mesh.boundary["x0"])
        result = solve_random_vibration_3d(
            mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY, prescribed_displacement=supports,
            excitation_direction=(0., 0., 1.), frequency=band, base_acceleration_spectral_density=[1., 1.],
            mode_count=1, modal_damping_ratio=ratio)
        shape = solve_structural_modes_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
                                          prescribed_displacement=supports).mass_normalized_displacement[0]
        tip = mesh.boundary["x1"]
        # One mode of one sign on the tip face: the RMS of the mean equals the mean of the RMS.
        assert np.all(np.sign(shape[tip, 2]) == np.sign(shape[tip[0], 2]))
        fractions.append(result.effective_mass[0] / result.total_mass)
        tips.append(abs(shape[tip, 2].mean() * result.participation_factor[0]))
        rms.append(result.rms_displacement[tip, 2].mean())
    print(f"R4c fractions {np.round(fractions, 5)} (EB 0.6131); tip factors {np.round(tips, 5)} (EB 1.5660)")
    print(f"R5 tip RMS {[f'{v:.5e}' for v in rms]} m; EB {beam_rms:.5e} m; finest rel {rms[-1] / beam_rms - 1:+.4f}")
    assert abs(fractions[-1] / .6131 - 1) <= .03 and abs(tips[-1] / 1.5660 - 1) <= .03
    assert np.all(np.diff(np.abs(np.diff(rms))) < 0)
    assert abs(rms[-1] / beam_rms - 1) <= .05


# ---- R6 frequency-grid convergence ---------------------------------------------------------------------------------

def test_r6_automatic_grid_converges_to_the_quadrature():
    errors = {}
    for points in (1, 2, 4, 8, 16):
        mesh, band, result = _first_mode_response(points)
        natural, gamma = result.natural_frequency[0], result.participation_factor[0]
        tip = mesh.boundary["x1"][0]
        shape = solve_structural_modes_3d(mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
                                          prescribed_displacement=clamp(mesh.boundary["x0"])).mass_normalized_displacement
        reference = abs(shape[0, tip, 2] * gamma) * np.sqrt(_single_mode_quadrature(natural, .02, band))
        errors[points] = relative(result.rms_displacement[tip, 2], reference)
    print("R6", {n: f"{e:.3e}" for n, e in errors.items()})
    values = list(errors.values())
    assert all(b <= a for a, b in zip(values, values[1:])), errors
    assert errors[2] <= 1e-2 and errors[8] <= 1e-5


def _single_mode_closed_form(ratio, start, end):
    """Integral from start to end of dw/((1 - w^2)^2 + (2 ratio w)^2) by partial fractions over its four roots."""
    roots = np.roots([1, 0, 4 * ratio ** 2 - 2, 0, 1]).astype(complex)
    return sum(np.log((end - r) / (start - r)) / np.prod([r - s for j, s in enumerate(roots) if j != i])
               for i, r in enumerate(roots)).real


@pytest.mark.parametrize("ratio", [.02, .1, .3, 1.001, 3., 8., 50.])
def test_the_automatic_grid_resolves_heavily_damped_modes(ratio):
    """Before the bound on the ratio that sets the spacing the RMS was 0.4 % off at 1, 2.7 % at 3 and 11 % at 8."""
    band = np.array([.01, 100.])
    grid = random_vibration3d._automatic_grid(band, ratio, 8)
    response = random_vibration3d._trapezoid_weights(grid) @ (1 / ((1 - grid ** 2) ** 2 + (2 * ratio * grid) ** 2))
    assert abs(np.sqrt(response / _single_mode_closed_form(ratio, *band)) - 1) <= 1e-4
    step = 1 + 2 * min(ratio, .1) / 8
    assert grid[1] == band[0] * step            # a ratio up to 0.1 keeps its grid bit for bit


@pytest.mark.parametrize("height", [30.0, 1e4])
@pytest.mark.parametrize("width", [1e-3, 1e-2])
def test_a_narrow_peak_of_the_density_holds_its_own_power(height, width):
    """The power between two breakpoints of a log-log line in closed form, (b S_b - a S_a)/(slope + 1). Without points
    between them the trapezoid gave up to 4 times as much."""
    knots = np.array([20.0, 100 * (1 - width), 100.0, 100 * (1 + width), 2000.0])
    values = np.array([1 / height, 1 / height, 1.0, 1 / height, 1 / height])
    grid = random_vibration3d._automatic_grid(knots, 0.1, 8, values)
    power = random_vibration3d._trapezoid_weights(grid) @ random_vibration3d._interpolate_loglog(knots, values, grid)
    slope = np.diff(np.log(values)) / np.diff(np.log(knots))
    exact = np.sum(np.diff(knots * values) / (slope + 1))
    assert np.sqrt(power / exact) == pytest.approx(1, abs=5e-3)
    assert set(knots) <= set(grid)


def test_a_density_without_steep_parts_keeps_its_grid_bit_for_bit():
    knots, values = np.array([20.0, 80.0, 350.0, 2000.0]), np.array([0.9617, 3.847, 3.847, 0.6732])
    assert np.array_equal(random_vibration3d._automatic_grid(knots, 0.02, 8, values),
                          random_vibration3d._automatic_grid(knots, 0.02, 8))


def test_a_mode_overdamped_by_rayleigh_damping():
    mesh, _band, lightly = _first_mode_response(8)
    natural = lightly.natural_frequency[0]
    band = np.array([natural / 100, 100 * natural])
    result = solve_random_vibration_3d(
        mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
        prescribed_displacement=clamp(mesh.boundary["x0"]), excitation_direction=(0., 0., 1.), frequency=band,
        base_acceleration_spectral_density=[1., 1.], mode_count=1,
        mass_proportional_damping_coefficient=2 * 3. * 2 * np.pi * natural)           # a ratio of 3
    assert result.modal_damping_ratio[0] == pytest.approx(3., rel=1e-12)
    # both runs respond with the same shape, so their RMS values stand as the roots of the two integrals
    tip = mesh.boundary["x1"][0]
    expected = np.sqrt(_single_mode_closed_form(3., .01, 100.) / _single_mode_closed_form(.02, .01, 100.))
    assert result.rms_displacement[tip, 2] / lightly.rms_displacement[tip, 2] == pytest.approx(expected, rel=1e-4)
    # the same ratio given directly is solved too, with a warning that it is a fraction
    with pytest.warns(UserWarning, match="write 2 % as 0.02"):
        direct = solve_random_vibration_3d(
            mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
            prescribed_displacement=clamp(mesh.boundary["x0"]), excitation_direction=(0., 0., 1.), frequency=band,
            base_acceleration_spectral_density=[1., 1.], mode_count=1, modal_damping_ratio=3.)
    np.testing.assert_allclose(direct.rms_displacement, result.rms_displacement, rtol=1e-10)


# ---- R7 log-log input ----------------------------------------------------------------------------------------------

def test_r7_navmat_profile_rms_and_breakpoints():
    knots = np.array([20., 80., 350., 2000.])
    psd = G ** 2 * np.array([.04 * 20 / 80, .04, .04, .04 * 350 / 2000])
    exact = 0.
    for (fa, fb), (sa, sb) in zip(zip(knots, knots[1:]), zip(psd, psd[1:])):
        slope = np.log(sb / sa) / np.log(fb / fa)
        exact += sa * fa * np.log(fb / fa) if abs(slope + 1) < 1e-14 else sa * fa / (slope + 1) * ((fb / fa) ** (slope + 1) - 1)
    mesh = cantilever(8, 1, 1)
    result = solve_random_vibration_3d(
        mesh, youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY, prescribed_displacement=clamp(mesh.boundary["x0"]),
        excitation_direction=(0., 0., 1.), frequency=knots, base_acceleration_spectral_density=psd, mode_count=1,
        modal_damping_ratio=.02)
    rel = relative(result.input_rms_acceleration, np.sqrt(exact))
    at_knots = result.base_acceleration_spectral_density[np.searchsorted(result.frequency, knots)]
    print(f"R7 input RMS {result.input_rms_acceleration / G:.5f} g, exact {np.sqrt(exact) / G:.5f} g, rel {rel:.2e}")
    assert rel <= 1e-4
    assert np.all(np.isin(knots, result.frequency))
    assert relative(at_knots, psd) <= 1e-14


# ---- R9 refusals ---------------------------------------------------------------------------------------------------

def _valid():
    mesh = cantilever(8, 1, 1)
    return mesh, dict(youngs_modulus=YOUNG, poisson_ratio=0., mass_density=DENSITY,
                      prescribed_displacement=clamp(mesh.boundary["x0"]), excitation_direction=(0., 0., 1.),
                      frequency=[10., 1e4], base_acceleration_spectral_density=[1., 1.], mode_count=2,
                      modal_damping_ratio=.02)


@pytest.mark.parametrize("change, message", [
    (dict(excitation_direction=(0., 0., 0.)), "excitation_direction"),
    (dict(excitation_direction=(0., 1.)), "excitation_direction"),
    (dict(base_acceleration_spectral_density=[1., 0.]), "positive"),
    (dict(base_acceleration_spectral_density=[1., -1.]), "positive"),
    (dict(frequency=[10., 10.]), "strictly increasing"),
    (dict(frequency=[1e4, 10.]), "strictly increasing"),
    (dict(frequency=[0., 10.]), "positive"),
    (dict(frequency=[10.], base_acceleration_spectral_density=[1.]), "two breakpoints"),
    (dict(modal_damping_ratio=None), "Rayleigh"),
    (dict(mass_proportional_damping_coefficient=1.), "not both"),
    (dict(modal_damping_ratio=0.), "positive"),
    (dict(modal_damping_ratio=[.02, .02, .02]), "one value per mode"),
    (dict(mode_count=1000), "mode_count"),
    (dict(response_nodes=[10 ** 6]), "response_nodes"),
    (dict(response_elements=[1.5]), "integer"),
    (dict(points_per_half_power_bandwidth=0), "points_per_half_power_bandwidth"),
])
def test_r9_invalid_input_is_refused(change, message):
    mesh, kwargs = _valid()
    kwargs.update(change)
    with pytest.raises(ValueError, match=message):
        solve_random_vibration_3d(mesh, **kwargs)


def test_r9_nonzero_support_and_text_are_refused():
    mesh, kwargs = _valid()
    kwargs["prescribed_displacement"] = {**kwargs["prescribed_displacement"], (0, 0): 1e-3}
    with pytest.raises(ValueError, match="zero prescribed displacement"):
        solve_random_vibration_3d(mesh, **kwargs)
    mesh, kwargs = _valid()
    kwargs["base_acceleration_spectral_density"] = ["1 m^2/s^3", 1.]
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_random_vibration_3d(mesh, **kwargs)


# ---- size of the part (2026-12-23) -----------------------------------------------------------------------------

@pytest.mark.parametrize("exponent", [-30, -20, 10])
def test_the_size_of_the_part_does_not_change_the_response(exponent):
    """The same cantilever 2^exponent times as large, the base acceleration density over the size (the same strains):
    the same RMS stresses (registered 1e-9). The 1 um and 1 nm parts used to be refused with these ten modes."""
    def solve(size):
        mesh = box_mesh(size, .1 * size, .13 * size, 16, 2, 2)
        return solve_random_vibration_3d(
            mesh, youngs_modulus=YOUNG, poisson_ratio=.3, mass_density=DENSITY,
            prescribed_displacement=clamp(mesh.boundary["x0"]), excitation_direction=(0., 0., 1.),
            frequency=np.array([10., 1e5]) / size, base_acceleration_spectral_density=np.array([1., 1.]) / size,
            mode_count=10, modal_damping_ratio=.02)

    size = 2.0**exponent
    a, b = solve(1.0), solve(size)
    assert np.max(np.abs(b.rms_stress - a.rms_stress)) <= 1e-9 * np.max(a.rms_stress)
    assert np.max(np.abs(b.rms_displacement / size - a.rms_displacement)) <= 1e-9 * np.max(a.rms_displacement)
