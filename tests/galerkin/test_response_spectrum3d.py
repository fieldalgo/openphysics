# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.response_spectrum3d: design spectra, SRSS and CQC, and the 3D response spectrum solve.

References (docs/packages/galerkin/response_spectrum3d.md, "Validation"):
- RS-C1, RS-C2: E.L. Wilson, A. Der Kiureghian and E.P. Bayo, "A Replacement for the SRSS Method in
  Seismic Analysis", Earthquake Engng Struct. Dyn. 9 (1981) 187-192, eqs. (13), (14) and Table I.
- RS-S1, RS-B1: the single oscillator and a two-storey shear building, in closed form here.
- RS-K1 to RS-K5: Euler-Bernoulli cantilever modes. The K gates were set after pilot runs of the existing
  modal code (random_vibration3d, structural_modes3d) and registered before this module was written.
- RS-M3, RS-P1: the existing static solver solve_elasticity_3d as an independent path.
"""
import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin import _elasticity3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.response_spectrum3d import (DesignSpectrum, ResponseSpectrum3DResult, cqc_correlation,
                                          combine_modal_responses, solve_response_spectrum_3d)

E, NU, RHO = 200e9, 0.0, 7800.0
Y = [0.0, 1.0, 0.0]

# W81 Table I (modal cross-correlation coefficients, zeta = 0.05) and the Fig. 2 frequencies (rad/s).
W81_OMEGA = np.array([13.869, 13.931, 43.995, 44.189, 54.418])
W81_TABLE_I = np.array([[1.000, 0.998, 0.006, 0.006, 0.004],
                        [0.998, 1.000, 0.006, 0.006, 0.004],
                        [0.006, 0.006, 1.000, 0.998, 0.180],
                        [0.006, 0.006, 0.998, 1.000, 0.186],
                        [0.004, 0.004, 0.180, 0.186, 1.000]])


def _rho_equal(f, z):
    """W81 eq. (14), written separately from the module."""
    out = np.empty((f.size, f.size))
    for i in range(f.size):
        for j in range(f.size):
            r = f[j] / f[i]
            out[i, j] = 8 * z * z * (1 + r) * r ** 1.5 / ((1 - r * r) ** 2 + 4 * z * z * r * (1 + r) ** 2)
    return out


def _hand_combine(values, rho):
    values = np.asarray(values, dtype=float)
    total = np.zeros(values.shape[1:])
    for i in range(values.shape[0]):
        for j in range(values.shape[0]):
            total = total + rho[i, j] * values[i] * values[j]
    return np.sqrt(total)


def _loglog(f, f0, f1, v0, v1):
    return v0 * (f / f0) ** (np.log(v1 / v0) / np.log(f1 / f0))


def _cantilever(nx, ny, nz):
    mesh = box_mesh(1.0, 0.05, 0.1, nx, ny, nz)
    fixed = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
    return mesh, fixed


def _eb():
    roots = np.array([brentq(lambda b: np.cos(b) * np.cosh(b) + 1, a, a + 3) for a in (1, 4, 7, 10, 13)])
    sigma = (np.sinh(roots) - np.sin(roots)) / (np.cosh(roots) + np.cos(roots))
    ratio = 4 * sigma ** 2 / roots ** 2
    tip = 4 * sigma * (-1.0) ** np.arange(roots.size) / roots
    return ratio, tip


EB_RATIO, EB_TIP = _eb()
FLAT_SD = 1e-3
FLAT = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1e-3, 1e9], spectral_displacement=[FLAT_SD, FLAT_SD])


def _solve(mesh, fixed, spectrum=FLAT, **kw):
    kw.setdefault("mode_count", 20)
    return solve_response_spectrum_3d(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      prescribed_displacement=fixed, excitation_direction=Y, spectrum=spectrum,
                                      **kw)


# ---- correlation and combination -------------------------------------------------------------------------------

def test_rs_c1_table_i_of_wilson_der_kiureghian_bayo():
    rho = cqc_correlation(frequency=W81_OMEGA / (2 * np.pi), modal_damping_ratio=0.05)
    assert np.abs(rho - W81_TABLE_I).max() <= 5e-4


def test_rs_c2_symmetry_equal_damping_form_and_small_damping_limit():
    rng = np.random.default_rng(1)
    f = np.sort(rng.uniform(0.5, 50.0, size=8))
    for z in (0.02, 0.05, 0.3):
        rho = cqc_correlation(frequency=f, modal_damping_ratio=z)
        assert np.abs(rho - rho.T).max() <= 1e-15 and np.all(np.diag(rho) == 1.0)
        np.testing.assert_allclose(rho, _rho_equal(f, z), rtol=1e-15, atol=0)
    z = rng.uniform(0.01, 0.2, size=8)
    rho = cqc_correlation(frequency=f, modal_damping_ratio=z)
    assert np.abs(rho - rho.T).max() <= 1e-15 * np.abs(rho).max()
    far = cqc_correlation(frequency=[1.0, 10.0], modal_damping_ratio=1e-6)
    assert abs(far[0, 1]) <= 1e-5


def test_rs_c3_combination_rules():
    rng = np.random.default_rng(2)
    f = np.sort(rng.uniform(1.0, 20.0, size=6))
    values = rng.normal(size=(6, 4, 3))
    rho = _rho_equal(f, 0.05)
    cqc = combine_modal_responses(values, frequency=f, modal_damping_ratio=0.05, combination="cqc")
    srss = combine_modal_responses(values, frequency=f, modal_damping_ratio=0.05, combination="srss")
    np.testing.assert_allclose(cqc, _hand_combine(values, rho), rtol=1e-14)
    np.testing.assert_allclose(srss, _hand_combine(values, np.eye(6)), rtol=1e-14)
    for combination in ("srss", "cqc"):
        one = combine_modal_responses([[-2.5, 3.0]], frequency=[4.0], modal_damping_ratio=0.05,
                                      combination=combination)
        np.testing.assert_array_equal(one, [2.5, 3.0])


# ---- single oscillator ------------------------------------------------------------------------------------------

@pytest.mark.parametrize("abscissa", ["frequency", "period"])
@pytest.mark.parametrize("ordinate", ["spectral_acceleration", "spectral_displacement"])
def test_rs_s1_single_oscillator_peak_is_the_spectrum_value(abscissa, ordinate):
    m, f0, f1 = 3.0e3, 2.0, 8.0
    v0, v1 = (4.0, 9.0) if ordinate == "spectral_acceleration" else (0.03, 0.002)
    knots = [f0, f1] if abscissa == "frequency" else [1 / f1, 1 / f0]
    values = [v0, v1] if abscissa == "frequency" else [v1, v0]
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, **{abscissa: knots, ordinate: values})
    for f in (f0, 3.3, f1):
        omega = 2 * np.pi * f
        ordinate_value = v0 if f == f0 else v1 if f == f1 else _loglog(f, f0, f1, v0, v1)
        sd = ordinate_value / omega ** 2 if ordinate == "spectral_acceleration" else ordinate_value
        mode, gamma = 1 / np.sqrt(m), np.sqrt(m)
        sa = spectrum.spectral_acceleration_at(frequency=f)[0]
        peak = combine_modal_responses([mode * gamma * sa / omega ** 2], frequency=[f], modal_damping_ratio=0.05,
                                       combination="cqc")
        np.testing.assert_allclose(peak, sd, rtol=1e-14)


@pytest.mark.parametrize("combination", ["srss", "cqc"])
def test_rs_s2_one_mode_of_a_solid(combination):
    mesh, fixed = _cantilever(10, 1, 2)
    r = _solve(mesh, fixed, mode_count=1, combination=combination)
    assert isinstance(r, ResponseSpectrum3DResult)
    np.testing.assert_allclose(r.modal_coordinate[0], r.participation_factor[0] * FLAT_SD, rtol=1e-14)
    np.testing.assert_allclose(r.displacement, np.abs(r.modal_displacement[0]), rtol=1e-14, atol=0)


# ---- two-storey shear building ----------------------------------------------------------------------------------

def _two_storey(m1, m2, k1, k2):
    """Closed-form modes of a two-storey shear building: (omega^2, mass-normalized shapes, Gamma)."""
    a = m1 * m2
    b = -(m1 * k2 + m2 * (k1 + k2))
    c = k1 * k2
    w2 = np.array([(-b - np.sqrt(b * b - 4 * a * c)) / (2 * a), (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)])
    shapes = []
    for w in w2:
        x = np.array([1.0, (k1 + k2 - m1 * w) / k2])
        shapes.append(x / np.sqrt(m1 * x[0] ** 2 + m2 * x[1] ** 2))
    shapes = np.array(shapes)
    gamma = shapes @ np.array([m1, m2])
    return w2, shapes, gamma


@pytest.mark.parametrize("case", ["symmetric", "tuned"])
@pytest.mark.parametrize("combination", ["srss", "cqc"])
def test_rs_b1_two_storey_shear_building(case, combination):
    if case == "symmetric":
        m, k = 2e5, 4e7
        m1, m2, k1, k2, zeta = m, m, k, k, 0.05
        w2, shapes, gamma = _two_storey(m1, m2, k1, k2)
        np.testing.assert_allclose(w2, k / m * (3 - np.array([1, -1]) * np.sqrt(5)) / 2, rtol=1e-14)
    else:
        m1, k1 = 2e5, 4e7
        m2 = 0.05 * m1
        k2 = m2 * k1 / m1
        zeta = 0.02
        w2, shapes, gamma = _two_storey(m1, m2, k1, k2)
    f = np.sqrt(w2) / (2 * np.pi)
    f0, f1, s0, s1 = 0.5 * f[0], 2.0 * f[1], 3.0, 8.0
    spectrum = DesignSpectrum(modal_damping_ratio=zeta, frequency=[f0, f1], spectral_acceleration=[s0, s1])
    sa_hand = _loglog(f, f0, f1, s0, s1)
    np.testing.assert_allclose(spectrum.spectral_acceleration_at(frequency=f), sa_hand, rtol=1e-14)
    q = gamma * sa_hand / w2
    floors = shapes * q[:, None]                                      # (mode, storey)
    shears = np.stack([k1 * floors[:, 0], k2 * (floors[:, 1] - floors[:, 0])], axis=1)
    rho = _rho_equal(f, zeta) if combination == "cqc" else np.eye(2)
    # the module's chain: its spectrum value, omega = 2 pi f, its combination
    sa = spectrum.spectral_acceleration_at(frequency=f)
    floors_module = shapes * (gamma * sa / (2 * np.pi * f) ** 2)[:, None]
    shears_module = np.stack([k1 * floors_module[:, 0], k2 * (floors_module[:, 1] - floors_module[:, 0])], axis=1)
    for hand, module in ((floors, floors_module), (shears, shears_module)):
        got = combine_modal_responses(module, frequency=f, modal_damping_ratio=zeta, combination=combination)
        np.testing.assert_allclose(got, _hand_combine(hand, rho), rtol=1e-12)


# ---- cantilever ------------------------------------------------------------------------------------------------

def _y_modes(r, count=3):
    return np.sort(np.argsort(r.effective_mass_ratio)[-count:])


def _tip_factors(r, mesh, modes):
    tip = mesh.boundary["x1"]
    return np.array([r.modal_displacement[i][tip, 1].mean() / FLAT_SD for i in modes])


def _cantilever_measures(shape):
    mesh, fixed = _cantilever(*shape)
    r = _solve(mesh, fixed)
    modes = _y_modes(r)
    ratio_error = (r.effective_mass_ratio[modes] - EB_RATIO[:3]) / EB_RATIO[:3]
    tip_error = (_tip_factors(r, mesh, modes) - EB_TIP[:3]) / np.abs(EB_TIP[:3])
    i = modes[0]
    reaction = -r.modal_reaction_force[i][:, 1].sum() / r.modal_base_shear[i, 1]
    return r, mesh, modes, ratio_error, tip_error, abs(reaction - 1)


MESHES = [(10, 1, 2), (20, 2, 4), (40, 4, 8)]


@pytest.fixture(scope="module")
def cantilevers():
    return [_cantilever_measures(shape) for shape in MESHES]


def test_rs_k1_k2_effective_mass_and_tip_factors(cantilevers):
    _, _, _, ratio_error, tip_error, _ = cantilevers[-1]
    assert np.all(np.abs(ratio_error) <= [0.005, 0.015, 0.025]), ratio_error
    assert np.all(np.abs(tip_error) <= [0.005, 0.015, 0.03]), tip_error


def test_rs_k3_k4_mode_one_converges(cantilevers):
    ratio = [abs(c[3][0]) for c in cantilevers]
    tip = [abs(c[4][0]) for c in cantilevers]
    reaction = [c[5] for c in cantilevers]
    assert ratio[0] > ratio[1] > ratio[2], ratio
    assert tip[0] > tip[1] > tip[2], tip
    assert reaction[0] > reaction[1] > reaction[2], reaction
    assert reaction[2] <= 1e-4


@pytest.mark.slow
def test_rs_k3_k4_mode_one_converges_fine(cantilevers):
    fine = _cantilever_measures((80, 8, 16))
    assert abs(fine[3][0]) < abs(cantilevers[-1][3][0])
    assert abs(fine[4][0]) < abs(cantilevers[-1][4][0])
    assert fine[5] < cantilevers[-1][5]


def test_rs_k5_combined_tip_displacement(cantilevers):
    mesh, fixed = _cantilever(*MESHES[-1])
    r = _solve(mesh, fixed, mode_count=10, combination="srss")
    y_modes = int(np.sum(r.effective_mass_ratio > 1e-3))
    tip = r.displacement[mesh.boundary["x1"], 1].mean()
    hand = FLAT_SD * np.sqrt(np.sum(EB_TIP[:y_modes] ** 2))
    assert abs(tip - hand) <= 0.01 * hand, (tip, hand, y_modes)


# ---- effective mass and missing mass ---------------------------------------------------------------------------

def _all_modes():
    mesh = box_mesh(1.0, 0.5, 0.5, 2, 1, 1)
    fixed = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
    free = 3 * mesh.num_nodes - len(fixed)
    return mesh, fixed, free


def test_rs_m1_effective_mass_bookkeeping():
    mesh, fixed = _cantilever(10, 1, 2)
    r = _solve(mesh, fixed, mode_count=12)
    np.testing.assert_allclose(np.cumsum(r.effective_mass_ratio), r.cumulative_effective_mass_ratio, rtol=1e-14)
    mesh, fixed, free = _all_modes()
    r = _solve(mesh, fixed, mode_count=free)
    np.testing.assert_allclose(r.effective_mass.sum(), r.all_mode_effective_mass, rtol=1e-10)
    assert abs(r.missing_mass) <= 1e-10 * r.total_mass


def _stiffness(mesh):
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, E, NU)
    return _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame).tocsr()


def _static(mesh, fixed, a0):
    return solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                               body_force_density=[0.0, RHO * a0, 0.0])


def test_rs_m2_residual_is_k_orthogonal_post_hoc():
    """Post hoc (not registered). RS-M2's first part is registered, not met: |phi_i^T K u_r| reaches
    4.5e-10 (Haswell) and 2.6e-10 (SkylakeX) of ||K phi_i|| ||u_r|| against 1e-10. u_r is the 2.4e-4 part of
    K^-1 (M r) a0 left after the modes cancel the rest, so the eigenvector error (eigenpair residuals up to
    1.2e-10) is magnified by 1/2.4e-4. Against the uncancelled scale ||K phi_i|| ||K^-1 (M r) a0|| it
    measures at most 1.1e-13; this test bounds that at 1e-12."""
    a0 = 3.0
    mesh, fixed = _cantilever(20, 2, 4)
    r = _solve(mesh, fixed, mode_count=8, zero_period_acceleration=a0)
    k = _stiffness(mesh)
    u = r.residual_displacement.ravel()
    static = _static(mesh, fixed, a0).displacement.ravel()
    free = np.ones(u.size, bool)
    free[[3 * n + c for n, c in fixed]] = False
    for i in range(8):
        kphi = k @ (r.modal_displacement[i].ravel() / r.modal_coordinate[i])
        assert abs(kphi[free] @ u[free]) <= 1e-12 * np.linalg.norm(kphi) * np.linalg.norm(static)


def test_rs_m2_residual_vanishes_with_all_modes():
    a0 = 3.0
    mesh, fixed, free = _all_modes()
    r = _solve(mesh, fixed, mode_count=free, zero_period_acceleration=a0)
    static = _static(mesh, fixed, a0).displacement
    assert np.linalg.norm(r.residual_displacement) <= 1e-8 * np.linalg.norm(static)


def test_rs_m3_modes_plus_residual_equal_the_static_solve():
    a0 = 9.81
    mesh, fixed = _cantilever(20, 2, 4)
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1e-3, 1e9], spectral_acceleration=[a0, a0])
    r = _solve(mesh, fixed, spectrum=spectrum, mode_count=10, zero_period_acceleration=a0)
    static = _static(mesh, fixed, a0)
    total = r.modal_displacement.sum(axis=0) + r.residual_displacement
    np.testing.assert_allclose(total, static.displacement, rtol=0, atol=1e-8 * np.abs(static.displacement).max())
    reaction = r.modal_reaction_force.sum(axis=0) + r.residual_reaction_force
    want = np.zeros_like(reaction)
    for n, c in fixed:
        want[n, c] = static.reaction_force[n, c] + static.applied_force[n, c]
    np.testing.assert_allclose(reaction, want, rtol=0, atol=1e-8 * np.abs(want).max())


@pytest.mark.parametrize("combination", ["srss", "cqc"])
def test_rs_m4_combination_with_and_without_the_residual(combination):
    mesh, fixed = _cantilever(10, 1, 2)
    plain = _solve(mesh, fixed, mode_count=6, combination=combination)
    assert plain.residual_displacement is None and plain.zero_period_acceleration is None
    for name in ("displacement", "stress", "reaction_force", "base_shear"):
        modal = getattr(plain, "modal_" + name)
        np.testing.assert_array_equal(getattr(plain, name), combine_modal_responses(
            modal, frequency=plain.natural_frequency, modal_damping_ratio=0.05, combination=combination))
    corrected = _solve(mesh, fixed, mode_count=6, combination=combination, zero_period_acceleration=2.0)
    for name in ("displacement", "stress", "reaction_force", "base_shear"):
        want = np.sqrt(getattr(plain, name) ** 2 + getattr(corrected, "residual_" + name) ** 2)
        np.testing.assert_allclose(getattr(corrected, name), want, rtol=1e-14, atol=0)


def test_rs_p1_modal_stress_matches_the_static_solver():
    mesh, fixed = _cantilever(10, 1, 2)
    r = _solve(mesh, fixed, mode_count=3)
    for i in range(3):
        prescribed = {(n, c): float(r.modal_displacement[i][n, c]) for n in range(mesh.num_nodes) for c in range(3)}
        static = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed)
        scale = np.abs(static.stress).max()
        np.testing.assert_allclose(r.modal_stress[i], static.stress, rtol=0, atol=1e-10 * scale)


def test_modal_base_shear_along_the_excitation_is_effective_mass_times_sa():
    mesh, fixed = _cantilever(10, 1, 2)
    r = _solve(mesh, fixed, mode_count=6)
    np.testing.assert_allclose(r.modal_base_shear[:, 1], r.effective_mass * r.spectral_acceleration, rtol=1e-12)
    np.testing.assert_allclose(r.spectral_acceleration, FLAT_SD * (2 * np.pi * r.natural_frequency) ** 2,
                               rtol=1e-14)


# ---- refusals ---------------------------------------------------------------------------------------------------

def _small():
    return _cantilever(10, 1, 2)


@pytest.mark.parametrize("call", [
    lambda: DesignSpectrum(modal_damping_ratio=0.0, frequency=[1, 2], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=1.0, frequency=[1, 2], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=-0.05, frequency=[1, 2], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2], period=[1, 2], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2], spectral_acceleration=[1, 1],
                           spectral_displacement=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[2, 1], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[0, 1], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, period=[1, 1], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2], spectral_acceleration=[1, 0]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2], spectral_acceleration=[1, 2, 3]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1], spectral_acceleration=[1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2],
                           spectral_acceleration=[1, 1]).spectral_acceleration_at(frequency=[3.0]),
    lambda: cqc_correlation(frequency=[1, 2, 3], modal_damping_ratio=[0.05, 0.05]),
    lambda: cqc_correlation(frequency=[1, 2], modal_damping_ratio=0.0),
    lambda: cqc_correlation(frequency=[0, 2], modal_damping_ratio=0.05),
    lambda: combine_modal_responses([1.0, 2.0], frequency=[1, 2], modal_damping_ratio=0.05, combination="abs"),
    lambda: combine_modal_responses([1.0, 2.0, 3.0], frequency=[1, 2], modal_damping_ratio=0.05,
                                    combination="cqc"),
    lambda: _solve(*_small(), mode_count=1000),
    lambda: _solve(*_small(), combination="sum"),
    lambda: _solve(*_small(), zero_period_acceleration=-1.0),
    lambda: _solve(*_small(), spectrum="flat"),
    lambda: solve_response_spectrum_3d(_small()[0], youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                       prescribed_displacement=_small()[1], excitation_direction=[0, 0, 0],
                                       spectrum=FLAT, mode_count=2),
])
def test_refusals(call):
    with pytest.raises(ValueError):
        call()


def test_modes_outside_the_spectrum_are_refused_by_name():
    mesh, fixed = _small()
    narrow = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1.0, 200.0], spectral_acceleration=[1.0, 1.0])
    with pytest.raises(ValueError, match=r"mode 3 at .* Hz lies outside the spectrum"):
        _solve(mesh, fixed, spectrum=narrow, mode_count=5)


@pytest.mark.parametrize("call", [
    lambda: DesignSpectrum(modal_damping_ratio="5 %", frequency=[1, 2], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, period=["1 s", "2 s"], spectral_acceleration=[1, 1]),
    lambda: DesignSpectrum(modal_damping_ratio=0.05, frequency=[1, 2], spectral_displacement="1 mm"),
    lambda: cqc_correlation(frequency="1 Hz", modal_damping_ratio=0.05),
    lambda: _solve(*_small(), zero_period_acceleration="1 g"),
    lambda: cqc_correlation([1.0, 2.0], 0.05),
    lambda: DesignSpectrum(0.05, [1, 2], None, [1, 1]),
])
def test_text_and_positional_quantities_are_type_errors(call):
    with pytest.raises(TypeError):
        call()


# ---- size of the part (2026-12-23) -----------------------------------------------------------------------------

@pytest.mark.parametrize("exponent", [-30, -20, 10])
def test_the_size_of_the_part_does_not_change_the_response(exponent):
    """The same cantilever 2^exponent times as large, base displacement in proportion: the same stresses (registered
    1e-9). With 40 modes the 1 um and 1 nm parts used to be refused; with 10 or 20, stresses could be 2e-8 off."""
    def solve(size):
        mesh = box_mesh(size, .1 * size, .13 * size, 16, 2, 2)
        fixed = {(int(n), a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
        sd = FLAT_SD * size
        return _solve(mesh, fixed, mode_count=40, spectrum=DesignSpectrum(
            modal_damping_ratio=0.05, frequency=[1e-6, 1e18], spectral_displacement=[sd, sd]))

    size = 2.0**exponent
    a, b = solve(1.0), solve(size)
    assert np.max(np.abs(b.stress - a.stress)) <= 1e-9 * np.max(a.stress)
    assert np.max(np.abs(b.displacement / size - a.displacement)) <= 1e-9 * np.max(a.displacement)
