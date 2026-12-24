# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a modal analysis says about its own modes and their combination, against solves that have what is missing.

``RandomVibration3DResult.missing_mode_change`` against the same mesh with 80 modes; ``combination_checks`` of the response
spectrum against CQC and against a spectrum solve with more modes. The results themselves are not changed by either.
"""
import numpy as np
import pytest
from scipy import sparse

from galerkin import _structural_eigen
from galerkin.mesh3d import box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.response_spectrum3d import (DesignSpectrum, combination_checks, next_natural_frequency,
                                         solve_response_spectrum_3d)

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0)


def held(mesh):
    return {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}


def shaken(mesh, direction, count, band):
    return solve_random_vibration_3d(
        mesh, **STEEL, prescribed_displacement=held(mesh), excitation_direction=direction, mode_count=count,
        frequency=band, base_acceleration_spectral_density=[1.0, 1.0], modal_damping_ratio=0.02)


def true_change(few, many):
    return max(abs(getattr(few, k).max() / getattr(many, k).max() - 1) for k in ("rms_displacement", "rms_stress"))


@pytest.mark.parametrize("direction, count", [([1, 0, 0], 3), ([1, 0, 0], 8), ([0, 0, 1], 1), ([0, 0, 1], 4)])
def test_the_static_part_of_the_missing_modes_is_the_error_below_the_band(direction, count):
    """A band far below the modes left out: they follow the base, and the estimate is the error of the largest values."""
    mesh = box_mesh(0.2, 0.05, 0.03, 10, 3, 2)
    few, many = shaken(mesh, direction, count, [20.0, 80.0]), shaken(mesh, direction, 80, [20.0, 80.0])
    error = true_change(few, many)
    corrected = 1 / (1 - error) - 1 if few.rms_stress.max() < many.rms_stress.max() else error      # relative to the few
    if corrected > 100:                                            # no mode of the direction: nothing but rounding is left
        assert few.missing_mode_change > 100
    else:
        assert few.missing_mode_change == pytest.approx(corrected, rel=0.15, abs=0.005)
    assert many.missing_mode_change < 0.01


@pytest.mark.parametrize("copies", [1, 2])
def test_the_static_answer_shares_the_factorization_and_changes_no_mode(copies):
    """On one body and on two separate ones: K u = load, and the modes equal those without a load in every bit."""
    side = 200
    chain = sparse.diags([np.full(side - 1, -1.0), np.linspace(2.0, 3.0, side), np.full(side - 1, -1.0)], [-1, 0, 1])
    stiffness = sparse.block_diag([chain] * copies, format="csr")
    mass = sparse.identity(side * copies, format="csr")
    load = np.arange(1.0, side * copies + 1)
    values, vectors, static = _structural_eigen.lowest_modes(stiffness, mass, 5, load)
    plain = _structural_eigen.lowest_modes(stiffness, mass, 5)
    assert np.array_equal(values, plain[0]) and np.array_equal(vectors, plain[1])
    assert np.abs(stiffness @ static - load).max() < 1e-10 * load.max()


def test_every_mode_of_a_mesh_leaves_nothing():
    mesh = box_mesh(0.2, 0.05, 0.03, 2, 1, 1)
    free = 3 * mesh.num_nodes - len(held(mesh))
    assert shaken(mesh, [1, 1, 1], free, [20.0, 80.0]).missing_mode_change < 1e-9


FLAT = dict(modal_damping_ratio=0.05, frequency=[1.0, 1000.0, 3000.0, 1e7], spectral_acceleration=[10.0, 10.0, 2.0, 2.0])


def spectrum_solve(mesh, direction, count, combination, a0=2.0):
    spectrum = DesignSpectrum(**FLAT)
    return solve_response_spectrum_3d(
        mesh, **STEEL, prescribed_displacement=held(mesh), excitation_direction=direction, mode_count=count,
        spectrum=spectrum, combination=combination, zero_period_acceleration=a0), spectrum


def test_srss_of_a_square_section_is_told_by_cqc():
    """Two bending modes at one frequency: the change is that of the CQC solve, per direction."""
    mesh = box_mesh(0.5, 0.05, 0.05, 10, 2, 2)
    (srss, spectrum), (cqc, _) = (spectrum_solve(mesh, [0, 1, 2], 4, c) for c in ("srss", "cqc"))
    found = combination_checks(srss, spectrum=spectrum)
    shear = np.abs(cqc.base_shear / srss.base_shear - 1)[1:]
    assert found.close_modes_change > 0.05 and found.close_modes_change >= shear.max() * (1 - 1e-12)
    assert combination_checks(cqc, spectrum=spectrum).close_modes_change is None


def test_apart_frequencies_need_no_cqc():
    mesh = box_mesh(0.5, 0.05, 0.03, 10, 2, 2)
    srss, spectrum = spectrum_solve(mesh, [0, 0, 1], 1, "srss")
    assert combination_checks(srss, spectrum=spectrum).close_modes_change < 1e-12


def test_the_missing_mass_is_bounded_where_the_spectrum_is_amplified():
    """Axial shaking of a 1.5 m bar: its axial mode, near 850 Hz on the plateau, is not among the first modes. The bound
    covers the solve that has it, and falls to 0 once the modes reach the flat end."""
    mesh = box_mesh(1.5, 0.05, 0.05, 20, 1, 1)
    few, spectrum = spectrum_solve(mesh, [1, 0, 0], 4, "cqc")
    many, _ = spectrum_solve(mesh, [1, 0, 0], 40, "cqc")
    found = combination_checks(few, spectrum=spectrum).missing_mass_change
    assert found == pytest.approx(4.0, rel=1e-6)                                                    # 10 against 2 m/s^2
    assert 1 < many.base_shear[0] / few.base_shear[0] <= 1 + found
    assert many.natural_frequency[-1] > 3000 and combination_checks(many, spectrum=spectrum).missing_mass_change == 0
    none, _ = spectrum_solve(mesh, [1, 0, 0], 4, "cqc", None)
    assert combination_checks(none, spectrum=spectrum).missing_mass_change is None


def test_a_spectrum_that_still_rises_above_the_modes_counts_at_its_peak():
    """The first modes of the 1.5 m bar are below 100 Hz, where Sa is 2 m/s^2; the plateau of 10 m/s^2 begins at 500 Hz."""
    mesh = box_mesh(1.5, 0.05, 0.05, 20, 1, 1)
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1.0, 200.0, 500.0, 1000.0, 3000.0, 1e7],
                              spectral_acceleration=[2.0, 2.0, 10.0, 10.0, 2.0, 2.0])
    few = solve_response_spectrum_3d(mesh, **STEEL, prescribed_displacement=held(mesh), excitation_direction=[1, 0, 0],
                                     mode_count=2, spectrum=spectrum, combination="cqc", zero_period_acceleration=2.0)
    assert few.natural_frequency[-1] < 200
    assert combination_checks(few, spectrum=spectrum).missing_mass_change == pytest.approx(4.0, rel=1e-6)


def test_rigid_modes_add_with_their_signs_to_the_static_answer():
    """Every mode of a short bar is above the frequency where Sa is flat: the signed sum is the static answer, whatever
    the number of modes, and its base shear is the moving mass times a0."""
    mesh = box_mesh(0.2, 0.05, 0.03, 6, 2, 2)
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1.0, 10.0, 33.0, 1e7], spectral_acceleration=[8.0, 8.0, 2.0, 2.0])
    for count in (1, 3, 10):
        response = solve_response_spectrum_3d(
            mesh, **STEEL, prescribed_displacement=held(mesh), excitation_direction=[0, 0, 1], mode_count=count,
            spectrum=spectrum, combination="cqc", zero_period_acceleration=2.0)
        found = combination_checks(response, spectrum=spectrum)
        assert found.rigid_modes == count
        shear = response.modal_base_shear[:, 2].sum() + response.residual_base_shear[2]
        assert shear == pytest.approx(2 * response.all_mode_effective_mass, rel=0.05)        # the mass at the clamp is coarse
        assert found.rigid_range_change >= shear / response.base_shear[2] - 1 - 1e-9 > 0.05


def test_modes_below_the_rigid_range_are_left_to_the_rule():
    mesh = box_mesh(0.5, 0.05, 0.03, 10, 2, 2)
    response, spectrum = spectrum_solve(mesh, [0, 0, 1], 1, "cqc", None)
    found = combination_checks(response, spectrum=spectrum)
    assert (found.rigid_modes, found.rigid_range_change) == (0, None)


def test_the_next_mode_settles_whether_the_missing_mass_is_rigid():
    """One bending mode on the plateau and the next one above it: what is left out moves with the base, as the correction
    takes it. Without the next frequency the bound is taken from the mode found. The mode itself, at five times a0, moves
    with the base for a fifth."""
    mesh = box_mesh(0.5, 0.05, 0.03, 10, 2, 2)
    solid = dict(**STEEL, prescribed_displacement=held(mesh))
    first, second, third = (next_natural_frequency(mesh, **solid, mode_count=n) for n in (1, 2, 3))
    spectrum = DesignSpectrum(modal_damping_ratio=0.05, frequency=[1.0, first * 1.01, first * 1.3, 1e7],
                              spectral_acceleration=[10.0, 10.0, 2.0, 2.0])
    response = solve_response_spectrum_3d(mesh, **solid, excitation_direction=[0, 1, 1], mode_count=2, spectrum=spectrum,
                                          combination="cqc", zero_period_acceleration=2.0)
    assert response.natural_frequency[1] == pytest.approx(first, rel=1e-9) and second > 1.3 * first and third > second
    alone = combination_checks(response, spectrum=spectrum)
    informed = combination_checks(response, spectrum=spectrum, frequency=second)
    assert alone.missing_mass_change > 0.05 and informed.missing_mass_change == 0
    assert informed.rigid_modes == 0 and 0 < informed.rigid_range_change < 0.05
    free = 3 * mesh.num_nodes - len(held(mesh))
    assert next_natural_frequency(mesh, **solid, mode_count=free) is None


def test_other_records_are_refused():
    mesh = box_mesh(0.2, 0.05, 0.03, 2, 1, 1)
    response, spectrum = spectrum_solve(mesh, [0, 0, 1], 2, "cqc")
    with pytest.raises(ValueError, match="response must be"):
        combination_checks(spectrum, spectrum=spectrum)
    with pytest.raises(ValueError, match="spectrum must be"):
        combination_checks(response, spectrum=2.0)
