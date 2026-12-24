# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``rigid_response="lindley_yow"``: the parts of the modes that move with the base added with their signs.

Registered before implementation (2026-12-24): one mode with nothing left out is that mode, 1e-12; modes that are all rigid give
the static answer, 1e-9; above the peak of the spectrum the rigid parts and the missing mass are the static answer under a0
whatever the modes and the spectrum (the "static ZPA method" of NRC Regulatory Guide 1.92, revision 3, C.1.4.2), 1e-9.
"""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.response_spectrum3d import (DesignSpectrum, combination_checks, combine_modal_responses, cqc_correlation,
                                         rigid_response_coefficient, solve_response_spectrum_3d)

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3)
A0 = 2.0
FIELDS = ("displacement", "stress", "reaction_force", "base_shear")


def spectrum(frequency, values):
    return DesignSpectrum(modal_damping_ratio=0.05, frequency=frequency, spectral_acceleration=values)


def body():
    mesh = box_mesh(0.4, 0.05, 0.03, 6, 2, 2)
    return mesh, {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}


def solve(spec, count=6, rule="cqc", direction=(0.0, 0.6, 0.8), **more):
    mesh, held = body()
    return solve_response_spectrum_3d(mesh, **STEEL, mass_density=7800.0, prescribed_displacement=held, excitation_direction=direction,
                                      spectrum=spec, mode_count=count, combination=rule, zero_period_acceleration=A0, **more)


def static():
    """The body under the body force rho a0 along the excitation."""
    mesh, held = body()
    return solve_elasticity_3d(mesh, **STEEL, prescribed_displacement=held, body_force_density=7800.0 * A0 * np.array([0.0, 0.6, 0.8]))


def close(got, want, bound):
    assert np.abs(got - want).max() <= bound * np.abs(want).max()


def test_the_coefficient_is_the_zero_period_acceleration_over_the_spectrum_above_its_peak():
    """Peak 10 from 2 Hz on (9.6, 96 %, counts; 8.5 does not), a0 = 2: 0 below it, then 2 / Sa on a log-log line, never above 1."""
    spec = spectrum([0.5, 1.5, 2.0, 4.0, 8.0, 32.0, 100.0], [1.0, 8.5, 9.6, 10.0, 10.0, 2.5, 1.0])
    found = rigid_response_coefficient(frequency=[0.5, 1.5, 2.0, 4.0, 16.0, 32.0, 100.0], spectrum=spec, zero_period_acceleration=A0)
    assert found == pytest.approx([0, 0, 2 / 9.6, 0.2, 0.4, 0.8, 1.0], abs=1e-14)


def test_a_lower_second_peak_does_not_move_the_first():
    spec = spectrum([1.0, 2.0, 3.0, 6.0, 9.0, 50.0], [2.0, 10.0, 3.0, 9.0, 2.0, 2.0])
    assert rigid_response_coefficient(frequency=[1.5, 3.0], spectrum=spec, zero_period_acceleration=A0) == pytest.approx([0, 2 / 3])


def test_the_lowest_frequency_peak_counts_though_a_later_one_is_higher():
    """As in the Regulatory Guide. The first peak begins at 95 % of its own Sa; a dip of 5 % or a bump below a0 is no peak."""
    first = [1.0, 2.0, 2.5, 4.0, 8.0, 50.0]
    for values, f, want in (([1.0, 5.8, 6.0, 3.0, 10.0, 2.0], [1.9, 2.0, 4.0, 8.0], [0, 2 / 5.8, 2 / 3, 0.2]),
                            ([1.0, 5.8, 6.0, 5.7, 10.0, 2.0], [2.5, 4.0, 8.0], [0, 0, 0.2]),
                            ([1.0, 1.8, 1.9, 1.0, 10.0, 2.0], [2.5, 4.0, 8.0], [0, 0, 0.2])):
        assert rigid_response_coefficient(frequency=f, spectrum=spectrum(first, values),
                                          zero_period_acceleration=A0) == pytest.approx(want, abs=1e-14)


@pytest.mark.parametrize("rule", ["srss", "cqc"])
def test_one_mode_with_nothing_left_out_is_that_mode(rule):
    values = np.array([[3.0, -4.0, 0.0]])
    for share in (0.0, 0.3, 1.0):
        got = combine_modal_responses(values, frequency=[5.0], modal_damping_ratio=0.05, combination=rule,
                                      rigid_response_coefficient=[share], missing_mass_response=np.zeros(3))
        close(got, np.abs(values[0]), 1e-12)


@pytest.mark.parametrize("rule", ["srss", "cqc"])
@pytest.mark.parametrize("count", [1, 4, 12])
def test_rigid_modes_give_the_static_answer(rule, count):
    """Sa = a0 for every mode: the ordinary rules stay below it."""
    spec, want = spectrum([1e-3, 1e-2, 1e-1, 1e9], [5.0, 5.0, A0, A0]), static()
    result = solve(spec, count, rule, rigid_response="lindley_yow")
    assert np.all(result.rigid_response_coefficient == 1)
    close(result.displacement, np.abs(want.displacement), 1e-9)
    close(result.stress, np.abs(want.stress), 1e-9)
    if count > 1:
        assert solve(spec, count, rule).displacement.max() < 0.97 * np.abs(want.displacement).max()


@pytest.mark.parametrize("count", [1, 5, 12])
def test_above_the_peak_the_rigid_parts_are_the_static_answer_under_the_zero_period_acceleration(count):
    spec, want = spectrum([1.0, 30.0, 5000.0, 1e9], [9.0, 9.0, A0, A0]), np.abs(static().displacement)
    result = solve(spec, count, "srss", rigid_response="lindley_yow")
    share = result.rigid_response_coefficient
    assert 0.2 < share.min() < 0.9
    periodic = np.sum((1 - share ** 2)[:, None, None] * result.modal_displacement ** 2, axis=0)
    close(np.sqrt(np.maximum(result.displacement ** 2 - periodic, 0)), want, 1e-9 ** 0.5)
    close(result.displacement ** 2 - periodic, want ** 2, 1e-9)


def test_the_solve_is_the_formula_written_out_for_every_field():
    """A spectrum whose peak lies between the modes: alpha 0 below, a0 / Sa above, CQC of the periodic parts."""
    plain = solve(spectrum([1.0, 1e9], [1.0, 1.0]))
    f = plain.natural_frequency
    spec = spectrum([1.0, (f[1] * f[2]) ** 0.5, f[3] * 1.05, 1e9], [1.5, 9.0, 4.0, A0])
    result = solve(spec, rigid_response="lindley_yow")
    share = np.where(np.arange(6) < 2, 0.0, np.minimum(1, A0 / result.spectral_acceleration))
    close(result.rigid_response_coefficient, share, 1e-14)
    rho = cqc_correlation(frequency=f, modal_damping_ratio=0.05)
    for name in FIELDS:
        modal, rest = getattr(result, "modal_" + name), getattr(result, "residual_" + name)
        rigid = rest + sum(a * m for a, m in zip(share, modal))
        periodic = sum(rho[i, j] * np.sqrt((1 - share[i] ** 2) * (1 - share[j] ** 2)) * modal[i] * modal[j]
                       for i in range(6) for j in range(6))
        close(getattr(result, name), np.sqrt(rigid ** 2 + np.maximum(periodic, 0)), 1e-12)
        got = combine_modal_responses(modal, frequency=f, modal_damping_ratio=0.05, combination="cqc",
                                      rigid_response_coefficient=share, missing_mass_response=rest)
        close(got, getattr(result, name), 1e-12)
    assert result.rigid_response == "lindley_yow"


@pytest.mark.parametrize("rule", ["srss", "cqc"])
def test_the_check_tells_the_change_to_that_combination(rule):
    spec = spectrum([1.0, 30.0, 5000.0, 1e9], [9.0, 9.0, A0, A0])
    plain, with_it = solve(spec, rule=rule), solve(spec, rule=rule, rigid_response="lindley_yow")
    assert (plain.rigid_response, plain.rigid_response_coefficient) == (None, None)
    found = combination_checks(plain, spectrum=spec)
    change = [abs(with_it.stress.max() / plain.stress.max() - 1), *np.abs(with_it.base_shear / plain.base_shear - 1)[1:]]
    assert found.rigid_range_change >= max(change) * (1 - 1e-12) > 0.05
    assert combination_checks(with_it, spectrum=spec).rigid_range_change is None


def test_modes_that_move_with_the_base_are_not_close_modes():
    """The two bending modes of a square section under SRSS, all rigid: CQC has nothing left to correlate."""
    mesh = box_mesh(0.4, 0.05, 0.05, 6, 2, 2)
    held = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    spec = spectrum([1e-3, 1e-2, 1e-1, 1e9], [5.0, 5.0, A0, A0])
    found = [combination_checks(solve_response_spectrum_3d(
        mesh, **STEEL, mass_density=7800.0, prescribed_displacement=held, excitation_direction=[0, 1, 2], spectrum=spec, mode_count=4,
        combination="srss", zero_period_acceleration=A0, rigid_response=choice), spectrum=spec).close_modes_change
        for choice in (None, "lindley_yow")]
    assert found[0] > 0.05 and found[1] < 1e-9


def test_it_is_not_guessed_without_a_zero_period_acceleration():
    mesh, held = body()
    spec = spectrum([1.0, 1e9], [2.0, 2.0])
    for a0 in (None, 0.0):
        with pytest.raises(ValueError, match="needs a zero_period_acceleration above 0"):
            solve_response_spectrum_3d(mesh, **STEEL, mass_density=7800.0, prescribed_displacement=held, spectrum=spec, mode_count=1,
                                       excitation_direction=[0, 0, 1], zero_period_acceleration=a0, rigid_response="lindley_yow")
    with pytest.raises(ValueError, match="rigid_response must be None or one of"):
        solve(spec, rigid_response="gupta")
    with pytest.raises(ValueError, match="must be positive"):
        rigid_response_coefficient(frequency=[2.0], spectrum=spec, zero_period_acceleration=0.0)
    with pytest.raises(ValueError, match="must be a DesignSpectrum"):
        rigid_response_coefficient(frequency=[2.0], spectrum=2.0, zero_period_acceleration=1.0)


@pytest.mark.parametrize("more, words", [
    (dict(missing_mass_response=[1.0]), "give rigid_response_coefficient too"),
    (dict(rigid_response_coefficient=[0.5]), "one value in"),
    (dict(rigid_response_coefficient=[0.5, 1.1]), "one value in"),
    (dict(rigid_response_coefficient=[0.5, -0.1]), "one value in"),
    (dict(rigid_response_coefficient=[0.5, 1.0], missing_mass_response=[1.0, 2.0]), "the shape of one mode"),
])
def test_bad_parts_are_refused(more, words):
    with pytest.raises(ValueError, match=words):
        combine_modal_responses([[1.0], [2.0]], frequency=[1.0, 2.0], modal_damping_ratio=0.05, combination="srss", **more)
