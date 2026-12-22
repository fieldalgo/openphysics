# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.core_loss against closed forms, hand calculations and field solves.

Gates C1-C18 were fixed before the module existed (pre-registration of 2026-12-22 and its amendment 1); the measured
values are in docs/packages/galerkin/core_loss.md. C14, an independent tool, and C17, the unchanged solver files, are
checked outside this file. Registered, not met (measured, not asserted): C5's invariance under time reversal, up to 8.6e-2
> 1e-11, because a minor loop closes on the return to the value it left. All coefficients are invented.
"""
import dataclasses

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad

import api_scan
import applied_field_cases as field_cases
import eddy_current_cases as planar_cases
from galerkin import core_loss as module
from galerkin.core_loss import (BertottiLoss, CoreLossResult, SteinmetzLoss, core_loss_total, sinusoidal_core_loss,
                                waveform_core_loss)
from galerkin.eddy_current import solve_eddy_current
from galerkin.mesh import rectangle_mesh
from galerkin.transient_eddy_current import solve_transient_eddy_current

ALPHA, BETA, F, B0 = 1.45, 2.6, 50.0, 1.2
LAW = SteinmetzLoss(reference_core_loss_density=2e4, reference_frequency=60.0, reference_magnetic_flux_density=0.8,
                    frequency_exponent=ALPHA, flux_density_exponent=BETA)
SPLIT = BertottiLoss(reference_hysteresis_loss_density=1.5e4, reference_excess_loss_density=3e3, reference_frequency=60.0,
                     reference_magnetic_flux_density=0.8, flux_density_exponent=1.9, electrical_conductivity=2e6,
                     thickness=0.35e-3)
K = 2e4 / (60.0 ** ALPHA * 0.8 ** BETA)
PARTS = ("hysteresis_loss_density", "classical_loss_density", "excess_loss_density")


def k_i(alpha=ALPHA, beta=BETA, k=K):
    """The published integral, by adaptive quadrature."""
    integral = 4 * quad(lambda x: np.cos(x) ** alpha, 0, np.pi / 2, epsabs=0, epsrel=1e-13)[0]
    return k / ((2 * np.pi) ** (alpha - 1) * integral * 2 ** (beta - alpha))


def sine(b, frequency=F, law=LAW):
    return sinusoidal_core_loss(magnetic_flux_density=np.atleast_2d(b), frequency=frequency, loss=law)


def wave(y, t, law=LAW):
    """The loss of (S+1,) values along x, or of (S+1, 2) vectors."""
    y = np.asarray(y, dtype=float)
    if y.ndim == 1:
        y = np.stack([y, np.zeros_like(y)], axis=1)
    return waveform_core_loss(magnetic_flux_density=y[:, None, :], time=t, loss=law)


def total(y, t, law=LAW):
    return wave(y, t, law).core_loss_density[0]


def turn(angle):
    return np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])


def test_c1_steinmetz_law_and_linear_phasors():
    assert abs(sine([0.8, 0], 60.0).core_loss_density[0] / 2e4 - 1) <= 1e-13
    exact = K * F ** ALPHA * B0 ** BETA
    assert abs(sine([B0, 0]).core_loss_density[0] / exact - 1) <= 1e-13
    for angle, phase in ((0.3, 0.0), (1.1, 0.7), (np.pi / 2, 2.0)):
        b = B0 * np.array([np.cos(angle), np.sin(angle)]) * np.exp(1j * phase)
        assert abs(sine(b).core_loss_density[0] / exact - 1) <= 1e-12
    result = sine([B0, 0])
    assert all(getattr(result, name) is None for name in PARTS) and result.periodicity_gap is None     # a total


def test_c2_triangles_against_the_closed_form():
    for duty in (0.5, 0.2):
        t = np.array([0.0, duty, 1.0]) / F
        exact = k_i() * (2 * B0) ** BETA * F ** ALPHA * (duty ** (1 - ALPHA) + (1 - duty) ** (1 - ALPHA))
        assert abs(total([-B0, B0, -B0], t) / exact - 1) <= 1e-12


def _sampled_error(n, law=LAW):
    t = np.linspace(0, 1 / F, n + 1)
    return total(B0 * np.sin(2 * np.pi * F * t + 0.3), t, law) / sine([B0, 0], law=law).core_loss_density[0] - 1


def test_c3_a_sampled_sine_gives_the_steinmetz_loss():
    assert abs(_sampled_error(400)) <= 1e-4
    assert abs(_sampled_error(100)) >= 8 * abs(_sampled_error(400))


MINOR_T = np.array([0, 3, 4, 8, 14.0]) * 1e-3
MINOR_B = np.array([-1, 0.5, 0.2, 1, -1.0])


def _minor_loop_by_hand():
    back = 4e-3 * 0.3 / 0.8                                                          # the return from 0.2 T to 0.5 T
    outer = 2 ** (BETA - ALPHA) * (3e-3 * (1.5 / 3e-3) ** ALPHA + (4e-3 - back) * (0.5 / (4e-3 - back)) ** ALPHA
                                   + 6e-3 * (2 / 6e-3) ** ALPHA)
    inner = 0.3 ** (BETA - ALPHA) * (1e-3 * (0.3 / 1e-3) ** ALPHA + back * (0.3 / back) ** ALPHA)
    return k_i() * (outer + inner) / 14e-3


def test_c4_a_minor_loop_against_a_hand_calculation():
    assert abs(total(MINOR_B, MINOR_T) / _minor_loop_by_hand() - 1) <= 1e-12
    unsplit = k_i() * 2 ** (BETA - ALPHA) * np.sum(np.diff(MINOR_T) ** (1 - ALPHA) * np.abs(np.diff(MINOR_B)) ** ALPHA) / 14e-3
    assert abs(unsplit / _minor_loop_by_hand() - 1) >= 1e-2


def test_c5_random_waveforms():
    for seed in range(100):
        rng = np.random.default_rng(seed)
        steps = rng.uniform(0.2, 1.0, 40)
        t = np.concatenate([[0.0], np.cumsum(steps)])
        steps = np.diff(t)
        y = rng.normal(size=41)
        y[-1] = y[0]
        loops = module._closed_loops(y, steps)
        length = sum(abs(q - p) for _, pieces in loops for p, q, _ in pieces)
        assert abs(length / np.abs(np.diff(y)).sum() - 1) <= 1e-11
        assert abs(sum(h for _, pieces in loops for *_, h in pieces) / t[-1] - 1) <= 1e-11
        for size, pieces in loops:
            assert abs(sum(q - p for p, q, _ in pieces)) <= 1e-11
            assert abs(max(max(p, q) for p, q, _ in pieces) - min(min(p, q) for p, q, _ in pieces) - size) <= 1e-11
        base = total(y, t)
        rolled, order = np.concatenate([y[17:-1], y[:18]]), np.concatenate([steps[17:], steps[:17]])
        for other, times in ((rolled, order), (y + 3.0, steps), (-y, steps)):
            assert abs(total(other, np.concatenate([[0.0], np.cumsum(times)])) / base - 1) <= 1e-11
        hysteresis = wave(y, t, SPLIT).hysteresis_loss_density[0]                    # depends on the reversals only
        backwards = wave(y[::-1], np.concatenate([[0.0], np.cumsum(steps[::-1])]), SPLIT).hysteresis_loss_density[0]
        assert abs(backwards / hysteresis - 1) <= 1e-11


def test_c5_flat_steps_and_equal_peaks():
    t = np.arange(8.0)
    flat = total([0, 1, 1, 0, 0, -1, -1, 0], t)
    exact = k_i() * 2 ** (BETA - ALPHA) * 4 / 7                                      # four unit slopes of duration 1
    assert abs(flat / exact - 1) <= 1e-12
    twice = total([0, 1, 0, 1, 0], np.arange(5.0))
    assert abs(twice / total([0, 1, 0], np.arange(3.0)) - 1) <= 1e-12
    assert total(np.full(5, 0.7), np.arange(5.0)) == 0


def _every_start(y, steps, change=lambda q: q):
    """The loss with the period starting at each of its instants, the vector or sign of the path changed first."""
    out = []
    for s in range(len(steps)):
        path, order = np.concatenate([y[s:-1], y[:s + 1]]), np.concatenate([steps[s:], steps[:s]])
        out.append(total(change(path), np.concatenate([[0.0], np.cumsum(order)])))
    return np.array(out)


def test_c5_equal_extrema_do_not_depend_on_the_start():
    """The largest value reached more than once divides the period into excursions, each closed by itself."""
    y, steps = np.array([1.0, 0, 1, -1, 1]), np.array([1, 1, 8, 10]) * 1e-3
    energy = lambda size, pieces: size ** (BETA - ALPHA) * sum(q ** ALPHA * h ** (1 - ALPHA) for q, h in pieces)  # noqa: E731
    exact = k_i() * (energy(1, [(1, 1e-3), (1, 1e-3)]) + energy(2, [(2, 8e-3), (2, 10e-3)])) / 20e-3
    assert np.abs(_every_start(y, steps) / exact - 1).max() <= 1e-12
    cases = [np.array([1.0, 0, 1, -1, 1, 0.5, 1]), np.array([1.0, 1, 0, 1, 1, -1, 1]),       # three; flat ones
             np.array([1.0, -1, 0, -1, 0.5, -1, 1]), np.array([0.0, 1, 0, 1, 0])]            # equal smallest values
    for seed in range(40):                                                                   # and everything at once
        z = np.random.default_rng(seed).integers(-2, 3, 21).astype(float)
        z[-1] = z[0]
        cases.append(z)
    rotated = lambda q: np.stack([q, np.zeros_like(q)], axis=1) @ turn(np.pi / 6).T          # noqa: E731
    for seed, z in enumerate(cases):
        h = np.random.default_rng(seed).uniform(0.2, 1.0, len(z) - 1)
        reference = _every_start(z, h)
        for losses in (reference, _every_start(-z, h), _every_start(z, h, rotated)):
            assert np.abs(losses / reference[0] - 1).max() <= 1e-11


def test_c5_levels_that_differ_by_rounding():
    """Equal levels a few units in the last place apart: a cut must not leave a piece of time 0 (ZeroDivisionError) or,
    by rounding, below 0 (a complex power, TypeError)."""
    examples = [([0.19999999999999996, -0.09999999999999999, 0.1, -0.1, -0.20000000000000007, 0.19999999999999996],
                 np.arange(6) * 1e-3),
                ([2.0, 0.8507898539506994, -0.3612115822287819, 0.8507898539506994, -0.361211582228782, -2.0, 2.0],
                 [0.0, 0.7803447774014615, 1.2722409351900108, 2.25672848586476, 2.7425829096010848, 3.596059623614276,
                  3.7091470918391938])]
    for y, t in examples:
        assert abs(total(y, t) / total(np.round(y, 12), t) - 1) <= 1e-11
    for uneven in (False, True):
        for seed in range(60):
            rng = np.random.default_rng(seed)
            steps = 10 ** rng.uniform(-9, 0, 24) if uneven else np.full(24, 1e-3)
            t = np.concatenate([[0.0], np.cumsum(steps)])
            y = rng.integers(-2, 3, 25).astype(float)
            y[-1] = y[0]
            exact, noise = total(y, t), rng.uniform(-1, 1, 25)
            noise[-1] = noise[0]
            for size in 10.0 ** np.arange(-16, -9):
                loss = total(y + size * noise, t)
                assert np.isfinite(loss) and loss > 0
                assert abs(loss / exact - 1) <= 1e-11 + 10 * size
                pieces = [h for _, loop in module._closed_loops(y + size * noise, np.diff(t)) for *_, h in loop]
                assert min(pieces) > 0


@pytest.mark.parametrize("third", [0.15, 0.3, 0.5])
def test_c5_two_symmetric_peaks_with_noise(third):
    """sin + h sin 3wt has two equal peaks per half period: the noise must not decide which of them cuts the loop."""
    x = np.linspace(0, 1, 401)
    y = np.sin(2 * np.pi * x) + third * np.sin(6 * np.pi * x)
    exact = total(y, x / F)
    for size in (1e-13, 1e-11, 1e-9, 1e-7):
        for seed in range(10):
            z = y + size * np.random.default_rng(seed).uniform(-1, 1, 401)
            z[-1] = z[0]
            assert abs(total(z, x / F) / exact - 1) <= 1e-12 + 10 * size


def test_c5_two_symmetric_peaks_in_a_transient_solve():
    """The same current in the ring core: B has the shape of the current in every element, up to the solver's rounding."""
    x = np.linspace(0, 1, 41)
    current = 5 * (np.sin(2 * np.pi * x) + 0.5 * np.sin(6 * np.pi * x))
    mesh = planar_cases.coax_mesh(1e-3, 2e-3, 3e-3, 1e-3, 0)
    core = np.asarray(mesh.regions) == 2
    field = solve_transient_eddy_current(mesh, time=x / F, current={"wire": lambda s: float(np.interp(s * F, x, current))},
                                         **RING).magnetic_flux_density[:, core]
    loss = waveform_core_loss(magnetic_flux_density=field, time=x / F, loss=LAW).core_loss_density
    span = np.linalg.norm(np.ptp(field, axis=0), axis=1)
    assert np.abs(loss / span ** BETA / (total(current, x / F) / np.ptp(current) ** BETA) - 1).max() <= 1e-8


def test_c5_the_vectorised_path_agrees_with_the_loops():
    for y in ([1.0, 0.2, -1, -1, 0.3, 1, 1], [0.0, 1, 1, 0, -1, 0], [-1.0, 1, -1]):
        y, steps = np.array(y), np.random.default_rng(len(y)).uniform(0.2, 1.0, len(y) - 1)
        loops = module._closed_loops(y, steps)
        slow = sum(size ** (BETA - ALPHA) * sum(abs(q - p) ** ALPHA * h ** (1 - ALPHA) for p, q, h in pieces)
                   for size, pieces in loops) / steps.sum()
        assert abs(module._igse_mean(y[:, None], steps, ALPHA, BETA)[0] / slow - 1) <= 1e-12


def test_c6_classical_loss_against_the_solved_lamination():
    """The eddy-current loss of part 1's lamination at delta/d = 10, against the classical term at its mean B."""
    omega, d = field_cases.omega_of(10.0), field_cases.A
    result, scale, _ = field_cases.run("lamination", 1.0, 10.0, 3)
    sheet = np.asarray(result.mesh.regions) == 0
    p = result.mesh.nodes[result.mesh.triangles[sheet]]
    area = 0.5 * np.abs(np.linalg.det(p[:, 1:] - p[:, :1]))
    mean = area @ result.magnetic_flux_density[sheet] / area.sum()
    law = dataclasses.replace(SPLIT, electrical_conductivity=field_cases.SIGMA, thickness=d)
    classical = sine(mean, omega / (2 * np.pi), law).classical_loss_density[0]
    assert abs(result.joule_power_per_depth / (d * scale) / classical - 1) <= 1e-4


def test_c7_excess_loss_of_ellipses_and_sampled_sines():
    factor = 3e3 / ((2 * np.pi * 60 * 0.8) ** 1.5 * 2 / np.pi * quad(lambda x: np.cos(x) ** 1.5, 0, np.pi / 2,
                                                                       epsabs=0, epsrel=1e-13)[0])
    for ratio in (0.0, 0.3, 0.99, 1.0):
        mean = 2 / np.pi * quad(lambda x: (np.cos(x) ** 2 + ratio ** 2 * np.sin(x) ** 2) ** 0.75, 0, np.pi / 2,
                                epsabs=0, epsrel=1e-13)[0]                           # noqa: B023
        exact = factor * (2 * np.pi * F * B0) ** 1.5 * mean
        assert abs(sine([B0, 1j * ratio * B0], law=SPLIT).excess_loss_density[0] / exact - 1) <= 1e-12
    t = np.linspace(0, 1 / F, 401)
    sampled = wave(B0 * np.sin(2 * np.pi * F * t + 0.3), t, SPLIT).excess_loss_density[0]
    assert abs(sampled / sine([B0, 0], law=SPLIT).excess_loss_density[0] - 1) <= 1e-4


def test_c8_bertotti_parts():
    result = sine([B0, 0], law=SPLIT)
    f, b = F / 60, B0 / 0.8
    exact = (1.5e4 * f * b ** 1.9, np.pi ** 2 * 2e6 * 0.35e-3 ** 2 * F ** 2 * B0 ** 2 / 6, 3e3 * (f * b) ** 1.5)
    for name, value in zip(PARTS, exact, strict=True):
        assert abs(getattr(result, name)[0] / value - 1) <= 1e-12
    assert result.core_loss_density[0] == pytest.approx(sum(exact), rel=1e-12)
    t = np.linspace(0, 1 / F, 41)
    for shape in (np.cos(2 * np.pi * F * t), np.cos(2 * np.pi * F * t) ** 3, np.interp(t * F, [0, 0.5, 1], [1, -1, 1])):
        assert abs(wave(B0 * shape, t, SPLIT).hysteresis_loss_density[0] / exact[0] - 1) <= 1e-12


def _two_harmonics(t):
    w = 2 * np.pi * F * t
    return np.stack([np.cos(w) + 0.3 * np.cos(3 * w + 0.4), 0.5 * np.sin(w + 0.2) + 0.2 * np.sin(5 * w)], axis=1)


def _rotation_error():
    t = np.linspace(0, 1 / F, 121)
    y, r = _two_harmonics(t), turn(np.pi / 6)
    phasor = np.array([1.0 + 0.2j, 0.4j])
    return max(abs(total(y @ r.T, t, law) / total(y, t, law) - 1) for law in (LAW, SPLIT)), \
        max(abs(sine(r @ phasor, law=law).core_loss_density[0] / sine(phasor, law=law).core_loss_density[0] - 1)
            for law in (LAW, SPLIT))


def test_c9_rotation_of_the_axes_changes_nothing():
    assert max(_rotation_error()) <= 1e-11


def test_c10_circular_field_loses_twice_the_linear_loss():
    t = np.linspace(0, 1 / F, 401)
    circle = B0 * np.stack([np.cos(2 * np.pi * F * t), np.sin(2 * np.pi * F * t)], axis=1)
    linear = sine([B0, 0]).core_loss_density[0]
    assert abs(total(circle, t) / (2 * linear) - 1) <= 1e-3
    assert abs(sine([B0, 1j * B0]).core_loss_density[0] / (2 * linear) - 1) <= 1e-12


RING = dict(electrical_conductivity={"inner": 5.8e7, "air": 0.0, "outer_conductor": 0.0}, conductors={"wire": "inner"},
            relative_permeability={"inner": 1.0, "air": 1.0, "outer_conductor": 1000.0},
            prescribed_magnetic_vector_potential={"outer": 0.0})


def _ring_integral():
    """int (mu/(2 pi r))^beta 2 pi r dr over the ring 2 mm < r < 3 mm, per ampere^beta."""
    return 2 * np.pi * (mu_0 * 1000 / (2 * np.pi)) ** BETA * (3e-3 ** (2 - BETA) - 2e-3 ** (2 - BETA)) / (2 - BETA)


def test_c11_ring_core_in_a_time_harmonic_solve():
    error = []
    for level in (2, 3):
        mesh = planar_cases.coax_mesh(1e-3, 2e-3, 3e-3, 1e-3, level)
        field = solve_eddy_current(mesh, frequency=F, current={"wire": 5.0}, **RING)
        result = sinusoidal_core_loss(magnetic_flux_density=field.magnetic_flux_density, frequency=F, mesh=mesh,
                                      loss={"outer_conductor": LAW})
        assert np.all(result.core_loss_density[np.asarray(mesh.regions) != 2] == 0)
        loss = core_loss_total(mesh, core_loss_density=result.core_loss_density)
        # the same nonnegative terms, with and without the zeros of the other regions: the order of summation, and so
        # the last digits, depend on the CPU; pairwise summation of 1e4 terms keeps about 14 eps = 3e-15
        named = core_loss_total(mesh, core_loss_density=result.core_loss_density, regions="outer_conductor")
        assert abs(named / loss - 1) <= 1e-13
        error.append(loss / (K * F ** ALPHA * 5.0 ** BETA * _ring_integral()) - 1)
    assert abs(error[-1]) <= 1e-3
    assert planar_cases.observed_order(error)[-1] >= 1.8


def test_c12_ring_core_in_a_transient_solve():
    t = np.linspace(0, 1 / F, 9)
    current = np.array([0, 1, 2, 1, 0, -1, -2, -1, 0]) * 2.5
    error = []
    for level in (0, 1):
        mesh = planar_cases.coax_mesh(1e-3, 2e-3, 3e-3, 1e-3, level)
        field = solve_transient_eddy_current(mesh, time=t, current={"wire": lambda x: float(np.interp(x, t, current))},
                                             **RING)
        result = waveform_core_loss(magnetic_flux_density=field.magnetic_flux_density, time=t, mesh=mesh,
                                    loss={"outer_conductor": LAW})
        loss = core_loss_total(mesh, core_loss_density=result.core_loss_density)
        error.append(loss / (total(current, t) * _ring_integral()) - 1)
    assert abs(error[-1]) <= 5e-3
    assert abs(error[0] / error[1]) >= 3


def test_c13_totals():
    mesh = rectangle_mesh(2.0, 3.0, 4, 5)
    q = np.full(len(mesh.triangles), 7.0)
    assert core_loss_total(mesh, core_loss_density=q) == pytest.approx(42.0, rel=1e-13)
    assert core_loss_total(mesh, core_loss_density=q, axisymmetric=True) == pytest.approx(7 * np.pi * 4 * 3, rel=1e-13)


def test_c18_waveforms_that_do_not_close():
    t = np.linspace(0, 1 / F, 401)
    y = np.sin(2 * np.pi * F * t + 0.4)
    drifted = y + 5e-3 * 2 * t * F
    result = wave(drifted, t)
    assert abs(result.core_loss_density[0] / total(y, t) - 1) <= 1e-12
    assert abs(result.periodicity_gap[0] - abs(drifted[-1] - drifted[0]) / np.ptp(drifted)) <= 1e-12
    assert 4e-3 <= result.periodicity_gap[0] <= 6e-3
    lag = np.arctan(2 * np.pi * F * 0.5 / F)
    started = np.sin(2 * np.pi * F * t - lag) + np.sin(lag) * np.exp(-t * F / 0.5)
    with pytest.raises(ValueError, match="not one period: in element 0"):
        wave(started, t)
    # an element with a negligible field is reported, not refused
    b = np.zeros((401, 2, 2))
    b[:, 0, 0], b[:, 1, 0] = y - y[0] * 0, 1e-9 * t * F
    b[-1, 0, 0] = b[0, 0, 0]
    both = waveform_core_loss(magnetic_flux_density=b, time=t, loss=LAW)
    assert both.periodicity_gap[1] == pytest.approx(1.0)


# -- C15: injected errors ----------------------------------------------------------------------------------------------

def test_c15_injections(monkeypatch):
    t = np.array([0.0, 0.5, 1.0]) / F
    triangle = k_i() * (2 * B0) ** BETA * F ** ALPHA * 2 * 0.5 ** (1 - ALPHA)
    real_mean, real_igse, real_series = module._mean_cos_power, module._igse_mean, module._principal_series
    with monkeypatch.context() as patch:                                             # (i) 2^(beta - alpha) dropped
        patch.setattr(module, "_mean_cos_power", lambda a: real_mean(a) / 2 ** (BETA - ALPHA))
        assert abs(total([-B0, B0, -B0], t) / triangle - 1) >= 1e-11
    with monkeypatch.context() as patch:                                             # (ii) minor loops not split
        patch.setattr(module, "_closed_loops", lambda y, h: [(np.ptp(y), list(zip(y[:-1], y[1:], h, strict=True)))])
        assert abs(total(MINOR_B, MINOR_T) / _minor_loop_by_hand() - 1) >= 1e-11
    with monkeypatch.context() as patch:                                             # (iii) the peak for the peak to peak
        patch.setattr(module, "_igse_mean", lambda s, h, a, b: real_igse(s, h, a, b) / 2 ** (b - a))
        assert abs(_sampled_error(400)) >= 1e-3
    with monkeypatch.context() as patch:                                             # (iv) x and y instead of the principal axes
        patch.setattr(module, "_principal_series", lambda b, h: (b[:, :, 0], b[:, :, 1]))
        assert _rotation_error()[0] >= 1e-10
    assert real_series is module._principal_series
    mesh = rectangle_mesh(2.0, 3.0, 4, 5)                                            # (v) 2 pi r dropped
    planar = core_loss_total(mesh, core_loss_density=np.full(40, 7.0))
    assert abs(planar / (7 * np.pi * 12) - 1) >= 1e-12
    thick = dataclasses.replace(SPLIT, thickness=SPLIT.thickness * np.sqrt(2))       # (vi) d^2/6 for d^2/12
    ratio = sine([B0, 0], law=thick).classical_loss_density[0] / sine([B0, 0], law=SPLIT).classical_loss_density[0]
    assert abs(ratio - 1) >= 1e-3


# -- C16: refusals and the result surface ---------------------------------------------------------------------------------

@pytest.mark.parametrize("change, message", [
    (dict(frequency_exponent=0.9), "frequency_exponent must be at least 1"),
    (dict(flux_density_exponent=1.4), "flux_density_exponent must be at least 1.45"),
    (dict(reference_core_loss_density=-1.0), ">= 0"), (dict(reference_frequency=0.0), "positive"),
    (dict(reference_magnetic_flux_density=-1.0), "positive"), (dict(reference_frequency=np.nan), "positive"),
    (dict(reference_core_loss_density=True), "boolean")])
def test_c16_refused_steinmetz_coefficients(change, message):
    with pytest.raises(ValueError, match=message):
        dataclasses.replace(LAW, **change)


@pytest.mark.parametrize("change", [dict(electrical_conductivity=0.0), dict(thickness=0.0), dict(flux_density_exponent=0.5),
                                    dict(reference_excess_loss_density=-1.0), dict(reference_hysteresis_loss_density=np.inf)])
def test_c16_refused_bertotti_coefficients(change):
    with pytest.raises(ValueError):
        dataclasses.replace(SPLIT, **change)
    with pytest.raises(TypeError, match="SI numbers"):
        dataclasses.replace(SPLIT, thickness="0.35 mm")


def test_c16_refused_inputs():
    b, t = np.zeros((4, 1, 2)), np.arange(4.0)
    for bad in (np.zeros(3), np.zeros((1, 3)), np.array([[np.nan, 0.0]]), np.zeros((0, 2)), np.array([[True, False]])):
        with pytest.raises(ValueError, match="magnetic_flux_density"):
            sinusoidal_core_loss(magnetic_flux_density=bad, frequency=F, loss=LAW)
    for bad in (-1.0, np.inf, 1j, [50.0]):
        with pytest.raises(ValueError, match="frequency"):
            sinusoidal_core_loss(magnetic_flux_density=np.ones((1, 2)), frequency=bad, loss=LAW)
    for times in ([0.0, 1.0], [0.0, 1.0, 1.0, 2.0], [0.0, 2.0, 1.0, 3.0], np.zeros((2, 2))):
        with pytest.raises(ValueError, match="time must be"):
            waveform_core_loss(magnetic_flux_density=b, time=times, loss=LAW)
    for bad in (np.zeros((3, 1, 2)), np.zeros((4, 2)), 1j * np.ones((4, 1, 2))):
        with pytest.raises(ValueError, match="magnetic_flux_density"):
            waveform_core_loss(magnetic_flux_density=bad, time=t, loss=LAW)
    mesh = rectangle_mesh(1.0, 1.0, 1, 1)
    ones = np.ones((2, 2))
    for loss, given in ((None, None), ({}, mesh), ({"core": LAW}, None), ({"core": 3.0}, mesh)):
        with pytest.raises(ValueError):
            sinusoidal_core_loss(magnetic_flux_density=ones, frequency=F, loss=loss, mesh=given)
    ring = planar_cases.coax_mesh(1e-3, 2e-3, 3e-3, 1e-3, 0)
    with pytest.raises(ValueError, match="not in mesh.region_names"):
        sinusoidal_core_loss(magnetic_flux_density=np.ones((len(ring.triangles), 2)), frequency=F, loss={"iron": LAW}, mesh=ring)
    with pytest.raises(ValueError, match="elements"):
        sinusoidal_core_loss(magnetic_flux_density=np.ones((3, 2)), frequency=F, loss=LAW, mesh=ring)
    for density, extra in ((np.ones(3), {}), (np.ones((2, 2)), {}), (np.ones(2), dict(axisymmetric=1)), (np.ones(2), dict(regions=[]))):
        with pytest.raises(ValueError):
            core_loss_total(mesh, core_loss_density=density, **extra)


def test_result_surface():
    rules = api_scan.load_rules()
    names = [f.name for f in dataclasses.fields(CoreLossResult)]
    assert set(CoreLossResult.UNITS) == set(names)
    for name in names:
        places, unit = rules.registry[name][:2]
        assert "result" in places and unit == CoreLossResult.UNITS[name], name
    mesh = planar_cases.coax_mesh(1e-3, 2e-3, 3e-3, 1e-3, 0)
    ones = np.ones((len(mesh.triangles), 2))
    mixed = sinusoidal_core_loss(magnetic_flux_density=ones, frequency=F, mesh=mesh, loss={"inner": LAW, "outer_conductor": SPLIT})
    assert all(getattr(mixed, name) is None for name in PARTS)
    split = sinusoidal_core_loss(magnetic_flux_density=ones, frequency=F, loss=SPLIT)
    assert split.core_loss_density == pytest.approx(sum(getattr(split, name) for name in PARTS))
    assert not split.core_loss_density.flags.writeable
    with pytest.raises(dataclasses.FrozenInstanceError):
        split.core_loss_density = None
