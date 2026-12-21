"""galerkin.rotating_machine: torque methods, time orders and cogging (the registered checks that are met).

T3 (b) the Arkkio torque of the slotless sweep against the central difference of the co-energy over +-1 pitch
(<= 1e-2 of T_max at N = 192); T7 time orders on the turning copper rotor (BDF2 >= 1.8, backward Euler >= 0.9) and
injection (v); T8 (a) the cogging torque's periodicity (<= 1e-8 of the peak) and (d) its convergence (the
384 -> 768 change is smaller than the 192 -> 384 change; N = 768 is slow). T3 (a), T8 (b, c) and T10 are
registered, not met (see the docs); their assertions are kept outside this file.
"""
import numpy as np
import pytest

import rotating_machine_cases as c
from galerkin import rotating_machine as rm

MM = c.MM


def test_t3_arkkio_against_the_coenergy_derivative(record_property):
    n = 192
    pitch = 2*np.pi/n
    angles = np.rint(np.arange(24)*np.pi/24/pitch)*pitch
    torque = c.sl_static(n, angles, current=10.0)[2].torque
    plus = c.sl_static(n, angles + pitch, current=10.0)[2].magnetic_coenergy
    minus = c.sl_static(n, angles - pitch, current=10.0)[2].magnetic_coenergy
    derivative = (plus - minus)/(2*pitch)
    exact = np.array([c.gap_torque(c.sl_field(a, 10.0, n_max=2), 25*MM) for a in angles])
    t_max = abs(exact).max()
    record_property("t3b", {"arkkio_vs_coenergy": abs(torque - derivative).max()/t_max,
                            "coenergy_vs_exact": abs(derivative - exact).max()/t_max})
    assert abs(torque - derivative).max()/t_max <= 1e-2


def _orders(scheme):
    n = 96
    pitch = 2*np.pi/n
    duration = 2*8*pitch/c.SV_SPEED
    finals = [c.sv_run(n, duration, pitches=p, scheme=scheme)[2] for p in (8, 4, 2, 1)]
    dt = [abs(a.torque[-1] - b.torque[-1]) for a, b in zip(finals[:-1], finals[1:])]
    da = [abs(a.rotor_magnetic_vector_potential[-1] - b.rotor_magnetic_vector_potential[-1]).max()
          for a, b in zip(finals[:-1], finals[1:])]
    return np.log2(dt[-2]/dt[-1]), np.log2(da[-2]/da[-1])


def test_t7_time_orders():
    assert min(_orders("bdf2")) >= 1.8
    assert min(_orders("backward_euler")) >= 0.9


def test_t11_v_bdf2_coefficient_injection():
    saved = rm.INJECT["bdf2"]
    rm.INJECT["bdf2"] = 1.45
    try:
        assert _orders("bdf2")[0] < 1.5
    finally:
        rm.INJECT["bdf2"] = saved


def _cogging(n):
    pitch = 2*np.pi/n
    k = n//24
    angles = pitch*np.arange(-k, 2*k + 1)
    return c.cg_static(n, angles)[2].torque, k


def test_t8_cogging_periodicity():
    torque, k = _cogging(384)
    peak = abs(torque).max()
    assert abs(torque[2*k:3*k + 1] - torque[k:2*k + 1]).max() <= 1e-8*peak


@pytest.mark.slow
def test_t8_cogging_peak_converges():
    peaks = [abs(_cogging(n)[0]).max() for n in (192, 384, 768)]
    assert abs(peaks[2] - peaks[1]) < abs(peaks[1] - peaks[0]), peaks
