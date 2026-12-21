# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The rotating machine's torque gates on alternating-diagonal meshes.

The cases, angle sets, bands, time grids and thresholds are those of test_rotating_machine.py and
test_rotating_machine_cogging.py; only both machine meshes are built with ``diagonals="alternating"``. On the default
(uniform) meshes the Arkkio torque carries an offset that flips sign with the diagonal orientation, and these gates
are not met there (see the rotating machine page). The checkerboard mesh is mapped onto itself by the reflection about
every node line, which removes that offset.
"""

import numpy as np
import pytest
import rotating_machine_cases as c

MM = c.MM
ALT = "alternating"


def _snapped(angles, n):
    pitch = 2*np.pi/n
    return np.rint(np.asarray(angles)/pitch)*pitch


def _sl_sweep(n, current=10.0):
    angles = _snapped(np.arange(24)*np.pi/24, n)
    r = c.sl_static(n, angles, current=current, diagonals=ALT)[2]
    exact = np.array([c.gap_torque(c.sl_field(a, current, n_max=2), 25*MM) for a in angles])
    return angles, r, exact


def _shell_moment(rotor, stator, k, mu, magnets, windings=None, current=0.0):
    res, mesh, _ = c.magnetostatic_merged(rotor, stator, k, mu, magnets, windings, current)
    body = [n for n in mesh.region_names if n.startswith(("magnet", "pole")) or n in ("rotor_iron", "interpole")]
    return res.magnetic_force(body=body, thickness=0.5*MM, moment_origin=(0.0, 0.0)).moment_per_depth*c.LENGTH


def test_r_t2_torque_against_the_closed_form(record_property):
    diff = {}
    for n in (192, 384):
        _, r, exact = _sl_sweep(n)
        diff[n] = abs(r.torque - exact).max()
        t_max = abs(exact).max()
    record_property("error_192", diff[192]/t_max)
    record_property("ratio_192_384", diff[192]/diff[384])
    assert diff[192]/t_max <= 5e-3
    assert diff[192]/diff[384] >= 3.0


def test_r_t3_torque_methods_on_the_slotless_machine(record_property):
    n = 192
    pitch = 2*np.pi/n
    angles, r, exact = _sl_sweep(n)
    rotor, stator = c.sl_meshes(n, ALT)
    t_max = abs(exact).max()
    shell = np.array([_shell_moment(rotor, stator, round(a/pitch), c.SL_MU, c.SL_MAGNET, c.SL_WINDING, 10.0)
                      for a in angles])
    plus = c.sl_static(n, angles + pitch, current=10.0, diagonals=ALT)[2].magnetic_coenergy
    minus = c.sl_static(n, angles - pitch, current=10.0, diagonals=ALT)[2].magnetic_coenergy
    coenergy = (plus - minus)/(2*pitch)
    record_property("arkkio_vs_shell", abs(r.torque - shell).max()/t_max)
    record_property("arkkio_vs_coenergy", abs(r.torque - coenergy).max()/t_max)
    assert abs(r.torque - shell).max()/t_max <= 1e-2              # (a)
    assert abs(r.torque - coenergy).max()/t_max <= 1e-2           # (b)


def test_r_t3a_torque_methods_on_the_slotted_machine(record_property):
    rel = {}
    for n in (192, 384):
        k = n//24
        angles = 2*np.pi/n*np.arange(0, k + 1)
        rotor, stator, r = c.cg_static(n, angles, diagonals=ALT)
        shell = np.array([_shell_moment(rotor, stator, i, c.CG_MU, c.CG_MAGNET) for i in range(k + 1)])
        rel[n] = abs(r.torque - shell).max()/abs(r.torque).max()
    record_property("arkkio_vs_shell", rel)
    assert rel[384] <= 3e-2
    assert rel[384] < rel[192]


def _cogging(n):
    pitch = 2*np.pi/n
    k = n//24
    r = c.cg_static(n, pitch*np.arange(-k - 1, 2*k + 2), diagonals=ALT)[2]
    t = r.torque[1:-1]                        # one period either side of the aligned position at index k
    coenergy = (r.magnetic_coenergy[2:] - r.magnetic_coenergy[:-2])/(2*pitch)
    return k, t, coenergy


@pytest.fixture(scope="module")
def cogging():
    return {n: _cogging(n) for n in (192, 384)}


def test_r_t8_cogging_symmetry_and_mean(cogging, record_property):
    k, t, _ = cogging[384]
    i0 = k
    peak = abs(t[i0:i0 + 2*k + 1]).max()
    periodicity = abs(t[i0 + k:i0 + 2*k + 1] - t[i0:i0 + k + 1]).max()/peak
    odd = abs(t[i0 + 1:i0 + k + 1] + t[i0 - 1::-1][:k]).max()/peak
    mean = abs(t[i0:i0 + k].mean())/peak
    record_property("periodicity", periodicity)
    record_property("odd_symmetry", odd)
    record_property("mean", mean)
    assert periodicity <= 1e-8                 # (a)
    assert odd <= 2e-2                         # (b)
    assert mean <= 2e-2                        # (c)


def test_n1_arkkio_agrees_with_the_coenergy_derivative(cogging, record_property):
    rel = {}
    for n, (k, t, coenergy) in cogging.items():
        span = slice(k, 2*k + 1)
        rel[n] = abs(t[span] - coenergy[span]).max()/abs(coenergy[span]).max()
    record_property("arkkio_vs_coenergy", rel)
    assert rel[384] <= 1e-2
    assert rel[384] < rel[192]


@pytest.mark.slow
def test_r_t8d_cogging_peak_converges():
    peaks = {}
    for n in (192, 384, 768):
        k = n//24
        peaks[n] = abs(c.cg_static(n, 2*np.pi/n*np.arange(0, k + 1), diagonals=ALT)[2].torque).max()
    assert abs(peaks[768] - peaks[384]) < abs(peaks[384] - peaks[192])


def test_r_t10_energy_balance(record_property):
    res = c.energy_balance(192, "bdf2", diagonals=ALT)
    record_property("residual", res["residual_over_mechanical"])
    assert abs(res["residual_over_mechanical"]) <= 1e-2
