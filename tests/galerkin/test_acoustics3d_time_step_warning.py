# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d.solve_acoustic_transient_3d says when the step does not resolve the shortest waves.

A rigid duct of 1 m, 40 quadratic cells, driven at x = 0 by a sin^2 velocity pulse 0.1 m long; after one round trip its
peak at mid-length is 0.62 of d'Alembert's at dt = h/(2c) and 0.99 at h/(8c).
"""
import warnings

import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import AcousticTimeStepWarning, solve_acoustic_transient_3d
from galerkin.mesh3d import box_mesh

RHO, C, CELLS = 1.2, 343.0, 40
MESH = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1 / CELLS, 1 / CELLS, CELLS, 1, 1))
TAU = 0.1 / C


def solve(time, **drive):
    return solve_acoustic_transient_3d(MESH, mass_density=RHO, speed_of_sound=C, time=time, **drive)


def pulse(divisor):
    """(result, peak of the returned pulse at mid-length over the exact one, rho c V0) at dt = h/(divisor c)."""
    dt = 1 / CELLS / (divisor * C)
    time = np.arange(int(np.ceil((2.0 / C + TAU) / dt)) + 1) * dt
    result = solve(time, outward_normal_velocity={
        "x0": lambda t: -np.sin(np.pi * t / TAU)**2 if t <= TAU else 0.0})
    middle = np.argmin(np.abs(MESH.nodes - (0.5, 0.0, 0.0)).sum(axis=1))
    returned = time >= time[-1] - 1.0 / C                                      # back from the far end, x = 0.5 m
    return result, result.acoustic_pressure[returned, middle].max() / (RHO * C)


def test_a_step_of_half_an_element_warns_and_the_step_it_names_is_enough():
    with pytest.warns(AcousticTimeStepWarning, match=r"5\.\d* steps, and the scheme delays such waves") as caught:
        result, peak = pulse(2)
    assert len(caught) == 1 and caught[0].filename == __file__
    assert peak < 0.7
    named = float(str(caught[0].message).split("Use steps of ")[1].split(" s ")[0])
    assert 1 / CELLS / (9 * C) < named < 1 / CELLS / (7 * C)                   # about h/(8c) for this pulse


def test_a_step_of_an_eighth_of_an_element_is_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticTimeStepWarning)
        _result, peak = pulse(8)
    assert peak == pytest.approx(1.0, abs=0.02)


@pytest.mark.parametrize("drive", [
    dict(initial_acoustic_pressure=3.0),                                       # constant to rounding
    dict(),
    dict(outward_normal_velocity={"x0": lambda t: -min(t / 5e-3, 1.0)}),       # a slow start, a rising mean pressure
])
def test_slow_and_constant_pressures_are_silent(drive):
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticTimeStepWarning)
        solve(np.arange(60) * 1e-4, **drive)


def test_an_initial_pressure_is_judged_like_a_drive():
    x = MESH.nodes[:, 0]
    bump = np.where(np.abs(x - 0.5) < 0.05, np.cos(np.pi * (x - 0.5) / 0.1)**2, 0.0)
    with pytest.warns(AcousticTimeStepWarning):
        solve(np.arange(170) / CELLS / (2 * C), initial_acoustic_pressure=bump)


def test_a_short_record_of_a_tone_is_judged_and_a_much_larger_slow_pressure_does_not_hide_it():
    time = np.arange(40)/8e3                                                   # 1 kHz, 8 steps per period, 39 steps
    impedance = {"x1": RHO*C}
    for slow in (0.0, 10.0):
        with pytest.warns(AcousticTimeStepWarning):
            solve(time, specific_acoustic_impedance=impedance, outward_normal_velocity={
                "x0": lambda t: np.sin(2e3*np.pi*t) + slow*(1 - np.cos(40*np.pi*t))})
