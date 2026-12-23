# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d.solve_acoustic_transient_3d says when the waves drift from their phase.

The time step delays them and the cells advance them; the warning states the part of the pressure each puts in error. In a rigid duct of 1 m its first mode has the exact pressure
cos(pi c t) cos(pi x), and a sin^2 velocity pulse at x = 0 d'Alembert's solution.
"""
import re
import warnings

import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import AcousticDispersionWarning, solve_acoustic_transient_3d
from galerkin.mesh3d import box_mesh

RHO, C, CELLS = 1.2, 343.0, 40
MESH = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1 / CELLS, 1 / CELLS, CELLS, 1, 1))
X = MESH.nodes[:, 0]


def solve(time, **drive):
    return solve_acoustic_transient_3d(MESH, mass_density=RHO, speed_of_sound=C, time=time, **drive)


def standing(steps, periods):
    """(largest error of the first mode over its amplitude, time step)."""
    time = np.arange(steps * periods + 1) * 2.0 / C / steps
    pressure = solve(time, initial_acoustic_pressure=np.cos(np.pi * X)).acoustic_pressure
    return np.max(np.abs(pressure - np.cos(np.pi * C * time)[:, None] * np.cos(np.pi * X))), time[1]


def pulse(length, divisor):
    """The largest error of a pulse of ``length`` m over the largest pressure (at the far wall), one round trip at dt = h/(divisor c)."""
    dt, tau = 1 / CELLS / (divisor * C), length / C
    time = np.arange(int(np.ceil((2.0 / C + tau) / dt)) + 1) * dt

    def shape(t):
        return np.where((t >= 0) & (t <= tau), np.sin(np.pi * t / tau)**2, 0.0)
    pressure = solve(time, outward_normal_velocity={"x0": lambda t: -float(shape(t))}).acoustic_pressure
    exact = np.array([sum(shape(t - X / C - 2 * j / C) + shape(t + X / C - 2 * (j + 1) / C) for j in range(3)) for t in time])
    return np.max(np.abs(pressure / (RHO * C) - exact)) / np.max(np.abs(exact))


def stated(caught):
    assert len(caught) == 1 and caught[0].filename == __file__
    share, step = re.search(r"time step dominates.* about (\d+) % of the pressure .* Steps of (\S+) s", str(caught[0].message)).groups()
    return int(share) / 100, float(step)


@pytest.mark.parametrize("steps, periods", [(25, 10), (12, 3), (40, 30)])
def test_a_standing_wave_is_wrong_by_what_the_warning_states(steps, periods):
    with pytest.warns(AcousticDispersionWarning) as caught:
        error, dt = standing(steps, periods)
    share, step = stated(caught)
    assert share == pytest.approx(error, rel=0.25)
    with warnings.catch_warnings():                                            # the step it names is enough
        warnings.simplefilter("error", AcousticDispersionWarning)
        better, _ = standing(int(np.ceil(steps * dt / step)), periods)
    assert better < 0.07


def test_a_resolved_standing_wave_and_a_resolved_pulse_are_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticDispersionWarning)
        assert standing(60, 10)[0] < 0.06
        assert pulse(0.2, 8) < 0.03


def test_a_pulse_at_half_an_element_per_step_is_reported():
    with pytest.warns(AcousticDispersionWarning) as caught:
        error = pulse(0.2, 2)
    assert stated(caught)[0] == pytest.approx(error, abs=0.1) and error > 0.35


def test_absorbed_waves_do_not_collect_error_over_a_long_record():
    """1 kHz, 60 steps per period, 60 periods: a wave leaves the 1 m duct after 3 periods. Closed, the same run is wrong."""
    def tone(**end):
        solve(np.arange(3601) / 6e4, outward_normal_velocity={"x0": lambda t: np.sin(2e3 * np.pi * t)}, **end)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticDispersionWarning)
        tone(specific_acoustic_impedance={"x1": RHO * C})
    with pytest.warns(AcousticDispersionWarning):
        tone()


@pytest.mark.parametrize("drive", [
    dict(initial_acoustic_pressure=3.0),                                       # constant to rounding
    dict(),
    dict(outward_normal_velocity={"x0": lambda t: -min(t / 5e-3, 1.0)}),       # a slow start, a rising mean pressure
])
def test_slow_and_constant_pressures_are_silent(drive):
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticDispersionWarning)
        solve(np.arange(60) * 1e-4, **drive)


def test_a_short_record_of_a_tone_is_judged_and_a_much_larger_slow_pressure_does_not_hide_it():
    time = np.arange(40) / 8e3                                                 # 1 kHz, 8 steps per period, 39 steps
    for slow in (0.0, 10.0):
        with pytest.warns(AcousticDispersionWarning):
            solve(time, specific_acoustic_impedance={"x1": RHO * C}, outward_normal_velocity={
                "x0": lambda t: np.sin(2e3 * np.pi * t) + slow * (1 - np.cos(40 * np.pi * t))})


def first_order_wave(cells, steps, waves=5, periods=10):
    """Largest error of cos(2 pi waves x) in the 1 m duct on linear tetrahedra, ``cells`` along it, and the time step."""
    mesh = box_mesh(1.0, 1 / cells, 1 / cells, cells, 1, 1)
    k, time = 2 * np.pi * waves, np.arange(steps * periods + 1) / (waves * C) / steps
    shape = np.cos(k * mesh.nodes[:, 0])
    pressure = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=time,
                                           initial_acoustic_pressure=shape).acoustic_pressure
    return np.max(np.abs(pressure - np.cos(k * C * time)[:, None] * shape)), time[1]


def test_linear_cells_that_advance_the_wave_are_reported_and_the_advice_covers_both():
    """8 cells per wavelength over 10 wavelengths. A coarse step hides part of the mesh's error; refining only the step
    makes the result worse, so the cells are named, and the step too where it matters."""
    with pytest.warns(AcousticDispersionWarning, match="the mesh dominates"):
        worse, _ = first_order_wave(40, 100)
    with pytest.warns(AcousticDispersionWarning, match="can make the result worse") as coarse_step:
        better, dt = first_order_wave(40, 15)
    assert worse > 1.2 > 0.6 > better
    step, cells = map(float, re.search(r"Steps of (\S+) s or less and cells (\S+) times", str(coarse_step[0].message)).groups())
    with warnings.catch_warnings():
        warnings.simplefilter("error", AcousticDispersionWarning)
        assert first_order_wave(int(np.ceil(40 / cells)), int(np.ceil(15 * dt / step)))[0] < 0.05


@pytest.mark.parametrize("order, mode, periods, lead", [(1, (1, 1, 0), 3, 0.18), (2, (2, 2, 2), 8, 0.14), (1, (1, 1, 0), 1, None)])
def test_the_lead_of_the_cells_follows_the_direction_of_the_waves(order, mode, periods, lead):
    """Modes of a rigid box, oblique to the cells; ``lead`` is the measured drift of the mode's amplitude."""
    size = np.array([1.0, 0.5, 0.4])
    mesh = box_mesh(*size, 16, 8, 6)
    mesh = QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh
    k = np.pi * np.array(mode) / size
    omega = C * np.linalg.norm(k)
    time = np.arange(80 * periods + 1) * 2 * np.pi / omega / 80
    shape = np.prod(np.cos(mesh.nodes * k), axis=1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        pressure = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=time,
                                               initial_acoustic_pressure=shape).acoustic_pressure
    drift = np.max(np.abs(pressure @ shape / (shape @ shape) - np.cos(omega * time)))
    if lead is None:
        assert not caught and drift < 0.1
        return
    assert drift == pytest.approx(lead, abs=0.02)
    assert int(re.search(r"advance them by about (\d+) %", str(caught[0].message))[1]) / 100 == pytest.approx(drift, rel=0.3)
