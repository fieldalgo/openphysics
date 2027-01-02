# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""FewStepsWarning: the steps per period that solve_structural_transient_3d reads from its own motion."""
import math
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.structural_transient3d import FewStepsWarning, solve_structural_transient_3d

MESH = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
HELD = {(int(k), c): 0.0 for k in range(MESH.num_nodes) for c in range(3) if c or MESH.nodes[k, 0] < .5}
#: mostly one shape is left, u_x = x q: stiffness E A/L = 4 (poisson_ratio 0) and mass rho A L/3
OMEGA = math.sqrt(4*3)


def steps(time, held=HELD, load=1e-3, **more):
    """The steps per period in the warning, or None without one."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_structural_transient_3d(MESH, youngs_modulus=4.0, poisson_ratio=0.0, mass_density=1.0, time=time,
                                               prescribed_displacement=held, traction={"x1": (load, 0, 0)} if load else None, **more)
    found = [w.message.steps_per_period for w in caught if w.category is FewStepsWarning]
    return (found[0] if found else None), result


@pytest.mark.parametrize("number", [3, 5, 8, 9.5])
def test_a_step_load_gives_the_steps_per_period(number):
    found, _ = steps(np.arange(0, 6*math.ceil(number) + 1)*2*math.pi/OMEGA/number)
    assert found == pytest.approx(number, rel=.06)


def test_enough_steps_are_silent():
    """Two shapes move, one faster. At 15 and 20 steps the displacement is 29 and 22 % off, which is told (test_structural_transient3d_step_error)."""
    assert steps(np.arange(0, 3*40 + 1)*2*math.pi/OMEGA/40)[0] is None


def single():
    """One free component, its start 1e-3 away, and its omega."""
    corner = int(np.argmax(MESH.nodes.sum(axis=1)))
    held = {(k, c): 0.0 for k in range(MESH.num_nodes) for c in range(3) if (k, c) != (corner, 0)}
    start = np.zeros((MESH.num_nodes, 3))
    start[corner, 0] = 1e-3
    first = steps([0.0, 1e-3], held=held, load=0.0, initial_displacement=start)[1]
    return corner, dict(held=held, load=0.0, initial_displacement=start), math.sqrt(-first.acceleration[0, corner, 0]/1e-3)


def warned(time, **more):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = steps_result(time, **more)
    return [w.message for w in caught if w.category is FewStepsWarning], result


def steps_result(time, held=HELD, load=1e-3, **more):
    return solve_structural_transient_3d(MESH, youngs_modulus=4.0, poisson_ratio=0.0, mass_density=1.0, time=time, prescribed_displacement=held,
                                         traction={"x1": (load, 0, 0)} if load else None, **more)


@pytest.mark.parametrize("number, periods", [(12, 3), (20, 8), (40, 30)])
def test_a_history_that_runs_late_is_told_though_its_peak_is_right(number, periods):
    """u = u0 cos(omega t) from the exact oscillator: the largest difference is what the warning says, and the step it advises brings it
    down to about a tenth."""
    corner, more, omega = single()
    period = 2*math.pi/omega
    time = np.arange(number*periods + 1)*period/number
    (found,), result = warned(time, **more)
    off = np.abs(result.displacement[:, corner, 0] - 1e-3*np.cos(omega*time)).max()/1e-3
    assert off > 0.2 and found.history_error == pytest.approx(off, rel=0.2) and found.steps_per_period == pytest.approx(number, rel=0.03)
    assert found.period == pytest.approx(period, rel=0.03) and np.abs(result.displacement).max() == pytest.approx(1e-3, rel=1e-9)
    assert "then halve them once and compare" in str(found)
    assert "runs late" in str(found) and "largest displacement is not affected" in str(found)
    time = np.linspace(0, time[-1], math.ceil(time[-1]/found.time_step) + 1)
    found, result = warned(time, **more)
    assert not found and np.abs(result.displacement[:, corner, 0] - 1e-3*np.cos(omega*time)).max() < 0.12e-3


def test_the_step_advised_is_enough_from_far_too_long_ones():
    """Half a step per period: the lag a step adds is no longer in the ratio of the squares."""
    corner, more, omega = single()
    period = 2*math.pi/omega
    (found,), _result = warned(np.arange(11)*2*period, **more)
    assert found.steps_per_period < 1 and "misses" not in str(found) and "can miss its peaks" in str(found)
    time = np.linspace(0, 20*period, math.ceil(20*period/found.time_step) + 1)
    _found, result = warned(time, **more)
    assert np.abs(result.displacement[:, corner, 0] - 1e-3*np.cos(omega*time)).max() < 0.2e-3


def test_damping_and_a_varying_load_do_not_run_late():
    """A damped motion is over before the lag has added up. One that follows a smooth load ten times slower than the body has none: 30 steps
    in each of 40 periods of the load."""
    period = 2*math.pi/OMEGA
    time = np.arange(20*20 + 1)*period/20
    assert len(warned(time)[0]) == 1
    assert not warned(time, mass_proportional_damping_coefficient=0.1*2*OMEGA)[0]
    time = np.arange(40*30 + 1)*period/3
    slow = (1 - np.cos(2*math.pi*time/(10*period)))[:, None]*np.array([1e-3, 0, 0])
    with warnings.catch_warnings():
        warnings.simplefilter("error", FewStepsWarning)
        solve_structural_transient_3d(MESH, youngs_modulus=4.0, poisson_ratio=0.0, mass_density=1.0, time=time, prescribed_displacement=HELD,
                                      traction={"x1": slow})


def test_the_period_is_as_much_longer_as_the_message_says():
    """One free component at 5 steps per period: u(t) = u0 cos(omega_h t), omega_h dt = 2 atan(omega dt/2)."""
    corner = int(np.argmax(MESH.nodes.sum(axis=1)))
    held = {(k, c): 0.0 for k in range(MESH.num_nodes) for c in range(3) if (k, c) != (corner, 0)}
    start = np.zeros((MESH.num_nodes, 3))
    start[corner, 0] = 1e-3
    first = steps([0.0, 1e-3], held=held, load=0.0, initial_displacement=start)[1]
    omega = math.sqrt(-first.acceleration[0, corner, 0]/1e-3)
    dt = 2*math.pi/omega/5
    found, result = steps(np.arange(31)*dt, held=held, load=0.0, initial_displacement=start)
    longer = math.pi/5/math.atan(math.pi/5) - 1
    assert longer == pytest.approx(.12, abs=.005)
    assert found == pytest.approx(5, rel=.02)
    assert result.displacement[:, corner, 0] == pytest.approx(1e-3*np.cos(omega/(1 + longer)*np.arange(31)*dt), abs=1e-12)


def test_rest_and_free_flight_are_silent():
    assert steps(np.linspace(0, 100, 5), load=0.0)[0] is None
    flight = np.tile([.1, 0, 0], (MESH.num_nodes, 1))
    assert steps(np.linspace(0, 100, 5), held={}, load=0.0, initial_velocity=flight)[0] is None
