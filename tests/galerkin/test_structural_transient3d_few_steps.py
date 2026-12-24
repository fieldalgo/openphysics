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


@pytest.mark.parametrize("number", [12, 20, 40])
def test_enough_steps_are_silent(number):
    assert steps(np.arange(0, 3*number + 1)*2*math.pi/OMEGA/number)[0] is None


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
