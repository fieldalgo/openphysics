# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The uniform time grid of the transient solvers: T1 long grids, whose instants are rounded, are accepted; T2 a grid
that the former test (1e-12 of the first step) accepted gives the same step; T3 uneven grids stay refused; T4 random
grids."""
import level_set_cases as lc
import numpy as np
import pytest
import rotating_machine_cases as rc
import scipy.sparse.linalg
import transient_eddy_current3d_cases as t3
import transient_eddy_cases as tc
from galerkin import (
    _porous_common,
    acoustics3d,
    circuit_eddy_current,
    fsi,
    level_set,
    poroelasticity,
    porous_flow,
    rotating_machine,
    transient_eddy_current,
    transient_eddy_current3d,
    transient_navier_stokes,
    transient_navier_stokes3d,
)
from galerkin import circuit_eddy_current, level_set, rotating_machine, transient_eddy_current
from galerkin import _transient_flow, transient_eddy_current3d, transient_navier_stokes, transient_navier_stokes3d
from galerkin.core.checks import uniform_step
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh

MODULES = [level_set, rotating_machine, transient_eddy_current, transient_eddy_current3d, transient_navier_stokes,
           transient_navier_stokes3d, circuit_eddy_current, fsi]
EPS = np.finfo(float).eps


def _checked(module):
    """The function that reads the module's time argument."""
    if module is transient_navier_stokes:
        return _transient_flow.times                       # the 2D integrator, shared with the buoyant flow
    return module.checked_times if module in (transient_eddy_current, circuit_eddy_current) else module._times


def _former(t):
    d = np.diff(t)
    return np.max(np.abs(d - d[0])) <= 1e-12*d[0]


@pytest.mark.parametrize("module", MODULES, ids=lambda m: m.__name__.split(".")[-1])
def test_t1_t3_the_grids_of_each_module(module):
    for steps in (8000, 10000, 100000):
        for t in (np.linspace(0, 1/60, steps + 1), np.arange(steps + 1)*(1/60/steps)):
            assert not _former(t)
            back, dt = _checked(module)(t)
            assert np.array_equal(back, t) and dt == t[1] and abs(dt*steps*60 - 1) <= 1e-9
    for t in _uneven():
        with pytest.raises(ValueError, match="uniformly spaced"):
            _checked(module)(t)


def test_t1_t3_acoustics_has_its_own_test_of_the_grid():
    """galerkin.acoustics3d takes the mean step and 1e-9 of it: long grids pass and uneven ones do not."""
    for steps in (8000, 100000):
        t = np.linspace(0, 1/60, steps + 1)
        assert acoustics3d._uniform_time(t)[1] == t[-1]/steps
    for t in _uneven():
        with pytest.raises(ValueError, match="uniformly spaced"):
            acoustics3d._uniform_time(t)


@pytest.mark.parametrize("module", MODULES, ids=lambda m: m.__name__.split(".")[-1])
def test_t2_a_short_grid_keeps_its_step(module):
    for t in (np.linspace(0, 0.3, 8), 0.7 + np.arange(5)*1.3e-3, [0.0, 0.1, 0.2]):
        assert _former(t)
        back, dt = _checked(module)(t)
        assert np.array_equal(back, t) and dt == np.diff(t)[0]


def test_t1_t3_the_grid_of_the_porous_solvers():
    """BDF2 only; a grid that the former test accepted has no nominal step, so its factor keys are the old ones."""
    for steps, length in ((8000, 1/60), (10000, 1.0), (100000, 1.0)):
        t = np.linspace(0, length, steps + 1)
        back, nominal = _porous_common.time_grid(t, "bdf2")
        assert np.array_equal(back, t) and nominal == t[1]
    for t in (np.linspace(0, 0.3, 8), np.arange(41)*1.3e-3):
        assert _porous_common.time_grid(t, "bdf2")[1] is None
    for t in _uneven():
        with pytest.raises(ValueError, match="uniformly spaced .* use 'backward_euler' for a graded grid"):
            _porous_common.time_grid(t, "bdf2")
        assert _porous_common.time_grid(t, "backward_euler")[1] is None


def _uneven():
    for steps in (100, 10000):
        for size in (1e-6, 1e-8, 2e-9):
            t = np.linspace(0, 1, steps + 1)
            t[steps//2] += size/steps
            yield t                                                              # one instant moved
            yield np.cumsum(np.r_[0, 1 + size*np.linspace(-1, 1, steps)])/steps  # steps that grow
    yield 1e6 + np.r_[0, np.cumsum(1e-9*(1 + 0.05*np.sin(np.arange(100))))]      # 5 % uneven, far from t = 0
    yield np.linspace(0, 1, 1001).astype(np.float32).astype(float)


def test_t2_t4_random_grids():
    rng = np.random.default_rng(0)
    former = 0
    for _ in range(20000):
        steps, length = int(10**rng.uniform(0.5, 4)), 10**rng.uniform(-12, 6)
        start = 0.0 if rng.random() < 0.7 else length*10**rng.uniform(-2, 3)*rng.choice([-1, 1])
        t = np.linspace(start, start + length, steps + 1) if rng.random() < 0.5 \
            else start + np.arange(steps + 1)*(length/steps)
        if _former(t):
            former += 1
            assert uniform_step(t) == np.diff(t)[0]
        elif EPS*np.max(np.abs(t)) <= 2e-10*length/steps:
            assert uniform_step(t) == t[1] - t[0]
    assert 5000 < former < 19000


# -- one solve per module through the new branch: the same problem started at 1000 s --------------------------------

def _level_set(t):
    return level_set.advect_level_set(lc.crossed_mesh(8, 8), time=t, advection_velocity=lambda x, y, t: lc.rotation(
        x, y, 0.0), initial_level_set=lc.circle(0.5, 0.5, 0.25)).level_set


def _machine(t):
    rotor, stator = rc.sl_meshes(96)
    return rotating_machine.solve_rotating_machine(
        rotor, stator, time=t, rotor_angle=2*np.pi/96*np.arange(len(t)), relative_permeability=rc.SL_MU,
        length=rc.LENGTH, integration_annulus_radii=(24*rc.MM, 26*rc.MM), permanent_magnet=rc.SL_MAGNET,
        windings=rc.SL_WINDING, prescribed_magnetic_vector_potential=rc.WALLS).torque


def _bars(t):
    mesh, conductors = tc.bars_mesh(40)
    return transient_eddy_current.solve_transient_eddy_current(
        mesh, time=t, electrical_conductivity=tc.SIGMA, conductors=conductors, current={"a": 1.0, "b": -1.0},
        prescribed_magnetic_vector_potential=tc.WALLS).magnetic_vector_potential


def _slab(t):
    return transient_eddy_current3d.solve_transient_eddy_current_3d(
        t3.slab_mesh(4)[0], time=t, electrical_conductivity=t3.SIGMA, flux_walls=["x0", "x1"],
        wall_vector_potential=lambda p, t: np.stack([0*p[:, 0], p[:, 0], 0*p[:, 0]], axis=1)).vector_potential


def _channel(t):
    return transient_navier_stokes.solve_transient_navier_stokes(
        rectangle_mesh(1.0, 1.0, 4, 4), mass_density=1.0, dynamic_viscosity=0.1, time=t,
        prescribed_velocity=dict.fromkeys(["left", "right"], (0.0, 0.0)),
        initial_velocity=lambda x, y: np.stack([0*x, 0*x], axis=-1),
        body_force_density=(0.0, 1.0)).velocity


def _channel3d(t):
    return transient_navier_stokes3d.solve_transient_navier_stokes_3d(
        box_mesh(1.0, 1.0, 1.0, 3, 2, 2), mass_density=1.0, dynamic_viscosity=0.1, time=t,
        prescribed_velocity=dict.fromkeys(["x0", "x1"], (0.0, 0.0, 0.0)), initial_velocity=np.zeros_like,
        body_force_density=(0.0, 1.0, 0.0)).velocity


def _beam(t):
    return fsi.solve_st_venant_kirchhoff_dynamic_2d(
        rectangle_mesh(2.0, 0.5, 4, 1), youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0, time=t,
        prescribed_displacement={"left": (0.0, 0.0)}, body_force_density=(0.0, 1e-3)).displacement


def _darcy(t):
    return porous_flow.solve_transient_darcy(
        rectangle_mesh(1.0, 1.0, 4, 4), permeability=1.0, dynamic_viscosity=1.0, storage_coefficient=1.0, time=t,
        initial_pore_pressure=1.0, prescribed_pore_pressure={"left": 0.0}).pore_pressure


def _biot(t):
    return poroelasticity.solve_poroelasticity(
        rectangle_mesh(1.0, 1.0, 3, 3), youngs_modulus=1.0, poisson_ratio=0.2, biot_coefficient=1.0,
        storage_coefficient=0.1, permeability=1.0, dynamic_viscosity=1.0, time=t,
        prescribed_displacement={("left", 0): 0.0, ("right", 0): 0.0, ("bottom", 1): 0.0},
        traction={"top": (0.0, -1.0)}, prescribed_pore_pressure={"top": 0.0}).pore_pressure


@pytest.mark.parametrize("solve", [_darcy, _biot])
def test_the_factorizations_do_not_grow_with_the_grid(solve, monkeypatch):
    """The steps of these grids differ by rounding; one factor serves backward Euler and one BDF2."""
    count, original = [], scipy.sparse.linalg.splu
    monkeypatch.setattr(scipy.sparse.linalg, "splu", lambda *a, **k: count.append(1) or original(*a, **k))
    for steps in (20, 80):
        t = 1000 + np.arange(steps + 1)*1e-3
        assert len({_porous_common.step_key(dt, 1.5) for dt in np.diff(t)}) == 2      # two factors of BDF2 by their own
        count.clear()
        solve(t)
        assert len(count) == 2


@pytest.mark.parametrize("solve", [_level_set, _machine, _bars, _slab, _channel, _channel3d, _beam, _darcy, _biot])
def test_t1_a_solve_far_from_zero(solve):
    t = np.arange(4)*1e-3
    assert _former(t) and not _former(1000 + t)
    near, far = solve(t), solve(1000 + t)
    assert np.max(np.abs(near)) > 0 and np.max(np.abs(far - near)) <= 1e-8*np.max(np.abs(near))
