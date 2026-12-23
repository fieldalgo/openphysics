# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steady flow stops when its velocity has converged too (galerkin._flow_residual.Settled).

Pushed through a long thin channel, the pressure's terms are so large that the Stokes velocity met the normalized residual
1e-10 with convection missing: off by up to 9e-4 of the largest speed. Registered before the measurements: three cases found
before and sixty fixed random ones right to 1e-7 or ten times the rounding of the system, none refused, at most three
steps more. Eight of the random ones run here; the largest error of all 63 was 9e-9.
"""
import numpy as np
import pytest

import galerkin.navier_stokes as steady
from galerkin import _flow_residual
from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow
from galerkin.stokes import solve_stokes
from test_pressure_error_estimate import bulk_with_channel

FOUND = [(100.0, 1e-2, 10.0), (100.0, 1e-3, 1.0), (1.0, 1e-3, 1.0)]
#: of the registered sixty, seven the residual alone left 9e-7 to 9e-4 off, and one it did not: (length, h, Re)
RANDOM = [(2.73, 2.6e-3, 22.1), (50.9, 2.5e-3, 4.6), (83.6, 2.8e-3, 8.63), (36.6, 2e-3, 3.66), (5.48, 2.4e-3, 1.07),
          (1.55, 1.1e-3, 10.5), (83.2, 7.2e-2, 22.9), (10.1, 5.9e-2, 3.78)]


def push(x, y):
    return np.stack([0*x, -4*x*(1 - x)], axis=-1)


HELD = {"top": push, "wall": (0.0, 0.0)}


def solved(length, h, reynolds, scale=1.0):
    return steady._solve(bulk_with_channel(h, length), mass_density=scale*reynolds, dynamic_viscosity=scale,
                         prescribed_velocity=HELD)


def error_and_floor(problem, u):
    """The velocity's error against eight more Newton steps, and the last of their updates, over the largest speed."""
    v, update = u.copy(), np.inf
    for _ in range(8):
        C = problem.oseen(v)
        w, *_ = problem.solve(problem.A + C + problem.newton_part(v), problem.load + C @ v)
        update, v = np.max(np.abs(w - v)), w
    speed = np.max(np.abs(v))
    return np.max(np.abs(u - v))/speed, update/speed


@pytest.mark.parametrize("length,h,reynolds", FOUND + RANDOM)
def test_the_velocity_has_converged(length, h, reynolds):
    problem, u, _p, _m, _r, history = solved(length, h, reynolds)
    estimate = np.max(np.abs(problem.error()[0]))/np.max(np.abs(u))
    error, floor = error_and_floor(problem, u)
    assert history[-1] <= 1e-10
    assert error <= max(1e-7, 10*floor), (error, floor)
    if error > max(1e-11, 3*floor):
        assert 0.05 <= estimate/error <= 20, (estimate, error)


def test_injection_the_residual_alone_stops_too_early(monkeypatch):
    monkeypatch.setattr(_flow_residual, "VELOCITY", np.inf)
    wrong = 0
    for case in FOUND:
        problem, u, *_ = solved(*case)
        error, floor = error_and_floor(problem, u)
        wrong += error > max(1e-7, 10*floor)
    assert wrong >= 2


def test_a_flow_without_a_thin_channel_keeps_its_bits(monkeypatch):
    first = solved(1.0, 0.2, 10.0)
    monkeypatch.setattr(_flow_residual, "VELOCITY", np.inf)
    second = solved(1.0, 0.2, 10.0)
    assert np.array_equal(first[1], second[1]) and np.array_equal(first[2], second[2]) and first[5] == second[5]


def test_units_that_differ_by_powers_of_two_take_the_same_steps():
    one = solved(100.0, 1e-3, 1.0)
    for scale in (2.0**-20, 2.0**20):
        other = solved(100.0, 1e-3, 1.0, scale)
        assert np.array_equal(one[1], other[1]) and len(one[5]) == len(other[5])


def test_a_non_newtonian_flow_is_asked_too(monkeypatch):
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    mesh = bulk_with_channel(1e-3, 100.0)

    def flow():
        return solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=1.0, prescribed_velocity=HELD)
    right = flow()
    monkeypatch.setattr(_flow_residual, "VELOCITY", 1e-12)                       # out of reach: stops at the rounding
    best = flow()
    speed = np.max(np.abs(best.velocity))
    assert best.iteration_count <= 30 and best.newton_residuals[-1] <= 1e-10
    assert np.max(np.abs(right.velocity - best.velocity)) <= 1e-7*speed


def test_without_density_the_stokes_velocity_is_taken_as_it_is():
    mesh = bulk_with_channel(1e-2)
    flow = steady.solve_navier_stokes(mesh, mass_density=0.0, dynamic_viscosity=1.0, prescribed_velocity=HELD)
    creeping = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=HELD)
    assert flow.iteration_count == 0 and np.array_equal(flow.velocity, creeping.velocity)


def test_the_rule_itself():
    speed = np.array([2.0, -1.0])
    rule = _flow_residual.Settled()
    assert rule(None, speed) and rule((np.array([1e-9]), None), speed)
    first = (np.array([1e-3]), None)
    assert not rule(first, speed) and not rule(first, speed)                      # the same state twice is one judgement
    assert not rule((np.array([1e-5]), None), speed)
    assert rule((np.array([0.9e-5]), None), speed)                                # no longer halved: rounding
    with pytest.raises(ValueError, match="rounding leaves the velocity uncertain"):
        stuck = _flow_residual.Settled()
        stuck((np.array([1e-2]), None), speed)
        stuck((np.array([0.9e-2]), None), speed)
    assert _flow_residual.Settled()((np.array([1.0]), None), np.array([1e-20]), at_rest=True)
