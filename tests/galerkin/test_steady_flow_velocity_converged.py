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
from galerkin import _flow_residual, _stokes_common
from galerkin.non_newtonian import Carreau, NonNewtonianConvergenceError, solve_non_newtonian_flow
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


@pytest.mark.parametrize("density", [1.0, 10.0])                    # 10: its estimate jumps up twice before it converges
def test_a_non_newtonian_flow_is_asked_too(monkeypatch, density):
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    mesh = bulk_with_channel(1e-3, 100.0)

    def flow():
        return solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=density, prescribed_velocity=HELD)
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


class Estimated:
    """A problem whose velocity estimates are given, and what roundings do to its velocity; the largest speed is 2."""
    at_rest, solver, earlier_speed = False, "Navier–Stokes", 0.0

    def __init__(self, rounding, *estimates):
        self.size, self.states, self.now = rounding, iter(estimates), None

    def error(self):
        return self.now

    def rounding(self):
        return [(np.array([2*self.size]), None)]

    def judged(self):
        rule, out = _flow_residual.Settled(self), []
        for x in self.states:
            self.now = (np.array([2*x]), None)
            out.append(rule(np.array([2.0, -1.0])))
            assert out[-1] or not rule(np.array([2.0, -1.0]))                     # the same state again is one judgement
        return out, rule.usable


def test_the_rule_itself():
    assert Estimated(0.0, 0.9e-8).judged() == ([True], True)
    assert Estimated(1e-5, 1e-3, 1e-5, 0.9e-5).judged() == ([False, False, True], True)               # at the rounding
    assert Estimated(1e-7, 1e-3, 1e-5, 0.9e-5, 2e-5).judged() == ([False]*4, True)                     # above it: goes on
    assert Estimated(1e-7, 1e-2, 1.1e-2, 1.2e-2, 1e-2, 2e-2).judged() == ([False]*5, False)            # not rounding: no refusal
    with pytest.raises(ValueError, match="Navier–Stokes solve refused: rounding leaves the velocity uncertain"):
        Estimated(1e-1, 1e-2, 1.1e-2, 1e-2, 1.2e-2).judged()
    rest = Estimated(0.0, 1.0)
    rest.at_rest = True
    assert rest.judged() == ([True], True)
    rest.states, rest.error = iter([1.0]), lambda: None                           # no factors, no estimate
    assert rest.judged() == ([True], True)


def test_a_newton_that_is_only_slow_at_first_is_not_taken_for_rounding():
    """The estimates of an independent review's flow through two chambers at Re 40: refused at the second value before."""
    slow = [4.0e-4, 2.1e-4, 8.9e-5, 6.4e-5, 5.7e-6, 6.9e-8, 2.8e-9]
    assert Estimated(1e-6, *slow).judged() == ([False]*6 + [True], True)


def test_a_refusal_names_the_flow():
    """A step's linear solve refuses, not a Stokes flow; the text names the solve the caller made."""
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    mesh = bulk_with_channel(1e-7, 100.0)
    for solve, name, fluid in ((solve_stokes, "Stokes", {"dynamic_viscosity": 1.0}),
                               (steady.solve_navier_stokes, "Navier–Stokes", {"dynamic_viscosity": 1.0, "mass_density": 1.0}),
                               (solve_non_newtonian_flow, "Non-Newtonian", {"viscosity_model": law, "mass_density": 1.0})):
        with pytest.raises(ValueError, match=f"^{name} solve refused: rounding leaves the velocity uncertain"):
            solve(mesh, prescribed_velocity=HELD, **fluid)


def test_a_velocity_that_does_not_converge_is_not_returned(monkeypatch):
    monkeypatch.setattr(steady, "_NEWTON_STEPS", 0)                               # the Stokes velocity, 5e-4 off
    with pytest.raises(steady.NavierStokesConvergenceError, match="the velocity is not converged"):
        solved(100.0, 1e-3, 1.0)


@pytest.mark.parametrize("density,refused", [(1.0, True), (0.1, False)])         # estimates 2.0e-4 and 2.4e-5
def test_a_non_newtonian_flow_that_cannot_go_on_is_judged_as_it_is(monkeypatch, density, refused):
    """Its further Newton steps made to fail: the state comes back only if its velocity is right to 1e-4."""
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    solve, calls = _stokes_common.Stokes.solve, []

    def failing(self, *args, **kwargs):
        calls.append(1)
        if len(calls) > 2:
            raise ValueError("made to fail")
        return solve(self, *args, **kwargs)
    monkeypatch.setattr(_stokes_common.Stokes, "solve", failing)

    def flow():
        return solve_non_newtonian_flow(bulk_with_channel(1e-3, 100.0), viscosity_model=law, mass_density=density,
                                        prescribed_velocity=HELD)
    if refused:
        with pytest.raises(NonNewtonianConvergenceError, match="with a converged velocity"):
            flow()
    else:
        assert flow().newton_residuals[-1] <= 1e-10


# -- time steps ------------------------------------------------------------------------------------

def pushed_in_time(length=82.1, h=2.3e-3, reynolds=22.4, step=2.6e-3, **options):
    """From rest, three steps; the residual alone left the worst of the registered runs 4e-4 off."""
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    return solve_transient_navier_stokes(
        bulk_with_channel(h, length), mass_density=reynolds, dynamic_viscosity=1.0, time=step*np.arange(4),
        initial_velocity=lambda x, y: np.stack([0*x, 0*x], axis=-1),
        prescribed_velocity={"top": lambda x, y, t: push(x, y), "wall": (0.0, 0.0)}, **options).velocity


def two_phase(jacobian):
    from galerkin.level_set import solve_two_phase_flow
    return solve_two_phase_flow(
        bulk_with_channel(3.1e-3, 2.32, n=22), time=0.02*np.arange(3), mass_density=(26.4, 0.264),
        initial_level_set=lambda x, y: np.hypot(x - 0.5, y - 0.5) - 0.25, dynamic_viscosity=(1.0, 0.01),
        surface_tension=0.1, prescribed_velocity=HELD, newton_jacobian=jacobian).velocity


def moving():
    return pushed_in_time(mesh_displacement=lambda x, y, t: np.stack([0.02*np.sin(t/2.6e-3)*x*(1 - x)*(x < 1)*y, 0*y], axis=-1))


@pytest.mark.parametrize("run", [pushed_in_time, moving, lambda: two_phase("exact")], ids=["fixed mesh", "moving mesh", "two-phase"])
def test_every_time_step_has_a_converged_velocity(monkeypatch, run):
    def distance(a, b):
        return np.max(np.abs(a - b))/np.max(np.abs(b))
    found = run()
    monkeypatch.setattr(_flow_residual.Settled, "__call__", lambda self, velocity: True)
    monkeypatch.setattr(_flow_residual, "BALANCE", np.inf)          # nor the solve more that an open balance asks for
    early = run()

    def three_more(self, velocity):
        self.asked = getattr(self, "asked", -1) + 1
        return self.asked >= 3
    monkeypatch.setattr(_flow_residual.Settled, "__call__", three_more)
    best = run()
    assert distance(found, best) <= 1e-7 < 1e-6 < distance(early, best)


def test_a_reused_jacobian_asks_for_the_velocity_too():
    assert np.max(np.abs(two_phase("reused") - two_phase("exact"))) <= 1e-7*np.max(np.abs(two_phase("exact")))


def test_a_step_whose_velocity_does_not_converge_is_named(monkeypatch):
    import galerkin.transient_navier_stokes as transient
    monkeypatch.setattr(transient, "_NEWTON_STEPS", 2)
    with pytest.raises(transient.TransientNavierStokesConvergenceError, match="time step 1 .*the velocity is not converged"):
        pushed_in_time()


def test_a_weight_does_not_end_a_long_step_early(monkeypatch):
    """Water in a closed 10 mm box whose lid moves at 1 nm/s, from 1 um/s, in steps of 1e8 s. The weight is balanced by the
    pressure, but it is in the scale of the residual: the residual alone took the velocity 1.6e-2 of its size off. The bound
    is that of the rule: 1e-8 of the speed the step starts from, here 1e-5 of the last speed."""
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    from stokes_cases import box_mesh
    side, lid, still = 0.01, 1e-9, (0.0, 0.0)

    def run(gravity):
        def start(x, y):
            a, b = np.pi*x/side, np.pi*y/side
            return 1e-6*np.stack([np.sin(a)**2*np.sin(2*b), -np.sin(2*a)*np.sin(b)**2], axis=-1)
        return solve_transient_navier_stokes(
            box_mesh(side, side, 8, 8), mass_density=1000.0, dynamic_viscosity=1e-3, time=[0.0, 1e8, 2e8],
            initial_velocity=start, body_force_density=(0.0, -1000*gravity),
            prescribed_velocity={"top": lambda x, y, t: np.stack([4*lid*x/side*(1 - x/side), 0*x], axis=-1),
                                 "left": still, "right": still, "bottom": still}).velocity[-1]

    def distance():
        level = run(0.0)
        return np.max(np.abs(run(9.81) - level))/np.max(np.abs(level))
    found = distance()
    monkeypatch.setattr(_flow_residual.Settled, "__call__", lambda self, velocity: True)
    early = distance()
    assert found <= 1e-5 and early > 1e-3


def test_a_reused_jacobian_still_refuses_an_uncertain_flow_that_moves():
    """The rest test of the reused path (stage 3's B1) passes a fluid at rest only: a pushed flow through a channel
    1e-7 thin is still not returned, its velocity uncertain by far more than 1e-4 of the largest speed."""
    from galerkin.level_set import TwoPhaseFlowConvergenceError, solve_two_phase_flow
    with pytest.raises(TwoPhaseFlowConvergenceError, match="the velocity is not converged, uncertain by"):
        solve_two_phase_flow(bulk_with_channel(1e-7, 2.32, n=22), time=0.02*np.arange(3), mass_density=(1.0, 1.0),
                             initial_level_set=lambda x, y: np.hypot(x - 0.5, y - 0.5) - 0.25,
                             dynamic_viscosity=(1.0, 1.0), surface_tension=0.0, prescribed_velocity=HELD,
                             newton_jacobian="reused")
