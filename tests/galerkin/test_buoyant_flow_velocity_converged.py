# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A buoyant flow is returned with its velocity and temperature converged, not only its normalized residual.

A flow pushed through a channel that widens from a thin end: the pressure's terms there are so large that the residual
1e-10 was met before convection was balanced. The reference is the same discrete system after six more Newton solves.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import _buoyant_flow_stop
from galerkin import buoyant_flow as steady
from galerkin import transient_buoyant_flow as transient
from galerkin._buoyant_flow_stop import SETTLED, Settled
from galerkin.mesh import Mesh
from galerkin.property_laws import TemperatureLaw


def widening(thin, length, n=6):
    """A channel of the given length whose height grows from ``thin`` to 1 geometrically: crossed cells."""
    xs, ys = np.linspace(0, 1, 3 * n), np.linspace(0, 1, n)
    nx, ny = len(xs), len(ys)
    points = [(x, y) for x in xs for y in ys]
    tri = []
    for i in range(nx - 1):
        for j in range(ny - 1):
            a, b, c, d = i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1
            m = len(points)
            points.append(((xs[i] + xs[i + 1]) / 2, (ys[j] + ys[j + 1]) / 2))
            tri += [[a, b, m], [b, c, m], [c, d, m], [d, a, m]]
    q = np.array(points)
    nodes = np.stack([length * q[:, 0], thin ** (1 - q[:, 0]) * q[:, 1]], axis=1)
    left, right = np.arange(ny), (nx - 1) * ny + np.arange(ny)
    low, high = np.arange(nx) * ny, np.arange(nx) * ny + ny - 1
    edges = {"in": np.stack([left[:-1], left[1:]], 1), "out": np.stack([right[:-1], right[1:]], 1),
             "wall": np.concatenate([np.stack([low[:-1], low[1:]], 1), np.stack([high[:-1], high[1:]], 1)])}
    return Mesh(nodes, np.array(tri), {k: np.unique(v) for k, v in edges.items()}, edges,
                np.zeros(len(tri), int), ["fluid"])


def arguments(thin, viscosity=0.02):
    return dict(fluid_regions=("fluid",), mass_density=1.0, dynamic_viscosity=viscosity, thermal_conductivity=0.1,
                volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=1e-3, reference_temperature=300.0,
                gravitational_acceleration=(0.0, -9.81), prescribed_temperature={"in": 310.0},
                convection={"wall": (5.0, 290.0)},
                prescribed_velocity={"in": lambda x, y, t=0.0: np.stack([4 * (y / thin) * (1 - y / thin), 0 * y], -1),
                                     "wall": (0.0, 0.0)})


def further(system, u, pressure, temperature, solves=6):
    for _ in range(solves):
        _norm, vector, J = system.residual(u, pressure, 0.0, temperature, 1.0, jacobian=True)
        lu = splu(J, permc_spec="COLAMD")
        step = lu.solve(-vector)
        step += lu.solve(-vector - J @ step)
        u, pressure, _m, temperature = system.update(u, pressure, 0.0, temperature, step)
    return u, temperature


def offsets(monkeypatch):
    """Every accepted Newton run's distance from ``further``, over the largest speed and the temperature's range."""
    found = []

    def note(system, u, p, T, solves):
        U, reference = further(system, u, p, T)
        found.append((np.abs(u - U).max() / max(np.abs(U).max(), 1e-300),
                      np.abs(T - reference).max() / max(np.ptp(reference), 1e-300), solves))
    steady_newton, step_newton = steady._newton, transient._newton

    def one(system, state, s, iterations):
        out = steady_newton(system, state, s, iterations)
        if out[2] and s == 1.0:
            note(system, out[0][0], out[0][1], out[0][3], len(out[1]) - 1)
        return out

    def step(system, *args, **kwargs):
        out = step_newton(system, *args, **kwargs)
        note(system, out[0], out[1], out[2], len(out[3]) - 1)
        return out
    monkeypatch.setattr(steady, "_newton", one)
    monkeypatch.setattr(transient, "_newton", step)
    return found


def solve(kind, thin, length, **changes):
    mesh, data = widening(thin, length), {**arguments(thin), **changes}
    if kind == "steady":
        return steady.solve_buoyant_flow(mesh, **data)
    return transient.solve_transient_buoyant_flow(mesh, time=np.linspace(0, 1, 5), initial_temperature=300.0, **data)


def test_a_viscosity_that_depends_on_the_temperature_is_converged_too(monkeypatch):
    """The path of a temperature law judges its state alike."""
    law = TemperatureLaw(lambda T: 0.005 * (T / 300.0) ** 0.7, (200.0, 400.0))
    found = offsets(monkeypatch)
    solve("steady", 1e-4, 50.0, dynamic_viscosity=law)
    assert found and max(max(u, t) for u, t, _n in found) < 1e-7
    found.clear()
    monkeypatch.setattr(Settled, "__call__", lambda self, *state: True)
    solve("steady", 1e-4, 50.0, dynamic_viscosity=law)
    assert max(max(u, t) for u, t, _n in found) > 1e-6


@pytest.mark.parametrize("kind", ["steady", "transient"])
@pytest.mark.parametrize("thin, length", [(1e-4, 50.0), (1e-4, 16.6), (3e-5, 10.0)])
def test_the_velocity_and_the_temperature_are_converged(monkeypatch, kind, thin, length):
    found = offsets(monkeypatch)
    solve(kind, thin, length, dynamic_viscosity=0.005)
    assert found and max(max(u, t) for u, t, _n in found) < 1e-7
    solves = [n for _u, _t, n in found]
    found.clear()
    monkeypatch.setattr(Settled, "__call__", lambda self, *state: True)          # the residual's test alone
    solve(kind, thin, length, dynamic_viscosity=0.005)
    assert max(max(u, t) for u, t, _n in found) > 1e-6                           # the case would show the defect
    assert len(found) == len(solves) and all(b - a <= 3 for b, a in zip(solves, [n for _u, _t, n in found]))


def test_the_temperature_is_judged_too(monkeypatch):
    """With the velocity's estimate alone a transient step ends with the temperature off by more than 1e-8."""
    everything = Settled._groups
    monkeypatch.setattr(Settled, "_groups", lambda self, u, t: [g for g in everything(self, u, t)
                                                                if g[0] != "temperature"])
    found = offsets(monkeypatch)
    solve("transient", 1e-4, 16.6, dynamic_viscosity=0.005)
    assert max(t for _u, t, _n in found) > 1e-8
    found.clear()
    monkeypatch.setattr(Settled, "_groups", everything)
    solve("transient", 1e-4, 16.6, dynamic_viscosity=0.005)
    assert max(t for _u, t, _n in found) < 1e-8


@pytest.mark.parametrize("kind", ["steady", "transient"])
def test_a_flow_that_does_not_settle_says_so(monkeypatch, kind):
    """No estimate is small enough and none will do: the error names the velocity, not the residual."""
    monkeypatch.setattr(_buoyant_flow_stop, "SETTLED", 0.0)
    monkeypatch.setattr(_buoyant_flow_stop, "USABLE", 0.0)
    monkeypatch.setattr(np.random, "default_rng", lambda seed: SimpleNamespace(
        choice=lambda values, size: np.zeros(size)))                              # nothing is rounding
    monkeypatch.setattr(steady, "Settled", lambda system: Settled(system, 0.0))
    monkeypatch.setattr(transient, "Settled", lambda system, bound: Settled(system, 0.0))
    error = steady.BuoyantFlowConvergenceError if kind == "steady" else transient.TransientBuoyantFlowConvergenceError
    with pytest.raises(error, match="velocity or the temperature is not converged"):
        solve(kind, 1e-3, 4.0)


@pytest.mark.parametrize("kind", ["steady", "transient"])
def test_the_best_state_is_returned_when_further_solves_gain_nothing(monkeypatch, kind):
    """An estimate that never reaches the bound but will do: the solves end and the best state comes back.

    How many solves gain something is decided by rounding: over 24 viscosities 1e-12 apart it was 4 to 15, one above 12, and
    as many before the terms were assembled another way. So the middle one of three such runs is judged."""
    monkeypatch.setattr(np.random, "default_rng", lambda seed: SimpleNamespace(choice=lambda values, size: np.zeros(size)))
    monkeypatch.setattr(steady, "Settled", lambda system: Settled(system, 0.0))
    monkeypatch.setattr(transient, "Settled", lambda system, bound: Settled(system, 0.0))
    found = offsets(monkeypatch)
    solves = []
    for k in range(3):
        found.clear()
        solve(kind, 1e-3, 4.0, dynamic_viscosity=0.02 * (1 + k * 1e-12))
        assert max(max(u, t) for u, t, _n in found) < 1e-9
        solves.append(max(n for _u, _t, n in found))
    assert sorted(solves)[1] <= 12, solves


def cavity(kind, hot, cold, gravity=9.81):
    """A closed unit square of air-like fluid at 300 K between two walls."""
    mesh = widening(1.0, 1.0)
    data = dict(fluid_regions=("fluid",), mass_density=1.0, dynamic_viscosity=1e-2, thermal_conductivity=1e-2,
                volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=3e-3, reference_temperature=300.0,
                gravitational_acceleration=(0.0, -gravity), prescribed_temperature={"in": hot, "out": cold},
                prescribed_velocity={tag: (0.0, 0.0) for tag in ("in", "out", "wall")})
    if kind == "steady":
        return steady.solve_buoyant_flow(mesh, **data)
    return transient.solve_transient_buoyant_flow(mesh, time=np.linspace(0, 1, 5), initial_temperature=300.0, **data)


@pytest.mark.parametrize("kind", ["steady", "transient"])
@pytest.mark.parametrize("hot, cold", [(300.0, 300.0), (300.0 + 1e-7, 300.0), (310.0, 300.0)])
def test_rest_and_small_differences_are_not_refused(monkeypatch, kind, hot, cold):
    """Where the speed, or the range of the temperature, is near rounding the estimate is too: no refusal, and at most
    two more solves than the residual's test takes."""
    found = offsets(monkeypatch)
    cavity(kind, hot, cold)
    solves = [n for _u, _t, n in found]
    found.clear()
    monkeypatch.setattr(Settled, "__call__", lambda self, *state: True)
    cavity(kind, hot, cold)
    assert len(found) == len(solves) and all(b - a <= 2 for b, a in zip(solves, [n for _u, _t, n in found]))


def test_an_estimate_at_the_rounding_of_the_terms_is_accepted_once_it_stops_falling():
    """One velocity row, one pressure row and one temperature row whose factors return the right-hand side: an estimate
    of 1e-7 where roundings of the terms do 1e-6 is taken at the second state, not at the first."""
    system = SimpleNamespace(parts=[SimpleNamespace(free_u=np.arange(1))], free_p=np.arange(1),
                             velocity_slice=lambda part: slice(0, 1), terms=np.array([1e-6, 0, 0]) / np.finfo(float).eps)
    settled = Settled(system)
    state, factors = (np.ones(1), None, np.array([300.0, 310.0])), SimpleNamespace(solve=lambda rhs: rhs)
    residual = np.array([1e-7, 0, 0])
    assert not settled(factors, residual, state) and settled(factors, residual, state)
    system.terms = system.terms * 1e-3                                           # far above rounding: never
    settled = Settled(system)
    assert not any(settled(factors, residual, state) for _ in range(5))
    assert settled.idle and settled.best is state


def test_a_looser_newton_tolerance_loosens_the_bound_alike(monkeypatch):
    bounds = []
    real = Settled.__init__

    def keep(self, system, bound=SETTLED):
        bounds.append(bound)
        real(self, system, bound)
    monkeypatch.setattr(Settled, "__init__", keep)
    for tolerance in (1e-12, 1e-10, 1e-6):
        solve("transient", 1e-3, 4.0, newton_tolerance=tolerance)
    assert bounds == pytest.approx([1e-8] * 8 + [1e-4] * 4)


def test_a_start_that_meets_the_residual_is_judged_too(monkeypatch):
    """The state the residual's test alone ended with, given back as ``initial``: it came back after no solve, 1 % off."""
    mesh, data = widening(1e-4, 50.0), arguments(1e-4, viscosity=0.005)
    judge = Settled.__call__
    monkeypatch.setattr(Settled, "__call__", lambda self, *state: True)
    early = steady.solve_buoyant_flow(mesh, **data)
    monkeypatch.setattr(Settled, "__call__", judge)
    right = steady.solve_buoyant_flow(mesh, **data)
    again = steady.solve_buoyant_flow(mesh, initial=early, **data)
    off = lambda a: np.abs(a.velocity - right.velocity).max()/np.abs(right.velocity).max()
    assert off(early) > 1e-3 and off(again) < 1e-7 and len(again.newton_residuals) > 1
    kept = steady.solve_buoyant_flow(mesh, initial=right, **data)                       # a converged start stays as it is
    assert np.array_equal(kept.velocity, right.velocity) and len(kept.newton_residuals) == 1
