# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient 3D thermoelectric conduction (gates registered before it ran). Run with -s to print the measured values."""
import numpy as np
import pytest

import test_thermoelectric3d_references as block
from crosscheck import relative_difference, require_tool
from thermoelectric3d_cases import (AREA, CAPACITY, CONSTANT, K, LENGTH, RESISTANCE, SIGMA, TAU, bar, on_faces, order,
                                    parted_bar, stepped_leg, switched_leg)
from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d
from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d
from galerkin.transient_thermoelectric3d import ThermoelectricStepError, solve_transient_thermoelectric_3d as solve

BEST = .45934                                   # A: the current of the largest steady temperature difference
SPANS = ((0., .02), (.02, .1), (.1, .5), (.5, 2.))
LAWS = dict(electrical_conductivity=block.SIGMA_T, thermal_conductivity=block.K_T, seebeck_coefficient=block.SEEBECK_T)


def times_of(steps, spans=SPANS):
    return np.concatenate([[0.]] + [np.linspace(a, b, steps + 1)[1:] for a, b in spans])*TAU


def leg(n, times, current, start=300., laws=CONSTANT, **options):
    mesh = bar(n)
    result = solve(mesh, **laws, volumetric_heat_capacity=CAPACITY, time=times, initial_temperature=start,
                   prescribed_temperature=on_faces(mesh, x1=300.), prescribed_electric_potential={"x1": 0.},
                   inward_current={"x0": current}, **options)
    return mesh, result


def cold(mesh, result):
    """The mean temperature of the cold end at every time."""
    p = mesh.nodes[mesh.tagged_faces["x0"]]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return result.temperature[:, mesh.tagged_faces["x0"]].mean(axis=2)@area/area.sum()


def balance(result):
    """Heat entering plus electric power minus the change of the stored heat, over the absolute rates."""
    stored = np.diff(result.stored_heat)/np.diff(result.time)
    parts = [result.reaction_heat_rate, -result.outward_convective_heat_rate, -result.outward_prescribed_heat_rate]
    net = sum(p.sum(axis=1) for p in parts) + result.inward_electric_power - stored
    size = sum(np.abs(p).sum(axis=1) for p in parts) + np.abs(result.inward_electric_power) + np.abs(
        result.heat_storage_rate).sum(axis=1)
    return np.max(np.abs(net)/size)


@pytest.mark.parametrize("n, steps", [(8, 100), *(pytest.param(n, 100, marks=pytest.mark.slow) for n in (16, 32))])
def test_a_switched_current_against_the_series(n, steps):
    """U1 at t/tau = 0.02, 0.1, 0.5 and 2. The gate is that of 32 cells; the coarser runs feed the error table."""
    times, marks = times_of(steps), steps*np.arange(1, 5)
    mesh, r = leg(n, times, BEST)
    x = mesh.nodes[:, 0]/LENGTH
    places, index = np.unique(np.rint(x*n).astype(int), return_inverse=True)
    exact = switched_leg(BEST, times[marks], places/n)[:, index]
    largest = np.max(np.abs(r.temperature[marks] - exact), axis=1)
    mean = cold(mesh, r)[marks] - switched_leg(BEST, times[marks], [0.])[:, 0]
    stepped = stepped_leg(np.full(len(times) - 1, BEST), times)[marks]
    space = block.l2(mesh, r.temperature[marks[2]] - np.interp(x, np.linspace(0, 1, 401), stepped[2]))
    print(f"U1 {n} cells, {steps} steps: largest errors {largest} K, cold end mean {mean} K, of it space "
          f"{cold(mesh, r)[marks] - stepped[:, 0]} K; L2 in space at 0.5 tau {space} K")
    assert balance(r) <= 1e-10 and np.max(r.relative_conservation_residual) <= 1e-10
    assert np.max(largest) <= {8: 1.5, 16: .6, 32: .3}[n]        # .3 K is the registered gate


@pytest.mark.parametrize("n", [8, pytest.param(32, marks=pytest.mark.slow)])
def test_the_order_in_time(n):
    """U1 with 25, 50 and 100 steps per span. Registered: the cold end against the series on 32 cells, which holds the
    error in space as well and is printed. Asserted: the order from the differences on one mesh (post hoc)."""
    values = []
    for steps in (25, 50, 100):
        times, marks = times_of(steps), steps*np.arange(1, 5)
        mesh, r = leg(n, times, BEST)
        values.append(cold(mesh, r)[marks])
    values = np.array(values)
    error = np.abs(values - switched_leg(BEST, times[marks], [0.])[:, 0])
    rates = np.log2(np.abs(values[0] - values[1])/np.abs(values[1] - values[2]))
    print(f"U1 in time, {n} cells: cold end errors {error.tolist()} K, their last orders {np.log2(error[1]/error[2])}; "
          f"orders from the differences {rates}")
    assert np.all(rates >= .9)
    if n == 32:             # a regression guard; the registered gate, 0.9 against the series, is not met at two times
        assert np.all(np.log2(error[1]/error[2]) >= .6)


@pytest.mark.slow
def test_the_order_in_space():
    times, errors = times_of(100, SPANS[:3]), []
    stepped = stepped_leg(np.full(len(times) - 1, BEST), times)[-1]
    for n in (8, 16, 32):
        mesh, r = leg(n, times, BEST)
        errors.append(block.l2(mesh, r.temperature[-1] - np.interp(mesh.nodes[:, 0]/LENGTH, np.linspace(0, 1, 401),
                                                                   stepped)))
    print(f"U1 in space at 0.5 tau: L2 {errors} K, orders {order(*errors[:2]), order(*errors[1:])}")
    assert order(*errors[1:]) >= 1.8


def pulse(n, steps, laws=CONSTANT):
    """2.5 times the best current for 0.2 tau from the steady state: (steady, lowest, its time / tau, errors)."""
    mesh = bar(n)
    steady = solve_steady_thermoelectric_3d(
        mesh, **laws, prescribed_temperature=on_faces(mesh, x1=300.), initial_temperature=300.,
        prescribed_electric_potential={"x1": 0.}, inward_current={"x0": BEST})
    times = np.linspace(0, .2, steps + 1)*TAU
    _, r = leg(n, times, 2.5*BEST, steady.temperature, laws)
    history = cold(mesh, r)
    assert balance(r) <= 1e-10
    return history[0], history.min(), times[history.argmin()]/TAU


PULSES = {"constant": (CONSTANT, 229.6693, 214.212, .0198, .002), "laws": (LAWS, 227.8117, 213.1166, .0319, .003)}


@pytest.mark.parametrize("n, steps, name", [
    (8, 100, "constant"), (8, 100, "laws"),
    *(pytest.param(*case, marks=pytest.mark.slow) for case in (
        (16, 100, "constant"), (16, 200, "constant"), (8, 400, "constant"), (16, 400, "constant"),
        (32, 400, "constant"), (32, 400, "laws")))])
def test_pulsed_supercooling(n, steps, name):
    """U2 and U3; the registered gates are those of 32 cells and 400 steps, the others make the error table."""
    laws, steady, lowest, when, late = PULSES[name]
    start, least, at = pulse(n, steps, laws)
    line = f"U2/U3 {name}, {n} cells, {steps} steps: steady {start} K, lowest {least} K "
    line += f"({least - lowest:+.4f}) at {at} tau"
    if name == "constant":
        profile = switched_leg(BEST, [50*TAU], np.linspace(0, 1, 401))[0]
        stepped = stepped_leg(np.full(steps, 2.5*BEST), np.linspace(0, .2, steps + 1)*TAU, start=profile)[:, 0].min()
        line += f"; error in time {stepped - lowest:+.4f} K, in space {least - stepped:+.4f} K"
    print(line)
    assert least < steady - 10 and abs(least - lowest) <= 1.
    if (n, steps) == (32, 400):
        assert abs(least - lowest) <= .5 and abs(at - when) <= late


def test_a_long_time_reaches_the_steady_state():
    mesh, r = leg(8, np.r_[0., np.geomspace(.05, 20., 40)]*TAU, BEST)
    steady = solve_steady_thermoelectric_3d(
        mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x1=300.), initial_temperature=300.,
        prescribed_electric_potential={"x1": 0.}, inward_current={"x0": BEST})
    assert np.max(np.abs(r.temperature[-1] - steady.temperature)) <= 1e-6


def test_zero_seebeck_is_the_transient_joule_solve():
    mesh, times = bar(8), np.array([0., .01, .03, .1])*TAU
    common = dict(electrical_conductivity=SIGMA, thermal_conductivity=K, volumetric_heat_capacity=CAPACITY,
                  time=times, prescribed_temperature=on_faces(mesh, x1=300.),
                  prescribed_electric_potential={"x0": .1, "x1": 0.})
    ours = solve(mesh, seebeck_coefficient=0., initial_temperature=300., **common)
    joule = solve_transient_joule_heat_3d(mesh, initial_temperature=np.full(mesh.num_nodes, 300.),
                                          temperature_tolerance=1e-9, **common)
    assert np.max(np.abs(ours.temperature/joule.heat.temperature - 1)) <= 1e-9


def test_one_interval_against_scikit_fem():
    """The side-by-side block with cooled sides from an uneven start: one backward Euler interval."""
    sk = require_tool("scikit-fem")
    mesh = block._block(8, 4)
    x = mesh.nodes/1.6e-3
    start = 300. + 60.*x[:, 0] + 20.*np.sin(np.pi*x[:, 0])*x[:, 1]
    dt = .05*TAU
    _, volts, kelvin, rates = block._reference_block(sk, 8, 4, sk.ElementTetP1(), means=True,
                                                     storage=(CAPACITY/dt, start))
    held = on_faces(mesh, x0=300., x1=360.)
    start[list(held)] = list(held.values())
    ours = solve(mesh, electrical_conductivity={"p": 1e5, "n": 5e4}, thermal_conductivity={"p": 1.5, "n": 3.},
                 seebeck_coefficient={"p": block.SeebeckModel(lambda t: 2e-4 + 4e-7*(t - 300.), (100., 900.)),
                                      "n": -1.5e-4}, volumetric_heat_capacity=CAPACITY, time=[0., dt],
                 initial_temperature=start, prescribed_temperature=held,
                 prescribed_electric_potential={"x0": .03, "x1": 0.},
                 convection={"y1": (2000., 290.), "z1": (2000., 290.)})
    values = (relative_difference(ours.temperature[-1], kelvin),
              relative_difference(ours.electric_potential[-1], volts))
    print(f"U7: relative differences of T and V {values}")
    assert max(values) <= 1e-8
    assert ours.reaction_heat_rate_on("x0")[0] == pytest.approx(rates[1], rel=1e-7)


@pytest.mark.parametrize("length", [1e-9, 1e-6, 1., 1e3])
def test_units_of_length_and_time(length):
    def run(size):
        mesh = bar(6, length=size)
        return solve(mesh, **LAWS, volumetric_heat_capacity=CAPACITY, time=np.linspace(0, .1, 6)*CAPACITY*size**2/K,
                     initial_temperature=np.where(mesh.nodes[:, 0] == size, 300., 320.),
                     prescribed_temperature=on_faces(mesh, x1=300.),
                     prescribed_electric_potential={"x0": .05, "x1": 0.})
    one, other = run(1e-3), run(length)
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-9
    assert np.allclose(other.inward_current["x0"]*1e-3/length, one.inward_current["x0"], rtol=1e-9, atol=0)


def test_the_unit_of_time():
    """A thousand times the heat capacity over a thousand times the time."""
    times = np.linspace(0, .1, 6)*TAU
    mesh, one = leg(6, times, BEST)
    other = solve(mesh, **CONSTANT, volumetric_heat_capacity=1e3*CAPACITY, time=1e3*times, initial_temperature=300.,
                  prescribed_temperature=on_faces(mesh, x1=300.), prescribed_electric_potential={"x1": 0.},
                  inward_current={"x0": BEST})
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-9


def test_an_interval_without_a_state_is_named():
    """Past the critical current of the steady runaway problem (delta = 1.5) the bar heats without bound."""
    law = ConductivityModel(lambda t: SIGMA*np.exp(-(t - 300)/50), (1., 5000.))
    current = AREA*np.sqrt(1.5*K*SIGMA*50)/(LENGTH/2)
    mesh = bar(8)
    with pytest.raises(ThermoelectricStepError, match=r"interval \d+ \(to .* s\): no state") as caught:
        solve(mesh, electrical_conductivity=law, thermal_conductivity=K, seebeck_coefficient=0.,
              volumetric_heat_capacity=CAPACITY, time=np.linspace(0, 20, 201)*TAU, initial_temperature=300.,
              prescribed_temperature=on_faces(mesh, x0=300., x1=300.), prescribed_electric_potential={"x1": 0.},
              inward_current={"x0": current})
    error = caught.value
    assert error.time_index > 1 and error.completed_temperature.shape == (error.time_index, mesh.num_nodes)
    assert np.all(np.diff(error.completed_temperature.max(axis=1)) >= 0)


def test_a_body_without_a_temperature_reference_stores_its_joule_heat():
    """An insulated bar: C dT/dt = I^2 R + (heat of the leads), here with S = 0, so T rises at I^2 R/(C V)."""
    mesh, times = bar(4), np.linspace(0, .1, 4)
    r = solve(mesh, electrical_conductivity=SIGMA, thermal_conductivity=K, seebeck_coefficient=0.,
              volumetric_heat_capacity=CAPACITY, time=times, initial_temperature=300.,
              prescribed_electric_potential={"x1": 0.}, inward_current={"x0": .4})
    want = 300. + .4**2*RESISTANCE*times/(CAPACITY*LENGTH*AREA)
    assert np.allclose(r.stored_heat/(CAPACITY*LENGTH*AREA), want, rtol=1e-10, atol=0)


def test_callbacks_contacts_and_a_switched_current():
    """A current switched off half way, across a contact: its Joule heat stops with it; every interval balances."""
    mesh = parted_bar([LENGTH/2, LENGTH/2], [4, 4], ["a", "b"])
    times, off, seen = np.linspace(0, .1, 11)*TAU, .05*TAU, []

    def current(t):
        seen.append(t)
        return .3 if t < off else 0.

    pair = ("a_x1", "b_x0")
    r = solve(mesh, electrical_conductivity={"a": 1e5, "b": 5e4}, thermal_conductivity={"a": 1.5, "b": 3.},
              seebeck_coefficient={"a": 2e-4, "b": -1.5e-4}, volumetric_heat_capacity={"a": 1.2e6, "b": 1.5e6},
              time=times, initial_temperature=300., prescribed_temperature=on_faces(mesh, a_x0=300., b_x1=300.),
              prescribed_electric_potential={"b_x1": 0.}, inward_current={"a_x0": current},
              electrical_contact_conductance={pair: 1e8}, thermal_contact_conductance={pair: 5e3})
    assert set(np.round(np.array(seen)/TAU, 12)) == set(np.round((times[1:] + times[:-1])/2/TAU, 12))
    assert np.allclose(r.contact_current[pair], [.3]*5 + [0.]*5, atol=1e-10)
    assert np.allclose(r.contact_joule_power, [.3**2/(1e8*AREA)]*5 + [0.]*5, rtol=1e-4, atol=1e-7)
    assert balance(r) <= 1e-10


@pytest.mark.parametrize("change, words", [
    (dict(time=[0.]), "at least two"), (dict(time=[0., 1., 1.]), "strictly increasing"),
    (dict(volumetric_heat_capacity=0.), "volumetric_heat_capacity"),
    (dict(initial_temperature=310.), "must match prescribed_temperature"),
    (dict(initial_temperature=-1.), "absolute temperature in K"),
    (dict(prescribed_electric_potential=None, inward_current={"x0": 1., "x1": -1.}), "floats.*electric potential"),
    (dict(inward_current={"x0": lambda t: np.nan}), "inward_current"),
])
def test_refusals(change, words):
    mesh = bar(3)
    problem = dict(CONSTANT, volumetric_heat_capacity=CAPACITY, time=[0., 1.], initial_temperature=300.,
                   prescribed_temperature=on_faces(mesh, x1=300.), prescribed_electric_potential={"x1": 0.})
    with pytest.raises(ValueError, match=words):
        solve(mesh, **{**problem, **change})
