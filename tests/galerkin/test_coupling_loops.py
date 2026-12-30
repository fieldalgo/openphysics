# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The four loops of ``galerkin.coupling`` (``picard`` and ``fixed_point``), called directly.

Every solve is a stub that records its call, so no mesh is solved on. The numbers are small powers of two and their
sums, so each expected value is exact and compared with ``==``; where the form of an expression matters, numbers
that are no such sums tell two forms apart.

Registered before this file was written (never loosened):

- L1: the order of the calls.
- L2: each stopping condition at its limit (``<=``) and one step above it; one condition over is enough to go on.
- L3: the relaxation, as exact values of the next iterate.
- L4: what is returned, and which object.
- L5: the caller's error at the iteration limit, with its arguments; converging at the last iteration is no error.
- L6: the caller's arrays are left as they were (``relaxed`` is written in place, by contract).
- L7: NaN and empty arrays.
- L8: the hand-off between the intervals of the transient Joule loop.
- L9: the thermo-elastic loop's heat, its capacity at constant strain and its two heat paths.
- L10: the links of the multiphysics loop.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin.coupling import Field, fixed_point, picard
from galerkin.mesh3d import box_mesh

NAN = float("nan")
# 0.1 + 0.3 (0.7 - 0.1) and (1 - 0.3) 0.1 + 0.3 0.7 are different floats: they tell the two forms of a relaxation apart
ADDED, BLENDED = 0.1 + 0.3 * (0.7 - 0.1), (1 - 0.3) * 0.1 + 0.3 * 0.7
assert ADDED != BLENDED


def below(value):
    """The next float towards zero."""
    return float(np.nextafter(value, 0.0))


class Log(list):
    def add(self, name, *values):
        self.append((name, *(v.tolist() if isinstance(v, np.ndarray) else v for v in values)))

    def named(self, name):
        return [entry for entry in self if entry[0] == name]


class Stop(Exception):
    """The caller's error class: it keeps what the loop gave it."""

    def __init__(self, *args, **named):
        super().__init__(*args)
        self.named = named


def raised_plainly(error):
    """Raised with no cause and with its context left as it is (no ``from``)."""
    return error.__cause__ is None and not error.__suppress_context__


# -- the relative change of a conductivity (L7) --------------------------------------------------------------

@pytest.mark.parametrize("a,b,expected", [
    ([1.0, 2.0], [1.0, 4.0], 0.5),
    ([1.0, 4.0], [1.0, 2.0], 0.5),                       # the same either way round
    ([-4.0], [-2.0], 0.5),                               # the scale is the larger size, not the larger value
    ([NAN, 4.0], [2.0, 8.0], 0.5),                       # a pair with a NaN is left out
    ([2.0, 4.0], [NAN, 8.0], 0.5),
    ([float("inf"), 4.0], [1.0, 4.0], 0.0),              # and a pair that is not finite
    ([NAN, NAN], [NAN, 1.0], 0.0),                       # nothing left to compare: no change
    ([], [], 0.0),
])
def test_relative_change(a, b, expected):
    assert picard._relative_change(np.array(a, dtype=float), np.array(b, dtype=float)) == expected


# -- the steady Joule loop -----------------------------------------------------------------------------------

def steady(T, base, script, *, tolerance_k, conductivity_tolerance, iterations=8, relaxation=0.5, phase=True,
           insulating=None):
    """Run ``steady_joule`` on stubs: sigma = T / 16 (NaN where ``insulating``), the Joule power 2 sigma, half of it
    carried onto the heat mesh, and the heat solve answering the next entry of ``script``."""
    log, asked, sigmas, electrics, heats, answers = Log(), [], [], [], [], iter(script)

    def conductivity(temperature):
        log.add("conductivity", temperature)
        asked.append(temperature)
        sigma = np.asarray(temperature, dtype=float) / 16
        if insulating is not None:
            sigma = np.where(insulating, NAN, sigma)
        sigmas.append(sigma)
        return sigma

    def solve_electric(sigma):
        log.add("electric", sigma)
        electrics.append(SimpleNamespace(joule_power_density=2 * np.nan_to_num(sigma)))
        return electrics[-1], f"e{len(electrics)}"

    def to_heat(density):
        log.add("to_heat", density)
        return density / 2

    def solve_heat(source):
        log.add("heat", source)
        heats.append(SimpleNamespace(temperature=np.array(next(answers), dtype=float)))
        return heats[-1], f"h{len(heats)}"

    out = picard.steady_joule(T, base, conductivity=conductivity, solve_electric=solve_electric, solve_heat=solve_heat,
                              to_heat=to_heat, tolerance_k=tolerance_k, conductivity_tolerance=conductivity_tolerance,
                              iterations=iterations, relaxation=relaxation,
                              phase=(lambda name: log.add("phase", name)) if phase else None, error=Stop)
    return out, SimpleNamespace(log=log, asked=asked, sigmas=sigmas, electrics=electrics, heats=heats)


def test_steady_joule_calls_relaxes_and_returns():
    T, base = np.array([112.0, 256.0]), np.array([1.0, 2.0])
    (electric, heat, history, versions, sigma), seen = steady(
        T, base, [[128.0, 256.0], [120.0, 256.0]], tolerance_k=4.0, conductivity_tolerance=0.125)
    # L1, L3: the second iterate is T + 0.5 (T* - T)
    assert seen.log == [
        ("conductivity", [112.0, 256.0]), ("phase", "electric"), ("electric", [7.0, 16.0]),
        ("to_heat", [14.0, 32.0]), ("phase", "heat"), ("heat", [8.0, 18.0]), ("conductivity", [128.0, 256.0]),
        ("conductivity", [120.0, 256.0]), ("phase", "electric"), ("electric", [7.5, 16.0]),
        ("to_heat", [15.0, 32.0]), ("phase", "heat"), ("heat", [8.5, 18.0]), ("conductivity", [120.0, 256.0])]
    # L4: the last iteration's solutions and the sigma they were solved with (not the one at T*)
    assert electric is seen.electrics[1] and heat is seen.heats[1] and sigma is seen.sigmas[2]
    assert history == {"iterations": 2, "temperature_change_k": [16.0, 0.0], "conductivity_change_rel": [0.125, 0.0]}
    assert list(history) == ["iterations", "temperature_change_k", "conductivity_change_rel"]
    assert versions == {"electric": "e2", "heat": "h2"}
    # the conductivity is asked with the caller's first iterate and with the heat solutions' own arrays
    assert seen.asked[0] is T and seen.asked[1] is seen.heats[0].temperature
    assert seen.asked[3] is seen.heats[1].temperature
    # L6
    assert T.tolist() == [112.0, 256.0] and base.tolist() == [1.0, 2.0]


def test_steady_joule_without_a_phase_callback_makes_the_same_calls():
    _out, with_phase = steady(np.array([112.0]), np.array([0.0]), [[128.0], [120.0]], tolerance_k=4.0,
                              conductivity_tolerance=0.125)
    _out, without = steady(np.array([112.0]), np.array([0.0]), [[128.0], [120.0]], tolerance_k=4.0,
                           conductivity_tolerance=0.125, phase=False)
    assert without.log == [entry for entry in with_phase.log if entry[0] != "phase"]


def test_steady_joule_relaxation_adds_a_share_of_the_update():
    _out, seen = steady(np.array([0.1]), np.array([0.0]), [[0.7], [0.28]], tolerance_k=1e-3,
                        conductivity_tolerance=1.0, relaxation=0.3)
    assert seen.asked[2].tolist() == [ADDED]                  # T + w (T* - T), not (1 - w) T + w T*


@pytest.mark.parametrize("tolerance_k,conductivity_tolerance,changes,sigma_changes", [
    (16.0, 0.125, [16.0], [0.125]),                              # both at their limits: stop
    (below(16.0), 0.125, [16.0, 8.0], [0.125, 0.0625]),          # the temperature one step over: go on
    (16.0, below(0.125), [16.0, 8.0], [0.125, 0.0625]),          # the conductivity one step over: go on
    (8.0, 1.0, [16.0, 8.0], [0.125, 0.0625]),                    # the update is tested before it is relaxed to 8
])
def test_steady_joule_stopping_test(tolerance_k, conductivity_tolerance, changes, sigma_changes):
    (_e, _h, history, _v, _s), seen = steady(np.array([112.0]), np.array([0.0]), [[128.0], [128.0]],
                                             tolerance_k=tolerance_k, conductivity_tolerance=conductivity_tolerance)
    assert history == {"iterations": len(changes), "temperature_change_k": changes,
                       "conductivity_change_rel": sigma_changes}
    assert len(seen.heats) == len(changes)


def test_steady_joule_raises_the_caller_s_error_at_the_limit():
    with pytest.raises(Stop) as err:
        steady(np.array([112.0]), np.array([0.0]), [[128.0]] * 3, tolerance_k=1.0, conductivity_tolerance=1.0,
               iterations=3)
    # iterates 112, 120, 124: the last update is 4 K and sigma goes from 7.75 to 8
    assert err.value.args == (3, 4.0, 0.03125) and err.value.named == {} and raised_plainly(err.value)
    # converging at the last iteration is no error
    (_e, _h, history, _v, _s), seen = steady(np.array([112.0]), np.array([0.0]), [[128.0]] * 2, tolerance_k=8.0,
                                             conductivity_tolerance=1.0, iterations=2)
    assert history["iterations"] == 2 and len(seen.heats) == 2


def test_steady_joule_with_an_insulating_region_with_nothing_and_with_nan():
    # L7: sigma is NaN in an insulating tetrahedron; its pair is left out of the conductivity change
    (_e, _h, history, _v, sigma), _seen = steady(np.array([112.0, 256.0]), np.array([0.0, 0.0]), [[128.0, 256.0]],
                                                 tolerance_k=16.0, conductivity_tolerance=0.125,
                                                 insulating=np.array([False, True]))
    assert history == {"iterations": 1, "temperature_change_k": [16.0], "conductivity_change_rel": [0.125]}
    assert sigma[0] == 7.0 and np.isnan(sigma[1])
    # no node and no tetrahedron: no change
    (_e, _h, history, _v, _s), _seen = steady(np.zeros(0), np.zeros(0), [[]], tolerance_k=0.0,
                                              conductivity_tolerance=0.0)
    assert history == {"iterations": 1, "temperature_change_k": [0.0], "conductivity_change_rel": [0.0]}
    # a temperature that is NaN never passes the test: the loop runs to its limit
    with pytest.raises(Stop) as err:
        steady(np.array([112.0]), np.array([0.0]), [[NAN]] * 2, tolerance_k=16.0, conductivity_tolerance=1.0,
               iterations=2)
    assert err.value.args[0] == 2 and np.isnan(err.value.args[1]) and err.value.args[2] == 0.0


# -- the transient Joule loop --------------------------------------------------------------------------------

def transient(starts, script, *, tolerance_k=16.0, conductivity_tolerance=0.125, iterations=8, relaxation=0.5):
    """Run ``transient_joule`` on the stubs of ``steady``. ``run_heat`` hands ``starts[i]`` to interval i and takes
    the trial the loop returns; ``attempt`` answers the next entry of ``script``."""
    log, asked, sigmas, electrics, trials, taken, answers = Log(), [], [], [], [], [], iter(script)
    starts = [np.array(start, dtype=float) for start in starts]

    def conductivity(temperature):
        log.add("conductivity", temperature)
        asked.append(temperature)
        sigmas.append(np.asarray(temperature, dtype=float) / 16)
        return sigmas[-1]

    def solve_electric(sigma):
        log.add("electric", sigma)
        electrics.append(SimpleNamespace(joule_power_density=2 * np.nan_to_num(sigma)))
        return electrics[-1], f"e{len(electrics)}"

    def to_heat(density):
        log.add("to_heat", density)
        return density / 2

    def attempt(density):
        log.add("attempt", density)
        trials.append(SimpleNamespace(temperature=np.array(next(answers), dtype=float)))
        return trials[-1]

    def run_heat(interval):
        for index, start in enumerate(starts):
            taken.append(interval(index, start, attempt))
        return SimpleNamespace(temperature=[[1, 2], [3, 4]]), "h", [3, 5]

    out = picard.transient_joule(np.array([1.0]), conductivity=conductivity, solve_electric=solve_electric,
                                 to_heat=to_heat, run_heat=run_heat, tolerance_k=tolerance_k,
                                 conductivity_tolerance=conductivity_tolerance, iterations=iterations,
                                 relaxation=relaxation, phase=lambda name: log.add("phase", name),
                                 report=lambda interval: log.add("report", interval), error=Stop)
    return out, SimpleNamespace(log=log, asked=asked, sigmas=sigmas, electrics=electrics, trials=trials, taken=taken,
                                starts=starts)


def test_transient_joule_intervals_hand_off_and_history():
    # the second start is not the first interval's last temperature: the loop starts where run_heat says
    (temperatures, joule, electric, history, levels, versions, sigma), seen = transient(
        [[112.0], [96.0]], [[128.0], [160.0], [144.0]])
    assert seen.log == [
        ("conductivity", [112.0]), ("phase", "electric"), ("electric", [7.0]), ("to_heat", [14.0]),
        ("phase", "heat"), ("attempt", [8.0]), ("conductivity", [128.0]), ("report", 1),
        ("conductivity", [96.0]), ("phase", "electric"), ("electric", [6.0]), ("to_heat", [12.0]),
        ("phase", "heat"), ("attempt", [7.0]), ("conductivity", [160.0]),
        ("conductivity", [128.0]), ("phase", "electric"), ("electric", [8.0]), ("to_heat", [16.0]),
        ("phase", "heat"), ("attempt", [9.0]), ("conductivity", [144.0]), ("report", 2)]
    # L8: one entry per interval, its count and its last changes; each interval's state is its last trial
    assert history == {"iterations": [1, 2], "temperature_change_k": [16.0, 16.0],
                       "conductivity_change_rel": [0.125, 1 / 9]}
    assert list(history) == ["iterations", "temperature_change_k", "conductivity_change_rel"]
    assert seen.taken[0] is seen.trials[0] and seen.taken[1] is seen.trials[2]
    # L4: the Joule heat of each interval's last iteration, the last interval's electric solution and sigma
    assert joule.tolist() == [[7.0], [8.0]]
    assert electric is seen.electrics[2] and sigma is seen.sigmas[4]      # the sigma at 128 K, not the one at 144 K
    assert versions == {"electric": "e3", "heat": "h"}
    assert temperatures.dtype == float and temperatures.tolist() == [[1.0, 2.0], [3.0, 4.0]]
    assert isinstance(levels, np.ndarray) and levels.tolist() == [3, 5]
    # L6: an interval iterates on a copy of its start, and asks the conductivity at T* with the trial's own array
    assert seen.asked[0] is not seen.starts[0] and seen.asked[2] is not seen.starts[1]
    assert seen.asked[1] is seen.trials[0].temperature
    assert [start.tolist() for start in seen.starts] == [[112.0], [96.0]]


def test_transient_joule_relaxation_adds_a_share_of_the_update():
    _out, seen = transient([[0.1]], [[0.7], [0.28]], tolerance_k=1e-3, conductivity_tolerance=1.0, relaxation=0.3)
    assert seen.asked[2].tolist() == [ADDED]


def test_transient_joule_raises_the_caller_s_error_with_the_interval():
    with pytest.raises(Stop) as err:
        transient([[112.0], [96.0]], [[128.0], [160.0]], iterations=1)
    assert err.value.args == (1, 64.0, 0.4) and err.value.named == {"interval": 2} and raised_plainly(err.value)
    # the limit is int(iterations), and the error takes the number as it was given
    with pytest.raises(Stop) as err:
        transient([[112.0], [96.0]], [[128.0], [160.0], [160.0]], iterations=2.5)
    assert err.value.args == (2.5, 32.0, 0.2) and err.value.named == {"interval": 2}
    # converging at the last iteration is no error
    (_t, _j, _e, history, _l, _v, _s), _seen = transient([[112.0], [96.0]], [[128.0], [160.0], [144.0]], iterations=2)
    assert history["iterations"] == [1, 2]
    # L7: a temperature that is NaN never passes the test
    with pytest.raises(Stop) as err:
        transient([[112.0]], [[NAN]] * 2, conductivity_tolerance=1.0, iterations=2)
    assert err.value.args[0] == 2 and np.isnan(err.value.args[1]) and err.value.named == {"interval": 1}


# -- the thermo-elastic loop ---------------------------------------------------------------------------------

TETS = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])


def thermoelastic(script, *, initial=(256.0,) * 5, times=(0.0, 2.0, 6.0), tolerance_k=32.0,
                  displacement_tolerance=0.25, displacement_floor=0.0, conductivity_tolerance=1.0, iterations=8,
                  relaxation=0.5, electric=False, keep=None, thermo_heat=False, heat_run=False, capacities=None,
                  base_source=None, beta=(2.0, 4.0), trace_nan=False, rigid=False, whole_numbers=False):
    """Run ``transient_thermoelastic`` on stubs, two tetrahedra on five nodes: displacement (T - 256) / 256 at the
    nodes (0 when ``rigid``), trace (T[0], T[4]) / 64, alpha 1, ``beta``, capacity rho c = 8 (or the next entry of
    ``capacities``), and the heat step (or the trial of ``heat_run``) answering the next entry of ``script``."""
    log, solutions, trials, taken, answers = Log(), [], [], [], iter(script)
    asked = {"elastic": [], "moduli": [], "previous": []}
    given = iter(capacities) if capacities is not None else None
    initial = np.array(initial, dtype=float)

    def elastic(temperature):
        log.add("elastic", temperature)
        asked["elastic"].append(temperature)
        displacement = np.zeros(5) if rigid else (np.asarray(temperature) - 256.0) / 256.0
        solutions.append(SimpleNamespace(displacement=displacement))
        return solutions[-1], np.array([temperature[0], NAN if trace_nan else temperature[4]]) / 64.0

    def moduli(temperature):
        log.add("moduli", temperature)
        asked["moduli"].append(temperature)
        return np.array([1.0, 1.0]), np.array(beta)

    def strain_capacity(rho_c, reference, alpha, beta_):
        log.add("capacity", rho_c, reference, alpha, beta_)
        return np.array(next(given), dtype=float) if given is not None else np.array(rho_c)

    def heat_step(previous, start, end, source, capacity):
        log.add("heat", previous, start, end, source, capacity)
        asked["previous"].append(previous)
        answer = next(answers)
        return [int(v) for v in answer] if whole_numbers else np.array(answer, dtype=float)

    def sigma_at(temperature):
        return np.array([temperature[0], temperature[0]]) / 64.0

    def solve_electric(temperature):
        log.add("electric", temperature)
        return np.array([1.0, 2.0]), sigma_at(temperature), sigma_at

    def heat_of_the_caller(temperature, trace, trace_before, dt):
        log.add("thermo_heat", temperature, trace, trace_before, dt)
        return [3, 5]                                         # whole numbers, read as floats

    def run(times_, start, fixed, interval):
        log.add("heat_run", times_, start, fixed)

        def attempt(source):
            log.add("attempt", source)
            trials.append(SimpleNamespace(temperature=np.array(next(answers), dtype=float)))
            return trials[-1]
        for index in range(len(times_) - 1):
            taken.append(interval(index, None, attempt))

    out = picard.transient_thermoelastic(
        SimpleNamespace(num_tets=2, tets=TETS), times, initial, heat_step=heat_step, elastic=elastic, moduli=moduli,
        rho_c=[8.0, 8.0], reference_kelvin=256, base_source=base_source,
        electric=solve_electric if electric else None, tolerance_k=tolerance_k, iterations=iterations,
        relaxation=relaxation, report=lambda interval: log.add("report", interval),
        heat_run=run if heat_run else None, phase=lambda name: log.add("phase", name), keep=keep,
        thermo_heat=heat_of_the_caller if thermo_heat else None, strain_capacity=strain_capacity,
        conductivity_tolerance=conductivity_tolerance, displacement_tolerance=displacement_tolerance,
        displacement_floor=displacement_floor, error=Stop, capacity_error=Stop)
    return out, SimpleNamespace(log=log, asked=asked, solutions=solutions, trials=trials, taken=taken, initial=initial)


def five(value):
    return [float(value)] * 5


CAPACITY = ("capacity", [8.0, 8.0], 256.0, [1.0, 1.0], [2.0, 4.0])
TWO_INTERVALS = [five(320), five(304), five(368), five(336)]         # two iterations in each interval


def test_thermoelastic_calls_relaxes_and_returns():
    (temperatures, structures, sources, capacities, joules, history), seen = thermoelastic(TWO_INTERVALS)
    assert seen.log == [
        # the structure at the initial temperature is a structure solve too
        ("phase", "structure"), ("elastic", five(256)),
        # interval 1, from 0 s to 2 s; iteration 1: no strain change yet, so no thermoelastic heat
        ("moduli", five(256)), CAPACITY, ("phase", "heat"),
        ("heat", five(256), 0.0, 2.0, [0.0, 0.0], [8.0, 8.0]),
        # L3: the structure is solved at the relaxed temperature, 256 + 0.5 (320 - 256)
        ("phase", "structure"), ("elastic", five(288)),
        # iteration 2: -T0 beta (tr eps_k - tr eps_prev) / dt = -256 (2, 4) (4.5 - 4) / 2, from the same start
        ("moduli", five(288)), CAPACITY, ("phase", "heat"),
        ("heat", five(256), 0.0, 2.0, [-128.0, -256.0], [8.0, 8.0]),
        ("phase", "structure"), ("elastic", five(296)), ("report", 1),
        # interval 2, from 2 s to 6 s, starts at the heat step's temperature (304 K), not at the relaxed one
        ("moduli", five(304)), CAPACITY, ("phase", "heat"),
        ("heat", five(304), 2.0, 6.0, [0.0, 0.0], [8.0, 8.0]),
        ("phase", "structure"), ("elastic", five(336)),
        # the strain change is counted from the last interval's last structure (trace 296 / 64), over this
        # interval's 4 s: -256 (2, 4) (5.25 - 4.625) / 4
        ("moduli", five(336)), CAPACITY, ("phase", "heat"),
        ("heat", five(304), 2.0, 6.0, [-80.0, -160.0], [8.0, 8.0]),
        ("phase", "structure"), ("elastic", five(336)), ("report", 2)]
    # L4
    assert temperatures.tolist() == [five(256), five(304), five(336)] and temperatures.flags.c_contiguous
    assert len(structures) == 3
    assert all(a is b for a, b in zip(structures, [seen.solutions[0], seen.solutions[2], seen.solutions[4]]))
    assert sources.tolist() == [[-128.0, -256.0], [-80.0, -160.0]] and capacities.tolist() == [[8.0, 8.0]] * 2
    assert joules is None
    # the displacement change is measured against the last iterate's, and against the last interval's at its start
    assert history == {"iterations": [2, 2], "temperature_change_k": [16.0, 0.0],
                       "displacement_change_rel": [0.03125 / 0.15625, 0.0]}
    assert list(history) == ["iterations", "temperature_change_k", "displacement_change_rel"]
    # L6: the loop works on a copy of the caller's start, and an interval iterates on a copy of its own start
    assert seen.asked["elastic"][0] is not seen.initial and seen.initial.tolist() == five(256)
    assert seen.asked["previous"][0] is seen.asked["elastic"][0]
    assert seen.asked["moduli"][0] is not seen.asked["previous"][0]


def test_thermoelastic_relaxation_adds_a_share_of_the_update():
    _out, seen = thermoelastic([five(0.7), five(0.28)], initial=(0.1,) * 5, times=(0.0, 2.0), relaxation=0.3,
                               tolerance_k=1e-3)
    assert seen.asked["elastic"][1].tolist() == [ADDED] * 5


def test_thermoelastic_times_and_temperatures_are_read_as_floats():
    _out, seen = thermoelastic(TWO_INTERVALS, times=[0, 2, 6], whole_numbers=True)
    steps = seen.log.named("heat")
    assert [(step[2], step[3]) for step in steps] == [(0.0, 2.0), (0.0, 2.0), (2.0, 6.0), (2.0, 6.0)]
    assert all(isinstance(step[2], float) and isinstance(step[3], float) for step in steps)
    assert all(temperature.dtype == float for temperature in seen.asked["moduli"])


@pytest.mark.parametrize("named,iterations", [
    (dict(tolerance_k=64.0, displacement_tolerance=1.0), 1),                  # all at their limits: stop
    (dict(tolerance_k=below(64.0), displacement_tolerance=1.0), 2),           # the temperature one step over
    (dict(tolerance_k=64.0, displacement_tolerance=below(1.0)), 2),           # the displacement one step over
    (dict(tolerance_k=64.0, displacement_tolerance=0.0, displacement_floor=0.125), 1),      # the floor allows it
    (dict(tolerance_k=64.0, displacement_tolerance=0.0, displacement_floor=below(0.125)), 2),
    (dict(tolerance_k=64.0, displacement_tolerance=1.0, electric=True, conductivity_tolerance=0.2), 1),
    (dict(tolerance_k=64.0, displacement_tolerance=1.0, electric=True, conductivity_tolerance=below(0.2)), 2),
])
def test_thermoelastic_stopping_test(named, iterations):
    # iteration 1: the temperature changes by 64 K, the displacement by 0.125 of 0.125, sigma from 4 to 5
    (_t, _s, _q, _c, _j, history), _seen = thermoelastic([five(320), five(304)], times=(0.0, 2.0), **named)
    assert history["iterations"] == [iterations]
    assert history["temperature_change_k"] == [[64.0], [16.0]][iterations - 1]
    assert history["displacement_change_rel"] == [[1.0], [0.03125 / 0.15625]][iterations - 1]
    if named.get("electric"):
        assert history["conductivity_change_rel"] == [[0.2], [1 / 19]][iterations - 1]
        assert list(history)[-1] == "conductivity_change_rel"
    else:
        assert "conductivity_change_rel" not in history


def test_thermoelastic_with_an_electric_solve():
    (_t, _s, sources, _c, joules, history), seen = thermoelastic(
        [five(320)], times=(0.0, 2.0), tolerance_k=64.0, displacement_tolerance=1.0, electric=True,
        base_source=[0.5, 0.25])
    # the electric solve comes first; its Joule heat and the caller's source join the thermoelastic heat
    assert seen.log[2:7] == [("phase", "electric"), ("electric", five(256)), ("moduli", five(256)), CAPACITY,
                             ("phase", "heat")]
    assert seen.log[7] == ("heat", five(256), 0.0, 2.0, [1.5, 2.25], [8.0, 8.0])
    assert joules.tolist() == [[1.0, 2.0]] and sources.tolist() == [[0.0, 0.0]]
    assert history == {"iterations": [1], "temperature_change_k": [64.0], "displacement_change_rel": [1.0],
                       "conductivity_change_rel": [0.2]}


def test_thermoelastic_heat_of_the_caller_and_of_nan():
    (_t, _s, sources, _c, _j, _h), seen = thermoelastic([five(320), five(304)], times=(0.0, 2.0), thermo_heat=True)
    # the caller's heat is asked for after the capacity and before the heat solve is entered
    assert seen.log[2:7] == [("moduli", five(256)), CAPACITY,
                             ("thermo_heat", five(256), [4.0, 4.0], [4.0, 4.0], 2.0), ("phase", "heat"),
                             ("heat", five(256), 0.0, 2.0, [3.0, 5.0], [8.0, 8.0])]
    assert seen.log.named("thermo_heat")[1] == ("thermo_heat", five(288), [4.5, 4.5], [4.0, 4.0], 2.0)
    assert sources.dtype == float and sources.tolist() == [[3.0, 5.0]]
    # L7: where beta or the strain change is NaN (no structure there) the thermoelastic heat is 0
    for named in (dict(beta=(2.0, NAN)), dict(trace_nan=True)):
        (_t, _s, sources, _c, _j, _h), _seen = thermoelastic([five(320), five(304)], times=(0.0, 2.0), **named)
        assert sources.tolist() == [[-128.0, 0.0]]


def test_thermoelastic_capacity_that_is_not_positive():
    start = (256.0, 256.0, 256.0, 256.0, 512.0)
    # the smallest capacity is named, with the mean temperature of its tetrahedron's nodes
    with pytest.raises(Stop) as err:
        thermoelastic([], initial=start, capacities=[[-1.0, -2.0]])
    assert err.value.args == (1, -2.0, 320.0)
    with pytest.raises(Stop) as err:
        thermoelastic([], initial=start, capacities=[[8.0, NAN]])           # NaN is not positive
    assert err.value.args[0] == 1 and np.isnan(err.value.args[1]) and err.value.args[2] == 320.0
    # under one factorization the capacity at the start is checked before any interval
    with pytest.raises(Stop) as err:
        thermoelastic([], initial=start, capacities=[[-1.0, -2.0]], heat_run=True)
    assert err.value.args == (1, -2.0, 320.0)


@pytest.mark.parametrize("keep,kept", [(None, [True, True, True]), ({0, 2}, [True, False, True]),
                                       (set(), [False, False, False])])
def test_thermoelastic_keeps_the_structures_asked_for(keep, kept):
    (_t, structures, _q, _c, _j, _h), _seen = thermoelastic(TWO_INTERVALS, keep=keep)
    assert [structure is not None for structure in structures] == kept


def test_thermoelastic_under_one_factorization():
    (temperatures, _s, _q, capacities, _j, history), seen = thermoelastic(
        [five(320), five(304), five(304)], heat_run=True)
    assert seen.log[:5] == [
        ("phase", "structure"), ("elastic", five(256)), ("moduli", five(256)), CAPACITY,
        ("heat_run", [0.0, 2.0, 6.0], five(256), [8.0, 8.0])]
    assert seen.log[5:] == [
        ("moduli", five(256)), CAPACITY, ("phase", "heat"), ("attempt", [0.0, 0.0]),
        ("phase", "structure"), ("elastic", five(288)),
        ("moduli", five(288)), CAPACITY, ("phase", "heat"), ("attempt", [-128.0, -256.0]),
        ("phase", "structure"), ("elastic", five(296)), ("report", 1),
        ("moduli", five(304)), CAPACITY, ("phase", "heat"), ("attempt", [0.0, 0.0]),
        ("phase", "structure"), ("elastic", five(304)), ("report", 2)]
    # each interval's state is its last trial
    assert seen.taken[0] is seen.trials[1] and seen.taken[1] is seen.trials[2]
    assert temperatures.tolist() == [five(256), five(304), five(304)] and history["iterations"] == [2, 1]
    assert capacities.tolist() == [[8.0, 8.0], [8.0, 8.0]]
    # a capacity that changes, by one step of a float, is refused in these words
    with pytest.raises(ValueError, match="^the capacity at constant strain changed under a fixed factorization$"):
        thermoelastic([five(320)], heat_run=True, capacities=[[8.0, 8.0], [8.0, float(np.nextafter(8.0, 9.0))]])


def test_thermoelastic_raises_the_caller_s_error_with_the_displacement_change():
    with pytest.raises(Stop) as err:
        thermoelastic([five(320)], times=(0.0, 2.0), iterations=1)
    assert err.value.args == (1, 64.0, 0.0) and err.value.named == {"interval": 1} and raised_plainly(err.value)
    assert err.value.displacement_change_rel == 1.0
    with pytest.raises(Stop) as err:
        thermoelastic([five(320)], times=(0.0, 2.0), iterations=1, tolerance_k=64.0, displacement_tolerance=1.0,
                      electric=True, conductivity_tolerance=0.0)
    assert err.value.args == (1, 64.0, 0.2) and err.value.named == {"interval": 1}
    # in the second interval: iterates 304 and 336, the last update 64 K, the displacement from 0.3125 to 0.4375
    with pytest.raises(Stop) as err:
        thermoelastic([five(320), five(304), five(368), five(400)], iterations=2)
    assert err.value.args == (2, 64.0, 0.0) and err.value.named == {"interval": 2}
    assert err.value.displacement_change_rel == 0.125 / 0.4375
    # converging at the last iteration is no error
    (_t, _s, _q, _c, _j, history), _seen = thermoelastic(TWO_INTERVALS, iterations=2)
    assert history["iterations"] == [2, 2]
    # L7: a temperature that is NaN never passes the test, whatever the structure does
    with pytest.raises(Stop) as err:
        thermoelastic([five(NAN)] * 2, times=(0.0, 2.0), iterations=2, rigid=True)
    assert err.value.args[0] == 2 and np.isnan(err.value.args[1])


# -- the multiphysics loop -----------------------------------------------------------------------------------

A, B = box_mesh(1.0, 1.0, 1.0, 1, 1, 1), box_mesh(2.0, 1.0, 1.0, 1, 1, 1)
MESHES = {"ab": B, "aux": B, "ba": A, "stray": A}


def field(name, value, unit="K"):
    mesh = MESHES[name]
    values = np.full(mesh.num_nodes, float(value)) if np.ndim(value) == 0 else np.array(value, dtype=float)
    return Field(mesh, values, location="node", unit=unit)


def sweeps(script, *, relaxed=None, measured=("ab", "ba"), relaxation=0.25, tolerance=4.0, iterations=8,
           links=("ab", "aux", "ba")):
    """Run ``relaxed_sweeps`` on members a and b: links ab and aux leave a for b's mesh, ba leaves b for a's, and
    stray leaves a member that is not solved. Each carry answers the next field of its ``script``."""
    log, received = Log(), {name: [] for name in MESHES}
    answers = {name: iter(values) for name, values in script.items()}
    source = {"ab": "a", "aux": "a", "ba": "b", "stray": "c"}

    def carry(name):
        def call():
            log.add("carry", name)
            received[name].append(next(answers[name]))
            return received[name][-1]
        return call

    def mesh(name):
        def call():
            log.add("mesh", name)
            return MESHES[name]
        return call

    relaxed = {name: None for name in links} if relaxed is None else relaxed
    out = fixed_point.relaxed_sweeps(
        ["a", "b"], lambda name: log.add("solve", name),
        [(name, source[name], name in measured, carry(name), mesh(name)) for name in links], relaxed,
        relaxation=relaxation, tolerance=tolerance, iterations=iterations,
        report=lambda iteration, residual: log.add("report", iteration, residual))
    return out, SimpleNamespace(log=log, received=received, relaxed=relaxed)


SCRIPT = {"ab": [field("ab", 16), field("ab", 32), field("ab", 24, unit="mK")],
          "aux": [field("aux", 1), field("aux", 5), field("aux", 100)],
          "ba": [field("ba", 8), field("ba", 10), field("ba", 12.5)]}
FIRST = [("solve", "a"), ("carry", "ab"), ("carry", "aux"), ("solve", "b"), ("carry", "ba")]
LATER = [("solve", "a"), ("carry", "ab"), ("mesh", "ab"), ("carry", "aux"), ("mesh", "aux"), ("solve", "b"),
         ("carry", "ba"), ("mesh", "ba")]


def test_sweeps_links_residual_and_relaxation():
    (converged, iteration, history), seen = sweeps(SCRIPT, links=("ab", "aux", "ba", "stray"))
    # L1: each member's solve, then the links that leave it, in their order; the stray link's member is never
    # solved, so it is never carried. The first sweep has nothing to measure against: no residual, no report.
    assert seen.log == [*FIRST, *LATER, ("report", 2, 16.0), *LATER, ("report", 3, 4.0)]
    # the residual is the largest change of the measured links (16 of ab, before 2 of ba), not the last one;
    # aux changes by 98 in the third sweep and is not measured
    assert (converged, iteration, history) == (True, 3, [16.0, 4.0])
    # L3: (1 - w) x + w G(x) with w = 0.25: 16 -> 20 -> 21, 1 -> 2 -> 26.5, 8 -> 8.5 -> 9.5
    assert {name: seen.relaxed[name].values.tolist() for name in ("ab", "aux", "ba")} == {
        "ab": [21.0] * 8, "aux": [26.5] * 8, "ba": [9.5] * 8}
    assert seen.relaxed["stray"] is None
    # the relaxed field is bound to the receiver's mesh and takes the received field's location and unit
    assert seen.relaxed["ab"].signature.matches(B) and not seen.relaxed["ab"].signature.matches(A)
    assert seen.relaxed["ba"].signature.matches(A)
    assert (seen.relaxed["ab"].location, seen.relaxed["ab"].unit, seen.relaxed["ba"].unit) == ("node", "mK", "K")


def test_sweeps_a_link_that_holds_nothing_takes_its_field_as_it_is():
    (converged, iteration, history), seen = sweeps(SCRIPT, iterations=1)
    assert (converged, iteration, history) == (False, None, []) and seen.log == FIRST
    assert all(seen.relaxed[name] is seen.received[name][0] for name in ("ab", "aux", "ba"))


@pytest.mark.parametrize("measured,residuals", [(("ab", "ba"), [16.0, 4.0]), (("ab",), [16.0, 4.0]),
                                                (("ba",), [2.0]), (("aux", "ba"), [4.0])])
def test_sweeps_measure_the_links_marked_measured(measured, residuals):
    (converged, iteration, history), _seen = sweeps(SCRIPT, measured=measured)
    assert (converged, iteration, history) == (True, len(residuals) + 1, residuals)


def test_sweeps_the_largest_change_counts_whichever_link_or_node_holds_it():
    script = {"ab": [field("ab", 16), field("ab", 18)], "aux": [field("aux", 1)] * 2,
              "ba": [field("ba", 8), field("ba", 40)]}
    (converged, iteration, history), _seen = sweeps(script, iterations=2)
    assert (converged, iteration, history) == (False, None, [32.0])
    # over a field it is the largest change at a node, not a mean
    script["ab"] = [field("ab", 0), field("ab", np.arange(8.0))]
    script["ba"] = [field("ba", 8)] * 2
    assert sweeps(script, iterations=2)[0] == (False, None, [7.0])


def test_sweeps_relaxation_blends_the_two_fields():
    script = {"ab": [field("ab", 0.1), field("ab", 0.7)], "aux": [field("aux", 1)] * 2, "ba": [field("ba", 8)] * 2}
    _out, seen = sweeps(script, relaxation=0.3, iterations=2)
    assert seen.relaxed["ab"].values.tolist() == [BLENDED] * 8       # (1 - w) x + w G(x), not x + w (G(x) - x)


@pytest.mark.parametrize("tolerance,expected", [(16.0, (True, 2, [16.0])), (below(16.0), (True, 3, [16.0, 4.0])),
                                                (below(4.0), (False, None, [16.0, 4.0]))])
def test_sweeps_stopping_test(tolerance, expected):
    out, seen = sweeps(SCRIPT, tolerance=tolerance, iterations=3)
    assert out == expected
    # the report comes before the test: the sweep that stops the loop was reported
    assert [entry[1:] for entry in seen.log.named("report")] == list(enumerate(expected[2], start=2))


def test_sweeps_a_residual_of_zero_is_a_residual():
    script = {"ab": [field("ab", 16)] * 2, "aux": [field("aux", 1)] * 2, "ba": [field("ba", 8)] * 2}
    out, seen = sweeps(script, tolerance=0.0)
    assert out == (True, 2, [0.0]) and seen.log.named("report") == [("report", 2, 0.0)]


def test_sweeps_start_from_fields_the_caller_holds():
    held = {"ab": field("ab", 0), "aux": None, "ba": field("ba", 8)}
    out, seen = sweeps(SCRIPT, relaxed=held, iterations=1)
    assert out == (False, None, [16.0]) and seen.log.named("report") == [("report", 1, 16.0)]
    # L6: the caller's dictionary is the one written
    assert seen.relaxed is held and held["ab"].values.tolist() == [4.0] * 8 and held["aux"] is seen.received["aux"][0]


def test_sweeps_without_links_and_with_a_field_that_overflows():
    out, seen = sweeps({}, links=(), iterations=3)
    assert out == (False, None, []) and seen.log == [("solve", "a"), ("solve", "b")] * 3
    # a relaxed value that is not finite is refused by the field, which names the link
    script = {"ab": [field("ab", 1e308), field("ab", 1.5e308)], "aux": [field("aux", 1)] * 2, "ba": [field("ba", 8)] * 2}
    with np.errstate(over="ignore"), pytest.raises(ValueError, match="^ab must be finite"):
        sweeps(script, relaxation=2.0)
