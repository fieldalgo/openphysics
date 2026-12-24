# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""State-space models of 3D heat conduction (galerkin.state_space3d): the registered gates D2, D4, D6 to D11 and D16 for heat.

Two kinds of reference: the full discrete model (its own matrices, or solve_transient_heat_3d) and closed forms that do not use the
engine, a slab (series and hyperbolic functions) and a two-body RC chain.
"""
import warnings
from functools import lru_cache

import numpy as np
import pytest
from scipy.linalg import eigh, expm
from scipy.optimize import brentq
from scipy.sparse.linalg import splu

from galerkin.assembly3d import assemble_mass_3d, assemble_stiffness_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.state_space3d import (AmbientTemperatureInput, HeatFluxInput, HeatRateInput, HeatSourceInput, MeanTemperatureOutput, NoEffectWarning,
                                    PointTemperatureOutput, StateSpaceRangeWarning, reduce_heat_3d)
from galerkin.transient_heat3d import solve_transient_heat_3d

LENGTH, K, RHO_C, H = 0.1, 2.0, 1e6, 40.0
RANGE = (20.0, 1e5)


def slab(cells, unit=1.0, order=1, time_range=(20.0, 1e5), initial_temperature=0.0, **extra):
    """The slab 0 <= x <= L with convection at x = 0 and a flux at x = L, in units of 1/unit m."""
    mesh = box_mesh(LENGTH * unit, 0.02 * unit, 0.02 * unit, cells, 2, 2)
    inputs = {"flux": HeatFluxInput("x1"), "air": AmbientTemperatureInput("x0", heat_transfer_coefficient=H / unit ** 2)}
    corner = np.array([LENGTH, 0.02, 0.02]) * unit
    outputs = {"hot": PointTemperatureOutput(position=corner), "cold": MeanTemperatureOutput(faces="x0"),
               "mean": MeanTemperatureOutput(region=None, faces="x1")}
    return reduce_heat_3d(mesh, thermal_conductivity=K / unit, volumetric_heat_capacity=RHO_C / unit ** 3,
                          inputs=dict(list(inputs.items())[::order]), outputs=dict(list(outputs.items())[::order]), time_range=time_range,
                          initial_temperature=initial_temperature, **extra)


def slab_step(x, time, terms=400):
    """(T for unit flux at L, T for unit ambient temperature at 0) of the slab from rest at 0 K, by its eigenfunction series."""
    biot = H * LENGTH / K
    roots = np.array([brentq(lambda m: m * np.sin(m) - biot * np.cos(m), n * np.pi + 1e-12, n * np.pi + np.pi / 2 - 1e-12) for n in range(terms)])
    xi = 1 - x / LENGTH
    norm = 0.5 + np.sin(2 * roots) / (4 * roots)
    decay = np.exp(-np.outer(roots ** 2 * K / (RHO_C * LENGTH ** 2), time))
    scale = LENGTH / K
    steady = scale * (1 / biot + 1 - xi)
    of_flux = scale * ((1 / biot + 1) * np.sin(roots) / roots - np.sin(roots) / roots - (np.cos(roots) - 1) / roots ** 2) / norm
    of_air = np.sin(roots) / roots / norm
    shape = np.cos(roots * xi)
    return steady - (of_flux * shape) @ decay, 1 - (of_air * shape) @ decay


def slab_response(x, omega):
    """The same two temperatures as complex amplitudes for exp(-i omega t)."""
    g = np.sqrt(-1j * omega * RHO_C / K)
    # T = A cosh(g x) + B sinh(g x); K T'(0) = H (T(0) - u), K T'(L) = q.
    out = []
    for q, u in ((1.0, 0.0), (0.0, 1.0)):
        m = np.array([[-H, K * g], [K * g * np.sinh(g * LENGTH), K * g * np.cosh(g * LENGTH)]])
        a, b = np.linalg.solve(m, [-H * u, q])
        out.append(a * np.cosh(g * x) + b * np.sinh(g * x))
    return np.array(out)


def full_response(cells, omega):
    """(output, input, frequency) of the slab's full matrices, assembled here."""
    mesh = box_mesh(LENGTH, 0.02, 0.02, cells, 2, 2)
    a, e = assemble_stiffness_3d(mesh, K).tolil(), assemble_mass_3d(mesh, RHO_C).tocsc()
    load, mean = np.zeros((mesh.num_nodes, 2)), np.zeros((2, mesh.num_nodes))
    for column, tag in enumerate(("x1", "x0")):
        for face in mesh.tagged_faces[tag]:
            p = mesh.nodes[face]
            area = np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) / 2
            load[face, column] += (1.0 if tag == "x1" else H) * area / 3
            mean[column, face] += area / 3 / 0.02 ** 2
            if tag == "x0":
                for i in face:
                    for j in face:
                        a[i, j] += H * area / 12 * (2 if i == j else 1)
    hot = np.zeros(mesh.num_nodes)
    hot[np.argmax(mesh.nodes.sum(axis=1))] = 1
    sense, a = np.array([hot, mean[1], mean[0]]), a.tocsc()
    return np.stack([sense @ splu((a - 1j * w * e).tocsc()).solve(load.astype(complex)) for w in omega], axis=-1), a, e, load, sense


OMEGA = np.geomspace(1 / RANGE[1], 1 / RANGE[0], 50)


def test_d2_the_steady_response_is_that_of_the_full_mesh():
    full, a = full_response(40, [0.0])[:2]
    model = slab(40)
    error = np.abs(model.frequency_response(frequency=0.0)[..., 0] / full[..., 0].real - 1)
    print("condition number", np.linalg.cond(a.toarray()), "error", error.max(), "states", model.order)
    assert np.all(error <= 1e-9)


def test_d4_d10_the_frequency_response_and_an_honest_estimate():
    model = slab(40)
    full = full_response(40, OMEGA)[0]
    error = np.abs(model.frequency_response(frequency=OMEGA / (2 * np.pi)) - full).max(axis=2) / np.abs(full).max(axis=2)
    print("states", model.order, "error", error.max(), "estimate", model.estimated_relative_error.max())
    assert np.all(error <= 0.01)
    assert np.all(error <= 3 * model.estimated_relative_error + 1e-12)


def test_d4_the_frequency_response_against_hyperbolic_functions():
    errors = []
    for cells in (20, 40, 80):
        got = slab(cells, relative_tolerance=1e-3).frequency_response(frequency=OMEGA / (2 * np.pi))
        exact = np.stack([[slab_response(LENGTH, w) for w in OMEGA], [slab_response(0.0, w) for w in OMEGA]]).transpose(0, 2, 1)
        errors.append((np.abs(got[:2] - exact).max(axis=2) / np.abs(exact).max(axis=2)).max())
    print(errors)
    assert errors[-1] <= 0.01 and errors[0] > errors[1] > errors[2]


def test_d6_a_step_of_flux_and_of_the_ambient_temperature():
    time = np.concatenate([[0.0], np.geomspace(RANGE[0], RANGE[1], 60)])
    errors = []
    for cells in (20, 40, 80):
        model = slab(cells)
        worst = 0.0
        for name, column in (("flux", 0), ("air", 1)):
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                got = model.simulate(time=time, inputs={"flux": 0.0, "air": 0.0, name: 1.0}).output[1:]
            exact = np.array([slab_step(x, time[1:])[column] for x in (LENGTH, 0.0)]).T
            worst = max(worst, np.max(np.abs(got[:, :2] - exact)) / np.ptp(exact))
        errors.append(worst)
    # Every eigenvector of the full matrices, which are assembled here.
    _, a, e, load, sense = full_response(20, [0.0])
    rate, modes = eigh(a.toarray(), e.toarray())
    drive = modes.T @ load @ [1.0, 5.0]
    full = (sense @ modes @ (drive[:, None] * -np.expm1(-np.outer(rate, time[1:])) / rate[:, None])).T
    few = slab(20)
    against_full = np.max(np.abs(few.simulate(time=time, inputs={"flux": 1.0, "air": 5.0}).output[1:] - full)) / np.ptp(full)
    print("series", errors, "against", len(rate), "full states", against_full, "with", few.order)
    assert errors[-1] <= 0.01 and errors[0] > errors[1] > errors[2]
    assert against_full <= 0.01


STARTS = {"hot spot": ((0.1, 1e4), lambda x: 300 * np.exp(-((x - 0.095) / 0.004) ** 2)),
          "three half waves": ((0.05, 1e5), lambda x: np.sin(3 * np.pi * x / LENGTH)),
          "hot slice": ((20.0, 1e5), lambda x: 400.0 * (np.abs(x - 0.05) < 0.006)),
          "uniform": ((20.0, 1e5), lambda x: 0 * x + 400.0),
          "noise": ((20.0, 1e5), lambda x: 300 + 50 * np.random.default_rng(1).standard_normal(len(x)))}


@pytest.mark.parametrize("start", STARTS)
def test_d6_d10_the_decay_of_a_start_that_is_not_steady(start):
    """Asked for by the review of the first version, whose error estimate left out the start: up to 4.3 % off at an estimate of 0.7 %."""
    span, field = STARTS[start]
    x = box_mesh(LENGTH, 0.02, 0.02, 40, 2, 2).nodes[:, 0]
    model = slab(40, time_range=span, initial_temperature=field(x))
    _, a, e, _, sense = full_response(40, [0.0])
    rate, modes = eigh(a.toarray(), e.toarray())
    gain, read = modes.T @ (e @ field(x)), sense @ modes
    time = np.concatenate([[0.0], np.geomspace(*span, 60)])
    exact = (read @ (gain[:, None] * np.exp(-np.outer(rate, time[1:])))).T
    got = model.simulate(time=time, inputs={"flux": 0.0, "air": 0.0}).output[1:]
    error = np.max(np.abs(got - exact)) / np.max(np.abs(exact))
    omega = np.geomspace(1 / span[1], 1 / span[0], 50)
    full = read @ (gain[:, None] * omega / (rate[:, None] - 1j * omega))
    small = model.output_matrix @ (model.initial_state[:, None] * omega / (model.decay_rate[:, None] - 1j * omega))
    off = np.abs(small - full).max(axis=1) / np.abs(full).max(axis=1)
    print(start, "states", model.order, "in time", error, "in frequency", off, "estimate", model.estimated_relative_error_of_start)
    assert error <= 0.01
    assert np.all(off <= 3 * model.estimated_relative_error_of_start + 1e-9)


def test_d7_two_blocks_and_a_weak_link_are_an_rc_chain():
    side, gap, conductivity = 0.02, 0.001, 200.0
    biot = 1e-3
    box = box_mesh(2 * side + gap, side, side, 41, 4, 4)
    x = box.nodes[box.tets].mean(axis=1)[:, 0]
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=np.where(x < side, 0, np.where(x < side + gap, 1, 2)),
                  region_names=["left", "link", "right"])
    per_area = biot * conductivity / side
    model = reduce_heat_3d(mesh, thermal_conductivity={"left": conductivity, "link": per_area * gap, "right": conductivity},
                           volumetric_heat_capacity={"left": 2e6, "link": 1.0, "right": 3e6},
                           inputs={"power": HeatRateInput(region="left"), "air": AmbientTemperatureInput("x1", heat_transfer_coefficient=per_area)},
                           outputs={"a": MeanTemperatureOutput(region="left"), "b": MeanTemperatureOutput(region="right")},
                           time_range=(100.0, 1e5), initial_temperature=300.0)
    conductance, ca, cb = per_area * side ** 2, 2e6 * side ** 3, 3e6 * side ** 3
    m = np.array([[-conductance / ca, conductance / ca], [conductance / cb, -2 * conductance / cb]])
    drive = np.array([0.5 / ca, conductance * 320.0 / cb])
    steady = -np.linalg.solve(m, drive)
    time = np.concatenate([[0.0], np.geomspace(100.0, 5e4, 40)])
    exact = np.array([steady + expm(m * t) @ (300.0 - steady) for t in time])
    got = model.simulate(time=time, inputs={"power": 0.5, "air": 320.0}).output
    error = np.max(np.abs(got - exact)) / np.ptp(exact)
    print("RC chain", error, "states", model.order)
    assert error <= 0.01


@pytest.mark.parametrize("shape", ["ramp", "sine", "pulses"])
def test_d8_a_varying_heat_source_against_the_transient_solver(shape):
    drive = {"ramp": lambda t: t / 2000, "sine": lambda t: 1 + np.sin(2 * np.pi * t / 500), "pulses": lambda t: float(t % 400 < 200)}[shape]
    box = box_mesh(0.06, 0.04, 0.02, 9, 6, 3)
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=(box.nodes[box.tets].mean(axis=1)[:, 0] > 0.04).astype(int),
                  region_names=["body", "chip"])
    data = dict(thermal_conductivity={"body": 20.0, "chip": 5.0}, volumetric_heat_capacity=2e6, convection={"z0": (60.0, 300.0)})
    model = reduce_heat_3d(mesh, inputs={"source": HeatSourceInput("chip")}, outputs={"chip": MeanTemperatureOutput(region="chip")},
                           time_range=(5.0, 2e4), initial_temperature=310.0, **data)
    weight = np.zeros(mesh.num_nodes)
    np.add.at(weight, mesh.tets, (mesh.volumes() * (mesh.regions == 1))[:, None] / 4)
    histories = []
    for steps in (400, 800):
        time = np.linspace(0.0, 2000.0, steps + 1)
        result = solve_transient_heat_3d(mesh, time=time, initial_temperature=np.full(mesh.num_nodes, 310.0),
                                         heat_source_density=lambda t: {"body": 0.0, "chip": 1e6 * drive(t)}, **data)
        histories.append((result.temperature @ weight / weight.sum())[:: steps // 400])
    time = np.linspace(0.0, 2000.0, 401)
    if shape == "pulses":
        values = np.array([drive(t + 1e-9) for t in time])
        got = model.simulate(time=time, inputs={"source": 1e6 * values}, hold=True).output[:, 0]
    else:
        got = model.simulate(time=time, inputs={"source": 1e6 * np.array([drive(t) for t in time])}).output[:, 0]
    span = np.ptp(histories[1])
    errors = [np.max(np.abs(got - h)) / span for h in histories]
    print(shape, errors, "states", model.order)
    assert errors[1] <= 0.01


def test_one_long_step_of_a_ramp_equals_many_short_ones():
    model = slab(20)
    one = model.simulate(time=[0.0, 3000.0], inputs={"flux": [0.0, 90.0], "air": [5.0, 1.0]}).output[-1]
    time = np.linspace(0.0, 3000.0, 1001)
    with pytest.warns(StateSpaceRangeWarning, match="6 output time"):
        many = model.simulate(time=time, inputs={"flux": 0.03 * time, "air": 5.0 - time / 750.0}).output[-1]
    np.testing.assert_allclose(one, many, rtol=1e-11)


def test_d9_no_state_grows_and_heat_only_leaves_without_input():
    rng = np.random.default_rng(4)
    for _ in range(20):
        size = rng.uniform(0.01, 1.0, 3)
        mesh = box_mesh(*size, *rng.integers(2, 5, 3))
        k, c, h = 10 ** rng.uniform(-1, 3), 10 ** rng.uniform(5, 7), 10 ** rng.uniform(0, 4)
        slow = c * size.max() ** 2 / k + c * size.max() / h
        start = 300 + 50 * rng.standard_normal(mesh.num_nodes)
        model = reduce_heat_3d(mesh, thermal_conductivity=k, volumetric_heat_capacity=c, convection={"x0": (h, 0.0)},
                               inputs={"q": HeatFluxInput("z1")}, outputs={"t": MeanTemperatureOutput(faces="z1")},
                               time_range=(slow / 1e3, 10 * slow), initial_temperature=start)
        assert np.all(model.decay_rate > 0)
        field = model.rebuild(model.simulate(time=np.linspace(0, 3 * slow, 200), inputs={"q": 0.0}).state)
        capacity = assemble_mass_3d(mesh, c)
        energy = np.einsum("tn,tn->t", field, (capacity @ field.T).T)
        assert np.all(np.diff(energy) <= 1e-12 * energy[0])


def test_d11_units_and_the_order_of_names_do_not_matter():
    time = np.linspace(0.0, 5000.0, 101)
    base = slab(40).simulate(time=time, inputs={"flux": 100.0, "air": 20.0}).output
    millimetres = slab(40, unit=1e3).simulate(time=time, inputs={"flux": 100.0 / 1e6, "air": 20.0}).output
    turned = slab(40, order=-1).simulate(time=time, inputs={"air": 20.0, "flux": 100.0}).output[:, ::-1]
    print(np.max(np.abs(millimetres - base)) / np.ptp(base), np.max(np.abs(turned - base)) / np.ptp(base))
    np.testing.assert_allclose(millimetres, base, atol=1e-9 * np.ptp(base), rtol=0)
    np.testing.assert_allclose(turned, base, atol=1e-9 * np.ptp(base), rtol=0)


def test_a_fast_request_warns_by_name():
    model = slab(20)
    with pytest.warns(StateSpaceRangeWarning, match="the highest frequency"):
        model.frequency_response(frequency=1.0)
    with pytest.warns(StateSpaceRangeWarning, match="'flux' change by more than half"):
        model.simulate(time=[0.0, 100.0, 101.0], inputs={"flux": [0.0, 0.0, 1.0], "air": 0.0})
    with pytest.warns(StateSpaceRangeWarning, match="2 output time.*do not hold the initial temperature steady"):
        model.simulate(time=[0.0, 1.0, 2.0, 100.0], inputs={"flux": 1.0, "air": 0.0})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # A start that the first inputs hold steady may be sampled finely.
        model.simulate(time=np.linspace(0.0, 100.0, 101), inputs={"flux": np.linspace(0.0, 1.0, 101), "air": 0.0})


def test_d16_refusals():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    good = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1e6, inputs={"q": HeatFluxInput("x1")},
                outputs={"t": MeanTemperatureOutput(faces="x1")}, time_range=(1.0, 1e6), initial_temperature=300.0,
                convection={"x0": (10.0, 300.0)})
    for change, error, text in (
            (dict(outputs={"t": "maximum"}), TypeError, "not a linear output"),
            (dict(inputs={"t": 300.0}), TypeError, "a prescribed temperature that varies is not an input"),
            (dict(convection=None), ValueError, "steady temperature is not determined"),
            (dict(inputs={"q": HeatFluxInput("nowhere")}), ValueError, "'nowhere' is not a nonempty exterior face tag"),
            (dict(outputs={"t": MeanTemperatureOutput(region="chip")}), ValueError, "'chip' is not a region"),
            (dict(outputs={"t": PointTemperatureOutput(position=(2.0, 0.0, 0.0))}), ValueError, "outside the mesh"),
            (dict(time_range=(1.0, 1.0)), ValueError, "shortest and a longer"),
            (dict(inputs={}), ValueError, "inputs must map names")):
        with pytest.raises(error, match=text):
            reduce_heat_3d(mesh, **{**good, **change})
    with pytest.raises(ValueError, match="exactly the inputs"):
        reduce_heat_3d(mesh, **good).simulate(time=[0.0, 1.0], inputs={"Q": 1.0})


# ---- inputs faster than the range: gates Q1 to Q6, registered before the first run ----------------------------------

FAST_RANGE = (1.0, 1000.0)
EDGE = 1 / (2 * np.pi * FAST_RANGE[0])


@lru_cache(maxsize=None)
def fast_model():
    """(model, decay rates of the full problem, their part in each output from each input)."""
    model = slab(40, time_range=FAST_RANGE)
    _, a, e, load, sense = full_response(40, [0.0])
    rate, modes = eigh(a.toarray(), e.toarray())
    return model, rate, sense @ modes, modes.T @ load


def mode_by_mode(rate, read, gain, time, values):
    """The outputs (time, output) of the full problem from rest, exact for an input that is linear between the times."""
    state, rows = np.zeros(len(rate)), [np.zeros(len(read))]
    for step, low, high in zip(np.diff(time), values[:-1], values[1:]):
        z = rate * step
        first = -np.expm1(-z) / z
        second = np.where(z > 1e-3, (1 - first) / np.where(z > 0, z, 1.0), 0.5 - z / 6 + z * z / 24)
        state = np.exp(-z) * state + step * gain * (first * low + second * (high - low))
        rows.append(read @ state)
    return np.array(rows)


def assert_each_output(found, exact, steady, values):
    """Gate S2: each output by itself, relative to its largest value or a hundredth of its steady response."""
    size = np.maximum(np.abs(exact).max(axis=0), 0.01 * np.abs(steady) * np.max(np.abs(values)))
    each = np.abs(found - exact).max(axis=0) / size
    print("    each output", each)
    assert np.all(each <= 0.02)


def sine(hertz):
    time = np.linspace(0, 40 / hertz, 801)
    return time, np.sin(2 * np.pi * hertz * time)


def ramp(length):
    time = np.linspace(0, length, 101)
    return time, time / length


def split_jump(length):
    start = np.linspace(0, 500, 101)
    return np.concatenate([start, 500 + length * np.arange(1, 4) / 3, np.linspace(510, 1000, 50)]), np.concatenate([0 * start, [1 / 3, 2 / 3, 1], np.ones(50)])


CASES = {**{f"Q1 sine {f} Hz": (sine, f, True) for f in (1, 10, 100)}, **{f"Q2 ramp {s} s": (ramp, s, True) for s in (0.1, 0.03, 0.01)},
         **{f"Q3 jump in 3 steps, {s} s": (split_jump, s, True) for s in (0.3, 0.1, 0.03)},
         # Added after the first run: only the part above the range tells here, since no window changes by half the range.
         "fast ripple on a slow sine": (lambda _: (np.linspace(0, 100, 5001), sum(a * np.sin(2 * np.pi * f * np.linspace(0, 100, 5001))
                                                                                for a, f in ((1, 0.01), (0.2, 2)))), None, True),
         "Q4 sine 0.9": (sine, 0.9 * EDGE, False), "Q4 sine 0.1": (sine, 0.1 * EDGE, False), "Q4 ramp 5 s": (ramp, 5.0, False),
         "Q4 ramp 1000 s": (ramp, 1000.0, False),
         "Q4 jump 1 s apart": (lambda _: (np.arange(0.0, 200.0), (np.arange(200) >= 50) * 1.0), None, False)}


@pytest.mark.parametrize("case", CASES)
def test_q1_to_q4_q6_inputs_faster_than_the_range_warn(case):
    build, value, warns = CASES[case]
    time, flux = build(value)
    model, rate, read, gain = fast_model()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        found = model.simulate(time=time, inputs={"flux": flux, "air": 0.0}).output
    exact = mode_by_mode(rate, read, gain[:, 0], time, flux)
    error = np.max(np.abs(found - exact)) / np.max(np.abs(exact))
    steady = np.max(np.abs((read / rate) @ gain[:, 0])) * np.max(np.abs(flux))
    print(case, "error", error, "of the steady response", np.max(np.abs(found - exact)) / steady, [str(w.message)[:90] for w in caught])
    assert bool(caught) == warns
    if warns:
        assert "'flux'" in str(caught[0].message) and caught[0].filename == __file__
    else:
        # The first version missed this for the two sines and the short ramp: its error was relative to the steady response alone.
        assert error <= 0.02
        assert_each_output(found, exact, (read / rate) @ gain[:, 0], flux)


@pytest.mark.parametrize("hertz,warns", [(1.0, True), (0.1 * EDGE, False)])
def test_q5_the_ripple_of_an_ambient_temperature_counts_and_not_its_level(hertz, warns):
    model = slab(40, time_range=FAST_RANGE, initial_temperature=300.0)
    time, wave = sine(hertz)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.simulate(time=time, inputs={"flux": 0.0, "air": 300 + 20 * wave})
    assert bool(caught) == warns, [str(w.message) for w in caught]


def test_q4_a_constant_input_from_a_steady_start_is_silent():
    model = slab(40, time_range=FAST_RANGE, initial_temperature=300.0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        model.simulate(time=np.linspace(0, 0.1, 11), inputs={"flux": 0.0, "air": 300.0})


def test_a_fast_ripple_on_a_slowly_varying_ambient_temperature_warns():
    # 14 % of the change is fast, but only 1 % of the temperature itself: added when counting the level went unnoticed by Q5.
    model = slab(40, time_range=FAST_RANGE, initial_temperature=300.0)
    time = np.linspace(0, 100, 5001)
    with pytest.warns(StateSpaceRangeWarning, match="'air' .* oscillates faster than 0.159 Hz"):
        model.simulate(time=time, inputs={"flux": 0.0, "air": 300 + 20 * np.sin(0.02 * np.pi * time) + 3 * np.sin(4 * np.pi * time)})


# ---- error relative to the response at each frequency: gates S1 to S5, registered before the first run --------------
# S1 and S2 are in the Q4 cases above.

@pytest.mark.parametrize("span", [(1.0, 1000.0), (20.0, 1e5)])
def test_s3_the_estimate_holds_between_the_checked_frequencies(span):
    model = slab(40, time_range=span)
    omega = np.geomspace(1 / span[1], 1 / span[0], 50)
    full, steady = full_response(40, omega)[0], np.abs(full_response(40, [0.0])[0])
    size = np.maximum(np.abs(full), 1e-3 * np.maximum(steady, np.abs(full).max(axis=2, keepdims=True)))
    error = (np.abs(model.frequency_response(frequency=omega / (2 * np.pi)) - full) / size).max(axis=2)
    print(span, "states", model.order, "error", error, "estimate", model.estimated_relative_error)
    assert np.all(error <= 3 * model.estimated_relative_error)


def cube(time_range, cells=8):
    """(model, stiffness, capacity, load, reading) of a cube heated in one corner region and cooled at the bottom."""
    box = box_mesh(LENGTH, LENGTH, LENGTH, cells, cells, cells)
    corner = np.all(box.nodes[box.tets].mean(axis=1) < LENGTH / 4, axis=1)
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=corner.astype(int), region_names=["body", "chip"])
    model = reduce_heat_3d(mesh, thermal_conductivity=K, volumetric_heat_capacity=RHO_C, convection={"z0": (H, 0.0)}, initial_temperature=0.0,
                           inputs={"power": HeatRateInput(region="chip")}, time_range=time_range,
                           outputs={"far": PointTemperatureOutput(position=(LENGTH,) * 3), "chip": MeanTemperatureOutput(region="chip")})
    a, mean = assemble_stiffness_3d(mesh, K).tolil(), np.zeros(mesh.num_nodes)
    for face in mesh.tagged_faces["z0"]:
        p = mesh.nodes[face]
        area = np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) / 2
        a[np.ix_(face, face)] = a[np.ix_(face, face)].toarray() + H * area / 12 * (1 + np.eye(3))
    np.add.at(mean, mesh.tets[corner], mesh.volumes()[corner][:, None] / 4 / mesh.volumes()[corner].sum())
    far = np.zeros(mesh.num_nodes)
    far[np.argmax(mesh.nodes.sum(axis=1))] = 1
    return model, a.toarray(), assemble_mass_3d(mesh, RHO_C).toarray(), mean, np.array([far, mean])


def test_s4_inputs_inside_the_range_on_a_cube_heated_in_a_corner():
    model, a, e, load, sense = cube(FAST_RANGE)
    rate, modes = eigh(a, e)
    read, gain = sense @ modes, modes.T @ load
    for name, (time, power) in {"sine 0.9": sine(0.9 * EDGE), "sine 0.1": sine(0.1 * EDGE), "ramp 5 s": ramp(5.0)}.items():
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            found = model.simulate(time=time, inputs={"power": power}).output
        exact = mode_by_mode(rate, read, gain, time, power)
        error = np.max(np.abs(found - exact)) / np.max(np.abs(exact))
        print("cube", name, "states", model.order, "error", error)
        assert error <= 0.02
        assert_each_output(found, exact, (read / rate) @ gain, power)


def test_s5_a_range_of_seven_decades_is_built():
    models = slab(40, time_range=(0.1, 1e6)), cube((0.1, 1e6))[0]
    print("seven decades: states", [m.order for m in models], "estimates", [m.estimated_relative_error.max() for m in models])
    assert all(m.estimated_relative_error.max() <= 0.01 for m in models)


def test_a_tight_tolerance_is_reached_and_kept():
    # Added with S1 to S5: vectors that each start from the load again lose their new part in rounding and stop near 1e-4 here.
    model = slab(40, time_range=FAST_RANGE, relative_tolerance=1e-7)
    assert model.estimated_relative_error.max() <= 1e-7
    full = full_response(40, [2 * np.pi * EDGE])[0][0, 0, 0]
    assert abs(model.frequency_response(frequency=EDGE)[0, 0, 0] - full) <= 1e-6 * abs(full)


@pytest.mark.parametrize("failure", [SystemError("gstrf was called with invalid arguments"), MemoryError()])
def test_a_body_too_large_for_the_memory_is_refused_by_name(monkeypatch, failure):
    def full(*args, **options):
        raise failure
    monkeypatch.setattr("galerkin._state_space3d.splu", full)
    with pytest.raises(MemoryError, match=r"not enough memory to factor the 189 equations of this mesh: .* roughly .* GiB.*fewer cells"):
        slab(20)


def test_another_error_of_the_factorization_is_not_called_memory(monkeypatch):
    def broken(*args, **options):
        raise SystemError("something else")
    monkeypatch.setattr("galerkin._state_space3d.splu", broken)
    with pytest.raises(SystemError, match="something else"):
        slab(20)


def test_a_load_and_a_reading_on_prescribed_temperatures_have_no_effect():
    mesh = box_mesh(0.02, 0.01, 0.01, 4, 2, 2)
    with pytest.warns(NoEffectWarning) as caught:
        model = reduce_heat_3d(
            mesh, thermal_conductivity=200.0, volumetric_heat_capacity=2.4e6, initial_temperature=300.0, time_range=(0.1, 100.0),
            prescribed_temperature={int(n): 310.0 for n in mesh.boundary["x0"]},
            inputs={"heat": HeatFluxInput("x1"), "lost": HeatFluxInput("x0")},
            outputs={"end": PointTemperatureOutput(position=(0.02, 0.005, 0.005)), "root": MeanTemperatureOutput("x0")})
    assert [str(w.message).split(":")[0] for w in caught if w.category is NoEffectWarning] == ["inputs['lost']", "outputs['root']"]
    assert model.estimated_relative_error[0, 0] <= 0.01
    assert np.all(model.estimated_relative_error[1] == 0) and np.all(model.estimated_relative_error[:, 1] == 0)
    answer = model.simulate(time=[0.0, 1.0, 100.0], inputs={"heat": 1e4, "lost": 1e4}).output
    assert np.allclose(answer[:, 1], 310.0, rtol=1e-12) and answer[-1, 0] > 310.0
