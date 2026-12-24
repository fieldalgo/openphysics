# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TIME-STEP`` and ``W-TRANSIENT-OVERSHOOT`` of the transient porous-media documents (``simcase.porous_steps``).

The references are closed: the drained layer's series, Terzaghi's column and Mandel's problem (``refsol``)."""
import copy
import re

import numpy as np
import pytest

from refsol.poroelasticity import mandel, terzaghi_consolidation
from simcase import Document, run

LONG, SHORT, SUDDEN = "W-TIME-STEP", "W-TRANSIENT-OVERSHOOT", "I-SUDDEN-CHANGE"
C = 0.005                                                       # m^2/s: k / (mu S) of the layer
SKELETON = dict(youngs_modulus=10e6, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8, permeability=1e-13,
                dynamic_viscosity=1e-3)
UNITS = dict(youngs_modulus="Pa", storage_coefficient="1/Pa", permeability="m^2", dynamic_viscosity="Pa s")
C_BIOT = 1e-10 / (2e-8 + 1 / 12e6)


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def notes(result):
    return {d.code: d.message for d in result.doc.diagnostics if d.code in (LONG, SHORT, SUDDEN)}


def document(physics, times, cells, size=(0.25, 1.0)):
    return {"openphysics": "0.3", "name": "steps", "materials": {}, "physics": {"p": physics},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0.0, "xmax": size[0], "ymin": 0.0, "ymax": size[1]}},
            "mesh": {"subdivision_count": list(cells)}, "results": {"save_fields": False, "plots": False},
            "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}}}


def layer(times, cells=(2, 16), scheme="backward_euler", **more):
    return document({"type": "flow.darcy_transient2d", "permeability": "1e-13 m^2", "dynamic_viscosity": "0.001 Pa s",
                     "storage_coefficient": "2e-8 1/Pa", "initial_pore_pressure": "10 kPa", "prescribed_pore_pressure": {"top": "0 Pa"},
                     "time_integration": scheme, **more}, times, cells)


def column(times, cells=(2, 16), scheme="backward_euler", **more):
    skeleton = {k: f"{v!r} {UNITS[k]}" if k in UNITS else v for k, v in SKELETON.items()}
    return document({"type": "mechanics.poroelasticity2d", **skeleton, "prescribed_pore_pressure": {"top": "0 Pa"}, "time_integration": scheme,
                     "prescribed_displacement": {"left": {"x": "0 m"}, "right": {"x": "0 m"}, "bottom": {"x": "0 m", "y": "0 m"}},
                     "traction": {"top": {"x": "0 Pa", "y": "-10 kPa"}}, **more}, times, cells)


def drained(result):
    """The largest error of the volume that has left the layer, over the largest exact one."""
    root = (np.arange(500) + 0.5) * np.pi
    exact = np.array([1 - 2 * np.sum(np.exp(-root ** 2 * C * t) / root ** 2) for t in result.time[1:]])
    volume = np.asarray(result.solved.fluid_volume_per_depth) / (2e-8 * 1e4 * 0.25)
    return np.abs(volume[0] - volume[1:] - exact) / exact.max()


@pytest.mark.parametrize("scheme", ["backward_euler", "bdf2"])
def test_long_steps_of_a_draining_layer_are_told(scheme):
    r = solve(layer(np.arange(11) * 40.0, scheme=scheme))
    message = notes(r)[LONG]
    said = float(re.search(r"estimated ([\d.]+) of its range", message).group(1))
    error = drained(r)
    assert error.max() > 0.05 and 0.8 * error.max() < said < 4 * error.max()
    assert error[-1] < 0.05 and "Only the times up to t = " in message and SHORT not in notes(r)
    step = float(re.search(r"Take steps of about (\S+) s", message).group(1))
    better = solve(layer(np.arange(int(400 / step) + 2) * step, scheme=scheme))
    assert drained(better).max() < 0.05


def test_the_volume_and_the_pressure_are_both_judged():
    from simcase.porous_steps import _Run, step_errors
    r = solve(layer(np.arange(11) * 40.0, cells=(2, 32)))
    y, root = np.asarray(r.mesh.nodes)[:, 1], (np.arange(300) + 0.5) * np.pi
    exact = 2 * np.sum(np.sin(np.outer(1 - y, root)) / root * np.exp(-root ** 2 * C * 40.0), axis=1)
    true = {"fluid volume that has moved": drained(r).max(), "pore pressure (root mean square)": np.sqrt(np.mean((r.pore_pressure[1] / 1e4 - exact) ** 2))}
    said = step_errors(_Run(r))
    assert set(said) == set(true) and min(true.values()) > 0.05
    assert all(0.8 * true[k] < said[k].max() < 4 * true[k] for k in true)


def test_the_named_steps_end_the_warning_and_leave_the_first_instant():
    """PS-1 of the review: the first instant after a sudden change is off with any step, and is told without a warning."""
    first = solve(layer(np.arange(11) * 40.0, cells=(2, 16)))
    step = float(re.search(r"Take steps of about (\S+) s", notes(first)[LONG]).group(1))
    for length in (step, step / 3):
        r = solve(layer(np.arange(60) * length, cells=(2, 64)))
        assert LONG not in notes(r) and drained(r).max() < 0.05
    message = notes(solve(layer(np.arange(61) * 2.0, cells=(2, 32))))[SUDDEN]
    assert message.startswith("at t = 2 s, the first instant after a sudden change") and "Everywhere else" in message


def test_a_change_on_the_way_is_sudden_only_if_one_step_brings_it():
    from simcase.porous_steps import _Run, sudden_steps
    table = {"waveform": "table", "time": {"unit": "s", "values": [0, 100, 101, 200]}, "values": {"unit": "kPa", "values": [10, 10, 0, 0]}}
    slow = {**table, "time": {"unit": "s", "values": [0, 40, 180, 200]}}
    marked = [np.flatnonzero(sudden_steps(_Run(solve(layer(np.arange(11) * 20.0, prescribed_pore_pressure={"top": t}))))).tolist()
              for t in (table, slow)]
    assert marked == [[1, 6], [1]]


def test_steps_and_elements_are_named_together():
    """The steps that an early error asks for can be too short for the elements: the message says so."""
    assert "make them smaller too" in notes(solve(layer(np.arange(11) * 40.0, cells=(2, 4))))[LONG]
    assert "make them smaller too" not in notes(solve(layer(np.arange(11) * 40.0, cells=(2, 32))))[LONG]


def test_an_error_that_lasts_is_told_as_such():
    r = solve(layer(np.arange(3) * 60.0))
    assert drained(r)[-1] > 0.05 and "At the last time the estimate is still" in notes(r)[LONG]


def test_steps_that_suit_are_not_told():
    for r in (solve(layer(np.arange(401) * 0.25, cells=(2, 32))), solve(column(np.arange(201) * 0.25, cells=(2, 64))),
              solve(layer([0.0, 1.0, 2.0], initial_pore_pressure="0 Pa"))):                          # nothing moves
        assert notes(r) == {}


def test_a_settlement_that_lags_is_told():
    """The load raises the pressure at once; the estimate must not take that for a rate."""
    r = solve(column(np.arange(5) * 1.0 / C_BIOT / 4))
    points = np.asarray(r.mesh.nodes)
    exact = np.array([terzaghi_consolidation(points, time=t, length=1.0, traction=(0.0, -10e3), **SKELETON).displacement[:, 1].min()
                      for t in r.time[1:]])
    error = np.max(np.abs(r.mean_displacement()["top"][1:, 1] / exact[-1] - exact / exact[-1]))
    assert error > 0.05 and LONG in notes(r)


@pytest.mark.parametrize("make, c, top", [(layer, C, 1e4), (column, C_BIOT, None)])
def test_a_first_step_too_short_for_the_elements_is_told(make, c, top):
    cell = 1 / 16
    r = solve(make(np.arange(4) * 0.02 * cell ** 2 / c))
    top = top or 1e4 * (1 / 12e6) / (2e-8 + 1 / 12e6)
    assert r.pore_pressure.max() > 1.05 * top
    message = notes(r)[SHORT]
    step = float(re.search(r"first step of at least (\S+) s", message).group(1))
    assert step == pytest.approx(cell ** 2 / (2 * c), rel=0.06)
    better = solve(make(np.arange(4) * step))
    assert better.pore_pressure.max() < 1.02 * top and SHORT not in notes(better)


def test_the_range_counts_gravity_and_not_what_a_source_does():
    still = solve(layer(np.arange(4) * 1.0, initial_pore_pressure="0 Pa", fluid_mass_density="1000 kg/m^3",
                        gravitational_acceleration=["0 m/s^2", "-9.81 m/s^2"]))
    assert still.pore_pressure.max() > 100 and SHORT not in notes(still)          # the weight of the water builds up below
    fed = solve(layer(np.arange(4) * 40.0, initial_pore_pressure="0 Pa", fluid_source_density="1e-5 1/s"))
    assert fed.pore_pressure.max() > 1e3 and SHORT not in notes(fed)


def test_mandels_rise_of_the_pressure_is_no_overshoot():
    """The pressure at the centre rises above its first value, and is right."""
    given = dict(length=(1.0, 0.25), force_per_depth=(0.0, -1e4), **SKELETON)
    c = mandel([[0.0, 0.0]], time=0.0, **given).consolidation_coefficient
    times = np.arange(101) * float(f"{0.2 / c / 100:.4g}")
    plate = [float(mandel([[0.0, 0.25]], time=t, **given).displacement[0, 1]) for t in times]
    doc = column(times, cells=(32, 8), scheme="bdf2")
    p = doc["physics"]["p"]
    del p["traction"]
    p["prescribed_pore_pressure"] = {"right": "0 Pa"}
    p["prescribed_displacement"] = {"left": {"x": "0 m"}, "bottom": {"y": "0 m"}, "top": {"y": {
        "waveform": "table", "time": {"unit": "s", "values": [float(t) for t in times]}, "values": {"unit": "m", "values": plate}}}}
    doc["geometry"]["domain"].update(xmax=1.0, ymax=0.25)
    r = solve(doc)
    centre = int(np.argmin(np.linalg.norm(np.asarray(r.mesh.nodes), axis=1)))
    assert r.pore_pressure[:, centre].max() > 1.05 * r.pore_pressure[1, centre] and SHORT not in notes(r)


def test_a_reason_accepts_the_warnings():
    doc = layer(np.arange(6) * 40.0, accept={LONG: "only the last time is read"})
    warned = [d for d in solve(doc).doc.diagnostics if d.code == LONG]
    assert len(warned) == 1 and warned[0].acknowledged is not None
