# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SKIN-DEPTH`` of coils over bodies of revolution and of sine drives in time, and ``W-WAVEFORM-SAMPLING`` of time steps too
long for a sine or for a coil that is switched on. The limits were registered before the code."""
import copy
import json
import math

import numpy as np
import pytest
from scipy.constants import mu_0

from simcase import Document, run
from simcase.cli import main

SIGMA, RADIUS = 1e6, 1e-3
#: a rod in a coil, both as high as the model; 0.25 mm elements
SIZE = 2.5e-4


def coil(entry, study=None):
    return {"openphysics": "0.3", "name": "coil on a rod", "geometry": {"version": 1, "components": {"c": {
        "dimension": "axisymmetric", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 1},
        "background": {"material": "air"},
        "features": [{"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 1, "material": "metal"},
                     {"name": "winding", "type": "rect", "x": 1.5, "y": 0, "w": 1, "h": 1, "material": "air"}]}}},
        "materials": {"air": {}, "metal": {"electrical_conductivity": "1e6 S/m"}}, "physics": {"p": entry},
        "mesh": {"element_size": "0.25 mm"}, "study": study or {"type": "single"},
        "results": {"save_fields": False, "plots": False}}


def frequency_of(depth):
    return 1.0 / (math.pi * mu_0 * SIGMA * depth ** 2)


def impedance(*frequencies):
    return coil({"type": "em.eddy_current_axisymmetric", "frequency": {"unit": "Hz", "values": list(frequencies)},
                 "coils": {"w": {"region": "winding", "turn_count": 10}}})


def in_time(drive, times, **entry):
    return coil({"type": "em.transient_eddy2d", "coils": {"w": {"region": "winding", "turn_count": 10, **drive}}, **entry},
                {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}})


def sine(frequency, steps, periods=1, **entry):
    return in_time({"current": {"waveform": "sine", "amplitude": "1 A", "frequency": f"{frequency!r} Hz"}},
                   np.arange(periods * steps + 1) / (steps * frequency), **entry)


def found(doc):
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return [(d.code, d.path) for d in result.doc.diagnostics if d.code.startswith("W-")], result


DEPTH, STEPS = ("W-SKIN-DEPTH", "mesh.element_size"), ("W-WAVEFORM-SAMPLING", "study.time")


def test_a_coarse_rod_is_named_at_the_highest_frequency():
    fine, coarse = frequency_of(4 * SIZE), frequency_of(0.3 * SIZE)
    assert found(impedance(fine))[0] == []
    codes, result = found(impedance(coarse, fine))
    message, = [d.message for d in result.doc.diagnostics if d.code == "W-SKIN-DEPTH"]
    assert codes == [DEPTH] and "'rod'" in message and f"{coarse:.6g} Hz" in message
    assert found(impedance(0.0))[0] == []


def test_a_sine_in_time_is_held_to_the_same_depth():
    assert found(sine(frequency_of(4 * SIZE), 40))[0] == []
    assert found(sine(frequency_of(0.3 * SIZE), 40))[0] == [DEPTH]


@pytest.mark.parametrize("scheme, least", [("bdf2", 25), ("backward_euler", 40)])
def test_steps_in_a_period(scheme, least):
    f = frequency_of(4 * SIZE)
    assert found(sine(f, least, time_integration=scheme))[0] == []
    assert found(sine(f, least - 1, time_integration=scheme))[0] == [STEPS]


@pytest.mark.parametrize("steps, codes", [(4.0, []), (1.0, [STEPS]), (0.02, [])])
def test_a_coil_switched_on(steps, codes):
    """``steps`` to the time constant L/R; at 0.02 the current has settled within the first step as it should."""
    air = lambda d: d["materials"].update(metal={}) or d
    _none, r = found(air(impedance(1.0)))
    inductance = float(np.asarray(r.inductance)[0, 0, 0])
    tau = inductance / 2.0
    doc = air(in_time({"electric_potential": "-3 V", "resistance": "2 Ohm"}, np.arange(9) * tau / steps))
    got, result = found(doc)
    assert got == codes
    assert np.asarray(result.solved.current["w"])[1] == pytest.approx(-1.5 / (1 + steps), rel=1e-9)
    if codes:
        assert "50 % of its final current" in result.doc.diagnostics[-1].message


def test_the_warnings_can_be_accepted_and_belong_to_the_run(tmp_path):
    def end(name, doc):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(doc), encoding="utf-8")
        return main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)])
    deep = impedance(frequency_of(0.3 * SIZE))
    held = Document.from_dict(copy.deepcopy(deep))
    run(held, verbose=False)
    assert [d.code for d in held.diagnostics if d.code.startswith("W-")] == []
    assert end("deep", deep) == 3
    deep["mesh"]["element_size"] = {"value": "0.25 mm", "accept": {"W-SKIN-DEPTH": "a first look"}}
    assert end("deep_accepted", deep) == 0
    for name, doc in (("sine", sine(frequency_of(4 * SIZE), 10)),
                      ("switched", in_time({"electric_potential": "1 V", "resistance": "1 Ohm"}, np.arange(9) * 1e-6))):
        assert end(name, doc) == 3
        doc["study"]["time"] = {"value": doc["study"]["time"], "accept": {"W-WAVEFORM-SAMPLING": "a first look"}}
        assert end(f"{name}_accepted", doc) == 0
