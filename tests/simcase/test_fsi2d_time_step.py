# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""fsi.transient2d: the time-step check of a document (check_time_step, default true).

- On by default: the result's arrays and its other diagnostics are the same, bit for bit, with the check off; the
  check's own codes are the only difference, and the coarse run's warnings do not reach the document.
- Off: I-FSI-TIME-STEP-NOT-CHECKED at physics.<name>.check_time_step.
- A sudden start (a constant inflow from rest) is W-FSI-TIME-STEP-UNCHECKED; too few steps are not checked.
- fsi.steady2d refuses check_time_step.
"""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run

ROOT = Path(__file__).resolve().parents[2]


def flap(steps=4, **physics):
    data = json.loads((ROOT / "examples" / "simcase" / "fsi_flap_startup.json").read_text(encoding="utf-8"))
    data["study"]["time"]["values"] = [round(0.02 * i, 10) for i in range(steps + 1)]
    data["physics"]["fsi"].update({"spectral_radius": 0.8, **physics})
    data["mesh"] = {"element_size": "0.1 m", "controls": [{"select": "flap", "element_size": "0.04 m"}]}
    return data


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def codes(result):
    return [(d.code, d.path) for d in result.doc.diagnostics]


def arrays(result):
    s = result.solved
    return [np.asarray(s.solid.displacement), np.asarray(s.solid.velocity), np.asarray(s.flow.velocity),
            np.asarray(s.flow.pressure), np.asarray(s.interface_power_solid)]


@pytest.fixture(scope="module")
def on_and_off():
    return solved(flap()), solved(flap(check_time_step=False))


def test_the_check_changes_no_array_and_no_other_diagnostic(on_and_off):
    on, off = on_and_off
    assert all(np.array_equal(a, b) for a, b in zip(arrays(on), arrays(off)))
    mine = {"W-FSI-TIME-STEP", "W-FSI-TIME-STEP-UNCHECKED", "I-FSI-TIME-STEP-NOT-CHECKED", "I-FSI-TIME-STEP-RINGING"}
    assert [c for c in codes(on) if c[0] not in mine] == [c for c in codes(off) if c[0] not in mine]
    assert on.time_step_check is not None and on.time_step_check.status in ("silent", "warn")
    assert on.time_step_check.change is not None
    expected = set() if on.time_step_check.status == "silent" else {"last_window", "force"}
    assert set(on.time_step_check.others) == expected                  # information, measured when it warns
    assert on.timings["time_step_check"] > 0


@pytest.mark.parametrize("where", ["_inflow_magnitudes", "check_time_step_2d"])
def test_a_failing_check_keeps_the_solution(on_and_off, monkeypatch, where):
    import galerkin.fsi as engine
    from simcase import fsi2d

    def broken(*args, **kwargs):
        raise RuntimeError("planted")
    monkeypatch.setattr(fsi2d if where == "_inflow_magnitudes" else engine, where, broken)
    result = solved(flap())
    _on, off = on_and_off
    assert all(np.array_equal(a, b) for a, b in zip(arrays(result), arrays(off)))
    found = [d for d in result.doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert [d.path for d in found] == ["physics.fsi"] and "half the time step" in found[0].message
    assert result.time_step_check is None


def test_off_says_the_step_was_not_checked(on_and_off):
    _on, off = on_and_off
    assert ("I-FSI-TIME-STEP-NOT-CHECKED", "physics.fsi.check_time_step") in codes(off)
    assert off.time_step_check is None


def test_a_sudden_start_is_unchecked():
    data = flap()
    data["physics"]["fsi"]["prescribed_velocity"]["left"] = ["0.1 m/s", "0 m/s"]
    result = solved(data)
    assert ("W-FSI-TIME-STEP-UNCHECKED", "physics.fsi") in codes(result)
    assert result.time_step_check.status == "sudden"


def test_too_few_steps_are_not_checked():
    result = solved(flap(steps=3))
    assert ("I-FSI-TIME-STEP-NOT-CHECKED", "physics.fsi") in codes(result)


def test_the_steady_type_refuses_the_switch():
    data = json.loads((ROOT / "examples" / "simcase" / "fsi_flap_steady.json").read_text(encoding="utf-8"))
    data["physics"]["fsi"]["check_time_step"] = True
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert info.value.path == "physics.fsi.check_time_step"
