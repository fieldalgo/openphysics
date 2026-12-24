# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TORQUE-MESH`` of the rotating machine documents (docs/packages/simcase/em_rotating_machine2d.md, "A mesh too coarse for the
torque"). The cogging machine's torque at 3.75 degrees converges to 0.271 N m with the engine's own linear elements."""
import copy
import json
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run, torque_resolution

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODE = torque_resolution.CODE


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def layers(document):
    block = document["geometry"]["machine"]
    return [layer for side in ("rotor", "stator") for layer in block[side]["layers"]]


def coarse():
    """The shipped cogging machine with a quarter of its radial divisions: 0.322 N m, 19 % too much."""
    document = example("machine_cogging_12s8p")
    for layer in layers(document):
        layer["radial_divisions"] //= 4
    return document


def loaded(count, speed="9000 deg/s"):
    """The slotless machine turning with 40 A in its winding and magnets that conduct; ``count`` angular divisions."""
    document = example("machine_slotless_4pole")
    document["geometry"]["machine"]["angular_divisions"] = count
    for layer in layers(document):
        layer["radial_divisions"] = max(1, layer["radial_divisions"] * count // 96)
    document["materials"]["ndfeb"]["electrical_conductivity"] = "6.25e5 S/m"
    physics = document["physics"]["machine"]
    physics["windings"]["a"]["current"] = "40 A"
    physics["initial_state"] = "magnetostatic"
    document["study"]["time"]["values"] = [k / 600 for k in range(7)]                 # 15 degrees a step: whole pitches at 24 and 96
    return document


def told(document):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


def test_a_coarse_machine_is_told_the_better_torque_and_divisions_that_reach_it():
    result, notes = told(coarse())
    assert np.abs(result.torque).max() > 1.15 * 0.271 and len(notes) == 1
    assert notes[0].path == "geometry.machine.angular_divisions"
    assert float(re.search(r"at rotor angle 3.75 deg \((\S+) N m", notes[0].message)[1]) == pytest.approx(0.271, rel=0.01)
    document = coarse()
    document["geometry"]["machine"]["angular_divisions"] = int(re.search(r"angular_divisions (\d+)", notes[0].message)[1])
    for layer in layers(document):
        layer["radial_divisions"] = int(re.search(rf"\b{layer['name']} (\d+)", notes[0].message)[1])
    result, notes = told(document)
    assert np.abs(result.torque).max() == pytest.approx(0.271, rel=0.03) and not notes


def test_the_shipped_machines_are_quiet():
    """The slotless one carries no current: its torque is rounding, which is measured against what the gap could carry."""
    assert not told(example("machine_cogging_12s8p"))[1]
    document = example("machine_slotless_4pole")
    document["study"]["time"]["values"] = document["study"]["time"]["values"][:4]
    result, notes = told(document)
    assert np.abs(result.torque).max() < 1e-9 and not notes


def test_a_turning_machine_is_compared_with_its_currents_and_eddy_currents_held():
    """A quarter of the divisions; the instants are the same. Without the eddy currents or the current the torque is another. What is
    left is mostly the circle of 24 chords, which quadratic elements on the same mesh keep."""
    fine, quiet = told(loaded(96))
    result, notes = told(loaded(24))
    assert not quiet and "at time" in notes[0].message
    found = torque_resolution.compare((result.rotor, result.stator), result.solver_arguments, result.solved, range(1, 7))
    linear = np.array([one[1] for one in found])
    quadratic = np.array([one[2] for one in found])
    scale = np.abs(fine.torque).max()
    assert np.abs(quadratic - fine.torque[1:]).max() < 0.5 * np.abs(linear - fine.torque[1:]).max() < 0.05 * scale
    assert max(np.abs(result.solved.joule_power)) > 0


def test_the_result_is_the_same_and_the_warning_is_accepted(monkeypatch):
    document = coarse()
    document["physics"]["machine"]["accept"] = {CODE: "a trend only"}
    result, notes = told(document)
    assert len(notes) == 1 and notes[0].acknowledged == "a trend only"
    monkeypatch.setattr(torque_resolution, "flag", lambda *_a: None)
    without = told(coarse())[0]
    assert all(np.array_equal(value, without.arrays()[name]) for name, value in result.arrays().items())


def test_the_first_of_two_torques_equal_but_for_rounding_is_taken():
    size = np.array([0.0, 0.189, 0.322, 0.257, -0.257, -0.322 * (1 + 1e-14), -0.189])
    assert torque_resolution.looked_at(size, 0) == [2, 3]
    assert torque_resolution.looked_at(np.array([9.0, 1.0, 1.0]), 1) == [1]


def test_a_large_mesh_is_not_compared_and_says_so(monkeypatch):
    monkeypatch.setattr(torque_resolution, "MOST_NODES", 100)
    result, notes = told(coarse())
    assert not notes and "more than 100 nodes" in result.summary()["torque_note"]
    assert any("Not compared with quadratic elements" in line for line in result.log)
