# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-RESONANCE-SKIPPED`` and ``I-RESONANCE-SKIPPED`` of ``mechanics.harmonic3d``: a peak between the frequencies asked, and the
damping ratio per frequency of its summary. The shipped plate has its first resonance at 417 Hz."""
import json
import math
from pathlib import Path
from dataclasses import replace

import numpy as np
import pytest

from simcase import Document, run
from simcase import mechanics3d
from simcase.cli import main

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "harmonic_plate.json"
CODES = ("W-RESONANCE-SKIPPED", "I-RESONANCE-SKIPPED")


def plate(frequency=None, **entry):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = data["physics"]["response"]
    if frequency is not None:
        p["frequency"]["values"] = [float(f) for f in frequency]
    p.update(entry)
    data["physics"]["response"] = {k: v for k, v in p.items() if v is not None}
    return data


def resonance_hz(result):
    """The skipped resonance of the plate as the note finds it, on this run's own mesh: its last digits depend on the
    mesh, which macOS's Qhull (fused multiply-adds) makes otherwise (417.076 Hz there, 417.078 Hz on Linux)."""
    inputs = {**mechanics3d.harmonic_inputs(result.doc.copy(), result.mesh, {(int(n), c): 0.0 for n in np.flatnonzero(
        result.node_coordinates[:, 0] == 0) for c in range(3)}), "traction": {"z1": (0.0, 0.0, -1000.0)}}
    found, _lines, _spent = mechanics3d._look_between(result.quadratic, result.response, inputs)
    return found.frequency


def told(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code in CODES]


def test_the_shipped_plate_has_a_note():
    result, (note,) = told(plate())
    assert note.code == "I-RESONANCE-SKIPPED" and note.severity == "info" and note.path == "physics.response.frequency"
    hz = resonance_hz(result)
    assert f"{hz:.4g}" == "417.1"
    assert f"{hz:.6g} Hz lies between 100 and 500 Hz" in note.message and "17 times the largest one listed" in note.message
    assert "resonance_check" in result.summary()["timing"]["wall_time"]


def test_a_sweep_that_steps_over_the_peak_is_warned_and_the_spacing_advised_ends_it():
    coarse = [100, 300, 500, 700, 900]
    result, (found,) = told(plate(coarse, accept={"W-RESONANCE-SKIPPED": "a first look"}))
    assert found.code == "W-RESONANCE-SKIPPED" and found.acknowledged == "a first look"
    step = float(found.message.split("no more than ")[1].split(" Hz")[0])
    peak = float(found.message.split("largest |u| there is ")[1].split(" m")[0])
    fine, none = told(plate(sorted({*coarse, *(417.078 + step*(k + 0.5) for k in range(-3, 3))})))
    assert not none and 0.92*peak < fine.maximum_displacement_amplitude.max() <= 1.01*peak
    assert result.maximum_displacement_amplitude.max() < 0.1*peak
    assert fine.displacement[0].tobytes() == result.displacement[0].tobytes()


def test_strict_counts_a_sweep_and_not_a_few_frequencies(tmp_path):
    for frequency, code in (([100, 300, 500, 700, 900], 3), ([100, 500, 1000], 0)):
        model = tmp_path / "m.json"
        model.write_text(json.dumps(plate(frequency)), encoding="utf-8")
        assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / f"{code}")]) == code


def test_a_range_without_a_resonance_or_past_one_says_nothing():
    assert not told(plate([420, 500, 600, 700, 800]))[1]
    assert not told(plate([500]))[1]
    result, none = told(plate([100, 500]))
    assert not none and any("not checked" in line for line in result.log)


def test_a_search_that_fails_does_not_stop_the_run(monkeypatch):
    def boom(*args, **kwargs):
        raise ValueError("structural eigenpair residual exceeds 1e-6; check")
    monkeypatch.setattr("galerkin.structural_harmonic3d.skipped_resonance", boom)
    result, none = told(plate())
    assert not none and any("not checked (structural eigenpair residual" in line for line in result.log)


def test_without_damping_the_resonance_is_named_without_an_amplitude():
    _result, (found,) = told(plate([100, 200, 400, 500, 600], stiffness_proportional_damping_coefficient=None))
    assert found.code == "W-RESONANCE-SKIPPED" and "without damping the response has no limit there" in found.message


@pytest.mark.parametrize("near, one, damping", [(417.0, True, None), (417.0, True, "1e-12 s"), (400.0, False, None)])
def test_a_rounding_warning_beside_the_same_resonance_is_one_with_it(near, one, damping):
    """A resonance that is not the one beside the uncertain frequency keeps its own warning."""
    data = plate([100, 200, near, 500, 600], stiffness_proportional_damping_coefficient=damping)
    result = run(Document.from_dict(data), verbose=False)
    doc = result.doc.copy()
    before = len(doc.diagnostics)
    inputs = {**mechanics3d.harmonic_inputs(doc, result.mesh, {(int(n), c): 0.0 for n in np.flatnonzero(
        result.node_coordinates[:, 0] == 0) for c in range(3)}), "traction": {"z1": (0.0, 0.0, -1000.0)}}
    unsure = replace(result.response, rounding_correction=((), (), (3e-6, 1e-7), (), ()))
    mechanics3d._note_frequencies(doc, result.quadratic, unsure, inputs)
    said = [d for d in tuple(doc.diagnostics)[before:]]
    assert [d.code for d in said] == ["W-ROUNDING-UNCERTAIN"] + ["W-RESONANCE-SKIPPED"] * (not one)
    assert said[0].path == "physics.response.frequency" and "by 3.0e-06 of itself at " + str(int(near)) in said[0].message
    hz = resonance_hz(result)
    assert f"{hz:.4g}" == "417.1" and (f"which is at {hz:.9g} Hz" in said[0].message) == one
    if one:
        assert ("without damping the response there has no limit" in said[0].message) == (damping is None)


def test_the_summary_gives_the_damping_ratio():
    alpha, beta = 20.0, 1e-5
    data = plate([0, 100, 500], mass_proportional_damping_coefficient=f"{alpha} 1/s")
    rows = told(data)[0].summary()["frequencies"]
    assert "modal_damping_ratio" not in rows[0]                                        # alpha/(2 omega) at 0 Hz
    for row, f in zip(rows[1:], (100, 500)):
        assert row["modal_damping_ratio"] == {"value": pytest.approx(alpha/(4*math.pi*f) + beta*math.pi*f, rel=1e-12), "unit": "1"}
    rows = told(plate(stiffness_proportional_damping_coefficient=None))[0].summary()["frequencies"]
    assert not any("modal_damping_ratio" in row for row in rows)
