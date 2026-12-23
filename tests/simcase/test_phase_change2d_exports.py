# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.phase_change2d_mesh`` and ``simcase.solve_phase_change2d``: the phase-change kind's own mesh and solve,
exported so a caller (Studio) can mesh once and solve on that mesh.

The solve on the kind's own mesh equals ``simcase.run`` bitwise (SHA-256 of every result array), in the rectangle and
the region form; its summary and diagnostics equal ``run``'s but for the wall times (``W-PHASE-STEP`` on a one-step
strip, ``I-MESH-CONTROL-RAISED`` from the region mesher); a wall that run refuses after meshing is refused alike;
another kind is refused at its type."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def times_taken(doc, taken):
    """``doc`` on the study times ``taken`` (a slice), each time table cut alike (the test's own time budget)."""
    doc["study"]["time"]["values"] = doc["study"]["time"]["values"][taken]
    for group in doc["physics"]["pc"].values():
        if isinstance(group, dict):
            for value in group.values():
                if isinstance(value, dict) and "values" in value:
                    value["values"] = value["values"][taken]
    return doc


def strip(taken):
    """The shipped Neumann strip (the rectangle form)."""
    return times_taken(example("phase_change_neumann_strip"), taken)


def paraffin(taken):
    """The shipped paraffin in aluminium (the region form)."""
    return times_taken(example("phase_change_paraffin_in_aluminium"), taken)


def raised_circle(taken):
    """The paraffin as a circle beside an aluminium fin, its circle segment count raised by the mesher."""
    doc = paraffin(taken)
    doc["geometry"]["components"]["wall"]["features"] = [
        {"name": "paraffin", "type": "circle", "cx": 0.015, "cy": 0.005, "r": 0.003, "material": "paraffin"},
        {"name": "fin", "type": "rect", "x": 0.01803, "y": 0.003, "w": 0.005, "h": 0.004, "material": "aluminium"}]
    doc["mesh"]["controls"] = [{"select": "paraffin", "circle_segment_count": 8}]
    return doc


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def found(doc):
    return [(d.code, d.path, d.message) for d in doc.diagnostics]


CASES = {"strip, first 100 steps": (strip(slice(0, 101)), None),
         "strip in one step": (strip(slice(None, None, 800)), "W-PHASE-STEP"),
         "paraffin, first 40 steps": (paraffin(slice(0, 41)), None),
         "raised circle, first 4 steps": (raised_circle(slice(0, 5)), "I-MESH-CONTROL-RAISED")}


@pytest.mark.parametrize("case", list(CASES))
def test_the_solve_on_the_kinds_mesh_is_run(case):
    doc, code = CASES[case]
    given_a, given_mesh, given_b = (Document.from_dict(copy.deepcopy(doc)) for _ in range(3))
    a = run(given_a, verbose=False)
    meshed = simcase.phase_change2d_mesh(given_mesh)
    b = simcase.solve_phase_change2d(given_b, meshed)
    assert type(a) is type(b)
    a_arrays, b_arrays = a.arrays(), b.arrays()
    assert a_arrays.keys() == b_arrays.keys()
    assert {k: sha(v) for k, v in a_arrays.items()} == {k: sha(v) for k, v in b_arrays.items()}
    summary_a, summary_b = a.summary(), b.summary()
    # the wall times differ (the meshed solve does not mesh); everything else is the same
    summary_a.pop("timing"), summary_b.pop("timing")
    assert json.dumps(summary_a, sort_keys=True, default=str) == json.dumps(summary_b, sort_keys=True, default=str)
    assert found(a.doc) == found(b.doc) and found(given_a) == found(given_b)
    if code is not None:
        assert code in [d.code for d in given_a.diagnostics]
        assert code in [d["code"] for d in summary_b["diagnostics"]]


def test_a_wall_refused_after_meshing_is_refused_alike():
    doc = paraffin(slice(0, 3))
    doc["geometry"]["components"]["wall"]["features"][0]["x"] = 0.0          # the paraffin reaches the left side
    pc = doc["physics"]["pc"]
    pc["initial_temperature"] = {"background": "295 K", "paraffin": "290 K"}
    pc["prescribed_temperature"] = {"left": "295 K"}
    del pc["inward_heat_flux"]
    with pytest.raises(DocumentError) as by_run:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    meshed = simcase.phase_change2d_mesh(copy.deepcopy(doc))
    with pytest.raises(DocumentError) as by_solve:
        simcase.solve_phase_change2d(copy.deepcopy(doc), meshed)
    assert by_run.value.path == "physics.pc.prescribed_temperature.left"
    assert (str(by_solve.value), by_solve.value.path, by_solve.value.code) == (
        str(by_run.value), by_run.value.path, by_run.value.code)


def test_another_kind_is_refused_at_its_type():
    doc = example("flow_channel_post")
    (name, _p), = doc["physics"].items()
    with pytest.raises(DocumentError) as caught:
        simcase.phase_change2d_mesh(doc)
    assert (caught.value.path, caught.value.code) == (f"physics.{name}.type", "E-CONTRACT")
    with pytest.raises(DocumentError) as caught:
        simcase.solve_phase_change2d(doc, simcase.phase_change2d_mesh(strip(slice(0, 2))))
    assert (caught.value.path, caught.value.code) == (f"physics.{name}.type", "E-CONTRACT")
