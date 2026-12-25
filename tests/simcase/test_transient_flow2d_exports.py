# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.transient_flow2d_mesh`` and ``simcase.solve_transient_flow2d``: the transient 2D flow kind's own mesh and
solve, exported so a caller (Studio, record fixtures on stored meshes) can mesh once and solve on that mesh.

Registered with the transient 2D flow page (2026-12-22): the solve on the kind's own mesh equals ``simcase.run``
bitwise (SHA-256 of every result array); a boundary name without mesh edges is refused alike; another kind is refused
at its type."""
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


def short_startup(steps=12):
    """The shipped start-up channel over its first ``steps`` steps (the test's own time budget)."""
    doc = json.loads((EXAMPLES / "transient_channel_startup.json").read_text(encoding="utf-8"))
    values = doc["study"]["time"]["values"]
    doc["study"]["time"]["values"] = values[:steps + 1]
    return doc


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def test_the_solve_on_the_kinds_mesh_is_run():
    doc = short_startup()
    a = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    meshed = simcase.transient_flow2d_mesh(Document.from_dict(copy.deepcopy(doc)))
    b = simcase.solve_transient_flow2d(copy.deepcopy(doc), meshed)
    a_arrays, b_arrays = a.arrays(), b.arrays()
    assert a_arrays.keys() == b_arrays.keys()
    assert {k: sha(v) for k, v in a_arrays.items()} == {k: sha(v) for k, v in b_arrays.items()}
    summary_a, summary_b = a.summary(), b.summary()
    # the wall times differ (and the meshed solve takes no mesh seconds); everything else is the same
    summary_a.pop("timing"), summary_b.pop("timing")
    assert json.dumps(summary_a, sort_keys=True, default=str) == json.dumps(summary_b, sort_keys=True, default=str)


def test_a_name_without_mesh_edges_is_refused_alike():
    doc = short_startup(2)
    next(iter(doc["physics"].values()))["prescribed_velocity"]["nowhere"] = ["0 m/s", "0 m/s"]
    with pytest.raises(DocumentError) as by_run:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    with pytest.raises(DocumentError) as by_mesh:
        simcase.transient_flow2d_mesh(copy.deepcopy(doc))
    assert (str(by_mesh.value), by_mesh.value.path) == (str(by_run.value), by_run.value.path)


def test_another_kind_is_refused_at_its_type():
    doc = json.loads((EXAMPLES / "flow_channel_post.json").read_text(encoding="utf-8"))
    with pytest.raises(DocumentError) as caught:
        simcase.transient_flow2d_mesh(doc)
    assert caught.value.path.endswith(".type")
    with pytest.raises(DocumentError):
        simcase.solve_transient_flow2d(doc, simcase.flow2d_mesh(doc))
