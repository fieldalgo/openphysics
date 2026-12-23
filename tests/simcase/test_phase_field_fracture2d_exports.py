# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.phase_field_fracture2d_mesh`` and ``simcase.solve_phase_field_fracture2d``: the phase-field fracture
kind's own mesh and solve, exported so a caller (Studio's 2D page, record fixtures on stored meshes) can mesh once and
solve on that mesh.

Registered with the phase-field fracture page (2026-12-23, FR1): the solve on the kind's own mesh equals
``simcase.run`` bit for bit (SHA-256 of every result array), with the same summary but for the wall times and the
same ``W-RESOLUTION`` diagnostics; a stopped path raises the same ``E-PATH-STOPPED`` with equal ``partial`` arrays; a
stop at the first factor keeps nothing; another kind is refused at its type."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, examples, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def plate(factors=(0.4, 0.8), **extra):
    """The shipped edge-cracked plate at the given load factors (0.4 and 0.8: the crack stays put)."""
    doc = copy.deepcopy(examples.EXAMPLES["phase_field_edge_crack"])
    p = doc["physics"]["crack"]
    p["load_factors"] = {"values": list(factors)}
    p.update(extra)
    return doc


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def digests(result):
    return {k: sha(v) for k, v in result.arrays().items()}


def diagnostics(doc):
    return [(d.code, d.path, d.message) for d in doc.diagnostics]


def summary_without_times(result):
    out = result.summary()
    out.pop("timing")
    return json.dumps(out, sort_keys=True, default=str)


def test_fr1_the_solve_on_the_kinds_mesh_is_run():
    by_run = Document.from_dict(plate())
    a = run(by_run, verbose=False)
    by_split = Document.from_dict(plate())
    b = simcase.solve_phase_field_fracture2d(by_split, simcase.phase_field_fracture2d_mesh(by_split))
    assert a.arrays().keys() == b.arrays().keys()
    assert digests(a) == digests(b)
    assert summary_without_times(a) == summary_without_times(b)
    assert diagnostics(by_run) == diagnostics(by_split)
    assert [c for c, _p, _m in diagnostics(by_run)].count("W-RESOLUTION") == 1     # at mesh (the graded far zone)


def test_fr1_a_stopped_path_stops_alike_with_equal_partial_arrays():
    doc = plate((0.4, 0.8, 1.6), staggered_iteration_limit=20)        # the cracking step needs about 100
    with pytest.raises(DocumentError) as by_run:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    split = Document.from_dict(copy.deepcopy(doc))
    with pytest.raises(DocumentError) as by_split:
        simcase.solve_phase_field_fracture2d(split, simcase.phase_field_fracture2d_mesh(split))
    for err in (by_run.value, by_split.value):
        assert (err.code, err.path) == ("E-PATH-STOPPED", "physics.crack.load_factors")
    assert str(by_run.value) == str(by_split.value)
    a, b = by_run.value.partial, by_split.value.partial
    assert not a.complete and not b.complete and list(b.load_factor) == [0.4, 0.8]
    assert digests(a) == digests(b)
    assert summary_without_times(a) == summary_without_times(b)


def test_fr1_a_stop_at_the_first_factor_keeps_nothing_alike():
    doc = plate(staggered_iteration_limit=1)
    with pytest.raises(DocumentError) as by_run:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    with pytest.raises(DocumentError) as by_split:
        simcase.solve_phase_field_fracture2d(doc, simcase.phase_field_fracture2d_mesh(doc))
    assert (str(by_split.value), by_split.value.code) == (str(by_run.value), "E-PATH-STOPPED")
    assert getattr(by_split.value, "partial", None) is None


def test_another_kind_is_refused_at_its_type():
    doc = json.loads((EXAMPLES / "flow_channel_post.json").read_text(encoding="utf-8"))
    with pytest.raises(DocumentError) as caught:
        simcase.phase_field_fracture2d_mesh(doc)
    assert caught.value.path.endswith(".type") and caught.value.code == "E-CONTRACT"
    with pytest.raises(DocumentError) as caught:
        simcase.solve_phase_field_fracture2d(doc, simcase.flow2d_mesh(doc))
    assert caught.value.path.endswith(".type")


def test_the_names_are_public():
    assert {"phase_field_fracture2d_mesh", "solve_phase_field_fracture2d"} <= set(simcase.__all__)
