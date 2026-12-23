# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.contact2d_mesh`` and ``simcase.solve_contact2d_meshed``: the mesh ``run`` meshes for a
``mechanics.contact2d`` document and the solve on it, so that a caller (Studio's 2D page) can bound the mesh before
solving. Registered 2026-12-23 (Studio's 2D contact page): every result array equal to ``simcase.run``'s, bit for bit,
and the summary and diagnostics equal but for the timing; on the frictionless example and on the sliding example
coarsened (0.5 mm, 4 steps) with each of the standard and dual multipliers."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def coarse_sliding(multipliers=None, steps=4):
    d = _example("sliding_cylinder_on_block")
    d["mesh"]["element_size"] = "0.5 mm"
    e = next(iter(d["physics"].values()))
    rows = e["load_path"]["translation"]["top"]
    e["load_path"]["translation"]["top"] = [rows[round(i * (len(rows) - 1) / (steps - 1))] for i in range(steps)]
    if multipliers:
        e["multipliers"] = multipliers
    return d


def _equal(d):
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    b = simcase.solve_contact2d_meshed(d, simcase.contact2d_mesh(d))
    aa, bb = a.fields, b.fields
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k]) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb


def test_the_split_route_equals_run_frictionless():
    d = _example("contact_cylinder_on_block")
    d["mesh"]["element_size"] = "0.25 mm"
    _equal(d)


@pytest.mark.parametrize("multipliers", [None, "dual"])
def test_the_split_route_equals_run_along_a_load_path(multipliers):
    _equal(coarse_sliding(multipliers))


def test_the_split_route_refuses_as_run_does():
    d = _example("contact_cylinder_on_block")
    next(iter(d["physics"].values()))["prescribed_displacement"] = {"nowhere": {"x": "0 mm", "y": "0 mm"}}
    with pytest.raises(DocumentError) as split:
        simcase.solve_contact2d_meshed(d, simcase.contact2d_mesh(d))
    with pytest.raises(DocumentError) as whole:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(split.value) == str(whole.value) and split.value.path == whole.value.path
    assert {"contact2d_mesh", "solve_contact2d_meshed", "solve_contact2d"} <= set(simcase.__all__)
