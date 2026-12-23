# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.electrochemistry2d_mesh`` and ``simcase.solve_electrochemistry2d``: the mesh ``run`` meshes for an
``electrochemistry.secondary2d`` or ``electrochemistry.tertiary2d`` document and the solve on it, so that a caller
(Studio's 2D page) can bound the mesh before solving. Registered 2026-12-23: every result array equal to ``simcase.run``'s, bit for bit, and the summary
equal but for its timing, for each shipped example."""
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


@pytest.mark.parametrize("name", ["electrochemistry_secondary_cell", "electrochemistry_binary_layer", "electrochemistry_porous_transient"])
def test_the_split_route_equals_run(name):
    d = _example(name)
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    b = simcase.solve_electrochemistry2d(d, simcase.electrochemistry2d_mesh(d))
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k], equal_nan=True) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb


def test_the_split_route_refuses_as_run_does():
    d = _example("electrochemistry_secondary_cell")
    next(iter(d["physics"].values()))["prescribed_electric_potential"] = {"nowhere": "0 V"}
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.electrochemistry2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert "electrochemistry2d_mesh" in simcase.__all__ and "solve_electrochemistry2d" in simcase.__all__
