# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.porous2d_mesh`` and ``simcase.solve_porous2d``: the mesh ``run`` meshes for a ``flow.darcy2d``,
``flow.darcy_transient2d`` or ``mechanics.poroelasticity2d`` document and the solve on it, so that a caller (Studio's
2D page) can bound the mesh before solving. Registered 2026-12-22: every result array equal to ``simcase.run``'s, bit
for bit, and the summary equal but for its timing, for each shipped example of the three kinds."""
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


@pytest.mark.parametrize("name", ["porous_sheet_pile_seepage", "porous_drained_layer", "porous_terzaghi_column"])
def test_the_split_route_equals_run(name):
    d = _example(name)
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    b = simcase.solve_porous2d(d, simcase.porous2d_mesh(d))
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k]) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb


def test_the_split_route_refuses_as_run_does():
    d = _example("porous_sheet_pile_seepage")
    next(iter(d["physics"].values()))["type"] = "flow.darcy_transient2d"      # no study times: refused
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.porous2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert "porous2d_mesh" in simcase.__all__ and "solve_porous2d" in simcase.__all__
