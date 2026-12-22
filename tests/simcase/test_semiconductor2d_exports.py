# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.semiconductor2d_mesh`` and ``simcase.solve_semiconductor2d``: the mesh ``run`` meshes for a
``semiconductor.steady2d`` document and the sweep on it, so that a caller (Studio's 2D page) can bound the grid
before solving. Registered 2026-12-22: every result array equal to ``simcase.run``'s, bit for bit, and the summary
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


@pytest.mark.parametrize("name", ["semiconductor_pn_diode", "semiconductor_mos_capacitor"])
def test_the_split_route_equals_run(name):
    d = _example(name)
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    b = simcase.solve_semiconductor2d(d, simcase.semiconductor2d_mesh(d))
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k], equal_nan=True) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb
    assert a.iv_csv() == b.iv_csv()


def test_the_split_route_refuses_as_run_does():
    d = _example("semiconductor_pn_diode")
    next(iter(d["physics"].values()))["statistics"] = "fermi_dirac"
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.semiconductor2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert "semiconductor2d_mesh" in simcase.__all__ and "solve_semiconductor2d" in simcase.__all__
