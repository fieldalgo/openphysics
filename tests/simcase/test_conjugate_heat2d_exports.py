# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.conjugate_heat2d_mesh`` and ``simcase.solve_conjugate_heat2d``: the region mesh ``run`` meshes and the
solve on it, so that a caller (Studio's 2D page) can bound the mesh before solving. Registered 2026-12-22: every
result array equal to ``simcase.run``'s, bit for bit, and the summary equal but for its timing."""
from __future__ import annotations

import copy

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError
from simcase.examples import EXAMPLES


def _doc(**entry):
    d = copy.deepcopy(EXAMPLES["conjugate_chip_channel"])
    next(iter(d["physics"].values())).update(entry)
    return d


@pytest.mark.parametrize("entry", [{}, {"element_order": 1, "flow": None}])
def test_the_split_route_equals_run(entry):
    d = _doc(**{k: v for k, v in entry.items() if v is not None})
    if "flow" in entry:
        next(iter(d["physics"].values()))["flow"]["model"] = "flow.stokes2d"
    a = simcase.run(Document.from_dict(copy.deepcopy(d)), verbose=False)
    meshed = simcase.conjugate_heat2d_mesh(d)
    assert len(meshed[0].triangles) > 0 and set(meshed[1].values()) == {"water", "silicon"}
    b = simcase.solve_conjugate_heat2d(d, meshed)
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k]) and aa[k].dtype == bb[k].dtype, k
    sa, sb = a.summary(), b.summary()
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb


def test_the_split_route_refuses_as_run_does():
    d = _doc()
    del d["materials"]["silicon"]["thermal_conductivity"]
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.conjugate_heat2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert "conjugate_heat2d_mesh" in simcase.__all__ and "solve_conjugate_heat2d" in simcase.__all__
