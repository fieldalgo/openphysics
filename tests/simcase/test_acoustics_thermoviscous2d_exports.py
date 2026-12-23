# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.thermoviscous2d_mesh`` and ``simcase.solve_thermoviscous2d``: the mesh ``run`` meshes for an
``acoustics.thermoviscous2d`` document and the solve on it, so that a caller (Studio's 2D page) can bound the mesh
before solving. Registered 2026-12-23 (the boundary-layer acoustics page): every result array equal to
``simcase.run``'s, bit for bit, and the summary equal but for its timing, for each shipped example of the kind."""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError

sys.path.insert(0, str(Path(__file__).resolve().parent))
from acoustics2d_runs import run_once  # noqa: E402  (shared with the 2D acoustics page's tests: one run per document)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("name", ["porous_lined_duct", "thermoviscous_resonator", "thermoviscous_slit"])
def test_the_split_route_equals_run(name):
    d = _example(name)
    a = run_once(d)
    b = simcase.solve_thermoviscous2d(copy.deepcopy(d), simcase.thermoviscous2d_mesh(copy.deepcopy(d)))
    aa, bb = a.arrays(), b.arrays()
    assert list(aa) == list(bb)
    for k in aa:
        assert np.array_equal(aa[k], bb[k], equal_nan=True) and aa[k].dtype == bb[k].dtype, k
    sa, sb = copy.deepcopy(a.summary()), copy.deepcopy(b.summary())
    for s in (sa, sb):
        s.pop("timing", None)
    assert sa == sb


def test_the_split_route_refuses_as_run_does():
    d = _example("porous_lined_duct")
    next(iter(d["physics"].values()))["slip_walls"] = ["bottom", "top", "outer", "nowhere"]
    with pytest.raises(DocumentError) as mesh_refusal:
        simcase.thermoviscous2d_mesh(d)
    with pytest.raises(DocumentError) as run_refusal:
        simcase.run(Document.from_dict(d), verbose=False)
    assert str(mesh_refusal.value) == str(run_refusal.value)
    assert "thermoviscous2d_mesh" in simcase.__all__ and "solve_thermoviscous2d" in simcase.__all__
