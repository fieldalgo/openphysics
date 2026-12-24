# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of the shipped dynamic documents: at element_order 1, not as shipped."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def solved(document):
    result = run(Document.from_dict(document), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]


@pytest.mark.parametrize("name", ["harmonic_plate", "vibroacoustic_plate_cavity", "transient_plate"])
def test_a_plate_with_too_few_linear_tetrahedra(name):
    document = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    linear = copy.deepcopy(document)
    [entry] = linear["physics"].values()
    assert entry["element_order"] == 2
    entry["element_order"] = 1
    stiff, [*shape, found] = solved(linear)
    # before the solve the thickness of the plate has already said so (``mesh3d_locking``), except for the vibro-acoustic kind
    assert [d.path for d in shape] == ([] if name == "vibroacoustic_plate_cavity" else ["mesh.element_size"])
    assert found.path == f"physics.{next(iter(linear['physics']))}.element_order" and "too stiff" in found.message
    if name == "vibroacoustic_plate_cavity":                # 8 s at element_order 2
        return
    right, none = solved(document)
    assert not none
    first = slice(1) if name == "harmonic_plate" else slice(None)                   # 100 Hz, below the resonance
    size = lambda result: np.abs(result.arrays()["displacement"][first]).max()      # noqa: E731
    assert size(right) > 1.1*size(stiff)


def test_accept_acknowledges_it():
    document = json.loads((EXAMPLES / "harmonic_plate.json").read_text(encoding="utf-8"))
    [entry] = document["physics"].values()
    entry.update(element_order=1, accept={"W-P1-LOCKING": "a sketch"})
    _, found = solved(document)
    assert [(d.path.split(".")[-1], d.acknowledged) for d in found] == [("element_size", "a sketch"), ("element_order", "a sketch")]
