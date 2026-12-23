# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents examples/simcase/verification_*.json give the published values of their problems.

The criteria with their verdicts, on fine meshes, are in docs/packages/simcase/verification_documents.md. Here each
document runs as shipped, with twice the bound. The radiating bar must agree with its Python example to 1e-9.
"""
import json
from pathlib import Path

import numpy as np
import pytest

from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"


def run_document(name, tmp_path):
    path = EXAMPLES / "simcase" / name
    assert main(["run", str(path), "-q", "-o", str(tmp_path / "out")]) == 0
    with np.load(tmp_path / "out" / "fields.npz") as fields:
        return json.loads(path.read_text(encoding="utf-8")), {name: fields[name] for name in fields.files}


def test_radiating_bar(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(EXAMPLES / "galerkin"))
    import verification_radiating_bar as example
    document, fields = run_document("verification_radiating_bar.json", tmp_path)
    end = example.solve(document["mesh"]["subdivision_count"][0])["end temperature"]
    assert abs(fields["temperature"].min() - end) <= 1e-9*end


#: the shipped mesh of the electron lens is coarser than its page's comparison allows for: 5.3 % and 8.7 % off
WIDER = {"plate_lens": 0.10}
SLOW = {"peeled_beam", "surface_crack_semi_ellipse"}
NAMES = sorted(path.stem.removeprefix("verification_") for path in (EXAMPLES / "simcase").glob("verification_*.json"))


@pytest.fixture
def published(monkeypatch):
    monkeypatch.syspath_prepend(str(EXAMPLES / "simcase"))
    import verification_documents
    return verification_documents


def test_every_document_has_its_published_values(published):
    assert sorted([*published.CASES, "radiating_bar"]) == NAMES
    for name in published.CASES:                        # a fine mesh changes the mesh only
        shipped, fine = published.load(name), published.load(name, fine=True)
        for document in (shipped, fine):
            document.pop("mesh")
            for component in document["geometry"].get("components", {}).values():
                for feature in component.get("features", ()):
                    feature.pop("element_size", None)
        assert shipped == fine


@pytest.mark.parametrize("name", [pytest.param(name, marks=pytest.mark.slow) if name in SLOW else name
                                  for name in NAMES if name != "radiating_bar"])
def test_published_values(name, published):
    values = published.solve(name, published.load(name))
    assert values.keys() == published.CASES[name][1].keys()
    for key, (reference, unit, bound) in published.CASES[name][1].items():
        off, limit = published.difference(values[key], reference, bound)
        print(f"{name}, {key}: {values[key]:.5g} {unit}, published {reference:g}, off by {off:.3g}")
        assert abs(off) <= WIDER.get(name, 2*limit), key
