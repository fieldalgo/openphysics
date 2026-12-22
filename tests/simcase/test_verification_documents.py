# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents of the verification collection give the values of its Python examples.

Each document in examples/simcase/verification_*.json states a problem that examples/galerkin/ also solves in Python.
On the same mesh the two must agree to 1e-9; docs/packages/galerkin/verification_collection.md compares them with the
published values.
"""
import json
from pathlib import Path

import numpy as np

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
