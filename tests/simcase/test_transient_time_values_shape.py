# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A transient study's requested times are single numbers; a nested list is refused by name.

A tagged array may nest (a field's values do), so the unit reader takes ``"values": [[0], [1]]``.
``study_times_03`` then subtracted the entries and raised a bare TypeError ("unsupported operand type(s)
for -: 'list' and 'list'") from ``Document.from_dict`` for ``thermal.transient2d`` and
``thermal.transient3d``. Each entry that is not a number is now refused at its index, ``E-VALUE-FORM``.
"""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ["transient_thermal_uniform", "transient_thermal_regions"]


def example(name):
    return json.loads((ROOT / "examples/simcase" / f"{name}.json").read_text(encoding="utf-8"))


def transient3d():
    import test_thermal_transient3d as t3
    return t3.e1()


CASES = [([[0], [1]], 0), ([0, [1, 2]], 1), ([[0, 1], [2, 3]], 0), ([0, 1, []], 2)]


def refusal(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"]


@pytest.mark.parametrize("values,index", CASES)
@pytest.mark.parametrize("name", EXAMPLES + ["thermal.transient3d"])
def test_a_nested_time_is_refused_at_its_index(name, values, index):
    tree = transient3d() if name == "thermal.transient3d" else example(name)
    tree = copy.deepcopy(tree)
    tree["study"]["time"] = {"unit": "s", "values": values}
    where = f"study.time.values[{index}]"
    assert refusal(tree) == [("E-VALUE-FORM", where, f"{where}: a requested time is a single number, not a list")]


@pytest.mark.parametrize("name", EXAMPLES + ["thermal.transient3d"])
def test_a_missing_study_is_refused_by_name(name):
    """It was a bare KeyError: 'study', which the Studio check answered as a 500 (found by the 3D page's moisture inputs)."""
    tree = copy.deepcopy(transient3d() if name == "thermal.transient3d" else example(name))
    del tree["study"]
    (code, path, message), = refusal(tree)
    assert (code, path) == ("E-KEY-MISSING", "study") and '"type": "transient"' in message


@pytest.mark.parametrize("name", EXAMPLES + ["thermal.transient3d"])
def test_flat_times_read_as_before(name):
    tree = transient3d() if name == "thermal.transient3d" else example(name)
    assert Document.from_dict(tree)


def test_the_studio_route_answers_its_refusal_not_500():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    tree = example("transient_thermal_uniform")
    tree["study"]["time"]["values"] = [[0], [1]]
    reply = client.post("/api/thermal/transient/validate", json={"doc": tree, "client_revision": 1, "request_seq": 1})
    assert reply.status_code == 200 and reply.json()["error"]["code"] == "invalid_document"
