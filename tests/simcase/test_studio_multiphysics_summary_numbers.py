# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A multiphysics reply's summaries keep exact decimals as numbers.

``json.dumps(res.summary(), default=str)`` made every ``Decimal`` of a summary (an authored value of
the resolved inputs, such as 2.5 or 1.5) the string ``"2.5"``, in the result reply and so in the
session files Studio writes from it. The thermal routes write them with ``thermal_api.json_value``,
the number the decimal's text reads as; the multiphysics routes now do too. The reference here is
the engine's own summary, walked independently: every ``Decimal`` must arrive as ``float(text)``
(or ``int``) and every other value as the JSON round trip gives it.

A session file written before this keeps those strings: Studio reads it unchanged (its digests are
of its text), which ``studio_multiphysics_summary_strings.cjs`` checks on a version 15 fixture.
"""
import json
import time
from decimal import Decimal
from pathlib import Path

import pytest

import simcase
from simcase import Document, multiphysics

STATIC = Path(simcase.__file__).parent / "studio" / "static"


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def template():
    return json.loads((STATIC / "multiphysics-template.json").read_text(encoding="utf-8"))


def result_of(client, tree, timeout=300):
    job = client.post("/api/multiphysics/run", json={"doc": tree}).json()["job"]
    end = time.time() + timeout
    while time.time() < end:
        status = client.get(f"/api/multiphysics/jobs/{job}").json()
        if status["status"] != "running":
            break
        time.sleep(0.05)
    assert status["status"] == "done", status
    return client.get(f"/api/multiphysics/jobs/{job}/result").json()


def expected(value):
    """The engine summary as plain JSON, written out here: a Decimal as the number of its text."""
    if isinstance(value, dict):
        return {k: expected(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [expected(v) for v in value]
    if isinstance(value, Decimal):
        text = str(value)
        return int(text) if text.lstrip("-").isdigit() else float(text)
    return json.loads(json.dumps(value))


def decimals(value, path=()):
    """The key paths (tuples of keys and indices) of every Decimal in a tree."""
    if isinstance(value, dict):
        return [p for k, v in value.items() for p in decimals(v, path + (k,))]
    if isinstance(value, (list, tuple)):
        return [p for i, v in enumerate(value) for p in decimals(v, path + (i,))]
    return [path] if isinstance(value, Decimal) else []


def untimed(summary):
    """A summary without its wall times, which differ between two solves of one document."""
    return {k: v for k, v in summary.items() if k != "timing"}


def at(tree, path):
    for key in path:
        tree = tree[key]
    return tree


def test_a_coupled_run_s_summaries_keep_decimals_as_numbers(client):
    result = result_of(client, template())
    engine = multiphysics.run(Document.from_dict(template()), verbose=False)
    for name, res in engine.results.items():
        summary = res.summary()
        paths = decimals(summary)
        assert paths, name                          # the template's authored values are decimals
        got = result["physics"][name]["summary"]
        for path in paths:
            assert not isinstance(at(got, path), str), (name, path, at(got, path))
            assert at(got, path) == expected(at(summary, path)), (name, path)
        assert untimed(got) == untimed(expected(summary))
    # 2.5 (the domain's ymax) is the number 2.5
    assert result["physics"]["heat1"]["summary"]["resolved_inputs"]["geometry.components.xs.domain.ymax"]["authored"] == 2.5


def test_a_one_physics_run_s_summary_keeps_decimals_as_numbers(client):
    tree = template()
    del tree["physics"]["heat1"], tree["couplings"]
    tree["openphysics"] = "0.3"
    for record in tree["materials"].values():
        record.pop("thermo_optic_coefficient"), record.pop("reference_temperature")
    result = result_of(client, tree)
    summary = simcase.run(Document.from_dict(tree), verbose=False).summary()
    assert decimals(summary)
    assert untimed(result["physics"]["modes1"]["summary"]) == untimed(expected(summary))
