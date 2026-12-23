# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""BDF2 on graded study times is refused at the scheme, before meshing (review B2).

galerkin refuses ``time_integration: bdf2`` on a time grid whose steps spread by more than 1e-12 of the largest; it
said so after meshing, at the physics entry, so the check passed and the run was refused at another row. The
document's own check now says it at ``physics.<name>.time_integration``, with galerkin's tolerance; backward Euler on
the same times, and BDF2 on even times, are read as before. In Studio the check and the run give the same row.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from galerkin import _porous_common
from simcase import Document, DocumentError
from simcase import porous2d
from simcase.studio import server

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
GRADED = [0, 0.1, 0.3, 0.4, 1.0, 2.0]


def layer(times=None, scheme=None):
    doc = json.loads((EXAMPLES / "porous_drained_layer.json").read_text(encoding="utf-8"))
    if times is not None:
        doc["study"]["time"]["values"] = times
    if scheme is not None:
        next(iter(doc["physics"].values()))["time_integration"] = scheme
    return doc


def name_of(doc):
    return next(iter(doc["physics"]))


def test_the_tolerance_is_galerkin_s():
    assert porous2d.BDF2_UNIFORM_GRID == _porous_common.UNIFORM_GRID


@pytest.mark.parametrize("scheme", [None, "bdf2"])
def test_bdf2_on_graded_times_is_refused_at_the_scheme(scheme):
    doc = layer(GRADED, scheme)
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(copy.deepcopy(doc)).validate()
    assert caught.value.path == f"physics.{name_of(doc)}.time_integration"
    assert "'bdf2' needs a uniform time grid" in str(caught.value) and "backward_euler" in str(caught.value)


def test_backward_euler_on_graded_times_and_bdf2_on_even_times_are_read():
    Document.from_dict(layer(GRADED, "backward_euler")).validate()
    Document.from_dict(layer(None, "bdf2")).validate()


def test_studio_check_and_run_give_the_same_row():
    client = TestClient(server.app)
    doc = layer(GRADED, "bdf2")
    path = f"physics.{name_of(doc)}.time_integration"
    check = client.post("/api/physics2d/check", json={"doc": copy.deepcopy(doc)}).json()
    assert check["ok"] is False and check["path"] == path, check
    run = client.post("/api/physics2d/run", json={"doc": copy.deepcopy(doc)})
    assert run.status_code == 400 and run.json()["path"] == path, run.text
