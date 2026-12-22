# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.flow2d_mesh`` and ``simcase.solve_flow2d``: the 2D flow kind's own mesh and solve, exported so a caller
(Studio, record fixtures on stored meshes) can mesh once and solve on that mesh.

Pre-registered (Studio flow, F1, 2026-12-22): the solve on the kind's own mesh equals ``simcase.run`` bitwise
(SHA-256 of every result array), for Stokes and Navier–Stokes, planar and axisymmetric; a boundary name without mesh
edges is refused alike."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def channel_navier_stokes():
    """The channel as flow.navier_stokes2d with water at Re about 12 (the kind's F1 case)."""
    d = load("flow_channel_post")
    d["physics"]["flow"]["type"] = "flow.navier_stokes2d"
    d["materials"] = {"glycerol": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3"}}
    d["physics"]["flow"]["prescribed_velocity"]["left"] = ["10 mm/s", "0 mm/s"]
    return d


@pytest.mark.parametrize("make", [lambda: load("flow_channel_post"), lambda: load("flow_pipe_axisymmetric"),
                                  channel_navier_stokes], ids=["channel", "pipe", "channel-ns"])
def test_the_solve_on_the_kinds_mesh_is_run(make):
    doc = make()
    a = run(Document.from_dict(copy.deepcopy(doc)), verbose=False).arrays()
    meshed = simcase.flow2d_mesh(Document.from_dict(copy.deepcopy(doc)))
    b = simcase.solve_flow2d(copy.deepcopy(doc), meshed).arrays()
    assert a.keys() == b.keys()
    assert {k: sha(v) for k, v in a.items()} == {k: sha(v) for k, v in b.items()}


def test_a_name_without_mesh_edges_is_refused_alike():
    doc = load("flow_channel_post")
    doc["physics"]["flow"]["prescribed_velocity"]["nowhere"] = ["0 m/s", "0 m/s"]
    with pytest.raises(DocumentError) as by_run:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    with pytest.raises(DocumentError) as by_mesh:
        simcase.flow2d_mesh(copy.deepcopy(doc))
    assert (str(by_mesh.value), by_mesh.value.path) == (str(by_run.value), by_run.value.path)
