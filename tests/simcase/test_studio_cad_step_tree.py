# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The STEP listing's product tree (cad_document_v16.md section 4.2.1, draft), through Studio's list route with the
pinned worker.

The expected placements are checked against the file itself: the product's own vertices, read from the file's
``VERTEX_POINT`` entities, moved by the listed placement (version 13's axis and angle, by Rodrigues' formula as
version 13 reads it) must span the box the listing measures on the placed solid, which the kernel places and measures
without the tree. The tests need the pinned CAD worker; without it they are skipped, not passed.
"""
import math
import os
import re
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app

DATA = Path(__file__).parent / "data" / "cad_step"


@pytest.fixture
def client(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))
    return TestClient(app)


def listed(client, name):
    text = (DATA / name).read_bytes().decode("utf-8")
    reply = client.post("/api/model3d/cad/step-list", json={"name": name, "text": text}).json()
    assert reply["ok"], reply
    return text, reply


def vertices(text):
    """The points of the file's VERTEX_POINT entities."""
    ent = dict(re.findall(r"^#(\d+)=(.*);$", text, re.MULTILINE))
    out = []
    for body in ent.values():
        m = re.match(r"VERTEX_POINT\('[^']*',#(\d+)\)", body)
        if m:
            xyz = re.match(r"CARTESIAN_POINT\('[^']*',\(([^)]*)\)\)", ent[m.group(1)]).group(1)
            out.append([float(v) for v in xyz.split(",")])
    return out


def moved(p, placement):
    """A point moved by a version 13 placement: the rotation (Rodrigues), then the translation."""
    x = list(p)
    rot = placement.get("rotation")
    if rot:
        a = [v / math.sqrt(sum(w * w for w in rot["axis"])) for v in rot["axis"]]
        th = math.radians(rot["angle"])
        c, s = math.cos(th), math.sin(th)
        dot = sum(a[i] * x[i] for i in range(3))
        cross = [a[1] * x[2] - a[2] * x[1], a[2] * x[0] - a[0] * x[2], a[0] * x[1] - a[1] * x[0]]
        x = [x[i] * c + cross[i] * s + a[i] * dot * (1 - c) for i in range(3)]
    t = placement.get("translation", [0.0, 0.0, 0.0])
    return [x[i] + t[i] for i in range(3)]


def test_a_part_file_has_no_tree(client):
    _, reply = listed(client, "box_vertex_off.step")
    assert reply["tree"] is None


def test_an_assembly_lists_its_product_once_and_each_occurrence_where_the_file_places_it(client):
    text, reply = listed(client, "assembly_pair.step")
    tree = reply["tree"]
    # one product, the box, placed twice under the root product "pair", which holds no solid of its own
    assert tree["products"] == [{"name": "box", "items": [168]}]
    assert [o["occurrence"] for o in tree["occurrences"]] == [s["occurrence"] for s in reply["solids"]] == [[0, 0], [0, 1]]
    assert [o["name"] for o in tree["occurrences"]] == ["left", "right"]
    own = vertices(text)
    assert len(own) == 8
    for occurrence, solid in zip(tree["occurrences"], reply["solids"]):
        assert occurrence["product"] == 0 and occurrence["root"] is False
        assert occurrence["determinant"] == 1.0 and occurrence["scale"] == [1.0, 1.0, 1.0]
        corners = [moved(p, occurrence["placement"]) for p in own]
        box = solid["measure"]["bbox"]
        for k in range(3):
            assert min(c[k] for c in corners) == pytest.approx(box["min"][k], abs=1e-9)
            assert max(c[k] for c in corners) == pytest.approx(box["max"][k], abs=1e-9)
    # a quarter turn about z is written exactly, and a placement without a turn has no rotation
    assert tree["occurrences"][0]["placement"] == {"translation": [30.0, 0.0, 0.0]}
    assert tree["occurrences"][1]["placement"]["rotation"] == {"axis": [0.0, 0.0, 1.0], "angle": 90.0}


def test_a_second_listing_from_the_import_cache_gives_the_same_tree(client):
    _, first = listed(client, "assembly_pair.step")
    _, again = listed(client, "assembly_pair.step")
    assert again["tree"] == first["tree"]
