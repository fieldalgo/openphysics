# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the STEP listing says of a solid that is not closed (cad_document_v16.md section 4.4), and the same
keys on the import's ``open`` refusal, with the pinned worker.

Hand-made files, so that the expected values are known without the worker: ``box_missing_face.step`` (a
20 x 10 x 5 mm box without its 20 x 10 top: one planar loop of four free edges, 60 mm long, that no pair of
edges explains), and box_mm.step with its top face moved onto edges of its own ``GAP`` mm above the walls'
top edges (eight free edges in two planar 60 mm loops, each wall edge ``GAP`` from its twin: sewing at
``GAP`` closes it). A surface model is the NIST CTC-05 file's second solid, a ``SHELL_BASED_SURFACE_MODEL``.
The tests need the pinned CAD worker; without it they are skipped, not passed.
"""
import os
import re
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
from fastapi.testclient import TestClient

from simcase.studio import app, cad_replay

DATA = Path(__file__).parent / "data" / "cad_step"
GAP = 0.05
KEYS = ("open_kind", "free_edges", "largest_gap_mm", "loops", "repairable_at_mm")


@pytest.fixture
def client(monkeypatch, tmp_path):
    if not os.environ.get("OPENPHYSICS_CAD_WORKER"):
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path / "cache"))
    return TestClient(app)


def lifted_top(text, gap, face="z1"):
    """box_mm.step with its top face on edges of its own, `gap` mm above the side faces' top edges."""
    ents = {}
    for m in re.finditer(r"#(\d+)=(.*?);\s*$", text, re.M):
        ents[int(m.group(1))] = m.group(2)
    nxt = max(ents) + 1
    def new(body):
        nonlocal nxt
        ents[nxt] = body; nxt += 1; return nxt - 1
    def ref(s): return [int(x) for x in re.findall(r"#(\d+)", s)]
    top = next(i for i, b in ents.items() if b.startswith(f"ADVANCED_FACE('{face}'"))
    bound, plane = ref(ents[top])[0], ref(ents[top])[1]
    loop = ref(ents[bound])[0]
    oriented = ref(ents[loop])
    raised_point = {}
    def raise_point(p):
        if p not in raised_point:
            x, y, z = map(float, re.search(r"\(([^()]*)\)\)", ents[p]).group(1).split(","))
            raised_point[p] = new(f"CARTESIAN_POINT('',({x!r},{y!r},{z + gap!r}))")
        return raised_point[p]
    raised_vertex = {}
    def raise_vertex(v):
        if v not in raised_vertex:
            raised_vertex[v] = new(f"VERTEX_POINT('',#{raise_point(ref(ents[v])[0])})")
        return raised_vertex[v]
    for o in oriented:
        edge = ref(ents[o])[0]
        v1, v2, curve = ref(ents[edge])[:3]
        pt, vec = ref(ents[curve])[:2]
        line = new(f"LINE('',#{raise_point(pt)},#{vec})")
        sense = ents[edge].rsplit(",", 1)[1]
        copy = new(f"EDGE_CURVE('',#{raise_vertex(v1)},#{raise_vertex(v2)},#{line},{sense}")
        ents[o] = re.sub(r"#\d+(,\.[TF]\.\))$", f"#{copy}\\1", ents[o])
    place = ref(ents[plane])[0]
    origin = ref(ents[place])[0]
    ents[place] = ents[place].replace(f"#{origin},", f"#{raise_point(origin)},", 1)
    head, _, rest = text.partition("DATA;")
    tail = rest[rest.index("ENDSEC;"):]
    body = "".join(f"#{i}={b};\n" for i, b in sorted(ents.items()))
    return f"{head}DATA;\n{body}{tail}"


def listed(client, text, name="part.step"):
    reply = client.post("/api/model3d/cad/step-list", json={"name": name, "text": text}).json()
    assert reply["ok"] is True, reply
    return reply


def imported(text, solid):
    sha256, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 9, "name": "Open", "unit": "mm", "next_id": 4,
           "files": [{"id": "file1", "name": "part.step", "sha256": sha256, "bytes": size, "text": text}],
           "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                           "item": solid["item"], "occurrence": solid["occurrence"]}],
           "materials": [], "bodies": [], "interfaces": [], "conditions": []}
    return cad_replay.replay(doc)


def test_a_closed_solid_has_none_of_the_keys(client):
    (solid,) = listed(client, (DATA / "box_mm.step").read_text(encoding="utf-8"))["solids"]
    assert solid["closed"] is True and all(solid[k] is None for k in KEYS)


def test_a_missing_face_is_an_open_solid_that_sewing_cannot_close(client):
    text = (DATA / "box_missing_face.step").read_text(encoding="utf-8")
    (solid,) = listed(client, text)["solids"]
    assert solid["closed"] is False and solid["open_kind"] == "open_solid"
    assert solid["free_edges"] == 4
    assert solid["loops"] == [{"edges": 4, "length_mm": pytest.approx(60.0, abs=1e-9), "planar": True}]
    assert solid["largest_gap_mm"] == pytest.approx(10.0, abs=1e-9)   # the short side, across the hole
    assert solid["repairable_at_mm"] is None


def test_a_face_off_its_edges_is_an_open_solid_sewing_at_the_gap_closes(client):
    text = lifted_top((DATA / "box_mm.step").read_text(encoding="utf-8"), GAP)
    (solid,) = listed(client, text)["solids"]
    assert solid["closed"] is False and solid["open_kind"] == "open_solid"
    assert solid["free_edges"] == 8
    assert sorted((l["edges"], round(l["length_mm"], 9), l["planar"]) for l in solid["loops"]) == [(4, 60.0, True)] * 2
    assert solid["largest_gap_mm"] == pytest.approx(GAP, abs=1e-9)
    assert solid["repairable_at_mm"] == pytest.approx(GAP, abs=1e-9)
    # importing it stays refused, and the refusal names the same
    reply = imported(text, solid)
    assert reply["ok"] is False and reply["code"] == "CAD_IMPORT" and reply["params"]["reason"] == "open", reply
    assert {k: reply["params"][k] for k in KEYS} == {k: solid[k] for k in KEYS}


def test_a_surface_model_is_named_from_the_file_and_has_no_measures(client):
    text = (DATA / "nist" / "nist_ctc_05_asme1_rd.stp").read_text(encoding="utf-8")
    (opened,) = [s for s in listed(client, text)["solids"] if not s["closed"]]
    declared = re.search(rf"#{opened['item']}\s*=\s*([A-Z_]+)", text).group(1)
    assert declared == "SHELL_BASED_SURFACE_MODEL"
    assert opened["open_kind"] == "surface_model"
    assert all(opened[k] is None for k in KEYS[1:])
