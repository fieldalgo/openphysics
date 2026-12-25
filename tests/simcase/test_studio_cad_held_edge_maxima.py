# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record's optional ``held_edge_maxima`` (cad_document_v16.md section 26): a body whose largest von Mises stress, the one its
``values`` list, stands on the outline of a face that supports hold in all three directions. It changes no value.

The outline and the places are tested on meshes written by hand; the runs need the CAD worker and the compiled mesher.
"""
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase.studio import cad_structure, cad_study
from test_studio_cad_bonded_stress import document, face, native  # noqa: F401
from test_studio_cad_nodal_stress import BOX, solve

ALL = {"0": 0.0, "1": 0.0, "2": 0.0}
#: a square of two triangles, 0 1 2 3, and one beside it on the edge 1 2
SQUARE, BESIDE = np.array([[0, 1, 2], [0, 2, 3]]), np.array([[1, 4, 2]])


def support(name, faces, components=ALL):
    return dict(id=name, faces={f: components for f in faces})


def outline(supports, **exposed):
    edges, holders = cad_structure.held_outline(SimpleNamespace(exposed=exposed), supports)
    return {tuple(e): h for e, h in zip(edges.tolist(), holders)}


def test_the_outline_is_of_faces_held_in_all_three_directions():
    around = {(0, 1): [0], (1, 2): [0], (2, 3): [0], (0, 3): [0]}
    assert outline([support("bc1", ["a"])], a=SQUARE, b=BESIDE) == around                 # not its diagonal 0 2
    assert outline([support("bc1", ["a"], {"0": 0.0, "1": 0.0})], a=SQUARE) == {}
    assert outline([support("bc1", ["gone"])], a=SQUARE) == {}
    assert outline([], a=SQUARE) == {}
    # two supports hold the face together
    both = [support("bc1", ["a"], {"0": 0.0}), support("bc2", ["b"], {"0": 0.0}), support("bc3", ["a"], {"1": 1e-6, "2": 0.0})]
    assert outline(both, a=SQUARE, b=BESIDE) == {e: [0, 2] for e in around}
    # nothing bounds the edge between two held faces
    assert outline([support("bc1", ["a"]), support("bc2", ["b"])], a=SQUARE, b=BESIDE) == {
        (0, 1): [0], (2, 3): [0], (0, 3): [0], (1, 4): [1], (2, 4): [1]}


def test_a_body_is_named_with_the_supports_at_its_largest_in_document_order():
    supports = [support("bc7", ["a"]), support("bc3", ["b"])]
    shape = np.array([[0, 1], [2, 3], [4, 5]]), [[1], [0], [1, 0]]
    note = lambda **places: cad_structure.held_edge_maxima(shape, places, supports)
    assert note(body3=[9, 1], body6=[7]) == dict(bodies=dict(body3=dict(conditions=["bc3"])))
    assert note(body3=[1, 2]) == note(body3=[5]) == dict(bodies=dict(body3=dict(conditions=["bc7", "bc3"])))
    assert note(body3=[8]) is None and note() is None


def strip(order, held):
    return document([BOX(60, 0, 10, 10.0)], (2e11,), 0.3, held + [dict(kind="force", fx=10.0, fy=0, fz=0, faces=[face(0, "bc")])], order)


@pytest.mark.parametrize("order", [1, 2])
def test_a_clamped_strip_names_its_support(native, order):
    """Pulled at its end, a strip cannot narrow at the held one: its largest stress stands at that edge, at either order."""
    record = solve(strip(order, [dict(kind="fixed", faces=[face(0, "da")])]), 3.0)
    assert record["held_edge_maxima"] == dict(bodies=dict(body3=dict(conditions=["bc70"])))
    keys = list(record)
    assert keys[keys.index("held_edge_maxima") + 1] == "values"
    assert keys[keys.index("held_edge_maxima") - 1] == next(k for k in ("flat_maxima", "stiff_cells", "versions") if k in record)
    x = record["values"]["bodies"]["body3"].get("max_von_mises_nodal_at_mm")
    assert order == 1 or (x[0] == pytest.approx(0, abs=1e-9) and min(abs(x[i] - v) for i in (1, 2) for v in (0, 10)) < 1e-6)


@pytest.mark.parametrize("order", [1, 2])
def test_it_is_not_said_of_faces_held_in_one_direction_or_of_a_largest_elsewhere(native, order):
    # a mirror's three planes hold the strip together, but none of its faces in all three directions
    mirrored = [dict(kind="symmetry", faces=[face(0, "da")]), dict(kind="symmetry", faces=[face(0, "ab")]),
                dict(kind="symmetry", faces=[face(0, "start")])]
    assert "held_edge_maxima" not in solve(strip(order, mirrored), 5.0)
    # held where the section is wide, the largest stands at the root of the narrow part
    neck = (dict(a=(0, 0), b=(20, 0), c=(20, 40), d=(0, 40)), ("ab", "bc", "cd", "da"), (), (), 40.0)
    arm = (dict(a=(20, 16), b=(80, 16), c=(80, 24), d=(20, 24)), ("ab", "bc", "cd", "da"), (), (), 10.0)
    doc = document([neck, arm], (2e11, 2e11), 0.3, [
        dict(kind="fixed", faces=[face(0, "da")]), dict(kind="force", fx=0, fy=-10.0, fz=0, faces=[face(1, "bc")])], order)
    named = solve(doc, 6.0).get("held_edge_maxima", dict(bodies={}))
    assert "body6" not in named["bodies"]


def test_the_note_changes_nothing_else(native, monkeypatch):
    doc = strip(1, [dict(kind="fixed", faces=[face(0, "da")])])
    noted = solve(doc, 5.0)
    monkeypatch.setattr(cad_study, "record", lambda *a, _record=cad_study.record, **k: {
        key: v for key, v in _record(*a, **k).items() if key != "held_edge_maxima"})
    plain = solve(doc, 5.0)
    drop = lambda r: {k: v for k, v in r.items() if k not in ("held_edge_maxima", "run", "measured")}
    assert drop(noted) == drop(plain) and "held_edge_maxima" not in plain


def test_studio_reads_it_and_refuses_a_malformed_one(native, tmp_path):
    record = solve(strip(1, [dict(kind="fixed", faces=[face(0, "da")])]), 3.0)
    note = record["held_edge_maxima"]
    without = {k: v for k, v in record.items() if k != "held_edge_maxima"}
    bad = [dict(record, held_edge_maxima=n) for n in (
        None, {}, dict(bodies={}), dict(bodies=dict(body9=dict(conditions=["bc70"]))), dict(bodies=dict(body3={})),
        dict(bodies=dict(body3=dict(conditions=[]))), dict(bodies=dict(body3=dict(conditions=["bc71"]))),
        dict(bodies=dict(body3=dict(conditions=["bc70", "bc70"]))), dict(note, more=1))] + [dict(without, held_edge_maxima=note)]
    (tmp_path / "records.json").write_text(json.dumps([record, without, *bad]))
    reader = Path(cad_study.__file__).parent / "static" / "workspace-cad-heat-record.mjs"
    script = ("import fs from 'node:fs';const [r,m]=process.argv.slice(-2);const {isCadStructuralRecord:f}=await import(m);"
              "console.log(JSON.stringify(JSON.parse(fs.readFileSync(r)).map(x=>f(x))));")
    try:
        out = subprocess.run(["node", "--input-type=module", "-e", script, str(tmp_path / "records.json"), reader.as_uri()],
                             capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert json.loads(out.stdout) == [True, True] + [False] * len(bad), out.stderr
