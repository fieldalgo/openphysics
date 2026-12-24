# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-BENDING-BUCKLING`` of ``mechanics.frame_buckling3d``: the L-shaped strip of Code_Aster SSLL105, whose loads bend
it. The run warns, the command line too, the shipped column does not, and Studio's record carries it."""
import copy
import json
import warnings
from pathlib import Path

import pytest
from simcase import Document, DocumentError, run

CODE = "W-BENDING-BUCKLING"
COLUMN = Path(__file__).resolve().parents[2]/"examples"/"simcase"/"frame_column_buckling.json"


def strip(force=(-1, 0, 0), **entry):
    return {"openphysics": "0.3", "name": "L-shaped strip",
            "materials": {"alloy": {"youngs_modulus": "71240 MPa", "poisson_ratio": 0.31}},
            "geometry": {"frame": {
                "version": 1,
                "length_unit": "mm", "nodes": {"A": [0, 0, 0], "B": [240, 0, 0], "C": [240, -240, 0]},
                "sections": {"strip": {"shape": "rectangle", "width": "30 mm", "height": "0.6 mm"}},
                "members": {name: {"start": a, "end": b, "section": "strip", "material": "alloy", "orientation": [1, 1, 0]}
                            for name, a, b in (("foot", "A", "B"), ("arm", "B", "C"))},
                "subdivision_count": 10}},
            "physics": {"frame": {"type": "mechanics.frame_buckling3d", "held": {"A": ["clamped"]}, "mode_count": 1,
                                  "nodal_loads": [{"node": "C", "force": {"unit": "N", "values": list(force)}}],
                                  **entry}}}


def found(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def test_the_strip_warns_once_and_can_be_accepted():
    result = run(Document.from_dict(strip()), verbose=False)
    (d,), said = found(result), result.summary()["diagnostics"]
    assert d.path == "physics.frame.type" and d.acknowledged is None and "lateral-torsional" in d.message
    assert [x["code"] for x in said] == [CODE] and 1.6 < result.solved.load_factor[0] < 1.7
    accepted = run(Document.from_dict(strip(accept={CODE: "in-plane shape wanted"})), verbose=False)
    assert [x.acknowledged for x in found(accepted)] == ["in-plane shape wanted"]


def test_the_refusal_of_the_other_direction_says_what_is_left_out():
    with pytest.raises(DocumentError, match="does not mean that the loads are safe.*lateral-torsional"):
        run(Document.from_dict(strip((1, 0, 0))), verbose=False)


def test_the_shipped_column_does_not_warn():
    assert not found(run(Document.from_dict(json.loads(COLUMN.read_text(encoding="utf-8"))), verbose=False))


def test_the_command_line_is_strict_about_it(tmp_path, capsys):
    from simcase.cli import main
    path = tmp_path/"strip.json"
    path.write_text(json.dumps(strip()), encoding="utf-8")
    assert main(["run", str(path), "--out", str(tmp_path/"out"), "--strict"]) == 3
    assert CODE in capsys.readouterr().err


def test_studio_keeps_it():
    pytest.importorskip("fastapi")
    from simcase.studio import frame_runs, run_warnings
    body = frame_runs.record_body(run(Document.from_dict(strip()), verbose=False))
    assert [w["code"] for w in body["warnings"]] == [CODE] and run_warnings.KEYS == tuple(body["warnings"][0])
    column = json.loads(COLUMN.read_text(encoding="utf-8"))
    assert "warnings" not in frame_runs.record_body(run(Document.from_dict(copy.deepcopy(column)), verbose=False))
def test_the_solves_on_split_members_do_not_repeat_it():
    doc = strip()
    doc["geometry"]["frame"]["subdivision_count"], doc["physics"]["frame"]["mode_count"] = 1, 3
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = run(Document.from_dict(doc), verbose=False)
    assert len(found(result)) == 1 and [d.code for d in result.doc.diagnostics].count("W-FRAME-SUBDIVISION") == 1
