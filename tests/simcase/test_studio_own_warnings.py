# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 2D run's list of warnings holds the document's and those its page's adapter adds: a power balance that does not close, a
warning of the engine, a note of a default. The document's used to replace the adapter's as soon as there was one."""
import json
import subprocess
from pathlib import Path

import pytest

from simcase.studio import physics2d_acoustics, run_warnings
from test_studio_physics2d_compare import example, solve

STATIC = Path(run_warnings.__file__).parent / "static"


def codes(record):
    return [w["code"] for w in record["warnings"]]


def test_add_puts_the_documents_first_and_each_warning_once():
    found = [{"code": "W-A", "path": "", "message": "a", "acknowledged": "looked at"}, {"code": "W-B", "path": "x", "message": "b", "acknowledged": None}]
    own = [{"code": "I-N", "path": "x", "message": "a note"}, {"code": "W-A", "path": None, "message": "a"}, {"code": "W-B", "path": "x", "message": "b"},
           {"code": "W-B", "path": "x", "message": "another b"}, {"code": "W-B", "path": "y", "message": "b"}, {"code": "engine", "path": None, "message": "e"}]
    assert run_warnings.add({"warnings": own}, found)["warnings"] == [*found, own[0], *own[3:]]
    assert run_warnings.add({"warnings": own}, [])["warnings"] == own and run_warnings.add({}, []) == {}
    assert run_warnings.add({}, found) == {"warnings": found}


def acoustics():
    doc = example("acoustics2d", "porous_lined_duct")
    doc["physics"]["sound"]["specific_acoustic_impedance"]["right"] = "700 Pa s/m"
    return "acoustics2d", doc, {"W-TRANSMISSION-END"}, {"W-POWER-BALANCE"}


def electrochemistry():
    doc = example("electrochem2d", "electrochemistry_secondary_cell")
    doc["materials"]["electrolyte"]["electrical_conductivity"] = "1e9 S/m"
    return "electrochem2d", doc, {"W-MAGNITUDE"}, {"I-DEFAULT-BOUNDARY"}


def contact():
    doc = example("contact2d", "contact_cylinder_on_block")
    doc["materials"]["block"]["mass_density"] = "1 kg/m^3"
    return "contact2d", doc, {"W-MATERIAL-PAIR"}, {"I-UNUSED-PROPERTY"}


@pytest.mark.parametrize("case", [acoustics, electrochemistry, contact])
def test_each_page_that_adds_its_own_shows_both(case, monkeypatch):
    """The three adapters that write an entry which is no warning of the document."""
    monkeypatch.setattr(physics2d_acoustics, "CLOSURE_BOUND", -1.0)                             # no balance is below it
    adapter, doc, documents, own = case()
    record = solve(adapter, doc)
    found = codes(record)
    assert documents <= set(found) and own <= set(found), found
    assert found.index(min(documents)) < min(found.index(code) for code in own)                 # the document's first
    entries = [(w["code"], w["path"] or "", w["message"]) for w in record["warnings"]]
    assert len(set(entries)) == len(entries)
    script = ("const P=await import(process.argv[1]);let t='';for await(const c of process.stdin)t+=c;"
              "process.stdout.write(JSON.stringify(P.warningsOf(JSON.parse(t)).map(w=>w.code)))")
    shown = subprocess.run(["node", "--input-type=module", "-e", script, (STATIC / "workspace-physics2d.mjs").as_uri()],
                           input=json.dumps(record), capture_output=True, text=True, timeout=60, encoding="utf-8")
    assert shown.returncode == 0, shown.stderr
    assert json.loads(shown.stdout) == found
