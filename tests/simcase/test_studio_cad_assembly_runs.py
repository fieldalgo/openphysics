# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assemblies run through the server (cad_document_v13.md sections 7, 9 and 10): the worker's protocol 9
reply, the effective body entries, bonded and separated contacts between instances, and the record's
instances. The fixture is track E's AS4: two 20 x 10 x 5 mm plates of one part definition, the second
moved by (0, 0, 5) mm, k 10 by the part's default and 40 by the second instance's own entry, 400 K under
the first and 300 K over the second. Needs the pinned CAD worker (protocol 9) and the compiled mesher."""
import copy
import json
import os
import shutil
from pathlib import Path

import pytest

from simcase.studio import cad_heat, cad_sweep

PAIR = json.loads((Path(__file__).parent / "data" / "cad_assembly_pair.json").read_text())
TAG = "~inst1:body3|inst2:body3"


@pytest.fixture(autouse=True)
def native():
    if not (os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")):
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


def run(doc, h=2):
    out = cad_heat.run(copy.deepcopy(doc), h, jobs=Jobs())
    assert out["ok"], out
    return out["record"]


def test_bonded_instances_conduct_in_series():
    """R = 5 / (10 x 200) + 5 / (40 x 200) = 3.125 K/W: 32 W, 320 K at the contact (E's AS4)."""
    record = run(PAIR)
    s = dict(cad_sweep.record_summary(record))
    assert s["conditions_w/bc12"] == pytest.approx(-32.0, rel=1e-9)
    assert s["conditions_w/bc13"] == pytest.approx(32.0, rel=1e-9)
    assert s[f"interfaces_w/{TAG}"] == pytest.approx(32.0, rel=1e-9)
    assert s["bodies/inst1:body3/minimum_k"] == pytest.approx(320.0, abs=3.2e-7)
    assert s["bodies/inst2:body3/maximum_k"] == pytest.approx(320.0, abs=3.2e-7)
    assert abs(s["balance_w"]) <= 3.2e-8
    contact = record["values"]["interfaces"][TAG]
    assert (contact["state"], contact["area_mm2"]) == ("bonded", pytest.approx(200.0, rel=1e-9))
    assert record["field"]["region_names"] == ["inst1:body3", "inst2:body3"]
    assert list(record)[:4] == ["result", "run", "document", "instances"]
    assert record["instances"] == [{"instance": "inst1", "part": "partdef1"},
                                   {"instance": "inst2", "part": "partdef1", "placement": {"translation": [0, 0, 5]}}]
    assert record["document"] == PAIR                                          # the document as written


def test_separated_instances_pass_no_heat():
    """The same pair listed as separated: nothing crosses, each plate takes its own fixed temperature (AS5)."""
    doc = copy.deepcopy(PAIR)
    doc["interfaces"] = [{"bodies": ["inst1:body3", "inst2:body3"], "state": "separated"}]
    record = run(doc)
    s = dict(cad_sweep.record_summary(record))
    assert s[f"interfaces_w/{TAG}"] == 0.0 and record["values"]["interfaces"][TAG]["state"] == "separated"
    assert s["bodies/inst1:body3/minimum_k"] == pytest.approx(400.0, abs=1e-9)
    assert s["bodies/inst2:body3/maximum_k"] == pytest.approx(300.0, abs=1e-9)


def test_an_assembly_is_not_exported_as_step():
    """Contract 737e58c0c: CAD_EXPORT at /kind with reason assembly, before any worker starts."""
    from simcase.studio import cad_replay
    out = cad_replay.step_export(copy.deepcopy(PAIR))
    assert out == {"ok": False, "code": "CAD_EXPORT", "refused": out["refused"], "path": "/kind",
                   "params": {"reason": "assembly"}}


def test_the_editing_replay_of_an_assembly_gives_its_display():
    """The editing replay (no --plc) of an assembly: protocol 9 accepted, sources checked per instance, the
    display's regions and faces named with their instances, as Studio shows them."""
    from simcase.studio import cad_replay
    out = cad_replay.replay(copy.deepcopy(PAIR))
    assert out["ok"] and out["protocol"] == 9 and out["kind"] == "assembly", out
    display = out["display"]
    assert [r["name"] for r in display["regions"]] == ["inst1:body3", "inst2:body3"]
    names = [n for f in display["faces"] for n in f["names"]]
    assert len(display["faces"]) == 12 and all(n.split(":", 1)[0] in ("inst1", "inst2") for n in names)
    assert "inst2:body3/extrude2/sketch1/end" in names
