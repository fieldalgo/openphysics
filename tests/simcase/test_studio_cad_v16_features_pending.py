# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The clean-up and region commands of CAD document version 16 (cad_document_v16.md sections 5.1, 5.2,
6.1 and 6.2) are read by the worker and refused by name until their tracks land.

A version 16 part document holding `repair`, `defeature`, `enclosure` or `cavity` replays to the
refusal `CAD_WORKER` at `/commands/<i>` with `params` `{"reason": "not_implemented", "op"}`, never to a
silent no-op; the same command in a version 15 document is refused as an unknown command
(`CAD_SCHEMA` at `/commands/<i>/op`, section 11), as before version 16.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

#: a 30 x 30 x 2 mm plate: the first two commands of the part corpus's fixture b8_hole_patterns
FIXTURE = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())["fixtures"]["b8_hole_patterns"]

#: each command with its optional keys in the forms the contract allows (the plate is body3)
COMMANDS = {
    "repair": {"op": "repair", "id": "repair9", "body": "body3", "gap_mm": 0.01, "short_edge_mm": 0,
               "sliver_mm": 0, "patch_holes": True},
    "defeature": {"op": "defeature", "id": "defeature9", "body": "body3", "holes_mm": 1, "fillets_mm": 0.5,
                  "keep": ["body3/extrude2/top"]},
    "enclosure": {"op": "enclosure", "id": "enclosure9", "body": "body10", "shape": "box", "around": "all",
                  "margin": {"x": [1, 2], "y": [0, 0], "z": [3, 3]}},
    "enclosure-cylinder": {"op": "enclosure", "id": "enclosure9", "body": "body10", "shape": "cylinder",
                           "around": ["body3"], "margin": {"radial": 5, "axial": [1, 2]}, "axis": "x",
                           "subtract": False},
    "enclosure-sphere": {"op": "enclosure", "id": "enclosure9", "body": "body10", "shape": "sphere",
                         "around": ["body3"], "margin": 4},
    "cavity": {"op": "cavity", "id": "cavity9", "body": "body10", "from": "body3", "void": 0},
}


@pytest.fixture(scope="module")
def plate():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    doc = copy.deepcopy(FIXTURE)
    doc["commands"] = doc["commands"][:2]
    doc["conditions"] = []
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    current = upgraded["document"]
    assert current["version"] == 16
    current["next_id"] = 20
    assert cad_replay.replay(current)["ok"]
    return current


#: the commands whose tracks have not landed yet; a command leaves this list when its implementation
#: replaces the refusal (repair, enclosure and cavity: track F, sections 5.1, 6.1 and 6.2)
PENDING = [name for name in COMMANDS if COMMANDS[name]["op"] not in ("repair", "enclosure", "cavity")]


@pytest.mark.parametrize("name", PENDING)
def test_version_16_command_is_refused_by_name(plate, name):
    doc = copy.deepcopy(plate)
    doc["commands"].append(copy.deepcopy(COMMANDS[name]))
    op = COMMANDS[name]["op"]
    reply = cad_replay.replay(doc)
    assert reply == {"ok": False, "code": "CAD_WORKER", "path": "/commands/2",
                     "refused": f"{op} is not implemented in this worker yet",
                     "params": {"reason": "not_implemented", "op": op}}


@pytest.mark.parametrize("name", ["repair", "defeature", "enclosure", "cavity"])
def test_version_15_refuses_the_command_as_unknown(plate, name):
    doc = copy.deepcopy(plate)
    doc["version"] = 15
    doc["commands"].append(copy.deepcopy(COMMANDS[name]))
    reply = cad_replay.replay(doc)
    assert reply["ok"] is False
    assert (reply["code"], reply["path"]) == ("CAD_SCHEMA", "/commands/2/op")
    assert reply["refused"] == f"Unknown CAD command {name!r}.".replace("'", '"')
