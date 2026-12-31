# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The clean-up and region commands of CAD document version 16 (cad_document_v16.md sections 5.1, 5.2,
6.1 and 6.2) are version 16 commands only.

All four (`repair`, `defeature`, `enclosure` and `cavity`) are implemented and tested in their own files,
so the placeholder refusal `CAD_WORKER` `not_implemented` is gone. In a version 15 document each is
refused as an unknown command (`CAD_SCHEMA` at `/commands/<i>/op`, section 11), as before version 16.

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
    assert current["version"] == cad_replay.DOCUMENT_VERSION
    current["next_id"] = 20
    assert cad_replay.replay(current)["ok"]
    return current


@pytest.mark.parametrize("name", ["repair", "defeature", "enclosure", "cavity"])
def test_version_15_refuses_the_command_as_unknown(plate, name):
    doc = copy.deepcopy(plate)
    doc["version"] = 15
    doc["commands"].append(copy.deepcopy(COMMANDS[name]))
    reply = cad_replay.replay(doc)
    assert reply["ok"] is False
    assert (reply["code"], reply["path"]) == ("CAD_SCHEMA", "/commands/2/op")
    assert reply["refused"] == f"Unknown CAD command {name!r}.".replace("'", '"')
