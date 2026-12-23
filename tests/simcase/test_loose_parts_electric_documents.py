# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Current-distribution documents with two blocks apart: the refusal stands at the physics entry."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def cut(name):
    """An example cut in two by a void between x = 0.4 mm and 0.6 mm."""
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    component = next(iter(data["geometry"]["components"].values()))
    component["features"] = [{"name": "gap", "type": "rect", "material": None, "x": 0.4, "y": 0, "w": 0.2,
                              "h": component["domain"]["ymax"]}]
    data["mesh"]["element_size"] = "0.1 mm"
    return data, next(iter(data["physics"].values()))


def test_a_loose_block_of_electrolyte_is_refused_and_a_level_solves_it():
    for name, words in (("electrochemistry_binary_layer", "the concentration of M"),
                        ("electrochemistry_secondary_cell", "the electric potential")):
        data, physics = cut(name)
        wall = physics["electrodes"].pop("left")
        with pytest.raises(DocumentError, match=f"nothing sets {words}.*separate part of the electrolyte about x = 0.0002 m") as caught:
            run(Document.from_dict(copy.deepcopy(data)), verbose=False)
        assert caught.value.path == "physics." + next(iter(data["physics"]))
        if "bulk" in physics:
            physics["bulk"]["left"] = physics["bulk"]["right"]
        else:
            physics["electrodes"]["left"] = wall
        run(Document.from_dict(data), verbose=False)
