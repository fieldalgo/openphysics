"""em.moving_conductor3d: the fixes of an independent review, one failing case each.

- warnings under ``run --strict`` and ``accept`` in the physics entry;
- a uniform applied field the boundary cannot carry, refused;
- the sign of a DC coil's current;
- one motion region made of several bodies, and selecting a layer by its name.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
PLATE = EXAMPLES / "moving_conductor3d_plate_under_coil.json"
ALL_WALLS = ["left", "right", "bottom", "top", "z0", "z1"]


def plate_in_applied_field(walls=ALL_WALLS, field=("0 T", "0 T", "0.1 T"), size="10 mm"):
    data = json.loads(PLATE.read_text(encoding="utf-8"))
    p = data["physics"]["brake"]
    p.pop("coils")
    p["applied_flux_density"] = list(field)
    p["flux_walls"] = list(walls)
    data["mesh"]["element_size"] = size
    return data


def quiet_run(data):
    return run(Document.from_dict(data), verbose=False)


# ----------------------------------------------------------------------------- run --strict

def test_strict_counts_the_engine_warning_and_accept_acknowledges_it(tmp_path):
    data = plate_in_applied_field()          # the plate leaves through the left and right walls
    (tmp_path / "exit.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "exit.json"), "-o", str(tmp_path / "a")]) == 3
    written = json.loads((tmp_path / "a" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-FLUX-WALL-EXIT", None)]
    data["physics"]["brake"]["accept"] = {"W-MOVING-FLUX-WALL-EXIT": "the walls are meant"}
    (tmp_path / "accepted.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "accepted.json"), "-o", str(tmp_path / "b")]) == 0
    written = json.loads((tmp_path / "b" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-FLUX-WALL-EXIT", "the walls are meant")]
