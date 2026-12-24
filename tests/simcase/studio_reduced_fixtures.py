# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The run records the page's checks of reduced models read (studio_model3d_reduced.cjs), as the server writes them:
the heat example on a coarse mesh, and the arm as a small vibrating part of linear tetrahedra with an input and an output
that its supports hold (two warnings, and one of the linear tetrahedra).

    python tests/simcase/studio_reduced_fixtures.py --write     # once
"""
import copy
import json
import sys
import time
from pathlib import Path

FOLDER = Path(__file__).parent / "studio_session_fixtures"
NAMES = {"heat": "model3d-reduced-heat-run-record.json", "part": "model3d-reduced-part-run-record.json"}


def documents() -> dict:
    from simcase.examples import EXAMPLES
    heat, part = copy.deepcopy(EXAMPLES["state_space_chip_plate"]), copy.deepcopy(EXAMPLES["state_space_arm"])
    heat["mesh"]["element_size"] = "5 mm"
    part["mesh"]["element_size"] = "10 mm"
    arm = part["physics"]["arm"]
    arm.update(supports={"left": "fixed", "z0": "roller"}, element_order=1, frequency_limit="5 kHz")
    del arm["interfaces"]
    arm["inputs"] = {"pull": {"type": "traction", "boundary": "right", "direction": [1, 0, 0]},
                     "side": {"type": "body_force", "direction": [0, 1, 0]},
                     "lift": {"type": "traction", "boundary": "z0", "direction": [0, 0, 1]}}
    arm["outputs"] = {"end": {"type": "displacement", "position": ["100 mm", "10 mm", "5 mm"], "direction": [0, 1, 0]},
                      "root": {"type": "displacement", "position": ["0 mm", "10 mm", "5 mm"], "direction": [1, 0, 0]}}
    return {"heat": heat, "part": part}


def fresh_record(document) -> dict:
    from fastapi.testclient import TestClient
    from simcase.studio import app
    with TestClient(app) as client:
        run_id = client.post("/api/model3d/run", json={"doc": copy.deepcopy(document)}).json()["run"]
        while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
            time.sleep(0.05)
        assert status["status"] == "done", status
        return client.get(f"/api/model3d/runs/{run_id}/record").json()


def shape(value):
    """The keys, types and lengths of a record, without its numbers."""
    if isinstance(value, dict):
        return {k: shape(v) for k, v in value.items()}
    if isinstance(value, list):
        return [len(value), shape(value[0]) if value else None]
    return type(value).__name__ if not isinstance(value, (int, float)) or isinstance(value, bool) else "number"


if __name__ == "__main__":
    if sys.argv[1:] != ["--write"]:
        sys.exit(__doc__)
    for key, document in documents().items():
        (FOLDER / NAMES[key]).write_text(json.dumps(fresh_record(document), separators=(",", ":")), encoding="utf-8")
