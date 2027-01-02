# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's card 1 with Structure and with Natural frequencies, as the 3D screen writes them, for the run
record fixtures of the screen's checks (studio_session_fixtures/model3d-elasticity-run-record.json and
model3d-modes-run-record.json; test_studio_structure3d_fixtures.py checks they are the route's records)."""
import json
from pathlib import Path

import simcase

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
#: E, nu and rho of Studio's card 1 materials (the engine tests' silicon, oxide and copper)
ELASTIC = {"Si": ("130 GPa", 0.28, "2330 kg/m^3"), "Si (top)": ("130 GPa", 0.28, "2330 kg/m^3"),
           "SiO2": ("70 GPa", 0.17, "2200 kg/m^3"), "Cu": ("120 GPa", 0.34, "8960 kg/m^3")}


def _card(entry, density):
    data = json.loads(CARD.read_text(encoding="utf-8"))
    data["mesh"].pop("controls", None)  # the records are of card 1 at 40 um, without its via mesh control
    for name, (e, nu, rho) in ELASTIC.items():
        data["materials"][name].update({"youngs_modulus": e, "poisson_ratio": nu})
        if density:
            data["materials"][name]["mass_density"] = rho
    data["physics"] = {"solid": entry}
    return data


def structure_card() -> dict:
    """Card 1 with Structure: z0 fixed, a traction of 1 MPa in x on x1 (the screen's physics.solid)."""
    return _card({"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"},
                  "traction": {"x1": ["1 MPa", "0 MPa", "0 MPa"]}}, density=False)


def modes_card() -> dict:
    """Card 1 with Natural frequencies: z0 fixed, 4 modes."""
    return _card({"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": 4}, density=True)


def rename(record: dict, run_id: str) -> dict:
    """The record with its run id replaced (the record, its values and its surface carry it)."""
    for part in (record, record["values"], record["surface"]):
        part["run"] = run_id
    return record
