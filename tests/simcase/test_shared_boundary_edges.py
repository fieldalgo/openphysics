# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A side and a selection on the same edges, both given a load, flux or electrode: refused by both names. It used to be applied twice."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError, examples, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def strip(entry, material, time):
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.125, "ymin": 0, "ymax": 1},
                "background": {"material": "m"}}}},
            "materials": {"m": {"source": "test", "permeability": "1e-13 m^2", "dynamic_viscosity": "0.001 Pa s", "storage_coefficient": "2e-8 1/Pa",
                                **material}},
            "physics": {"p": entry}, "mesh": {"element_size": "0.05 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": time}}, "results": {"save_fields": False, "plots": False}}


def named(name):
    path = EXAMPLES / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else copy.deepcopy(examples.EXAMPLES[name])


CASES = {
    "flow.darcy_transient2d": (lambda: strip({
        "type": "flow.darcy_transient2d", "initial_pore_pressure": "10 kPa", "prescribed_pore_pressure": {"top": "0 Pa"},
        "inward_volumetric_flux": {"bottom": "1e-9 m/s"}}, {}, [0, 1]), "inward_volumetric_flux", "bottom"),
    "mechanics.poroelasticity2d": (lambda: strip({
        "type": "mechanics.poroelasticity2d", "prescribed_displacement": {"bottom": {"x": "0 m", "y": "0 m"}},
        "prescribed_pore_pressure": {"top": "0 Pa"}, "traction": {"top": {"x": "0 Pa", "y": "-10 kPa"}}},
        {"youngs_modulus": "10 MPa", "poisson_ratio": 0.25, "biot_coefficient": 1}, [0, 2.5]), "traction", "top"),
    "flow.stokes2d": (lambda: named("flow_channel_post"), "traction", "right"),
    "electrochemistry.secondary2d": (lambda: named("electrochemistry_secondary_cell"), "electrodes", "left")}


@pytest.mark.parametrize("kind", CASES)
def test_the_same_load_under_a_side_and_an_equal_selection(kind):
    make, key, side = CASES[kind]
    d = make()
    component = next(iter(d["geometry"]["components"].values()))
    component.setdefault("selections", {})["again"] = {"boundary": side}
    entry = next(e for e in d["physics"].values() if e["type"] == kind)
    for part in key.split("."):
        entry = entry[part]
    entry["again"] = copy.deepcopy(entry[side])
    with pytest.raises(DocumentError, match=f"tags '{side}' and 'again' share [0-9]+ mesh edges.*applied twice"):
        run(Document.from_dict(d), verbose=False)
    del entry[side]                                                                        # the selection alone stands for the side
    run(Document.from_dict(d), verbose=False)
