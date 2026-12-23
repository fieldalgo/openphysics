# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous documents with two blocks apart: the refusal names the block and stands at the physics entry."""
import copy

import numpy as np
import pytest

from simcase import Document, DocumentError, run

FLUID = {"permeability": "1e-12 m^2", "dynamic_viscosity": "1e-3 Pa s"}
SKELETON = {**FLUID, "youngs_modulus": "10 MPa", "poisson_ratio": 0.25, "biot_coefficient": 1.0, "storage_coefficient": "0 1/Pa"}
TIMES = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
CLAMP = {"x": "0 mm", "y": "0 mm"}


def blocks(physics, material, study):
    """Soil cut in two by a void: the left block carries the hold, the right one the clay and the load."""
    return {"openphysics": "0.3", "name": "blocks", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "depth": None, "length_unit": "mm", "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 1},
        "background": {"material": "soil"}, "features": [
            {"name": "gap", "type": "rect", "x": 1, "y": 0, "w": 1, "h": 1, "material": None},
            {"name": "right_block", "type": "rect", "x": 2, "y": 0, "w": 1, "h": 1, "material": "clay"}]}}},
        "materials": {"soil": material, "clay": material}, "physics": {"soil": physics}, "mesh": {"element_size": "0.5 mm"},
        "study": study}


DARCY = blocks({"type": "flow.darcy2d", "prescribed_pore_pressure": {"left": "0 Pa"}, "fluid_source_density": "1e-3 1/s"},
               FLUID, {"type": "single"})
TRANSIENT = blocks({"type": "flow.darcy_transient2d", "initial_pore_pressure": "0 Pa", "prescribed_pore_pressure": {"left": "0 Pa"},
                    "fluid_source_density": "1e-3 1/s"}, {**FLUID, "storage_coefficient": "0 1/Pa"}, TIMES)
BIOT = blocks({"type": "mechanics.poroelasticity2d", "prescribed_displacement": {"left": CLAMP},
               "prescribed_pore_pressure": {"left": "0 Pa"}, "body_force_density": ["0 N/m^3", "-1e6 N/m^3"]}, SKELETON, TIMES)
CASES = {"steady flow": (DARCY, "nothing sets the pressure level", "prescribed_pore_pressure", "0 Pa"),
         "transient flow": (TRANSIENT, "nothing sets the pressure level", "prescribed_pore_pressure", "0 Pa"),
         "poroelasticity": (BIOT, "leaves 3 rigid motions free", "prescribed_displacement", CLAMP)}


@pytest.mark.parametrize("name", CASES)
def test_a_block_that_nothing_holds_is_refused_and_a_hold_solves_it(name):
    data, words, key, hold = CASES[name]
    with pytest.raises(DocumentError, match=words) as caught:
        run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert caught.value.path == "physics.soil" and "right_block" in str(caught.value) and key in str(caught.value)
    held = copy.deepcopy(data)
    held["physics"]["soil"][key]["right"] = hold
    arrays = run(Document.from_dict(held), verbose=False).arrays()
    assert 0 < np.abs(arrays["pore_pressure"]).max() < 1e7
