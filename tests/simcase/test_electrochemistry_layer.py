# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A first step too short for the mesh (validation registered 2026-12-24, amendments 4 and 5): where the diffusion
length sqrt(D t) lies inside the first cells at an electrode while its species change, the current is made wrong by
the mesh, and the full step and its halves see the same error. W-LAYER-UNRESOLVED names the electrode and the time
t* = (h / c)^2 / D_min before which the currents are not resolved. These tests keep development cases."""
from __future__ import annotations

import copy
import json
import math
import re
import warnings
from pathlib import Path

import pytest

from simcase import Document, run
from simcase import electrochemistry2d as kind

EXAMPLE = Path(__file__).resolve().parents[2] / "examples/simcase/electrochemistry_porous_transient.json"


def cell(times, *, size="0.05 mm", V="-0.5 V", D=7.2e-10, c="100 mol/m^3", i0="10 A/m^2"):
    rx = {"exchange_current_density": i0, "electrode_potential": V, "kinetics": "butler-volmer", "electrons": 2,
          "stoichiometry": {"Cu": 1}, "cathodic_orders": {"Cu": 1}, "reference_concentration": {"Cu": c}}
    physics = {"type": "electrochemistry.tertiary2d", "temperature": "298.15 K",
               "transport": "supporting-electrolyte",
               "species": {"Cu": {"charge_number": 2, "diffusion_coefficient": f"{D!r} m^2/s"}},
               "bulk": {"right": {"concentration": {"Cu": c}, "electric_potential": "0 V"}},
               "electrodes": {"left": rx}, "initial_concentration": {"Cu": c}}
    comp = {"dimension": "2d", "length_unit": "mm", "depth": "10 mm",
            "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.1}, "background": {"material": "el"}}
    return {"openphysics": "0.3", "name": "layer", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"el": {"electrical_conductivity": "100 S/m"}}, "physics": {"e": physics},
            "mesh": {"element_size": size},
            "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}},
            "results": {"save_fields": False, "plots": False}}


def geometric(t0, ratio, end):
    out, t = [0.0], t0
    while t <= end * (1 + 1e-12):
        out.append(t)
        t *= ratio
    return out


def solve(data):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def test_the_cell_size_is_the_height_normal_to_the_electrode():
    result = solve(cell([0, 1e-3], size="0.05 mm"))
    (h, d, nodes, species) = kind.electrode_cells(result.solver_arguments, result.mesh)["left"]
    assert 0.5 * 0.05e-3 <= h <= 1.5 * 0.05e-3, h
    assert d == pytest.approx(7.2e-10) and species == ["Cu"] and len(nodes) >= 2


def test_a_first_step_too_short_for_the_mesh_warns_with_its_bound():
    """Development case DV6, shortened to 2 s: a 0.05 mm mesh and steps from 1 ms growing by 1.2. Its mesh error was
    up to 137 % at 18 ms and fell below 5 % near 0.85 s, where h / sqrt(D t) is 1.6. W-LAYER-UNRESOLVED at the entry
    names 'left' and t* = (h / c)^2 / D with one significant digit, and says the later currents are resolved."""
    result = solve(cell(geometric(1e-3, 1.2, 2.0)))
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-LAYER-UNRESOLVED"]
    assert found.path == "physics.e", found.path
    h, d, _nodes, _species = kind.electrode_cells(result.solver_arguments, result.mesh)["left"]
    star = (h / kind.LAYER_RESOLUTION) ** 2 / d
    assert f"before about t* = {star:.1g} s are made wrong by the mesh" in found.message, found.message
    assert "The currents after t* are resolved by the mesh (the time steps can still leave an error" in found.message
    assert re.search(r"the cells at 'left' \(\S+ m across\)", found.message), found.message
    last = float(re.search(r"the last at t = (\S+) s", found.message).group(1))
    assert h / math.sqrt(d * last) > kind.LAYER_RESOLUTION


@pytest.mark.parametrize("case", ["kinetic control", "a fine mesh"])
def test_a_resolved_or_unchanging_layer_is_silent(case):
    """Development case DV5 (kinetic control: the concentration hardly changes), and steps of 5 s on the 0.05 mm
    mesh, where h / sqrt(D t) is below 1 from the first time on: no W-LAYER-UNRESOLVED."""
    data = (cell(geometric(1e-3, 1.5, 1.0), D=1e-9, c="50 mol/m^3", i0="1 A/m^2", V="-0.01 V")
            if case == "kinetic control" else cell([0, 5.0, 10.0], size="0.05 mm"))
    result = solve(data)
    assert not [d for d in result.doc.diagnostics if d.code == "W-LAYER-UNRESOLVED"]


def test_the_shipped_porous_transient_is_silent():
    result = solve(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    assert not [d for d in result.doc.diagnostics if d.code == "W-LAYER-UNRESOLVED"]
