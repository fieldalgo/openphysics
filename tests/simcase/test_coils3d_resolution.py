"""A coil the mesh does not resolve warns (W-COIL-RESOLUTION) in every 3D kind that reads coils.

The winding's current density on the mesh is the discrete curl of its field T; with cells coarser than the winding
its moment, and every force and field it drives, is off. The check compares the moment on the mesh with the exact
pi N (c^3 - b^3) / (3 (c - b)) and warns beyond 2 %.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import coils3d
from simcase import thermal3d as t3

EX = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _doc(name, **coil):
    raw = json.loads((EX / name).read_text())
    raw = copy.deepcopy(raw)
    entry = next(iter(raw["physics"].values()))
    entry["coils"]["solenoid"].update(coil)
    doc = simcase.Document.from_dict(raw)
    doc.validate()
    return doc


def _check(doc):
    mesh = t3.build_thermal3d_mesh(doc)
    mesh = getattr(mesh, "mesh", mesh)
    coils3d.coil_current_densities(doc, mesh, np.zeros(mesh.num_tets))
    return [d for d in doc.diagnostics if d.code == "W-COIL-RESOLUTION"]


@pytest.mark.parametrize("inner, outer, ratio", [("2 mm", "3 mm", "0.588"), ("0.5 mm", "1 mm", "3.32")])
def test_a_winding_narrower_than_the_cells_warns_with_its_moment_ratio(inner, outer, ratio):
    found = _check(_doc("moving_conductor3d_plate_under_coil.json", inner_radius=inner, outer_radius=outer))
    assert len(found) == 1
    assert found[0].path == "physics.brake.coils.solenoid"
    assert f"is {ratio} times the exact one" in found[0].message


@pytest.mark.parametrize("name", ["moving_conductor3d_plate_under_coil.json", "magnetostatics_iron_rod_in_solenoid.json",
                                  "induction_rod_in_solenoid.json", "transient_eddy3d_rod_step.json"])
def test_the_examples_coils_are_resolved(name):
    assert _check(_doc(name)) == []


def test_the_exact_moment():
    spec = {"inner_radius": 0.006, "outer_radius": 0.014, "turns": 100}
    b, c = 0.006, 0.014
    r = np.linspace(b, c, 200001)
    # uniform J_theta = N / ((c - b) L) over the annulus: m = 1/2 int r J_theta 2 pi r dr L
    numeric = 0.5 * np.trapezoid(r * 100 / (c - b) * 2 * np.pi * r, r)
    assert coils3d.exact_moment(spec) == pytest.approx(numeric, rel=1e-9)


def test_a_kind_lists_the_warning_and_keeps_its_result():
    doc = _doc("magnetostatics_iron_rod_in_solenoid.json", inner_radius="1.9 mm", outer_radius="2 mm")
    result = simcase.run(doc, verbose=False)
    found = [d for d in result.summary()["diagnostics"] if d["code"] == "W-COIL-RESOLUTION"]
    assert len(found) == 1 and found[0]["severity"] == "warning"
    assert "is 0.874 times the exact one" in found[0]["message"]
