# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.preview_mesh2d``: the mesh a 2D document is solved on, bit for bit, for every type it takes."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, preview

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def topology() -> dict:
    doc = example("topology_cantilever2d")
    next(iter(doc["physics"].values()))["iteration_limit"] = 1
    return doc


def mirrored() -> dict:
    """A mirrored quarter: its run solves on four times the component's mesh."""
    doc = example("homogenization_fiber_composite")
    assert next(iter(doc["physics"].values()))["cell"] == "mirrored_quarter"
    return doc


RUNS = {"topology": topology, "mirrored cell": mirrored, "whole cell": lambda: example("homogenization_via_sheet"),
        "electrostatics": lambda: example("em_electrostatics_two_layer_capacitor"),
        "magnetostatics": lambda: example("em_magnetostatics_busbar_pair"), "eddy currents": lambda: example("eddy_current_core_loss"),
        "coil": lambda: example("coil_cylinder_impedance"), "induction": lambda: example("induction_rod_axisymmetric"),
        "transient eddy currents": lambda: example("transient_eddy_busbar_pair")}


@pytest.mark.parametrize("name", list(RUNS))
def test_the_preview_is_the_mesh_of_the_run(name):
    doc = RUNS[name]()
    mesh, materials = simcase.preview_mesh2d(copy.deepcopy(doc))
    solved = simcase.run(Document.from_dict(doc), verbose=False).mesh
    for part in ("nodes", "triangles", "regions"):
        np.testing.assert_array_equal(getattr(mesh, part), getattr(solved, part))
    assert list(mesh.region_names) == list(solved.region_names) and set(materials) == set(mesh.region_names)


def test_a_flow_document_and_an_actuator_are_the_meshes_of_their_kinds():
    """Solving these is their own tests' (the actuator takes minutes); here the preview is the mesh their runs start from."""
    from simcase import em_axisymmetric
    for name, own in (("flow_channel_post", simcase.flow2d_mesh), ("em_actuated_beam", em_axisymmetric.mesh)):
        doc = Document.from_dict(example(name))
        mesh, theirs = simcase.preview_mesh2d(doc)[0], own(doc)[0]
        np.testing.assert_array_equal(mesh.nodes, theirs.nodes)
        np.testing.assert_array_equal(mesh.triangles, theirs.triangles)


def test_a_document_is_left_as_it_is_and_another_type_refused_by_name():
    doc = Document.from_dict(example("em_electrostatics_two_layer_capacitor"))
    before = [d.as_dict() for d in doc.diagnostics]
    simcase.preview_mesh2d(doc)
    assert [d.as_dict() for d in doc.diagnostics] == before
    with pytest.raises(DocumentError, match="not thermal.steady2d") as error:
        simcase.preview_mesh2d(example("thermal_regions"))
    assert error.value.code == "E-CONTRACT" and error.value.path.endswith(".type")


def test_the_types_are_registered():
    from simcase import registry
    assert set(preview.TYPES) <= set(registry.physics_types())
