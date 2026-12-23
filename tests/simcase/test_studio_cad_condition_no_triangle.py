# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A condition on a face the volume mesh gives no triangle (cad_document_v16.md section 11) is refused after
meshing and before the solve, with CAD_MESH_UNSUPPORTED ``no_triangle`` naming the face and the condition, on
every route that solves: the steady heat route (cad_heat.run), and the study route (cad_study.run, which the job
runner and sweeps share through cad_study.mesh_run) for heat, structural and thermo-structural studies at
element order 1 and 2. Before, the solve failed and the user read "did not finish" with no face named.

No small public face is needed. The mesh is real (the stage 6a plate); the test takes the condition's face out of
the mesh's tagged faces, as the mesher leaves a very small face (NIST FTC-11, face 1227). A condition on another
face still solves. The tests need the CAD worker and the compiled mesher, and are skipped without them.
"""
import copy

import pytest

from simcase.studio import cad_heat, cad_mesh, cad_study

import test_studio_cad_order2 as plate
from test_studio_cad_order2 import native, order  # noqa: F401  (fixtures)

TOP, LEFT, RIGHT = plate.TOP, plate.LEFT, plate.RIGHT


@pytest.fixture
def faceless(monkeypatch):
    """Meshing gives ``lost`` (a set the test fills) no triangle: the faces are taken out of a copy of the mesh's
    tagged faces, so the kept mesh is not changed."""
    lost = set()
    real = cad_mesh.mesh

    def mesh(*args, **kwargs):
        built = real(*args, **kwargs)
        if not built.get("ok"):
            return built
        volume = dict(built["volume_mesh"], boundary_faces={t: f for t, f in built["volume_mesh"]["boundary_faces"].items()
                                                           if t not in lost})
        return dict(built, volume_mesh=volume)

    monkeypatch.setattr(cad_mesh, "mesh", mesh)
    return lost


def assert_refused(reply, face, condition):
    assert reply["ok"] is False, reply
    assert reply.get("code") == "CAD_MESH_UNSUPPORTED", reply
    assert reply["params"] == {"reason": "no_triangle", "face": face, "condition": condition}
    assert face in reply["refused"] and condition in reply["refused"]


def test_the_steady_heat_route_names_a_thermal_face_with_no_triangle(native, faceless):
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(plate.FIXTURES["plate"]))
    assert refusal is None
    doc = dict(doc, materials=[plate.material()], bodies=[dict(body="body3", material="mat90")], interfaces=[],
               conditions=[dict(id="bc70", kind="fixed_temperature", kelvin=400.0, faces=[LEFT], unresolved=[]),
                           dict(id="bc71", kind="convection", coefficient=50.0, ambient_kelvin=300.0, faces=[TOP],
                                unresolved=[])])
    faceless.add(TOP)
    assert_refused(cad_heat.run(doc, 2.0, jobs=plate.Jobs()), TOP, "bc71")
    faceless.clear()
    assert cad_heat.run(doc, 2.0, jobs=plate.Jobs())["ok"]


@pytest.mark.parametrize("element_order", [1, 2])
def test_a_structural_study_names_a_load_on_a_face_with_no_triangle(native, order, faceless, element_order):
    conditions = plate.AXIAL + [dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[RIGHT])]
    doc = plate.document(conditions, dict(kind="structural"), element_order=element_order)
    faceless.add(RIGHT)
    assert_refused(plate.run(doc), RIGHT, "bc84")
    faceless.clear()
    assert plate.run(doc)["ok"]


@pytest.mark.parametrize("element_order", [1, 2])
def test_a_thermo_structural_study_names_a_thermal_face_with_no_triangle(native, order, faceless, element_order):
    conditions = [dict(id="bc70", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]),
                  dict(id="bc71", kind="convection", coefficient=2000.0, ambient_kelvin=300.0, faces=[TOP]), *plate.AXIAL]
    doc = plate.document(conditions, dict(kind="thermo_structural", reference_kelvin=300.0), element_order=element_order)
    faceless.add(TOP)
    assert_refused(plate.run(doc), TOP, "bc71")


def test_a_transient_heat_study_names_a_thermal_face_with_no_triangle(native, order, faceless):
    conditions = [dict(id="bc70", kind="fixed_temperature", kelvin=400.0, faces=[LEFT])]
    study = dict(kind="transient_heat", initial_kelvin=300, time=dict(end_s=2.0, steps=4, save_every=2))
    doc = plate.document(conditions, study, element_order=None)
    faceless.add(LEFT)
    assert_refused(plate.run(doc), LEFT, "bc70")


def test_only_the_conditions_of_the_parts_a_run_solves_are_checked():
    """A condition a run does not solve with is not checked: a thermal face with no triangle does not stop a structural
    run, and a mesh size condition is never checked. An empty tag counts as no triangle."""
    import base64
    tri = base64.b64encode(b"\x00" * 12).decode()
    mesh = dict(boundary_faces={RIGHT: tri, LEFT: tri, TOP: ""})
    doc = dict(conditions=[dict(id="bc84", kind="force", faces=[RIGHT]), dict(id="bc71", kind="convection", faces=[TOP]),
                           dict(id="bc90", kind="mesh_size", size=0.5, faces=[TOP])])
    assert cad_mesh.no_triangle_refusal(doc, mesh, ["structure"]) is None
    refused = cad_mesh.no_triangle_refusal(doc, mesh, ["heat", "structure"])
    assert (refused["code"], refused["params"]) == ("CAD_MESH_UNSUPPORTED",
                                                     {"reason": "no_triangle", "face": TOP, "condition": "bc71"})
    assert cad_mesh.no_triangle_refusal(dict(conditions=[dict(id="bc1", kind="potential", faces=["x/y"])]), mesh,
                                        ["electric"])["params"]["face"] == "x/y"
