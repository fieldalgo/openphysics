# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``Mesh3D.interior_faces`` through the simcase functions that copy, split, cut up or store a mesh.

No document makes such faces yet; they are put on meshes made here."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh
from simcase import Document, build_thermal3d_mesh, conjugate_heat3d, flow3d, mechanics_nonlinear3d, thermal3d_natural
from simcase.mesh3d_arrays import mesh3d_from_arrays, mesh3d_to_arrays

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / name).read_text(encoding="utf-8"))


def inside(mesh, axis=2):
    """{"plate": every interior face in the middle plane, "patch": two faces elsewhere}."""
    faces, count = mesh.faces()
    faces = faces[count == 2]
    level = np.asarray(mesh.nodes)[faces][..., axis]
    flat = np.ptp(level, axis=1) <= 1e-12 * np.ptp(np.asarray(mesh.nodes))
    middle = np.unique(level[flat, 0])
    plate = flat & (level[:, 0] == middle[len(middle) // 2]) if len(middle) else np.zeros(len(faces), dtype=bool)
    return {"plate": faces[plate], "patch": faces[~plate][:2]}


def places(nodes, faces):
    """The faces as a sorted list of corner coordinates, whatever the numbering."""
    return sorted(sorted(map(tuple, np.asarray(nodes)[f].tolist())) for f in faces)


def test_splitting_corner_tetrahedra_and_retagging():
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    regions = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = Mesh3D(box.nodes, box.tets.copy(), regions=regions, region_names=["fluid", "solid"],
                  tagged_faces=box.tagged_faces, interior_faces=inside(box)).check()
    tags = list(mesh.tagged_faces)
    claims = {"spot": mesh.tagged_faces["x0"][:2]}
    for made, count in ((*flow3d.split_corner_tetrahedra(mesh, tags),), (*conjugate_heat3d.split_fluid_corners(mesh, ["fluid"], tags),),
                        (thermal3d_natural.tagged(mesh, claims), 1)):
        assert count > 0 and made is not mesh
        assert {k: v.tolist() for k, v in made.check().interior_faces.items()} == {k: v.tolist() for k, v in mesh.interior_faces.items()}


def test_the_arrays_of_a_mesh():
    data = {"openphysics": "0.3", "name": "slab",
            "geometry": {"version": 1, "components": {"slab": {
                "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
                "background": {"material": None},
                "features": [{"name": "body", "type": "layers", "z0": 0, "layers": [{"name": "body", "thickness": 2, "material": "m"}]}]}}},
            "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": "1 mm"}}
    mesh = build_thermal3d_mesh(Document.from_dict(copy.deepcopy(data)))
    before = mesh3d_to_arrays(mesh, data)
    assert not [k for k in before if "interior" in k] and "interior" not in str(before["meta"])     # nothing new without them
    assert mesh3d_from_arrays(before, data).interior_faces == {}
    mesh.interior_faces = inside(mesh)
    assert all(len(f) for f in mesh.check().interior_faces.values())
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data).check()
    assert list(back.interior_faces) == ["plate", "patch"]
    assert all(np.array_equal(back.interior_faces[k], f) for k, f in mesh.interior_faces.items())


def test_the_bodies_of_a_contact_run():
    doc = Document.from_dict(example("contact_sphere_on_block.json"))
    mesh = build_thermal3d_mesh(doc)
    mesh.interior_faces = inside(mesh)
    bodies = mechanics_nonlinear3d.contact_inputs(doc, mesh, None, "extrude")[1]
    assert len(bodies) == 1
    kept = bodies[0].mesh.check()
    assert {k: places(kept.nodes, f) for k, f in kept.interior_faces.items()} == {
        k: places(mesh.nodes, f) for k, f in mesh.interior_faces.items()}


def test_the_mesh_with_curved_cavities():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    doc = Document.from_dict(example("finite_plasticity_cavity_block.json"))
    mesh = build_thermal3d_mesh(doc).mesh
    mesh.interior_faces = inside(mesh)
    made, spheres = mechanics_nonlinear3d._cavity_mesh(doc, mesh, mesh)
    assert spheres and made is not mesh
    assert all(np.array_equal(made.check().interior_faces[k], f) for k, f in mesh.interior_faces.items())
