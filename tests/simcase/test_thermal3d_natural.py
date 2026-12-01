# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""simcase.thermal3d_natural: one implementation of the natural boundary names of the 3D heat kinds.

- ``tagged`` returns the mesh itself when every claimed name is already a tag of exactly its faces, and
  otherwise a copy in which the claimed faces carry the name and every other face keeps its tag.
- ``natural`` refuses, in this order, a name that selects no mesh face, a name on faces a fixed
  temperature holds, and two names sharing a face; the kind's refusals are the module's.
- thermal.transient3d takes its natural conditions from the module (no copy of the walk is left in it).
"""

from pathlib import Path

import numpy as np
import pytest

import simcase
import simcase.thermal3d_natural as nat
import simcase.thermal_transient3d as tt
from simcase import Document, DocumentError, build_thermal3d_mesh

import test_thermal_transient3d as kt


def test_tagged_keeps_a_mesh_whose_names_are_already_its_tags():
    mesh = build_thermal3d_mesh(kt.e1())
    claims = {"z1": np.asarray(mesh.tagged_faces["z1"])}
    assert nat.tagged(mesh, claims) is mesh


def test_tagged_moves_claimed_faces_to_the_name_and_keeps_every_other_face():
    mesh = build_thermal3d_mesh(kt.e1())
    z1 = np.asarray(mesh.tagged_faces["z1"])
    out = nat.tagged(mesh, {"lid": z1})
    assert out is not mesh
    assert nat.face_keys(out.tagged_faces["lid"]) == nat.face_keys(z1)
    assert len(out.tagged_faces["z1"]) == 0
    for tag in mesh.tagged_faces:
        if tag != "z1":
            assert nat.face_keys(out.tagged_faces[tag]) == nat.face_keys(mesh.tagged_faces[tag])
    assert np.array_equal(out.nodes, mesh.nodes) and np.array_equal(out.tets, mesh.tets)


def test_the_transient_kind_has_no_copy_of_the_walk():
    source = Path(tt.__file__).read_text(encoding="utf-8")
    assert "def _selection_faces" not in source and "def _natural" not in source
    assert "from .joule3d import" not in source
    assert tt.NATURAL is nat.NATURAL


def test_the_transient_kind_s_overlap_refusal_is_the_module_s(monkeypatch):
    calls = []
    original = nat.natural

    def spy(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)
    monkeypatch.setattr(nat, "natural", spy)
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"domain.z1": "1e6 W/m^2"}})
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert calls == [1]
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.heat.inward_heat_flux.domain.z1")
