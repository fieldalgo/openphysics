# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D document with its quantities written ``{"value", "accept"}`` is checked and meshed as the plain one.

Until 2026-12-23 an element size written so ended the check of an extruded component in a ``TypeError``. The page side is
``studio_accepted.cjs``.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from annotated_values import accepted
from simcase import GeometryError
from simcase.studio.run_kinds import RUN_KINDS

ROOT = Path(__file__).resolve().parents[2]


def documents() -> dict:
    """The smallest shipped or stored document of every kind the 3D page runs, on the tetrahedra that its check meshes."""
    found = {}
    for path in sorted([*(ROOT/"examples"/"simcase").glob("*.json"),
                        *(ROOT/"tests"/"simcase"/"studio_session_fixtures").glob("model3d-*run-record.json")]):
        data = json.loads(path.read_text(encoding="utf-8"))
        data = data.get("document", data)
        if (data.get("mesh") or {}).get("element_type") == "hexahedron":
            continue
        for entry in (data.get("physics") or {}).values():
            if entry.get("type") in RUN_KINDS and any(c["dimension"] == "3d" for c in data["geometry"]["components"].values()):
                found.setdefault(entry["type"], data)
    return found


DOCUMENTS = documents()


def test_the_kinds_of_the_page_are_covered():
    assert len(DOCUMENTS) >= 20


@pytest.mark.parametrize("kind", DOCUMENTS)
def test_the_check_answers_as_for_the_plain_document(kind):
    pytest.importorskip("fastapi")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("the 3D page meshes with meshloom's kernel")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    plain = DOCUMENTS[kind]
    data, paths = accepted(plain)
    assert ("mesh", "element_size") in paths
    component = next(k for k, c in plain["geometry"]["components"].items() if c["dimension"] == "3d")
    want, got = (TestClient(app).post("/api/model3d/check", json={"doc": d, "component": component}).json() for d in (plain, data))
    assert want["ok"] and want["mesh"]["ok"]
    for answer in (want, got):
        answer["mesh"].pop("key")                              # the digest of the mesh block as written
    assert got["mesh"] == want["mesh"] and got["run"]["ok"] == want["run"]["ok"] and got["display"] == want["display"]


def test_an_extruded_mesh_takes_an_annotated_element_size():
    plain = json.loads((ROOT/"examples"/"simcase"/"thermoelectric_contact_cooling.json").read_text(encoding="utf-8"))
    data = copy.deepcopy(plain)
    data["mesh"]["element_size"] = {"value": "0.1 mm", "accept": {"W-MAGNITUDE": "checked"}}
    assert simcase.estimate_mesh3d(data).tetrahedra == simcase.estimate_mesh3d(plain).tetrahedra
    assert simcase.build_thermal3d_mesh(data).num_tets == simcase.build_thermal3d_mesh(plain).num_tets
    data["mesh"]["element_size"]["value"] = "0.1 K"
    with pytest.raises(GeometryError) as caught:
        simcase.build_thermal3d_mesh(data)
    assert caught.value.path == "mesh.element_size.value"


def test_sizes_and_angles_annotated_outside_the_3d_mesh_are_read():
    """An annotated size of a 2D shape ended the reader of a thermal regions document in a TypeError."""
    from annotated_values import tagged
    plain = json.loads((ROOT/"examples"/"simcase"/"thermal_regions.json").read_text(encoding="utf-8"))
    data, paths = accepted(plain)
    assert ("geometry", "shapes", 1, "element_size") in paths
    path = "geometry.shapes[1].element_size"
    want, got = simcase.Document.from_dict(plain), simcase.Document.from_dict(data)
    assert got.exact(path) == want.exact(path) is not None
    assert (simcase.run(got, verbose=False).temperature == simcase.run(want, verbose=False).temperature).all()
    flow = json.loads((ROOT/"examples"/"simcase"/"flow_channel_post.json").read_text(encoding="utf-8"))
    assert len(tagged(flow)[1]) == 5


@pytest.mark.parametrize("name", ["tracing_electron_gap", "thermoelectric_contact_cooling", "transient_eddy_busbar_pair", "thermal_regions"])
def test_a_document_is_told_in_the_same_words(name):
    """The words of an annotated value were ``None``."""
    plain = json.loads((ROOT/"examples"/"simcase"/f"{name}.json").read_text(encoding="utf-8"))
    want, got = (simcase.Document.from_dict(d).summary() for d in (plain, accepted(plain)[0]))
    assert got == want and "None" not in got


@pytest.mark.parametrize("given, path", [({"accept": {"W-MAGNITUDE": "checked"}}, "mesh.element_size"), (["0.1 mm"], "mesh.element_size"),
                                         (None, "mesh.element_size"), (True, "mesh.element_size"),
                                         ({"value": {"value": "0.1 mm"}}, "mesh.element_size.value")])
def test_an_extruded_mesh_refuses_an_element_size_of_the_wrong_form(given, path):
    """The mesh functions take a plain dictionary, which no reader has checked."""
    data = json.loads((ROOT/"examples"/"simcase"/"thermoelectric_contact_cooling.json").read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = given
    for mesh in (simcase.estimate_mesh3d, simcase.build_thermal3d_mesh):
        with pytest.raises(GeometryError, match="an element size is a quantity string") as caught:
            mesh(data)
        assert (caught.value.path, caught.value.code) == (path, "E-VALUE-FORM")
