# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An element size written ``{"value", "accept"}`` is read and meshed as the plain one.

Until 2026-12-24 a 2D shape's ended the reader of a document in a ``TypeError``, and ``mesh.element_size`` the estimate and the
mesh of an extruded 3D component.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, GeometryError

EXAMPLES = Path(__file__).resolve().parents[2]/"examples"/"simcase"
REASON = {"W-MAGNITUDE": "checked"}


def example(name):
    return json.loads((EXAMPLES/f"{name}.json").read_text(encoding="utf-8"))


def accepted(value):
    return {"value": value, "accept": REASON}


def test_the_element_size_of_a_2d_shape():
    plain = example("thermal_regions")
    data, path = copy.deepcopy(plain), "geometry.shapes[1].element_size"
    data["geometry"]["shapes"][1]["element_size"] = accepted(plain["geometry"]["shapes"][1]["element_size"])
    want, got = Document.from_dict(plain), Document.from_dict(data)
    assert got.exact(path) == want.exact(path) is not None
    assert got.authored(path) == want.authored(path)
    assert (simcase.run(got, verbose=False).temperature == simcase.run(want, verbose=False).temperature).all()
    with pytest.raises(KeyError):
        got.pm("geometry.shapes[1].no_such_key")


def test_the_words_of_a_document_name_an_accepted_value():
    plain = example("transient_eddy_busbar_pair")
    data, count = copy.deepcopy(plain), 0

    def write(node):
        nonlocal count
        for key, value in node.items() if isinstance(node, dict) else ():
            if isinstance(value, dict):
                write(value)
            elif isinstance(value, str) and value[:1].isdigit() and " " in value:
                node[key], count = accepted(value), count + 1
    write(data["physics"])
    assert count
    want, got = Document.from_dict(plain).summary(), Document.from_dict(data).summary()
    assert got == want and "None" not in got


def test_the_element_size_of_an_extruded_3d_component():
    plain = example("thermoelectric_contact_cooling")
    data = copy.deepcopy(plain)
    data["mesh"]["element_size"] = accepted(plain["mesh"]["element_size"])
    assert simcase.estimate_mesh3d(data).tetrahedra == simcase.estimate_mesh3d(plain).tetrahedra


@pytest.mark.parametrize("given, path", [({"accept": REASON}, "mesh.element_size"), (["0.1 mm"], "mesh.element_size"),
                                         (None, "mesh.element_size"), (True, "mesh.element_size"),
                                         ({"value": {"value": "0.1 mm"}}, "mesh.element_size.value")])
def test_an_extruded_mesh_refuses_an_element_size_of_the_wrong_form(given, path):
    """The mesh functions take a plain dictionary, which no reader has checked."""
    data = example("thermoelectric_contact_cooling")
    data["mesh"]["element_size"] = given
    for mesh in (simcase.estimate_mesh3d, simcase.build_thermal3d_mesh):
        with pytest.raises(GeometryError, match="an element size is a quantity string") as caught:
            mesh(data)
        assert (caught.value.path, caught.value.code) == (path, "E-VALUE-FORM")
