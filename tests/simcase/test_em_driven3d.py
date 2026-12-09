# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d``: the kind's contract on toy inputs (not the registered cases).

The documents here are a toy guide (0.03 x 0.012 x 0.02 m) unlike the registered validation guide; the
checks are the refusals by name, the summary and the registration of the kind. Refusals after meshing come
from the solver's own checks, which run before any factorization; the solver is never asked for a value
here.
"""

import copy

import pytest

from simcase import Document, DocumentError, registry

TOY = {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0, "zmax": 0.02}
BOX = {"name": "slab", "type": "box", "xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0,
       "zmax": 0.005, "material": "dielectric"}


def toy(physics=None, materials=None, features=(), domain=None, mesh="0.01 m"):
    comp = {"dimension": "3d", "length_unit": "m", "domain": dict(domain or TOY),
            "background": {"material": "physmat:vacuum"}, "features": copy.deepcopy(list(features)),
            "selections": {"a": {"boundary": "domain.z0"}, "b": {"boundary": "domain.z1"}}}
    entry = {"type": "em.driven3d", "frequency": "7 GHz", "ports": ["a", "b"]}
    entry.update(physics or {})
    return {"openphysics": "0.3", "name": "toy guide", "geometry": {"version": 1, "components": {"g": comp}},
            "materials": copy.deepcopy(materials or {}), "physics": {"em1": entry}, "mesh": {"element_size": mesh}}


def refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    return err.value.code, err.value.path, str(err.value)


def test_the_kind_is_registered_with_its_type():
    kind = registry.kind_of_type("em.driven3d")
    assert kind is not None and kind.name == "em.driven3d" and kind.fresh_output
    assert registry.kind_of(toy()) is kind


def test_a_valid_toy_document_and_its_summary():
    doc = Document.from_dict(toy({"absorbing": [], "element_order": 2}))
    doc.validate()
    text = doc.summary()
    assert "em.driven3d" in text and "ports ['a', 'b']" in text and "every other outer face PEC" in text
    assert "element_order 2" in text


def test_element_order_defaults_to_one():
    doc = Document.from_dict(toy())
    doc.validate()
    assert "element_order 1" in doc.summary()


@pytest.mark.parametrize("physics,code,path,words", [
    ({"ports": []}, "E-KEY-MISSING", "physics.em1.ports", "at least one port"),
    ({"ports": ["nowhere"]}, "E-SELECTION-UNKNOWN", "physics.em1.ports[0]", "nowhere"),
    ({"ports": ["a"], "absorbing": ["a"]}, "E-CONTRACT", "physics.em1.absorbing[0]", "also a port"),
    ({"ports": ["a", "a"]}, "E-CONTRACT", "physics.em1.ports[1]", "listed twice"),
    ({"element_order": 3}, "E-VALUE-FORM", "physics.em1.element_order", "not one of 1, 2"),
    ({"driven_port": "a"}, "E-KEY-UNKNOWN", "physics.em1.driven_port", ""),
])
def test_document_refusals(physics, code, path, words):
    got = refusal(toy(physics))
    assert got[0] == code and got[1] == path and words in got[2]


def test_a_permeability_is_refused_by_name():
    data = toy(materials={"dielectric": {"relative_permittivity": 2, "relative_permeability": 2}}, features=[BOX])
    code, path, message = refusal(data)
    assert (code, path) == ("E-CONTRACT", "materials.dielectric.relative_permeability")
    assert "relative_permeability" in message


def test_a_gain_material_is_refused():
    data = toy(materials={"dielectric": {"relative_permittivity": {"re": 2, "im": -0.1}}}, features=[BOX])
    code, path, _ = refusal(data)
    assert code in ("E-GAIN", "E-DOMAIN") and path.startswith("materials.dielectric.relative_permittivity")


def test_a_sweep_is_refused():
    data = toy()
    data["study"] = {"type": "sweep", "parameter": "physics.em1.frequency", "values": {"unit": "GHz", "values": [6, 7]}}
    code, path, _ = refusal(data)
    assert path.startswith("study")


def test_a_flat_geometry_block_is_refused():
    data = toy()
    data["mesh"] = {"subdivision_count": [2, 2, 2]}
    with pytest.raises(DocumentError):
        Document.from_dict(data).validate()
