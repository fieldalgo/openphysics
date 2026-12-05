# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``boundary_tags[].tag`` follows the name rule of the .msh writers (meshine ``write_msh``,
gmshio ``.geo``): a mesh tag is written as a physical name, and one that would not come back
unchanged through Gmsh 4.15.2 is refused when the document is read, at its own path."""

import pytest

from simcase import Document
from simcase.geometry_document import MAX_TAG_BYTES, GeometryError, parse

PATH = "geometry.components.xs.boundary_tags[0].tag"


def _doc(tag):
    comp = {"dimension": "2d", "length_unit": "um", "depth": None,
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10}, "background": {"material": "SiO2"},
            "features": [{"name": "core", "type": "rect", "x": 1, "y": 1, "w": 2, "h": 1, "material": "Si"}],
            "boundary_tags": [{"tag": tag, "select": {"boundary": {"between": ["core", "exterior"]}}}]}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"xs": comp}}}


REFUSED = [
    ('in"ner', 'contains a double quote (") at index 2'),
    ("in\x00ner", "contains NUL at index 2"),
    *[(f"in{ch}ner", f"contains the line break {ch!r} at index 2")
      for ch in "\n\r\x0b\x0c\x1c\x1d\x1e\x85\u2028\u2029"],
    ("in\ud800ner", "contains the lone surrogate '\\ud800' at index 2"),
    ("t" * 129, "is 129 bytes in UTF-8"),
    ("\u00e9" * 65, "is 130 bytes in UTF-8"),
    ("", "is empty"),
]


@pytest.mark.parametrize("tag, problem", REFUSED, ids=[repr(t)[:12] for t, _ in REFUSED])
def test_a_tag_that_gmsh_would_change_is_refused_at_its_path(tag, problem):
    with pytest.raises(GeometryError) as info:
        parse(_doc(tag))
    err = info.value
    assert err.path == PATH and err.code == "E-VALUE-FORM"
    message = str(err)
    assert message.startswith(f"{PATH}: a mesh tag is written as a .msh physical name")
    assert problem in message and message.endswith(f"; got {tag!r}")


@pytest.mark.parametrize("tag", [5, None, ["a"], {"a": 1}, True])
def test_a_tag_that_is_not_a_string_is_refused_as_its_form(tag):
    with pytest.raises(GeometryError) as info:
        parse(_doc(tag))
    assert info.value.path == PATH and info.value.code == "E-VALUE-FORM"
    assert str(info.value) == (f"{PATH}: a mesh tag must be a string, not {type(tag).__name__}; "
                               f"got {tag!r}")


@pytest.mark.parametrize("tag", ["t" * MAX_TAG_BYTES, "\u00e9" * 64, " outer ", "in\tner", "a\\b", "a|b",
                                 "a\x01b", "a\x7fb", "\uc548\ucabd", "x.y", "\U0001f600"])
def test_a_tag_that_comes_back_unchanged_is_kept(tag):
    comp = parse(_doc(tag)).components["xs"]
    assert [e["tag"] for e in comp.boundary_tags] == [tag]


def test_the_document_reader_reports_the_same_path_and_code():
    with pytest.raises(Exception) as info:
        Document.from_dict(_doc("in\x0bner")).validate()
    assert PATH in str(info.value) and "line break '\\x0b'" in str(info.value)
    codes = [(d.code, d.path) for d in getattr(info.value, "diagnostics", ())]
    assert ("E-VALUE-FORM", PATH) in codes


def test_the_limit_is_the_msh_writers_limit():
    from meshine.mesh3d import MAX_NAME_BYTES as meshine_limit
    from gmshio.geo import MAX_NAME_BYTES as gmshio_limit
    assert MAX_TAG_BYTES == meshine_limit == gmshio_limit == 128
