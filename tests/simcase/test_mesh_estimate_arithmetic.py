# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The triangle estimate of a 2D component refuses a size where its arithmetic used to raise.

``checks.estimate`` works in doubles: N = 2 A / h^2 for every size. A size whose square overflows
raised ``OverflowError`` and one whose square is 0.0 raised ``ZeroDivisionError`` out of
``Document.from_dict``; Studio's 2D routes answered 500 or "Studio failed unexpectedly". Only that
arithmetic's own failure is caught, nothing is tested before it, so exactly the values that raised
are refused:

- a size too large: ``E-DOMAIN`` at the size's own path;
- a size too small: the count is infinite, which is the ``E-MESH-ESTIMATE`` that ``"1e-161 m"``
  already got;
- the radial grading, whose sizes too far apart raised ``ValueError`` (the logarithm of 0),
  ``OverflowError`` or ``ZeroDivisionError``: ``E-DOMAIN`` at ``mesh.grading``, with no key named,
  since with two extreme values the first one need not be the wrong one.

The neighbours that were read, and the grading that already got ``E-MESH-ESTIMATE``, are pinned.
"""
import copy

import pytest

from simcase import Document, DocumentError, examples

TOO_LARGE = "is too large for the element count to be estimated"
APART = "near, far and refinement_distance are too far apart for the element count to be estimated"


def edited(name, keys, value) -> dict:
    tree = copy.deepcopy(examples.EXAMPLES[name])
    node = tree
    for key in keys[:-1]:
        node = node[key]
    node[keys[-1]] = value
    return tree


def first_error(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    return first.code, first.path, first.message


def with_control(value) -> dict:
    tree = copy.deepcopy(examples.EXAMPLES["elastic_regions"])          # controls select in a version 1 block
    tree["mesh"]["controls"] = [{"select": "outside", "element_size": value}]
    return tree


SIZES = {
    "mesh.element_size flat": ("mesh.element_size", lambda v: edited("thermal_regions", ["mesh", "element_size"], v)),
    "mesh.element_size version 1": ("mesh.element_size", lambda v: edited("elastic_regions", ["mesh", "element_size"], v)),
    "shape": ("geometry.shapes[0].element_size",
              lambda v: edited("soi_strip", ["geometry", "shapes", 0, "element_size"], v)),
    "background": ("geometry.background.element_size",
                   lambda v: edited("soi_strip", ["geometry", "background", "element_size"], v)),
    "control": ("mesh.controls[0].element_size", with_control),
}


#: the background's size only replaces mesh.element_size when it is the smaller one, so a large one
#: was never squared
SQUARED_WHEN_LARGE = [position for position in SIZES if position != "background"]
LARGE = ["1.35e154 m", "1e200 m", "1e308 m", "1e300 um"]


@pytest.mark.parametrize("value", LARGE)
@pytest.mark.parametrize("position", SQUARED_WHEN_LARGE)
def test_a_size_whose_square_overflows_is_refused_at_its_path(position, value):
    path, build = SIZES[position]
    assert first_error(build(value)) == ("E-DOMAIN", path, f'"{value}" {TOO_LARGE}')


@pytest.mark.parametrize("value", LARGE)
def test_a_large_background_size_is_still_read(value):
    assert Document.from_dict(SIZES["background"][1](value)).canonical_json()


def test_a_long_size_is_not_echoed():
    value = "1." + "0" * 4000 + "e300 um"
    code, path, message = first_error(edited("thermal_regions", ["mesh", "element_size"], value))
    assert (code, path) == ("E-DOMAIN", "mesh.element_size")
    assert len(value) == 4009 and message == f'"{value[:40]}"… ({len(value)} characters) {TOO_LARGE}'


def test_a_size_with_more_digits_than_a_number_text_takes_is_refused_for_its_digits():
    value = "1." + "0" * 5000 + "e300 um"
    assert first_error(edited("thermal_regions", ["mesh", "element_size"], value)) == (
        "E-DOMAIN", "mesh.element_size", "a number with 5,000 digits after its point; at most 4,300 are read on each side")


def test_a_size_of_forty_characters_is_shown_whole_and_one_of_forty_one_is_cut():
    for length in (40, 41):
        value = "1." + "0" * (length - len("1.e300 um")) + "e300 um"
        assert len(value) == length
        shown = f'"{value}"' if length == 40 else f'"{value[:40]}"… (41 characters)'
        assert first_error(edited("thermal_regions", ["mesh", "element_size"], value)) == (
            "E-DOMAIN", "mesh.element_size", f"{shown} {TOO_LARGE}")


@pytest.mark.parametrize("position", SIZES)
def test_a_size_whose_square_is_zero_is_the_infinite_count(position):
    """``"1e-161 m"`` was refused before (its square is subnormal and the count infinite);
    ``"1e-162 m"`` and below, whose square is 0.0, are now the same refusal."""
    _path, build = SIZES[position]
    known = first_error(build("1e-161 m"))
    assert known[0] == "E-MESH-ESTIMATE" and known[2].startswith("about inf triangles from the element sizes")
    for value in ("1e-162 m", "1e-200 m", "1e-299 m", "1e-200 um"):
        assert first_error(build(value)) == known


@pytest.mark.parametrize("position", SIZES)
def test_the_largest_size_whose_square_is_a_double_is_still_read(position):
    _path, build = SIZES[position]
    assert Document.from_dict(build("1.34e154 m")).canonical_json()


# ---------------------------------------------------------------------------- the grading

def graded(key, value) -> dict:
    return edited("soi_strip", ["mesh", "grading", key], value)


@pytest.mark.parametrize("key, value", [("near", "1e100 um"), ("near", "1e300 um"), ("far", "1e-200 um"),
                                        ("far", "1e300 um"), ("refinement_distance", "1e300 um")])
def test_a_grading_whose_arithmetic_fails_is_refused_at_the_grading(key, value):
    assert first_error(graded(key, value)) == ("E-DOMAIN", "mesh.grading", APART)


@pytest.mark.parametrize("key, value", [("near", "1e12 um"), ("near", "0.2 um"), ("near", "1e-200 um"),
                                        ("far", "1e160 um"), ("refinement_distance", "1e-200 um")])
def test_the_gradings_that_were_read_are_still_read(key, value):
    assert Document.from_dict(graded(key, value)).canonical_json()


def test_the_grading_that_already_got_the_estimate_refusal_keeps_it():
    code, path, message = first_error(graded("refinement_distance", "1e160 um"))
    assert (code, path) == ("E-MESH-ESTIMATE", "geometry") and message.startswith("about inf triangles")


# ---------------------------------------------------------------------------- a size no hand-off can convert

def sized(name, where, value) -> dict:
    keys = ["geometry", "background", "element_size"] if where == "background" else ["geometry", "shapes", 0, "element_size"]
    return edited(name, keys, value)


PATH = {"background": "geometry.background.element_size", "shape": "geometry.shapes[0].element_size"}


@pytest.mark.parametrize("value", ["1.9e305 m", "1e308 m", "1.7e308 m"])
@pytest.mark.parametrize("where", ["background", "shape"])
@pytest.mark.parametrize("name", ["thermal_regions", "transient_thermal_regions"])
def test_a_size_the_region_hand_off_cannot_write_in_the_length_unit_is_refused(name, where, value):
    """The thermal region kinds write a size in the document's length unit (mm here) while they
    validate; above about 1.8e305 m that double does not exist."""
    assert first_error(sized(name, where, value)) == ("E-DOMAIN", PATH[where], f'"{value}" {TOO_LARGE}')


@pytest.mark.parametrize("name", ["thermal_regions", "transient_thermal_regions", "soi_strip"])
def test_a_background_size_the_mesher_cannot_take_in_micrometres_is_refused_when_meshed(name):
    """A large background size beside a mesh.element_size is read (the estimate never squares it);
    the mesher's micrometre double of it does not exist above about 1.8e302 m."""
    from simcase import thermal_regions, views
    for value in ("1e303 m", "1.7e305 m"):
        doc = Document.from_dict(sized(name, "background", value))                      # still read
        with pytest.raises(DocumentError) as caught:
            if name == "soi_strip":
                views.micrometre_frame(doc, None)
            else:
                views.region_mesh(thermal_regions.handoff_03(doc))
        assert (caught.value.code, caught.value.path) == ("E-DOMAIN", PATH["background"])
        assert str(caught.value) == f'{PATH["background"]}: "{value}" {TOO_LARGE}'              # outside the reader: with its path
    doc = Document.from_dict(sized(name, "background", "1e300 m"))                       # unchanged
    assert doc.canonical_json()


def in_nanometres() -> dict:
    tree = sized("soi_strip", "background", "1e300 m")
    assert tree["geometry"]["length_unit"] == "um"
    tree["geometry"]["length_unit"] = "nm"
    return tree


@pytest.mark.parametrize("tree, value", [(sized("soi_strip", "background", "1e303 m"), "1e303 m"),
                                         (sized("soi_strip", "background", "1.7e305 m"), "1.7e305 m"),
                                         (in_nanometres(), "1e300 m")], ids=["um", "um larger", "nm"])
def test_the_mode_kind_meshing_a_size_its_hand_off_cannot_write_says_where(tree, value):
    """An em.modes2d document makes its region hand-off when it is meshed, not when it is read:
    the hand-off's own conversion to the length unit fails first, outside the reader, so the
    refusal's text is all the caller has. It names the path and the code."""
    from simcase import build_mesh
    doc = Document.from_dict(tree)                                                        # still read
    with pytest.raises(DocumentError) as caught:
        build_mesh(doc)
    where, words = PATH["background"], f'"{value}" {TOO_LARGE}'
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", where)
    assert str(caught.value) == f"{where}: {words} (E-DOMAIN)"
    assert [(d.code, d.path, d.message) for d in caught.value.diagnostics] == [("E-DOMAIN", where, words)]


def test_the_mesh_route_answers_the_hand_off_refusal_with_its_path_and_code():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    client = TestClient(app, raise_server_exceptions=False)
    reply = client.post("/api/mesh", json={"doc": sized("soi_strip", "background", "1e303 m")})
    assert reply.status_code == 400
    assert reply.json() == {"detail": f'{PATH["background"]}: "1e303 m" {TOO_LARGE} (E-DOMAIN)'}
    known = client.post("/api/mesh", json={"doc": edited("soi_strip", ["mesh", "element_size"], "1e303 m")})
    assert known.json() == {"detail": f'mesh.element_size: "1e303 m" {TOO_LARGE} (E-DOMAIN)'}      # as the reader's


def test_a_thermal_shape_too_large_for_the_hand_off_and_for_the_estimate_is_refused_once():
    """Above about 1.8e305 m (length_unit mm) the hand-off cannot write a shape's size and the
    estimate cannot square it: the same refusal at the same path, given once."""
    for value in ("1e305 m", "1.7e305 m", "1.8e305 m", "1e308 m"):
        with pytest.raises(DocumentError) as caught:
            Document.from_dict(sized("thermal_regions", "shape", value))
        assert [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"] == [
            ("E-DOMAIN", PATH["shape"], f'"{value}" {TOO_LARGE}')]


# ---------------------------------------------------------------------------- which size is named

def several(name, **sizes) -> dict:
    tree = copy.deepcopy(examples.EXAMPLES[name])
    for where, value in sizes.items():
        if where == "mesh":
            tree["mesh"]["element_size"] = value
        elif where == "background":
            tree["geometry"]["background"]["element_size"] = value
        else:
            tree["geometry"]["shapes"][int(where[-1])]["element_size"] = value
    return tree


BACKGROUND, SHAPE0 = "geometry.background.element_size", "geometry.shapes[0].element_size"


@pytest.mark.parametrize("sizes, path, value", [
    # the estimate squares the smaller of mesh.element_size and the background's size
    ({"mesh": "1e300 m", "background": "1e200 m"}, BACKGROUND, "1e200 m"),
    ({"mesh": "1e200 m", "background": "1e300 m"}, "mesh.element_size", "1e200 m"),
    ({"mesh": "1e200 m", "background": "1e200 m"}, "mesh.element_size", "1e200 m"),
    # a background size that is not the smaller one is not squared, however large
    ({"background": "1e300 m", "shape0": "1e200 m"}, SHAPE0, "1e200 m"),
    ({"mesh": "1e300 m", "background": "1 um", "shape0": "1e200 m"}, SHAPE0, "1e200 m"),
    # of two shapes, the first one squared
    ({"shape0": "1e200 m", "shape1": "1e201 m"}, SHAPE0, "1e200 m"),
    ({"shape1": "1e201 m"}, "geometry.shapes[1].element_size", "1e201 m"),
], ids=["background is smaller", "mesh is smaller", "equal", "background not squared", "mesh not squared", "first shape",
        "second shape"])
def test_the_size_named_is_the_one_whose_square_overflowed(sizes, path, value):
    assert first_error(several("thermal_regions", **sizes)) == ("E-DOMAIN", path, f'"{value}" {TOO_LARGE}')


def test_a_large_mesh_size_beside_a_smaller_background_size_is_read():
    assert Document.from_dict(several("soi_strip", mesh="1e300 m", background="1 um")).canonical_json()
