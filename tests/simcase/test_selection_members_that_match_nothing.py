# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A member of ``any`` that matches nothing is refused, unless the selection is marked ``optional``.

Only the whole selection was checked: ``{"any": ["s.left", "nonsense.left"]}`` selected the faces of ``s.left``
and said nothing about the other name, so a misspelled part of a clamped face was left free. In a two-layer bar
clamped and pulled over such a selection the end moved 3.18e-6 m instead of 1.44e-6 m, with exit code 0.
A ``boundary_tags`` entry that matches nothing was silent too, against the geometry page.
"""
import copy

import pytest

from simcase import Document, DocumentError, parse_geometry
from simcase.geometry_document import GeometryError
from simcase.geometry_engine import evaluate
from simcase.geometry_engine3d import evaluate3d

WHERE = "geometry.components.c."


def planar(**extra):
    """A 10 mm square with two rects and a circle that a third rect covers."""
    return evaluate(parse_geometry({"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 m",
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10}, "background": {"material": "air"},
        "features": [{"name": "hidden", "type": "circle", "cx": 7, "cy": 7, "r": 0.5, "material": "iron"},
                     {"name": "a", "type": "rect", "x": 1, "y": 1, "w": 2, "h": 2, "material": "steel"},
                     {"name": "b", "type": "rect", "x": 5, "y": 5, "w": 4, "h": 4, "material": "steel"}],
        **extra}}}}))


def solid(**extra):
    """The same in 3D: two boxes, and a third that box b covers."""
    box = lambda name, lo, hi, material: {"name": name, "type": "box", "material": material,
                                          **{f"{x}min": lo for x in "xyz"}, **{f"{x}max": hi for x in "xyz"}}
    return evaluate3d(parse_geometry({"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {f"{x}{e}": v for x in "xyz" for e, v in (("min", 0), ("max", 10))}, "background": {"material": "air"},
        "features": [box("hidden", 6, 7, "iron"), box("a", 1, 3, "steel"), box("b", 5, 9, "steel")], **extra}}}}))


BOTH = pytest.mark.parametrize("build, side", [(planar, "left"), (solid, "x0")], ids=["2d", "3d"])


def refusal(build, **extra):
    with pytest.raises(GeometryError) as caught:
        build(**extra)
    return caught.value


@BOTH
def test_a_misspelled_name_in_any_is_refused_where_it_stands(build, side):
    err = refusal(build, selections={"s": {"boundary": {"any": [f"a.{side}", f"nonsense.{side}"]}}})
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", WHERE + "selections.s.boundary.any[1]")
    assert f'selection \'s\': any[1], "nonsense.{side}", selects nothing' in str(err)
    assert "'nonsense' is not a feature id" in str(err) and '"optional": true' in str(err)


@BOTH
def test_a_wrong_part_of_a_feature_is_answered_with_its_parts(build, side):
    err = refusal(build, selections={"s": {"boundary": {"any": [f"a.{side}", {"provenance": "a.lfet"}]}}})
    assert err.path == WHERE + "selections.s.boundary.any[1]"
    assert "the names of 'a' here are" in str(err) and f"a.{side}" in str(err)


@BOTH
@pytest.mark.parametrize("member", ["hidden", {"feature": "hidden"}, {"material": "stel"}, {"material": "iron"}], ids=str)
def test_a_region_member_without_a_cell_is_refused(build, side, member):
    err = refusal(build, selections={"s": {"region": {"any": ["a", member]}}})
    assert err.path == WHERE + "selections.s.region.any[1]" and "selects nothing" in str(err)


@BOTH
def test_every_any_is_searched_also_inside_other_selectors(build, side):
    bad = {"any": ["a", {"material": "stel"}]}
    for boundary, at in (({"any": [f"a.{side}", {"any": [f"b.{side}", "b.nothing"]}]}, "any[1].any[1]"),
                         ({"of": bad}, "of.any[1]"), ({"between": [bad, "background"]}, "between[0].any[1]"),
                         ({"any": [f"b.{side}", {"of": bad}]}, "any[1].of.any[1]")):
        assert refusal(build, selections={"s": {"boundary": boundary}}).path == WHERE + f"selections.s.boundary.{at}"


@BOTH
def test_optional_allows_members_that_match_nothing(build, side):
    got = build(selections={"s": {"boundary": {"any": [f"a.{side}", "hidden"]}, "optional": True},
                            "t": {"boundary": f"a.{side}"}}).selections
    assert got["s"] == got["t"] and got["t"][1]


@BOTH
def test_a_member_that_names_a_selection_follows_that_selections_own_flag(build, side):
    maybe = {"maybe": {"region": "hidden", "optional": True}}
    got = build(selections={**maybe, "s": {"region": {"any": ["a", "maybe"]}}, "t": {"region": "a"}}).selections
    assert got["s"] == got["t"] and got["maybe"] == ("region", frozenset())
    # an optional selection opens for its own members only: the others of the outer list are still held
    assert refusal(build, selections={**maybe, "s": {"region": {"any": ["a", "maybe", "hidden"]}}}).path \
        == WHERE + "selections.s.region.any[2]"


@BOTH
def test_a_boundary_tag_that_matches_nothing_is_refused(build, side):
    entry = {"tag": "wall", "select": {"boundary": f"domain.{side}s"}}
    err = refusal(build, boundary_tags=[entry])
    assert err.path == WHERE + "boundary_tags[0].select" and "boundary_tags[0] 'wall' selects nothing" in str(err)
    entry["select"]["boundary"] = {"any": [f"domain.{side}", f"domain.{side}s"]}
    err = refusal(build, boundary_tags=[entry])
    assert err.path == WHERE + "boundary_tags[0].select.boundary.any[1]"
    entry["select"]["optional"] = True
    built = build(boundary_tags=[entry])
    pieces = built.curves if build is planar else built.faces
    assert "wall" in {p.tag for p in pieces}


@BOTH
def test_a_side_that_an_earlier_tag_took_is_not_a_misspelling(build, side):
    """The first entry that names an edge keeps it, so a later one can be left with none."""
    take = {"tag": "wall", "select": {"boundary": f"domain.{side}"}}
    for later in (side, {"any": [side]}, {"any": [side, "domain." + ("right" if side == "left" else "x1")]}):
        built = build(boundary_tags=[take, {"tag": "later", "select": {"boundary": later}}])
        assert built.absent == [] and "wall" in {p.tag for p in (built.curves if build is planar else built.faces)}
    # a selection is held to the edges the name has left: a load on them would otherwise be lost
    err = refusal(build, boundary_tags=[take], selections={"s": {"boundary": {"any": ["a", side]}}})
    assert err.path == WHERE + "selections.s.boundary.any[1]"
    # an entry that names a tag declared after it finds nothing yet
    err = refusal(build, boundary_tags=[{"tag": "early", "select": {"boundary": "wall"}}, take])
    assert err.path == WHERE + "boundary_tags[0].select"


@BOTH
def test_a_mesh_control_holds_its_members_too(build, side):
    built = build(selections={"maybe": {"region": "hidden", "optional": True}})
    assert built.select({"any": ["a", "b"]})[0] == "region"
    assert built.select({"any": ["a", "maybe"]}) == built.select("a")
    for select, member in (({"any": ["a", "hidden"]}, '"hidden"'),
                           ({"any": [f"a.{side}", f"nonsense.{side}"]}, f'"nonsense.{side}"')):
        with pytest.raises(GeometryError) as caught:
            built.select(select)
        assert f"any[1], {member}, selects nothing" in str(caught.value) and "component's selections" in str(caught.value)


def held_plate(member):
    """A plate held at two temperatures; "hot" is two pieces of its left side."""
    piece = lambda name, y: {"name": name, "type": "rect", "x": 0, "y": y, "w": 5, "h": 5, "material": "steel"}
    return {"openphysics": "0.3", "name": "plate", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 m",
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10}, "background": {"material": "steel"},
        "features": [piece("low", 0), piece("high", 5)],
        "selections": {"hot": {"boundary": {"any": ["low.left", member]}}}}}},
        "materials": {"steel": {"thermal_conductivity": "50 W/(m K)"}},
        "physics": {"h": {"type": "thermal.steady2d", "prescribed_temperature": {"hot": "400 K", "right": "300 K"}}},
        "mesh": {"element_size": "1 mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def test_a_document_is_refused_when_it_is_validated():
    Document.from_dict(held_plate("high.left")).validate()
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(copy.deepcopy(held_plate("hihg.left"))).validate()
    assert "any[1]" in str(caught.value) and "hihg.left" in str(caught.value)


def test_what_optional_lets_match_nothing_is_noted():
    data = held_plate("hihg.left")
    comp = data["geometry"]["components"]["c"]
    comp["selections"]["hot"]["optional"] = True
    comp["selections"]["maybe"] = {"boundary": "low.lfet", "optional": True}
    comp["boundary_tags"] = [{"tag": "wall", "select": {"boundary": {"any": ["domain.top", "domain.tpo"]}, "optional": True}}]
    doc = Document.from_dict(data)
    doc.validate()
    doc.validate()                                      # again: no entry twice
    found = {d.path: d.message for d in doc.diagnostics if d.code == "I-SELECTION-EMPTY"}
    assert sorted(found) == [WHERE + "boundary_tags[0].select.boundary.any[1]", WHERE + "selections.hot.boundary.any[1]",
                             WHERE + "selections.maybe"]
    assert len(found) == sum(d.code == "I-SELECTION-EMPTY" for d in doc.diagnostics)
    assert "hihg.left" in found[WHERE + "selections.hot.boundary.any[1]"]
    assert "the names of 'low' here are" in found[WHERE + "selections.maybe"]
    comp["selections"] = {"hot": {"boundary": {"any": ["low.left", "high.left"]}, "optional": True}}
    comp["boundary_tags"] = []
    doc = Document.from_dict(data)
    doc.validate()
    assert not [d for d in doc.diagnostics if d.code == "I-SELECTION-EMPTY"]
