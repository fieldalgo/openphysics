# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Locations of geometry build refusals in a 3D document."""
import pytest

import model3d_holes_fixtures as H
from model3d_fixtures import doc
from simcase import GeometryError, display_complex3d, parse_geometry
from simcase import geometry_engine3d as engine


def test_an_internal_refusal_of_the_build_names_the_component(monkeypatch):
    """A refusal raised without a path inside the build (``_Builder.run``) leaves with the component's
    path, its words, its code and its class, so a page can place it. Forced here by making the
    triangulation fail, once with GeometryError and once with a subclass of it. (Refusals of the
    parser are not covered by this: some of them still carry no path.)"""
    class Narrower(GeometryError):
        pass
    from simcase import estimate_mesh3d
    for raised in (GeometryError, Narrower):
        def no_triangulation(outer, holes, raised=raised):
            raise raised("internal: a pinched face of the complex has no triangulation")
        monkeypatch.setattr(engine, "_triangulate", no_triangulation)
        for build in (lambda d: display_complex3d(parse_geometry(d), "c"), lambda d: estimate_mesh3d(d, "c")):
            with pytest.raises(GeometryError) as err:
                build(H.pinch())
            assert type(err.value) is raised
            assert str(err.value) == "internal: a pinched face of the complex has no triangulation"
            assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")
            assert [(d.code, d.path, d.message) for d in err.value.diagnostics] == [
                ("E-CONTRACT", "geometry.components.c", "internal: a pinched face of the complex has no triangulation")]

def test_an_internal_refusal_beside_a_cylinder_names_the_component(monkeypatch):
    """A component with a cylinder or sphere builds its prisms through the same builder: a refusal
    raised there without a path is placed at the component on that route too. Forced."""
    from simcase import display_shapes3d, estimate_mesh3d

    def refuse(*args, **kwargs):
        raise GeometryError("internal: forced for the test")
    d = doc([{"name": "b", "type": "box", "xmin": 1, "xmax": 4, "ymin": 1, "ymax": 4, "zmin": 0, "zmax": 1, "material": "mb"},
             {"name": "pin", "type": "cylinder", "axis": "z", "cx": 7, "cy": 7, "r": 1, "zmin": 0.5, "zmax": 2, "material": "mc"}])
    display_shapes3d(parse_geometry(d), "c")                     # forms when nothing is forced
    monkeypatch.setattr(engine, "_plan_vertices", refuse)
    for build in (lambda: display_shapes3d(parse_geometry(d), "c"), lambda: estimate_mesh3d(d, "c")):
        with pytest.raises(GeometryError) as err:
            build()
        assert type(err.value) is GeometryError and str(err.value) == "internal: forced for the test"
        assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.c")



@pytest.mark.parametrize("block, where, words", [
    ({"selections": {"s": {"region": "nothing_here"}}}, "selections.s",
     "selection 's': 'nothing_here' is not a selection, a region or a feature id"),
    ({"selections": {"s": {"region": {"feature": "zz"}}}}, "selections.s", "selection 's': no feature 'zz'"),
    ({"selections": {"s": {"region": {"any": ["s"]}}}}, "selections.s", "selection 's': selection 's' refers to itself"),
    ({"selections": {"s": {"region": {"material": "unobtainium"}}}}, "selections.s",
     "component 'c': selection 's' selects nothing"),
    ({"boundary_tags": [{"tag": "t", "select": {"boundary": {"feature": "zz"}}}]}, "boundary_tags[0].select",
     "boundary_tags 't': no feature 'zz'"),
])
def test_a_selection_refusal_of_the_build_carries_the_selections_own_path(block, where, words):
    """The component path is only for a refusal that has none. A selection or a
    boundary tag that the build cannot resolve is refused at its own place in the document, with the
    words it had."""
    d = H.pinch()
    d["geometry"]["components"]["c"].update(block)
    with pytest.raises(GeometryError) as err:
        display_complex3d(parse_geometry(d), "c")
    assert type(err.value) is GeometryError
    assert (str(err.value), err.value.code, err.value.path) == (words, "E-CONTRACT", f"geometry.components.c.{where}")
