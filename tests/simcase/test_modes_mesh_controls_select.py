# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.modes2d`` checks its ``mesh.controls`` selectors at validation, as the 2D region kinds do.

Before, an ``em.modes2d`` document with a version 1 geometry block did not look at its controls'
selectors until meshing: a name that is neither a selection, a region nor a feature id, and an
``element_size`` on a boundary, failed only then, as ``E-CONTRACT`` without a path; a selector that
resolves to nothing (``"core.boundary"`` on a rect, ``{"any": []}``) was meshed silently as if there
were no control (1,446 nodes, as with no control).

(a) a selector that names nothing, or selects nothing, is refused at validation with
    ``E-SELECTION-UNKNOWN`` at ``mesh.controls[i].select``;
(b) an ``element_size`` on a boundary selection is refused at validation at ``mesh.controls[i].select``;
(c) a selector that names something meshes as before the check (node counts measured before the
    change: 2,182 with ``element_size`` 0.02 um on the core, 1,690 with a distance grading on
    ``core.left``);
(d) an empty named selection marked ``optional`` still passes and meshes as no control (1,446 nodes);
(e) the controls' own values were already checked by the reader (a zero ``element_size`` is
    ``E-DOMAIN`` at its path); this is kept.
"""
import copy

import pytest

from simcase import Document, DocumentError, run

GRADING = {"near": "0.01 um", "far": "0.1 um", "refinement_distance": "0.2 um"}


def strip(controls=None, selections=None):
    """A 0.22 um silicon strip 0.5 um wide in oxide, PEC box, 1.55 um, one vector mode."""
    comp = {"dimension": "2d", "length_unit": "um", "depth": None,
            "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.2, "ymax": 1.2},
            "background": {"material": "oxide"},
            "features": [{"name": "core", "type": "rect", "x": -0.25, "y": -0.11, "w": 0.5, "h": 0.22,
                          "material": "si"}]}
    if selections:
        comp["selections"] = selections
    mesh = {"element_size": "0.1 um"}
    if controls is not None:
        mesh["controls"] = controls
    physics = {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": "1.55 um", "mode_count": 1,
               "boundary": {"left": "pec", "right": "pec", "top": "pec", "bottom": "pec"},
               "effective_index_threshold": 1.444}
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"xs": comp}},
            "materials": {"si": {"refractive_index": 3.48}, "oxide": {"refractive_index": 1.444}},
            "physics": {"em1": physics}, "mesh": mesh, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def refused(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    return err.value


def node_count(data):
    return len(run(Document.from_dict(data), verbose=False).node_coordinates)


@pytest.mark.parametrize("select", ["nothing", "core.boundary", {"any": []}])
def test_a_select_that_names_or_selects_nothing_is_refused_at_validation(select):
    err = refused(strip([{"select": select, **GRADING}]))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[0].select")


def test_the_refusal_names_the_component():
    err = refused(strip([{"select": "core.boundary", **GRADING}]))
    assert 'select "core.boundary" selects nothing' in str(err) and "component 'xs'" in str(err)


def test_an_element_size_on_a_boundary_is_refused_at_validation():
    err = refused(strip([{"select": "core.left", "element_size": "0.02 um"}]))
    assert (err.code, err.path) == ("E-CONTRACT", "mesh.controls[0].select")
    assert "boundary selection" in str(err)


def test_the_second_entry_is_named_by_its_index():
    err = refused(strip([{"select": "core", "element_size": "0.02 um"}, {"select": "nothing", **GRADING}]))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", "mesh.controls[1].select")


@pytest.mark.parametrize("control,nodes", [({"select": "core", "element_size": "0.02 um"}, 2_182),
                                           ({"select": "core.left", **GRADING}, 1_690)])
def test_a_select_that_names_something_meshes_as_before(control, nodes):
    data = strip([control])
    Document.from_dict(copy.deepcopy(data)).validate()
    assert node_count(data) == nodes


def test_an_optional_empty_named_selection_still_passes():
    data = strip([{"select": "none", **GRADING}], {"none": {"boundary": "core.boundary", "optional": True}})
    Document.from_dict(copy.deepcopy(data)).validate()
    assert node_count(data) == node_count(strip()) == 1_446


def test_a_control_value_is_still_checked_by_the_reader():
    err = refused(strip([{"select": "core", "element_size": "0 um"}]))
    assert (err.code, err.path) == ("E-DOMAIN", "mesh.controls[0].element_size")
