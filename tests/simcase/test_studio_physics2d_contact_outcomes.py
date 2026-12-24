# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D contact page: the rows of the contact kind's newer refusals and warnings.

Pre-registered (2026-12-23, before the page tests; the kind's thresholds untouched). Each outcome is forced through
``POST /api/physics2d/run`` with a document and checked at the row its path names, in the kind's words:

- O1 a master behind the slave (E-CONTRACT at ``physics.<n>.contact``; the sole pair's row);
- O2 a rigid line placed end-on (E-DOMAIN at ``….contact.<pair>.rigid_line.normal``; the pair's row), also reached
  by an edit of the pair's form;
- O3 a second pair on the same side with the same partner (at ``….contact.<second>.slave``; that pair's row);
- O4 redundant constraints, refused only on the converged sets (at ``physics.<n>.contact``: the sole pair's row, or
  the contact entry's with two pairs), also reached by an edit of the pair's form; a model whose start set alone is
  singular runs;
- O5 W-CONTACT-NO-PAIRED and O6 W-CONTACT-CIRCLE-SIDES on their pair's boundary row and tree row.

A run refusal selects its row and shows the kind's words in that row's form; the page's edits of a pair's point or
normal that the kind refuses are refused there too (the view on a stubbed server answering with the route's error).
"""
from __future__ import annotations

import copy
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from simcase.studio import app  # noqa: E402
from test_studio_physics2d_contact import example, page, route  # noqa: E402

MM = "0 mm"


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def two_blocks(slave="upper_face", master="lower_face") -> dict:
    """A 10 mm x 2.5 mm steel base (bottom held) and a 6 mm x 2.5 mm brass lid 0.5 mm above it, its top pressed
    0.502 mm down; their facing boundaries are lower_face and upper_face (the kind's own test model)."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"bottom": {"x": MM, "y": MM}, "top": {"x": MM, "y": "-0.502 mm"}},
            "contact": {"face": {"slave": slave, "master": master}}}
    return {"openphysics": "0.3", "name": "two blocks",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0.0, "xmax": 10.0, "ymin": 0.0, "ymax": 5.5},
                "background": {"material": "steel"},
                "features": [
                    {"name": "gap", "type": "rect", "x": -1.0, "y": 2.5, "w": 12.0, "h": 0.5, "material": None},
                    {"name": "upper", "type": "rect", "x": 2.0, "y": 3.0, "w": 6.0, "h": 2.5, "material": "brass"},
                    {"name": "air_left", "type": "rect", "x": -1.0, "y": 3.0, "w": 3.0, "h": 3.0, "material": None},
                    {"name": "air_right", "type": "rect", "x": 8.0, "y": 3.0, "w": 3.0, "h": 3.0, "material": None}],
                "finalize": "later_wins",
                "boundary_tags": [{"tag": "lower_face", "select": {"boundary": {"between": ["background", "gap"]}}},
                                  {"tag": "upper_face", "select": {"boundary": {"between": ["upper", "gap"]}}}]}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                          "brass": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.34}},
            "mesh": {"element_size": "0.5 mm"},
            "physics": {"pair": phys}}


def hertz(element_size="0.5 mm") -> dict:
    d = example("contact_cylinder_on_block")
    d["mesh"]["element_size"] = element_size
    return d


def block_on_line(point=(MM, MM), normal=(0, 1)) -> dict:
    """A 10 mm x 4 mm steel block on a rigid line, its top pressed 0.004 mm down and its left side held in x."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"top": {"y": "-0.004 mm"}, "left": {"x": MM}},
            "contact": {"floor": {"slave": "bottom", "rigid_line": {"point": list(point), "normal": list(normal)}}}}
    return {"openphysics": "0.3", "name": "block on a line",
            "geometry": {"version": 1, "components": {"block": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0.0, "xmax": 10.0, "ymin": 0.0, "ymax": 4.0},
                "background": {"material": "steel"}, "features": [], "finalize": "later_wins", "boundary_tags": []}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
            "mesh": {"element_size": "1 mm"}, "physics": {"press": phys}}


def held_on_line(point=(MM, MM)) -> dict:
    """The block on a line held by its sides (left x; right x and y) and pressed by a traction on its top: the
    bottom-right corner, on the slave, is held in its normal."""
    d = block_on_line(point)
    p = d["physics"]["press"]
    p["prescribed_displacement"] = {"left": {"x": MM}, "right": {"x": MM, "y": MM}}
    p["traction"] = {"top": ["0 MPa", "-100 MPa"]}
    return d


def half_disk(sides) -> dict:
    """A steel half disk (radius 4 mm, its flat top pushed 0.05 mm) on a rigid line; the curved slave is the arc,
    drawn from a circle of the given number of sides (the kind's own test model)."""
    phys = {"type": "mechanics.contact2d", "plane": "strain",
            "prescribed_displacement": {"top": {"x": MM, "y": "-0.05 mm"}},
            "contact": {"arc": {"slave": "arc", "rigid_line": {"point": [MM, MM], "normal": [0, 1]}}}}
    return {"openphysics": "0.3", "name": "half disk",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": -4.0, "xmax": 4.0, "ymin": 0.0, "ymax": 4.0},
                "background": {"material": "steel"},
                "features": [{"name": "air", "type": "rect", "x": -5.0, "y": -1.0, "w": 10.0, "h": 6.0, "material": None},
                             {"name": "disk", "type": "circle", "cx": 0.0, "cy": 4.0, "r": 4.0, "material": "steel"}],
                "finalize": "later_wins",
                "boundary_tags": [{"tag": "arc", "select": {"boundary": {"between": ["disk", "air"]}}}]}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
            "mesh": {"element_size": "0.1 mm", "controls": [{"select": "disk", "circle_segment_count": sides}]},
            "physics": {"pair": phys}}


def refused(client, doc):
    status, record, _seconds = route(client, doc)
    assert status["status"] == "failed" and record is None, status
    return status["error"]


def at_row(doc, error, row):
    """The refusal lands on `row`: the row its path names, the tree's mark there only, and the row's form showing the
    kind's words (and no other form)."""
    got = page({"action": "refused", "doc": doc, "refusal": error})
    assert got["row"] == row, got
    assert got["refused"] == [[row, error["detail"]]], got["refused"]
    marked = [key for key, _label, text in got["tree"] if text.endswith(" ⚠")]
    assert marked == [row], got["tree"]


def edited_and_refused(client, before, row, values):
    """A pair form's edit through setRow, then Run on the view (its server answering with the route's own error for
    the edited document): the run's refusal is selected and shown at that form."""
    edited = page({"action": "edit", "doc": before, "ops": [["setRow", row, values]]})
    assert "doc" in edited, edited
    error = refused(client, edited["doc"])
    got = page({"action": "run_refused", "doc": before, "ops": [["setRow", row, values]], "error": error})
    assert got["doc"] == edited["doc"] and got["editRefusal"] is None, got
    assert got["selection"] == row and got["refusal"]["path"] == error["path"], got
    assert got["refused"] == [[row, error["detail"]]], got["refused"]
    return edited["doc"], error


# --------------------------------------------------------------------------- O1

def test_o1_a_master_behind_the_slave_is_refused_at_its_pair_row(client):
    doc = two_blocks(slave="top", master="bottom")        # the lid's top against the base's bottom, 5.5 mm behind it
    e = refused(client, doc)
    assert (e["code"], e["path"]) == ("E-CONTRACT", "physics.pair.contact.face"), e      # the kind names the pair
    assert e["detail"].startswith("physics.pair.contact.face: the contact solve failed: contact pair 'face': the master lies "
                                  "behind the slave (reference gap -0.0055 m"), e
    assert "deeper than half the slave body's thickness 0.0025 m there" in e["detail"]
    assert e["detail"].endswith("a master must face the slave's outward side")
    at_row(doc, e, "contact.face")


# --------------------------------------------------------------------------- O2

def test_o2_a_rigid_line_end_on_is_refused_at_its_pair_row(client):
    doc = hertz()
    doc["physics"]["indent"]["contact"] = {"top": {"slave": "top", "rigid_line": {"point": ["9 mm", MM], "normal": [-1, 0]}}}
    e = refused(client, doc)
    assert (e["code"], e["path"]) == ("E-DOMAIN", "physics.indent.contact.top.rigid_line.normal"), e
    assert e["detail"] == ("physics.indent.contact.top.rigid_line: the line is perpendicular to the slave ('top' has "
                           "no extent along it); a rigid line must face the slave, its normal against the slave's "
                           "outward normal")
    at_row(doc, e, "contact.top")


def test_o2_the_pair_form_turning_the_line_end_on_is_refused_at_that_form(client):
    before = block_on_line()
    status, _record, _ = route(client, before)
    assert status["status"] == "done", status                      # the block on its line runs
    doc, e = edited_and_refused(client, before, "contact.floor", {"Point (x, y)": "12 mm, 0 mm", "Normal (x, y)": "-1, 0"})
    assert doc["physics"]["press"]["contact"]["floor"]["rigid_line"] == {"point": ["12 mm", MM], "normal": [-1, 0]}
    assert (e["code"], e["path"]) == ("E-DOMAIN", "physics.press.contact.floor.rigid_line.normal"), e
    assert "the line is perpendicular to the slave ('bottom' has no extent along it)" in e["detail"]


# --------------------------------------------------------------------------- O3

def _again():
    d = two_blocks()
    d["physics"]["pair"]["contact"]["again"] = {"slave": "upper_face", "master": "lower_face"}
    return d


def _rollers():
    d = hertz()
    d["physics"]["indent"]["contact"]["flat"] = {"slave": "top", "rigid_line": {"point": [MM, "1 mm"], "normal": [0, -1]}}
    return d


@pytest.mark.parametrize("make, path, row, words", [
    (_again, "physics.pair.contact.again.slave", "contact.again",
     "physics.pair.contact.again.slave: 'upper_face' shares edges with the slave of contact pair 'face', with the same "
     "partner; give each contact surface once"),
    (_rollers, "physics.indent.contact.flat.slave", "contact.flat",
     "physics.indent.contact.flat.slave: 'top' shares edges with the slave of contact pair 'top', with the same "
     "partner; give each contact surface once; for two rigid surfaces on one face (two rollers), tag one named piece "
     "of the face for each (geometry boundary_tags) and give each pair its own piece")], ids=["again", "rollers"])
def test_o3_a_second_pair_on_the_same_side_is_refused_at_that_pair(client, make, path, row, words):
    doc = make()
    e = refused(client, doc)
    assert (e["code"], e["path"], e["detail"]) == ("E-CONTRACT", path, words), e
    at_row(doc, e, row)                                   # that pair's row, not the first pair's nor the entry's


# --------------------------------------------------------------------------- O4

def test_o4_a_mirrored_pair_is_redundant_at_the_contact_entry(client):
    from galerkin.contact2d import UNSETTLED_REDUNDANT
    doc = two_blocks()
    doc["physics"]["pair"]["contact"]["mirror"] = {"slave": "lower_face", "master": "upper_face"}
    e = refused(client, doc)
    assert (e["code"], e["path"]) == ("E-CONTRACT", "physics.pair.contact"), e
    assert e["detail"] == (f"physics.pair.contact: the contact solve failed: {UNSETTLED_REDUNDANT} "
                           "(among the pairs 'face', 'mirror')")
    at_row(doc, e, "entry")                               # two pairs, and the path names neither


def test_o4_the_pair_form_holding_a_contact_node_is_refused_on_the_converged_sets(client):
    from galerkin.contact2d import REDUNDANT
    before = held_on_line(point=(MM, "-1 mm"))            # 1 mm below the block: it runs, untouched
    status, _record, _ = route(client, before)
    assert status["status"] == "done", status
    doc, e = edited_and_refused(client, before, "contact.floor", {"Point (x, y)": "0 mm, 0 mm"})
    assert doc == held_on_line()
    assert (e["code"], e["path"]) == ("E-CONTRACT", "physics.press.contact.floor"), e    # the kind names the pair
    assert e["detail"] == f"physics.press.contact.floor: the contact solve failed: {REDUNDANT}"
    assert "an active slave node held in its normal by prescribed displacements" in e["detail"]
    at_row(doc, e, "contact.floor")


def test_o4_a_start_set_singular_only_is_solved(client):
    """The Hertz half model with friction (its symmetry plane held in x): the start set's system is singular, the
    converged one is not, so it runs on the page."""
    doc = example("contact_cylinder_on_block")
    e = doc["physics"]["indent"]
    e["friction_coefficient"] = 0.3
    e["prescribed_displacement"]["left"] = {"x": MM}
    doc["geometry"]["components"]["block"]["domain"]["xmin"] = 0.0
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    top = next(r for r in record["boundary"]["rows"] if r["name"] == "top")
    assert top["fy"] < 0 and top["active"] > 0 and record["warnings"] == []


# --------------------------------------------------------------------------- O5, O6

def _warned_row(record, doc, code, pair):
    """The warning's path names `pair`: its boundary row alone carries "code: message", its tree row is the pair's."""
    (w,) = [w for w in record["warnings"] if w["code"] == code]
    assert w["path"].endswith(f".contact.{pair}"), w
    got = page({"action": "tables", "record": record})
    notes = {row[0]: row[-1] for row in got["boundary"]["rows"]}
    assert got["boundary"]["head"][-1] == "Notes"
    assert notes == {name: (f"{code}: {w['message']}" if name == pair else "") for name in notes}, notes
    assert page({"action": "paths", "doc": doc, "paths": [w["path"]]}) == [f"contact.{pair}"]
    return w


def test_o5_a_pair_that_never_pairs_warns_on_its_row(client):
    doc = two_blocks(master="bottom")                    # the base's bottom faces away from the lid
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    w = _warned_row(record, doc, "W-CONTACT-NO-PAIRED", "face")
    assert w["message"] == ("contact.face: no slave node is paired with the master at any step, so the pair carries "
                            "no force; check that the master faces the slave and overlaps it")
    face = next(r for r in record["boundary"]["rows"] if r["name"] == "face")
    assert face["fy"] == 0 and face["active"] == 0 and face["unpaired"] > 0


@pytest.mark.parametrize("sides, ratio", [(32, "2"), (64, "0.5")])
def test_o6_a_curved_slave_drawn_with_long_facets_warns_on_its_row(client, sides, ratio):
    """32 sides as registered; 64 sides added post hoc: at 32 the facet is twice the contact width, so a fraction
    raised from the kind's 0.25 to 1 still warned there; at 64 it is half the width."""
    doc = half_disk(sides)
    status, record, _ = route(client, doc)
    assert status["status"] == "done", status
    w = _warned_row(record, doc, "W-CONTACT-CIRCLE-SIDES", "arc")
    assert w["message"].startswith("contact.arc: the curved slave is drawn with straight facets up to ")
    assert f" m long, {ratio} of the contact width " in w["message"]
    assert w["message"].endswith("give the circle more sides (mesh.controls circle_segment_count)")


def test_o6_a_curved_slave_with_many_sides_does_not_warn(client):
    status, record, _ = route(client, half_disk(1024))
    assert status["status"] == "done" and record["warnings"] == [], record and record["warnings"]
    assert "Notes" not in page({"action": "tables", "record": record})["boundary"]["head"]


def test_the_outcome_documents_are_valid_before_meshing():
    """Each forcing document passes the reader: every refusal above comes from the run, not the check route."""
    from simcase.studio import physics2d_contact as A
    for doc in (two_blocks(slave="top", master="bottom"), _again(), _rollers(), held_on_line(),
                block_on_line(("12 mm", MM), (-1, 0)), half_disk(32), copy.deepcopy(two_blocks(master="bottom"))):
        A.read(doc)
