# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""flow.compressible2d: the front-face stagnation check (W-STAGNATION-LOW) and a supersonic inflow side that the
flow inside has reached (W-INFLOW-SHOCKED at the end).

The blunt and cone cases are the review's, seen while the checks were tuned: these tests are regression guards of
that tuning, not the judged evidence (which is in the engine page's tables). Each check has an injection that turns
it off, and the guard fails under it."""
import copy
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

import galerkin.compressible_flow as cf
from simcase import Document, run

ROOT = Path(__file__).resolve().parents[2]
CONE = json.loads((ROOT / "examples/simcase/compressible_cone_taylor_maccoll.json").read_text(encoding="utf-8"))
G, R, P0, RHO = 1.4, 287.05, 1e5, 1.1612
C0 = math.sqrt(G * P0 / RHO)


def state(mach, key="velocity"):
    return {"mass_density": f"{RHO} kg/m^3", key: ["0 m/s", f"{mach * C0:.8g} m/s"], "pressure": "100000 Pa"}


def document(width, height, polygon, entry, element_mm):
    d = copy.deepcopy(CONE)
    c = d["geometry"]["components"]["cone"]
    c["domain"] = {"xmin": 0, "xmax": width, "ymin": 0, "ymax": height}
    c["features"] = [{"name": "v", "type": "polygon", "material": None, "points": [list(map(float, q)) for q in polygon]}]
    e = d["physics"]["gas"]
    for k in ("supersonic_inflow", "supersonic_outflow", "slip_wall"):
        e.pop(k, None)
    e.update(entry)
    d["mesh"]["element_size"] = f"{element_mm:g} mm"
    return d


def blunt(element_mm, mach=3.0):
    """A flat-faced cylinder of radius 0.1 m facing a Mach ``mach`` stream, its face at z = 0.4 (the review's)."""
    entry = {"initial": state(mach), "supersonic_inflow": {"bottom": state(mach, "prescribed_velocity")},
             "supersonic_outflow": ["top", "right"], "slip_wall": ["outer"],
             "end_time": f"{14 * 0.6 / ((mach + 1) * C0):.6g} s"}
    return document(0.5, 0.6, [(0, 0.4), (0.1, 0.4), (0.1, 0.6), (0, 0.6)], entry, element_mm)


def cone_with_side(side_kind, mach=2.0, degrees=20.0, side=0.45, element_mm=70):
    """A cone in a domain whose side at r = ``side`` is a supersonic inflow (or outflow): the review's case B."""
    y, t = 1.6, math.tan(math.radians(degrees))
    entry = {"initial": state(mach), "supersonic_inflow": {"bottom": state(mach, "prescribed_velocity")},
             "supersonic_outflow": ["top"], "slip_wall": ["outer"], "end_time": f"{10.5 * y / ((mach + 1) * C0):.6g} s"}
    if side_kind == "supersonic_inflow":
        entry["supersonic_inflow"]["right"] = state(mach, "prescribed_velocity")
    else:
        entry["supersonic_outflow"].append("right")
    return document(side, y, [(0, 0.2), ((y - 0.2) * t, y), (0, y)], entry, element_mm)


def reviewer_body(polygon_of, mach, rb, element_mm):
    """The review's frame: a body of radius rb whose nose is at z0 = 0.3 + 0.3 rb on the axis of an X = 4.5 rb + 0.05 by
    Y = 0.3 + 3 rb domain, marched for 16 transits of Y."""
    x, y, z0 = 4.5 * rb + 0.05, 0.3 + 3 * rb, 0.3 + 0.3 * rb
    entry = {"initial": state(mach), "supersonic_inflow": {"bottom": state(mach, "prescribed_velocity")},
             "supersonic_outflow": ["top", "right"], "slip_wall": ["outer"],
             "end_time": f"{16 * y / ((mach + 1) * C0):.6g} s"}
    return document(x, y, polygon_of(rb, z0, y), entry, element_mm)


def tilted_nose(rb, z0, y, degrees=20.0):
    """A nose face 20 degrees from square: the wall meets the stream at 70 degrees, blunter than the cone's limit."""
    return [(0, z0), (rb, z0 + rb * math.tan(math.radians(degrees))), (rb, y), (0, y)]


def bevelled(rb, z0, y):
    """A flat face out to half the radius, then a bevel (the review's)."""
    return [(0, z0), (0.5 * rb, z0), (rb, z0 + 0.6 * rb), (rb, y), (0, y)]


NOSE = reviewer_body(tilted_nose, 2.8, 0.09, 45)                # -31 % at the nose, warned
BEVEL = reviewer_body(bevelled, 2.2261678830472245, 0.12197598167314024, 48.49925123499815)   # +6.1 %: unresolved


def notes(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


def face_error(result, mach=3.0):
    x = np.asarray(result.solved.cell_centroids)
    p = np.asarray(result.solved.pressure[-1])
    k = int(np.argmin(np.hypot(x[:, 0], x[:, 1] - 0.4) + 10 * (x[:, 1] > 0.4)))
    pitot = ((2.4 * mach * mach / 2) ** 3.5) * ((2.8 * mach * mach - 0.4) / 2.4) ** -2.5
    return float(p[k] / P0 / pitot - 1)


@pytest.fixture(scope="module")
def nose_run():
    return run(Document.from_dict(copy.deepcopy(NOSE)), verbose=False)


@pytest.fixture(scope="module")
def bevel_run():
    return run(Document.from_dict(copy.deepcopy(BEVEL)), verbose=False)


@pytest.fixture(scope="module")
def side_run():
    return run(Document.from_dict(cone_with_side("supersonic_inflow")), verbose=False)


def test_a_tilted_nose_whose_stagnation_pressure_is_off_the_pitot_value_is_warned(nose_run):
    """A nose 20 degrees from square, blunter than the cone's attached-shock limit at Mach 2.8: its cell at the axis is
    judged against the pitot pressure (A7's first rule)."""
    status, worst, cells, ratios, kinds, extra = nose_run.solved.front_stagnation_by_tag["outer"]
    assert status == "judged" and worst < -0.08 and all("nose on the axis" in k for k in kinds)
    found = notes(nose_run, "W-STAGNATION-LOW")
    assert len(found) == 1 and "% below the exact value" in found[0].message and "nose on the axis" in found[0].message
    assert "do not use this pressure" in found[0].message and "may not reach a steady state" in found[0].message


def test_the_nose_is_judged_because_of_the_attached_shock_limit(monkeypatch):
    monkeypatch.setitem(cf.INJECT, "no_nose_limit", True)
    r = run(Document.from_dict(copy.deepcopy(NOSE)), verbose=False)
    assert r.solved.front_stagnation_by_tag == {} and not notes(r, "W-STAGNATION-LOW")


def test_a_wall_in_scope_that_could_not_be_checked_is_warned_with_a_size_to_try(bevel_run):
    """The review's bevelled face at 2.5 cells per radius (+6.1 %): its shock is not resolved, so the check cannot
    be made, and the words say so instead of staying silent (A7's second rule)."""
    status, worst, _cells, _ratios, _kinds, extra = bevel_run.solved.front_stagnation_by_tag["outer"]
    assert status.startswith("not judged") and worst is None and extra["unresolved"] is True
    found = notes(bevel_run, "W-STAGNATION-LOW")
    assert len(found) == 1 and "could not be checked on this mesh" in found[0].message
    assert re.search(r"try an element size of at most [0-9.e+-]+ m", found[0].message)


def test_the_could_not_be_checked_words_come_from_the_record(bevel_run, monkeypatch):
    """The planted fault: the words turned off, the same solve is silent (the kind's notes are run again on it)."""
    import simcase.compressible_flow2d as kind
    monkeypatch.setitem(cf.INJECT, "no_unresolved_words", True)
    doc = Document.from_dict(copy.deepcopy(BEVEL))
    doc.validate()
    name, p, path = kind.common.entry(doc)
    kind._front_stagnation_notes(doc, p, path, bevel_run.solved)
    assert not [d for d in doc.diagnostics if d.code == "W-STAGNATION-LOW"]


@pytest.mark.slow
def test_a_blunt_face_whose_stagnation_pressure_is_off_the_pitot_value_is_warned():
    r = run(Document.from_dict(blunt(40)), verbose=False)
    assert face_error(r) < -0.05                                  # the review's -18 %: a bubble in front of the face
    status, worst, cells, ratios, kinds, _extra = r.solved.front_stagnation_by_tag["outer"]
    assert status == "judged" and worst < -0.05 and len(cells) == len(ratios) == len(kinds) >= 2
    assert any("corner of the axis" in k for k in kinds)        # the cells at the axis corner are judged too
    found = notes(r, "W-STAGNATION-LOW")
    assert len(found) == 1 and found[0].path == "physics.gas.slip_wall[0]"
    assert "% below the exact value" in found[0].message


@pytest.mark.slow
def test_the_stagnation_warning_comes_from_the_engine_record(monkeypatch):
    monkeypatch.setitem(cf.INJECT, "no_front_stagnation", True)
    r = run(Document.from_dict(copy.deepcopy(NOSE)), verbose=False)   # the document of the tilted-nose test
    assert r.solved.front_stagnation_by_tag == {} and not notes(r, "W-STAGNATION-LOW")


@pytest.mark.slow
def test_a_blunt_face_within_the_tolerance_of_the_pitot_value_is_quiet():
    r = run(Document.from_dict(blunt(24)), verbose=False)
    assert abs(face_error(r)) < 0.01
    status, _worst, _cells, ratios, kinds, _extra = r.solved.front_stagnation_by_tag["outer"]
    assert status == "judged"
    assert all(abs(q - 1) <= (0.05 if "corner" in k else 0.03) for q, k in zip(ratios, kinds))
    assert not notes(r, "W-STAGNATION-LOW")


@pytest.mark.slow
def test_a_face_shadowed_by_a_body_upstream_is_left_out_and_the_body_is_judged():
    """A disc of radius 0.04 m ahead of the face (A6's first shadowed body): the face behind it is not judged, by
    geometry; the disc's own face is, and any warning names a cell of the disc's face."""
    d = blunt(18, mach=3.2)
    d["geometry"]["components"]["cone"]["features"].append(
        {"name": "w", "type": "polygon", "material": None, "points": [[0.0, 0.22], [0.04, 0.22], [0.04, 0.24], [0.0, 0.24]]})
    r = run(Document.from_dict(d), verbose=False)
    status, _worst, cells, _ratios, _kinds, _extra = r.solved.front_stagnation_by_tag["outer"]
    assert status == "judged (1 shadowed face(s) left out)"
    x = np.asarray(r.solved.cell_centroids)
    assert all(x[c, 1] < 0.3 for c in cells)                      # the disc's face, not the face behind it


def test_a_supersonic_inflow_side_reached_by_the_shock_is_warned_with_its_place(side_run):
    r = side_run
    k, edges, first, worst = r.solved.disturbed_inflow_by_tag["right"]
    assert k > 0 and first is not None and worst > 1.2
    found = [d for d in notes(r, "W-INFLOW-SHOCKED") if "differs from the prescribed one" in d.message]
    assert len(found) == 1 and found[0].path.endswith("supersonic_inflow.right")
    assert r.summary()["steady_state"]["inflow_shocked"] is True
    assert r.solved.disturbed_inflow_by_tag["bottom"][0] == 0
    assert r.solved.front_stagnation_by_tag == {}                # an attached cone: no wall in the stagnation scope


def test_the_side_warning_comes_from_the_engine_record(monkeypatch):
    monkeypatch.setitem(cf.INJECT, "no_disturbed_inflow", True)
    r = run(Document.from_dict(cone_with_side("supersonic_inflow")), verbose=False)
    assert r.solved.disturbed_inflow_by_tag == {}
    assert not [d for d in notes(r, "W-INFLOW-SHOCKED") if "differs from the prescribed one" in d.message]


@pytest.mark.slow
def test_a_nozzle_that_stops_after_gas_entered_its_outlet_names_the_outlet_and_not_the_courant_number():
    """The review's case C: the example nozzle with a subsonic outflow at 3 bar (a shock in the diverging part) stops,
    and the words name the backflow at the outlet, not a smaller Courant number or a finer mesh, which do not help."""
    from simcase.diagnostics import DocumentError
    d = json.loads((ROOT / "examples/simcase/compressible_conical_nozzle.json").read_text(encoding="utf-8"))
    e = d["physics"]["gas"]
    e["initial"].update(pressure="300000 Pa", mass_density=f"{3e5 / (R * 300):.6g} kg/m^3")
    e.pop("supersonic_outflow")
    e["subsonic_outflow"] = {"top": {"pressure": "300000 Pa"}}
    e["end_time"] = "0.03 s"
    d["mesh"]["element_size"] = "30 mm"
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(d), verbose=False)
    words = str(caught.value)
    assert "E-SOLVE-STOPPED" in words and "SubsonicOutflow 'top'" in words
    assert "Courant" not in words and "finer mesh" not in words
