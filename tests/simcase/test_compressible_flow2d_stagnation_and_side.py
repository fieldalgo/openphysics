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


def cone_with_side(side_kind, mach=2.0, degrees=20.0, side=0.45, element_mm=45):
    """A cone in a domain whose side at r = ``side`` is a supersonic inflow (or outflow): the review's case B."""
    y, t = 1.6, math.tan(math.radians(degrees))
    entry = {"initial": state(mach), "supersonic_inflow": {"bottom": state(mach, "prescribed_velocity")},
             "supersonic_outflow": ["top"], "slip_wall": ["outer"], "end_time": f"{10.5 * y / ((mach + 1) * C0):.6g} s"}
    if side_kind == "supersonic_inflow":
        entry["supersonic_inflow"]["right"] = state(mach, "prescribed_velocity")
    else:
        entry["supersonic_outflow"].append("right")
    return document(side, y, [(0, 0.2), ((y - 0.2) * t, y), (0, y)], entry, element_mm)


def notes(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


def face_error(result, mach=3.0):
    x = np.asarray(result.solved.cell_centroids)
    p = np.asarray(result.solved.pressure[-1])
    k = int(np.argmin(np.hypot(x[:, 0], x[:, 1] - 0.4) + 10 * (x[:, 1] > 0.4)))
    pitot = ((2.4 * mach * mach / 2) ** 3.5) * ((2.8 * mach * mach - 0.4) / 2.4) ** -2.5
    return float(p[k] / P0 / pitot - 1)


def test_a_blunt_face_held_in_the_wrong_steady_state_is_warned_with_an_element_size():
    r = run(Document.from_dict(blunt(30)), verbose=False)
    assert face_error(r) < -0.05                                  # the review's -16 %: the wrong steady state
    found = notes(r, "W-STAGNATION-LOW")
    assert len(found) == 1 and found[0].path == "physics.gas.slip_wall[0]"
    fraction, cells, standoff, face = r.solved.front_stagnation_by_tag["outer"]
    assert 0.02 < face < 0.045                                  # the face's own elements, near the 30 mm asked
    assert fraction < 0.95 and len(cells) >= 1 and 0.04 < standoff < 0.08
    size = float(re.search(r"element_size at most ([0-9.e+-]+) m", found[0].message).group(1))
    assert size == pytest.approx(min(0.015, standoff / 5), rel=1e-2)
    assert "two steady states" in found[0].message and "not always" in found[0].message


def test_the_stagnation_warning_comes_from_the_engine_record(monkeypatch):
    monkeypatch.setitem(cf.INJECT, "no_front_stagnation", True)
    r = run(Document.from_dict(blunt(30)), verbose=False)
    assert r.solved.front_stagnation_by_tag == {} and not notes(r, "W-STAGNATION-LOW")


def test_a_blunt_face_in_the_right_state_with_a_thin_layer_gets_the_layer_words_only():
    """At 24 mm the face holds the right state (no bubble), but its shock layer is about 2.4 elements thick: the
    second branch warns of the layer, not of a false steady state (a warning on a right run that A4 counts)."""
    r = run(Document.from_dict(blunt(24)), verbose=False)
    assert abs(face_error(r)) < 0.01
    fraction, _cells, standoff, face = r.solved.front_stagnation_by_tag["outer"]
    assert fraction >= 0.95 and standoff < 4 * face
    found = notes(r, "W-STAGNATION-LOW")
    assert len(found) == 1 and "shock layer" in found[0].message and "false steady state" not in found[0].message
    assert f"at most {standoff / 5:.3g} m" in found[0].message


def test_a_supersonic_inflow_side_reached_by_the_shock_is_warned_with_its_place():
    r = run(Document.from_dict(cone_with_side("supersonic_inflow")), verbose=False)
    k, edges, first, worst = r.solved.disturbed_inflow_by_tag["right"]
    assert k > 0 and first is not None and worst > 1.2
    found = [d for d in notes(r, "W-INFLOW-SHOCKED") if "differs from the prescribed one" in d.message]
    assert len(found) == 1 and found[0].path.endswith("supersonic_inflow.right")
    assert r.summary()["steady_state"]["inflow_shocked"] is True
    assert r.solved.disturbed_inflow_by_tag["bottom"][0] == 0


def test_the_side_warning_comes_from_the_engine_record(monkeypatch):
    monkeypatch.setitem(cf.INJECT, "no_disturbed_inflow", True)
    r = run(Document.from_dict(cone_with_side("supersonic_inflow")), verbose=False)
    assert r.solved.disturbed_inflow_by_tag == {}
    assert not [d for d in notes(r, "W-INFLOW-SHOCKED") if "differs from the prescribed one" in d.message]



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
