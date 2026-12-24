# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SMALL-STRAIN`` of ``mechanics.elasticity3d`` documents with links, springs and bolts: a bar 30 times as long as thick
against the beam-column, whose bending stiffness is taken from the linear deflection so that only the theories differ."""
import json
import math
import re

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, _small_strain, run  # noqa: E402

LENGTH, THICK, YOUNG = 0.06, 0.002, 100e9
HELD = ["ux", "uy", "uz", "rx", "ry", "rz"]


def box(name, a, b):
    return {"name": name, "type": "box", "material": "steel", "xmin": a, "xmax": b, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2}


def bar(features=None, **entry):
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features or [box("bar", 0, 60)],
        "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2}}}},
        "materials": {"steel": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.0}},
        "physics": {"load": {"type": "mechanics.elasticity3d", "supports": {}, **entry}}, "mesh": {"element_size": "1 mm"}}


def wall(face, x, held=HELD):
    return {"type": "rigid", "boundaries": [face], "position": [f"{x} mm", "4 mm", "-1 mm"], "held": list(held)}


def body(thicknesses):
    """A body force that bends the bar with clamped ends by about this much."""
    q = 384*YOUNG*THICK**4/12*thicknesses*THICK/LENGTH**4
    return ["0 N/m^3", "0 N/m^3", f"{q/THICK**2:.12g} N/m^3"]


def solved(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d.message for d in result.doc.diagnostics if d.code == "W-SMALL-STRAIN"]


def told(message):
    return float(re.search(r"theory is about ([0-9.]+) times this one", message)[1])


def test_ends_held_by_links_are_as_ends_held_by_supports():
    linked, (one,) = solved(bar(body_force_density=body(1.5), connections={"links": {"a": wall("x0", 0), "b": wall("x1", 60)}}))
    plain, (two,) = solved(bar(body_force_density=body(1.5), supports={"x0": "fixed", "x1": "fixed"}))
    assert np.abs(linked.solid.displacement - plain.solid.displacement).max() < 1e-9*np.abs(plain.solid.displacement).max()
    assert told(one) == told(two) < 0.85
    assert "large_deflection_check" in linked.timings and "second linear solve" in "\n".join(linked.log)


def test_a_soft_spring_lets_the_end_move_in():
    def spring(stiffness):
        links = {"a": wall("x0", 0), "b": wall("x1", 60, HELD[1:])}
        return bar(body_force_density=body(1.5), connections={"links": links, "springs": {"s": {
            "between": ["b", "ground"], "translational_spring_stiffness": [f"{stiffness*YOUNG*THICK**2/LENGTH:.12g} N/m", "0 N/m", "0 N/m"]}}})
    assert not solved(spring(0.01))[1]
    assert told(solved(spring(100.0))[1][0]) < 0.85


@pytest.mark.parametrize("push, link", [(True, "rigid"), (False, "rigid"), (True, "distributing")])
def test_a_force_beside_the_axis(push, link):
    """A cantilever pushed or pulled at an offset e of its end: e (sec kL - 1) or e (1 - sech kL) against e (kL)^2/2."""
    stiffness, e = YOUNG*THICK**4/12, 0.002
    force = 0.6*stiffness/LENGTH**2
    data = bar(supports={"x0": "fixed"}, connections={"links": {"tip": {
        "type": link, "boundaries": ["x1"], "position": ["60 mm", "1 mm", "3 mm"], "force": [f"{(-1 if push else 1)*force:.12g} N", "0 N", "0 N"]}}})
    result, (message,) = solved(data)
    tip = abs(result.summary()["connections"]["links"]["tip"]["displacement"]["values"][2])
    k = math.sqrt(2*tip/e)
    true = (1/math.cos(k) - 1 if push else 1 - 1/math.cosh(k))/(k*k/2)
    # a thrust is over-estimated the more the nearer the buckling load is, as without links
    low, high = (0.0, 0.13) if push else (-0.03, 0.03)
    assert abs(true - 1) > 0.12 and low < told(message) - true < high


def test_a_link_that_only_turns_is_not_a_stretch():
    """Pure bending to 0.2 rad: the large-deformation deflection differs by 0.3 %."""
    moment = 0.2*YOUNG*THICK**4/12/LENGTH
    data = bar(supports={"x0": "fixed"}, connections={"links": {"tip": {
        "type": "rigid", "boundaries": ["x1"], "position": ["60 mm", "1 mm", "1 mm"], "moment": ["0 N m", f"{moment:.12g} N m", "0 N m"]}}})
    result, found = solved(data)
    assert abs(result.summary()["connections"]["links"]["tip"]["rotation"]["values"][1]) > 0.12 and not found


def bolted(newton, thicknesses):
    links = {"a": wall("low.x0", 0), "b": wall("high.x1", 60)}
    return bar([box("low", 0, 30), box("high", 30, 60)], body_force_density=body(thicknesses), connections={"links": links},
               bolts={"m": {"between": ["low", "high"], "axial_force": f"{newton} N"}})


def test_a_tightened_bolt_stiffens_its_bar():
    """The bolt's tension holds the bar straight under loads that bend it by a tenth of its thickness; linear theory leaves that out."""
    assert not solved(bolted(0, 0.1))[1]
    result, (message,) = solved(bolted(700, 0.1))
    assert told(message) < 0.8 and "the loads add to the tightened body" in message
    # the same state from its adjustment
    adjustment = result.tightened.pretension_sections["m"].adjustment
    data = bolted(700, 0.1)
    data["physics"]["load"]["bolts"]["m"] = {"between": ["low", "high"], "adjustment": f"{adjustment:.15g} m"}
    assert told(solved(data)[1][0]) == told(message)


@pytest.mark.parametrize("adjusted", [False, True])
def test_a_bolt_that_pushes_the_bar_beside_it(adjusted):
    """Two bars tied at their ends, one tightened: the other takes the same force in compression. Added with their signs the two
    parts cancel, and the check said nothing. The pushed bar bends 1/(1 - N/N_cr) times as far, nearly."""
    def beside(name, a, b, y):
        return {**box(name, a, b), "ymin": y, "ymax": y + 2}
    force = 0.5*4*math.pi**2*YOUNG*THICK**4/12/LENGTH**2
    links = {"a": {**wall("low.x0", 0), "boundaries": ["low.x0", "other.x0"]},
             "b": {**wall("high.x1", 60, HELD[1:]), "boundaries": ["high.x1", "other.x1"]}}
    data = bar([beside("low", 0, 30, 0), beside("high", 30, 60, 0), beside("other", 0, 60, 6)], body_force_density=body(0.05),
               connections={"links": links}, bolts={"m": {"between": ["low", "high"], "axial_force": f"{force:.12g} N"}})
    data["geometry"]["components"]["c"]["domain"]["ymax"] = 8
    result, (message,) = solved(data)
    if adjusted:
        data["physics"]["load"]["bolts"]["m"] = {"between": ["low", "high"],
                                                 "adjustment": f"{result.tightened.pretension_sections['m'].adjustment:.15g} m"}
        _, (message,) = solved(data)
    # linear tetrahedra are too stiff in bending: the critical force of this mesh follows from its own deflection
    bent = np.abs(result.solid.displacement - result.tightened.displacement)[:, 2].max()
    share = 0.5*bent/(0.05*THICK)
    assert told(message) == pytest.approx(1/(1 - share), rel=0.06) and "the loads add to the tightened body" in message


def test_an_adjustment_that_stresses_nothing():
    """The shank hangs free on one side: shortening it moves it and strains nothing, and the check must not refuse the run."""
    data = bar([box("low", 0, 30), box("high", 30, 60)], supports={"x0": "fixed"},
               traction={"high.x1": ["1 MPa", "0 MPa", "0 MPa"]}, bolts={"m": {"between": ["low", "high"], "adjustment": "0.01 mm"}})
    result, found = solved(data)
    assert result.solid.pretension_sections["m"].axial_force == pytest.approx(1e6*THICK**2) and not found


def test_a_check_that_is_not_made_is_said(monkeypatch):
    import galerkin._connected_large_deflection as module
    monkeypatch.setattr(module, "UNKNOWNS", 10)
    data = bar(body_force_density=body(1.5), connections={"links": {"a": wall("x0", 0), "b": wall("x1", 60)}})
    _, (message,) = solved(data)
    assert "it was not checked" in message and "was skipped" in message
    data["physics"]["load"]["accept"] = {_small_strain.CODE: json.dumps("a first look")}
    result, _ = solved(data)
    assert [d.acknowledged for d in result.doc.diagnostics if d.code == _small_strain.CODE] == ['"a first look"']
