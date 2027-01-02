# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-EDGE-STRESS``: a reserve factor or a stress read beside a side or a corner, where it is worse."""
import copy
import math
import re

import numpy as np
import pytest

from simcase import Document, _edge_stress_check, run
from simcase import mechanics_shell as shells
from simcase.examples import EXAMPLES

CODE = "W-EDGE-STRESS"
SIDES = ("left", "right", "bottom", "top")


def said(document):
    result = run(Document.from_dict(document), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


def number(message):
    return float(re.search(r"(?:about|roughly) (\d(?:[\d.e+-]*\d)?)", message)[1])


def plate(support="clamped", cells=(16, 16), **entry):
    """1 m x 1 m of steel, 10 mm thick, under 1 kPa."""
    return {"openphysics": "0.3", "name": "plate",
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
            "mesh": {"subdivision_count": list(cells)},
            "physics": {"plate": {"type": "mechanics.plate2d", "youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "thickness": "10 mm",
                                  "gauge_pressure": "1 kPa", "supports": dict.fromkeys(SIDES, support), **entry}}}


def laminate(name="plate_laminate_reserve", **entry):
    document = copy.deepcopy(EXAMPLES[name])
    next(iter(document["physics"].values())).update(entry)
    return document


@pytest.mark.parametrize("diagonals", ["uniform", "alternating"])
def test_the_stress_at_a_clamped_side_is_that_of_the_closed_form(diagonals):
    """Timoshenko: the largest moment of a clamped square plate is 0.0513 q a^2, in the middle of its sides."""
    document = plate()
    if diagonals == "alternating":
        document["mesh"]["cell_diagonals"] = diagonals
    exact = 6 * 0.0513 * 1e3 / 0.01**2 * math.sqrt(1 - 0.3 + 0.3**2)
    result, (found,) = said(document)
    read = result.summary()["maximum_von_mises_stress"]["value"]
    assert read < 0.9 * exact and number(found.message) == pytest.approx(exact, rel=0.03)
    assert "At the side" in found.message and found.path == "mesh.subdivision_count" and found.severity == "warning"


@pytest.mark.parametrize("name, read, true", [("plate_laminate_reserve", 1.757, 1.51), ("shell_laminate_cylinder", 10.77, 8.9)])
def test_the_reserve_factor_at_the_side_is_the_one_of_fine_meshes(name, read, true):
    """``true``: several finer meshes, continued to cells of size 0 (docs/packages/simcase/example_accuracy.md)."""
    result, (found,) = said(laminate(name))
    assert result.failure.factor.min() == pytest.approx(read, rel=1e-3)
    assert number(found.message) == pytest.approx(true, rel=0.02) and "lower" in found.message


def test_a_value_inside_the_plate_is_not_told():
    assert said(plate("simply_supported", (24, 24)))[1] == []


def test_a_corner_of_a_clamped_and_a_free_side_is_told_as_one():
    (found,) = said(plate(supports={"left": "clamped"}))[1]
    assert "At the corner of left and" in found.message and "mechanics.elasticity3d" in found.message


def test_the_last_cell_of_a_side_is_a_corner():
    """A skew ply, [-60]s, on three simple supports and a clamped side: in the corner of two sides whose deflection is held the twisting
    moment grows too, and no number there is one to design on."""
    document = laminate(supports={"left": "simply_supported", "right": "clamped", "bottom": "simply_supported", "top": "simply_supported"},
                        membrane_supports={"left": "fixed"}, failure={"criterion": "maximum_stress"})
    del document["physics"]["plate"]["temperature_change"]
    plies = document["materials"]["skin"]["laminate"]["plies"]
    document["materials"]["skin"]["laminate"]["plies"] = [{**plies[0], "thickness": "0.5 mm", "rotation": "-60 deg"}]
    result, (found,) = said(document)
    assert "At the corner of" in found.message and "or worse than that" in found.message and "Design on" not in found.message
    document["mesh"]["subdivision_count"] = [96, 96]
    assert said(document)[0].failure.factor.min() < number(found.message)


def test_a_side_that_governs_names_the_corner_that_may_pass_it():
    (found,) = said(laminate("shell_laminate_cylinder", held=dict.fromkeys(SIDES[1:], ["clamped"])))[1]
    assert "At the side" in found.message and "At the corner of" in found.message and "top the stress can grow" in found.message


def test_a_closed_cylinder_has_two_sides_and_no_corners():
    radius = 0.2
    document = {"openphysics": "0.3", "name": "tube", "geometry": {"length_unit": "m", "depth": None, "domain": {
        "xmin": 0, "xmax": 0.6, "ymin": -math.pi * radius, "ymax": math.pi * radius}}, "mesh": {"subdivision_count": [40, 48]},
        "physics": {"tube": {"type": "mechanics.shell3d", "surface": {"type": "cylinder", "radius": "0.2 m", "closed": True},
                             "youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "thickness": "10 mm", "gauge_pressure": "-1 MPa",
                             "held": {"left": ["clamped"], "right": ["clamped"]}}}}
    result, (found,) = said(document)
    assert re.search("At the side (left|right)", found.message) and "corner" not in found.message
    # a long tube's clamped end, by the theory of shells of revolution
    beta = (3 * (1 - 0.3**2)) ** 0.25 / math.sqrt(radius * 0.01)
    moment = 1e6 / (2 * beta**2)
    axial = 6 * moment / 0.01**2
    exact = axial * math.sqrt(1 - 0.3 + 0.3**2)                # the hoop stress there is Poisson's part of it
    assert result.summary()["maximum_von_mises_stress"]["value"] < 0.93 * exact and number(found.message) == pytest.approx(exact, rel=0.05)


def test_it_solves_nothing_again_and_can_be_accepted(monkeypatch):
    before = []
    kept = shells._engine

    def counted(function):
        before.append(function)
        return kept(function)
    monkeypatch.setattr(shells, "_engine", counted)
    quiet = said(laminate(accept={CODE: "the finer mesh was compared"}))[1]
    count = len(before)
    monkeypatch.setattr(_edge_stress_check, "after_solve", lambda *a: None)
    before.clear()
    assert said(laminate())[1] == [] and len(before) == count
    assert [d.acknowledged for d in quiet] == ["the finer mesh was compared"]


def test_what_is_told_by_others_or_means_nothing_is_left_alone():
    force = plate(point_forces=[{"position": ["0.5 m", "0.5 m"], "force": "-10 kN"}])
    result, found = said(force)
    assert found == [] and "W-POINT-STRESS" in [d.code for d in result.doc.diagnostics]
    assert said(laminate(gauge_pressure="200 Pa", temperature_change="0 K"))[1] == []                # a factor of hundreds
    assert said(laminate(temperature_change="-2000 K"))[1] == []                                     # the temperature alone fails it
    assert said(plate(cells=(2, 2)))[1] == []


@pytest.mark.parametrize("kind", ["uniform", "alternating", "shell", "closed"])
def test_the_triangles_beside_a_side_have_an_edge_along_it(kind):
    document = plate(cells=(5, 4))
    if kind == "alternating":
        document["mesh"]["cell_diagonals"] = kind
    if kind in ("shell", "closed"):
        entry = document["physics"]["plate"]
        entry.update(type="mechanics.shell3d", held=dict.fromkeys(SIDES[:2] if kind == "closed" else SIDES, ["clamped"]),
                     surface={"type": "cylinder", "radius": "1 m"} | ({"closed": True} if kind == "closed" else {}))
        del entry["supports"]
        if kind == "closed":
            document["geometry"]["domain"].update(ymin=-math.pi, ymax=math.pi)
    doc = Document.from_dict(document)
    doc.validate()
    mesh = shells.build_mesh(doc)
    grid = _edge_stress_check._Grid(np.asarray(mesh.triangles), 5, 4, kind != "uniform", SIDES[:2] if kind == "closed" else SIDES, {})
    numbers = np.arange(len(mesh.triangles), dtype=float)
    for side in grid.sides:
        on = {frozenset(edge) for edge in np.asarray(mesh.boundary_edges[side]).tolist()}
        picked = np.take_along_axis(numbers.reshape(4, 5, 2), grid.place[side][:, :, None], axis=2)[:, :, 0]
        first = grid.rows(side, picked)[:, 0].astype(int)
        assert {edge for t in np.asarray(mesh.triangles)[first] for edge in on if edge <= set(t.tolist())} == on


def test_a_dome_over_its_pole_is_read_at_its_rim():
    """At a pole a cell is one triangle, and the pole is no side. The rim's stress is that of two grids, continued to cells of size 0."""
    def dome(cells):
        return {"openphysics": "0.3", "name": "dome", "geometry": {"length_unit": "m", "depth": None, "domain": {
            "xmin": 0, "xmax": 1.2, "ymin": -3.14159265359, "ymax": 3.14159265359}}, "mesh": {"subdivision_count": cells},
            "physics": {"dome": {"type": "mechanics.shell3d", "surface": {"type": "sphere", "radius": "1 m", "closed": True},
                                 "youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "thickness": "40 mm", "gauge_pressure": "1 MPa",
                                 "held": {"right": ["clamped"]}}}}
    result, (found,) = said(dome([16, 24]))
    assert len(result.mesh.triangles) < 2 * 16 * 24 and "At the side right" in found.message
    coarse, fine = (r.summary()["maximum_von_mises_stress"]["value"] for r in (result, said(dome([64, 24]))[0]))
    true = fine + (fine - coarse) / 3                          # the error of what is read falls with the cells
    assert coarse < 0.9 * true and number(found.message) == pytest.approx(true, rel=0.08)
