# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``reaction_moment_by_support`` of the 3D solids: the moment of each support's traction about the centre of its faces.

The forces and the moments of the supports hold the loads in balance about any point, on every element, also where two
supports share an edge; a cantilever's wall carries force times arm."""
import copy

import numpy as np
import pytest

from simcase import Document, run
from simcase.mechanics3d import face_centre

BEAM = {
    "openphysics": "0.3", "name": "beam",
    "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 10}, "background": {"material": None},
        "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "bar", "thickness": 10, "material": "steel"}]}]}}},
    "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
    "physics": {"load": {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"},
                         "traction": {"right": ["0 MPa", "0.5 MPa", "-1 MPa"]}}},
    "mesh": {"element_size": "10 mm"},
}


def beam(hexahedra=False, **entry):
    tree = copy.deepcopy(BEAM)
    tree["physics"]["load"].update(entry)
    if hexahedra:
        tree["mesh"]["element_type"] = "hexahedron"
        tree["physics"]["load"]["element_order"] = 2
    return tree


def solved(tree):
    return run(Document.from_dict(tree), verbose=False)


def left_over(result):
    """The moment about the origin that supports and loads leave together, over the size of the loads' own."""
    forces = result.reaction_force_by_support()
    held = sum(moment + np.cross(about, forces[key]) for key, (moment, about) in result.reaction_moment_by_support().items())
    applied = np.cross(np.asarray(result.node_coordinates), np.asarray(result.solid.applied_force))
    return np.abs(held + applied.sum(axis=0)).max() / np.abs(applied).sum()


@pytest.mark.parametrize("hexahedra", [False, True])
def test_a_cantilevers_wall_carries_force_times_arm(hexahedra):
    result = solved(beam(hexahedra))
    entry = result.summary()["reaction_moment_by_support"]["left"]
    assert entry["about"]["values"] == pytest.approx([0, 0.010, 0.005], abs=1e-15) and entry["about"]["unit"] == "m"
    # F = (0, 100, -200) N at (60, 10, 5) mm about the wall's centre: M = -(r x F) = (0, -12, -6) N m
    assert entry["moment"]["unit"] == "N m"
    assert entry["moment"]["values"] == pytest.approx([0, -12, -6], rel=1e-8, abs=1e-7)
    assert left_over(result) < 1e-9


@pytest.mark.parametrize("hexahedra", [False, True])
@pytest.mark.parametrize("supports", [{"left": "fixed", "bottom": "roller"}, {"left": "fixed", "z0": "fixed", "right": "roller"}])
def test_supports_that_share_an_edge_balance_the_loads(supports, hexahedra):
    tree = beam(hexahedra, supports=supports, traction={"z1": ["1 MPa", "0.5 MPa", "-2 MPa"]})
    assert left_over(solved(tree)) < 1e-9


@pytest.mark.parametrize("order", [1, 2])
def test_a_heated_body_between_two_supports_balances_itself(order):
    tree = beam(supports={"left": "fixed", "bottom": "roller"})
    load = tree["physics"]["load"]
    del load["traction"]
    load.update(type="mechanics.thermoelastic3d", stress_free_temperature="300 K", element_order=order,
                prescribed_temperature={"z0": "300 K", "z1": "350 K"})
    tree["materials"]["steel"].update(thermal_conductivity="50 W/(m K)", linear_expansion_coefficient="12e-6 1/K")
    result = solved(tree)
    forces, moments = result.reaction_force_by_support(), result.reaction_moment_by_support()
    parts = [moment + np.cross(about, forces[key]) for key, (moment, about) in moments.items()]
    assert np.abs(parts[0]).max() > 1 and np.abs(sum(parts)).max() < 1e-7 * np.abs(parts[0]).max()


def test_the_moment_does_not_depend_on_where_the_body_is():
    tree = beam()
    here = solved(tree).reaction_moment_by_support()["left"][0]
    domain = tree["geometry"]["components"]["c"]["domain"]
    domain["xmin"], domain["xmax"] = 5000, 5060
    there = solved(tree).reaction_moment_by_support()["left"][0]
    assert there == pytest.approx(here, rel=1e-7, abs=1e-7)


def test_the_centre_is_that_of_the_area():
    points = [[0, 0, 0], [3, 0, 0], [0, 3, 0], [1, 1, 0]]
    faces = [[0, 1, 3], [1, 2, 3], [2, 0, 3], [3, 0, 1]]                 # the last is the first again
    assert face_centre(points, faces) == pytest.approx([1, 1, 0])


def test_links_give_the_force_of_a_pair_of_bolts():
    """Two rigid links 60 mm apart hold 1200 N that acts 10 mm above them: a pair of 200 N by hand."""
    tree = beam(supports={}, traction={"z1": ["1 MPa", "0 MPa", "0 MPa"]})
    held = ["ux", "uy", "uz"]
    tree["physics"]["load"]["connections"] = {"links": {
        "a": {"type": "rigid", "boundaries": ["left"], "position": ["0 mm", "10 mm", "0 mm"], "held": [*held, "rx"]},
        "b": {"type": "rigid", "boundaries": ["right"], "position": ["60 mm", "10 mm", "0 mm"], "held": ["uy", "uz"]}}}
    summary = solved(tree).summary()
    assert summary["reaction_moment_by_support"] == {}
    pull = 60e-3 * 20e-3 * 1e6 * 10e-3 / 60e-3                                # 1200 N along x tips the plate onto b
    links = summary["connections"]["links"]
    assert links["a"]["reaction_force"]["values"][2] == pytest.approx(-pull, rel=1e-6)
    assert links["b"]["reaction_force"]["values"][2] == pytest.approx(pull, rel=1e-6)
