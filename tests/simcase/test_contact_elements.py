# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-COARSE`` and ``W-CONTACT-PRESSURE`` of ``mechanics.contact2d`` and ``mechanics.contact3d``, and
``elements_to_edge`` of their summaries: too few elements for the force, enough for the force but not for the largest
pressure, enough for both."""
import copy
import json
import math

import numpy as np
import pytest

from galerkin.kernels import patch_elements
from simcase import Document, examples, run
from simcase.cli import main
from test_mechanics_contact3d import plane_block, two_bodies

COARSE, PRESSURE = "W-CONTACT-COARSE", "W-CONTACT-PRESSURE"


def found(result):
    return [d.code for d in result.doc.diagnostics if d.code.startswith("W-CONTACT")]


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def sphere(push, size="1 mm", **more):
    data = copy.deepcopy(examples.EXAMPLES["contact_sphere_on_block"])
    entry = data["physics"]["indent"]
    entry.pop("accept", None)
    entry["contact"]["ball"]["rigid_sphere"]["displacement"] = ["0 mm", "0 mm", f"{-push!r} mm"]
    entry.update(more)
    data["mesh"]["element_size"] = size
    return data


def cylinder(push, size, sliding="small", unit=1.0, poisson=0.3, height=4.0):
    """The cylinder of the example (R 50 mm) on a block, half an element beside a node; ``unit`` in mm."""
    data = copy.deepcopy(examples.EXAMPLES["contact_cylinder_on_block"])
    word = {1.0: "mm", 1000.0: "m", 25.4: "in"}[unit]
    comp = data["geometry"]["components"]["block"]
    comp.update(length_unit=word, domain={"xmin": -8 / unit, "xmax": 8 / unit, "ymin": -height / unit, "ymax": 0.0})
    entry = data["physics"]["indent"]
    ball = entry["contact"]["top"]["rigid_cylinder"]
    ball.update(center=[f"{size / 2 / unit!r} {word}", f"{50 / unit!r} {word}"], radius=f"{50 / unit!r} {word}",
                displacement=[f"0 {word}", f"{-push / unit!r} {word}"])
    if sliding == "large":
        entry.update(sliding="large", load_path={"translation": {"top": [ball.pop("displacement")]}})
    data["mesh"]["element_size"] = f"{size / unit!r} {word}"
    data["materials"]["block"]["poisson_ratio"] = poisson
    return data


def across(result):
    return result.summary()["steps"][-1]["contact"]["top"]["elements_to_edge"]


# ----------------------------------------------------------------------------- the two codes

@pytest.mark.parametrize("size, code", [(0.5, COARSE), (0.25, PRESSURE), (0.125, None)])
def test_a_cylinder_against_hertz(size, code):
    """Half width 0.97 mm. What is not named has a largest pressure within 20 % (registered); where only the pressure is named
    the force is within 5 % of the finest mesh here."""
    result, fine = solved(cylinder(0.02, size)), solved(cylinder(0.02, 0.125))
    assert found(result) == ([] if code is None else [code])
    last, best = (r.summary()["steps"][-1]["contact"]["top"] for r in (result, fine))
    force = abs(last["force_per_depth"]["values"][1])
    assert last["elements_to_edge"] == pytest.approx(0.97 / size, abs=1.0)            # one element
    if code != COARSE:
        assert force == pytest.approx(abs(best["force_per_depth"]["values"][1]), rel=0.05)
    if code is None:
        half = math.sqrt(4.0 * force * 0.05 / (math.pi * 1e9 / 0.91))
        assert last["maximum_contact_pressure"]["value"] == pytest.approx(2.0 * force / (math.pi * half), rel=0.2)


def test_a_sphere_with_enough_elements_for_its_force_only():
    result = solved(sphere(0.02, "0.4 mm"))                                # a contact radius of 1.1 mm
    assert found(result) == [PRESSURE]
    assert 3.0 < result.summary()["contact"]["ball"]["elements_to_edge"] < 6.0


def test_the_example_says_what_not_to_read_from_it():
    result = solved(examples.EXAMPLES["contact_sphere_on_block"])
    assert found(result) == [COARSE] and "largest pressure 1.8 times" in result.doc.diagnostics[-1].acknowledged
    assert result.summary()["contact"]["ball"]["elements_to_edge"] == pytest.approx(2.8, abs=0.05)


@pytest.mark.parametrize("unit", [1.0, 1000.0, 25.4])
@pytest.mark.parametrize("sliding", ["small", "large"])
def test_the_length_unit_changes_nothing(unit, sliding):
    result = solved(cylinder(0.02, 0.25, sliding, unit))
    assert found(result) == [PRESSURE] and across(result) == pytest.approx(4.0, abs=0.01)


def test_full_faces_and_open_pairs_have_no_edge():
    for data, pair in ((plane_block(), None), (two_bodies(0.6), "face"), (two_bodies(0.3), "face")):
        result = solved(data)
        entry, = result.summary()["contact"].values()
        assert not found(result) and entry["elements_to_edge"] is None


# ----------------------------------------------------------------------------- the count and the average

X = np.stack([np.linspace(0.0, 1.0, 21), np.zeros(21)], 1)
EDGES = np.stack([np.arange(20), np.arange(1, 21)], 1)


def of(pressure, active=None):
    pressure = np.asarray(pressure, dtype=float)
    return patch_elements(X, EDGES, np.arange(21), pressure > 0 if active is None else active, pressure, pressure)


def test_the_distance_to_the_edge_counts_elements():
    n = np.arange(21)
    assert of(np.abs(n - 10) <= 3)[:2] == pytest.approx((4.0, 4.0))
    assert of(n < 5)[:2] == pytest.approx((5.0, 5.0))                      # up to a symmetry plane
    assert of(np.ones(21))[:2] == (math.inf, math.inf) and of(np.zeros(21)) is None
    assert of(np.where((np.abs(n - 10) <= 3) & (n != 10), 1.0, 0.0))[0] == pytest.approx(4.0)      # one node drops out


def test_two_patches_are_told_apart():
    pressure = np.zeros(21)
    pressure[2:11], pressure[16] = 1.0, 5.0                                 # nine nodes with most of the force, one with the peak
    carrying, highest, _above, _layers = of(pressure)
    assert carrying == pytest.approx(5.0) and highest == pytest.approx(1.0)


def test_the_average_around_a_node_is_that_of_its_shape_function():
    n = np.arange(21)
    assert of(np.full(21, 3.0))[2] == pytest.approx(0.0, abs=1e-14)
    assert of(1.0 + 0.3 * (-1.0) ** n)[2] == pytest.approx(1.3 / 1.1 - 1.0)
    assert of(n == 10)[2] == pytest.approx(0.5)


# ----------------------------------------------------------------------------- strict and accept

def test_strict_stops_and_accepting_the_pressure_leaves_the_force_code(tmp_path, capsys):
    source = tmp_path / "roller.json"
    for size, code in ((0.25, 0), (0.5, 3)):
        data = cylinder(0.02, size)
        source.write_text(json.dumps(data))
        assert main(["run", str(source), "--strict", "--out", str(tmp_path / f"strict{size}")]) == 3
        assert (PRESSURE if size == 0.25 else COARSE) in capsys.readouterr().err
        data["physics"]["indent"]["accept"] = {PRESSURE: "only the force is used"}
        source.write_text(json.dumps(data))
        assert main(["run", str(source), "--strict", "--out", str(tmp_path / f"accepted{size}")]) == code


# ----------------------------------------------------------------------------- two elastic bodies

def cap_on_block(size_cap, size_block, swap):
    """The engine's bodies, pair and result of a rounded cap (radius 30) pressed on a block, each with its own element size."""
    from galerkin import Mesh, rectangle_mesh
    from galerkin.contact2d import ContactPair2D, ElasticBody2D, solve_frictionless_contact_2d

    def body(size, low, rounded, held, moved):
        unit = rectangle_mesh(8.0, 4.0, round(8 / size), round(4 / size))
        x = unit.nodes + [-4.0, low]
        if rounded:
            x[:, 1] += x[:, 0] ** 2 / 60 * (4 - x[:, 1]) / 4
        ends = np.unique(np.asarray(unit.boundary_edges[held]))
        mesh = Mesh(x, unit.triangles, boundary=unit.boundary, boundary_edges=unit.boundary_edges)
        return ElasticBody2D(mesh, youngs_modulus=1.0, poisson_ratio=0.3,
                             prescribed_displacement={(int(k), c): moved * c for k in ends for c in (0, 1)})
    bodies = [body(size_cap, 0.0, True, "top", -0.06), body(size_block, -4.0, False, "bottom", 0.0)]
    pair = ContactPair2D((1, "top"), (0, "bottom")) if swap else ContactPair2D((0, "bottom"), (1, "top"))
    return bodies, pair, solve_frictionless_contact_2d(bodies, [pair], plane="strain")


@pytest.mark.parametrize("swap", [False, True])
def test_the_summary_counts_the_coarser_of_two_elastic_surfaces(swap):
    from galerkin.contact2d import CoarseContactWarning
    from simcase._contact_checks import elements_to_edge
    with pytest.warns(CoarseContactWarning, match="on the coarser of its two surfaces") as caught:
        bodies, pair, result = cap_on_block(0.5 if swap else 0.1, 0.1 if swap else 0.5, swap)       # the slave is the fine one
    count = elements_to_edge(bodies, pair, result.contact[0], result.displacement)
    assert 1 < count < 3 and any(f"only about {count:.2g} elements" in str(w.message) for w in caught)
    slave_only = patch_elements(bodies[pair.slave[0]].mesh.nodes, bodies[pair.slave[0]].mesh.boundary_edges[pair.slave[1]],
                                result.contact[0].nodes, np.isin(result.contact[0].nodes, result.contact[0].active),
                                result.contact[0].contact_pressure, result.contact[0].contact_pressure)
    assert slave_only[1] == pytest.approx(5 * count, rel=0.05)
