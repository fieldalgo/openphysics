# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-RESOLUTION`` of ``mechanics.contact2d`` and ``mechanics.contact3d``: contacts that the elements miss or barely
resolve are named, resolved ones and full faces are not."""
import copy
import json
import math
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, _contact_checks as checks, examples, run
from simcase.cli import main
from test_mechanics_contact3d import plane_block, two_bodies

CODE = checks.WARNING


def found(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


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


# ----------------------------------------------------------------------------- a contact that is missed

@pytest.mark.parametrize("push, says", [(0.0025, True), (0.0001, True), (0.0, False), (-0.01, False)])
def test_a_sphere_smaller_in_contact_than_an_element(push, says):
    result = solved(sphere(push))
    assert np.linalg.norm(result.contact[0].contact_force) == 0.0
    assert bool(found(result)) is says
    if says:
        warning, = found(result)
        assert warning.path == "physics.indent.contact.ball" and "carries no force" in warning.message
        assert f"overlap by {push * 1e-3:.3g} m" in warning.message


@pytest.mark.parametrize("sliding", ["small", "large"])
def test_a_cylinder_smaller_in_contact_than_an_element(sliding):
    result = solved(cylinder(0.002, 1.0, sliding))
    warning, = found(result)
    assert "overlap by 2e-06 m" in warning.message and not np.any(result.fields["contact_pressure"])


def test_a_missed_load_step_is_named():
    result = solved(sphere(0.02, friction_coefficient=0.2, load_factors=[0.1, 1.0]))
    assert np.linalg.norm(result.engine.steps[0].contact[0].contact_force) == 0.0
    assert np.linalg.norm(result.engine.steps[1].contact[0].contact_force) > 0.0
    warning, = found(result)
    assert "carries no force" in warning.message


def test_two_bodies_apart_or_pressed_together_are_not_named():
    assert not found(solved(two_bodies(0.3)))                              # the 0.5 mm gap stays open
    assert not found(solved(two_bodies(0.6)))                              # the whole face is in contact


# ----------------------------------------------------------------------------- a contact of few elements

def test_the_example_names_its_three_elements_and_accepts_them():
    result = solved(examples.EXAMPLES["contact_sphere_on_block"])
    warning, = found(result)
    assert "only about 2.8 elements" in warning.message and warning.acknowledged


@pytest.mark.parametrize("size, says", [(0.5, True), (0.25, True), (0.125, False)])
def test_a_cylinder_against_hertz(size, says):
    """Half width 0.97 mm. What is not named has a force within 5 % and a largest pressure within 20 % (registered)."""
    result = solved(cylinder(0.02, size))
    assert bool(found(result)) is says
    if not says:
        last = result.summary()["steps"][-1]["contact"]["top"]
        force = abs(last["force_per_depth"]["values"][1])
        half = math.sqrt(4.0 * force * 0.05 / (math.pi * 1e9 / 0.91))
        assert last["maximum_contact_pressure"]["value"] == pytest.approx(2.0 * force / (math.pi * half), rel=0.2)


@pytest.mark.parametrize("unit", [1.0, 1000.0, 25.4])
def test_the_length_unit_changes_nothing(unit):
    few, = found(solved(cylinder(0.02, 0.5, unit=unit)))
    assert "only about 2 elements" in few.message
    assert "carries no force" in found(solved(cylinder(0.002, 1.0, unit=unit)))[0].message


def test_full_faces_have_no_edge():
    assert not found(solved(plane_block()))


# ----------------------------------------------------------------------------- pressures that alternate

def _line(n):
    x = np.stack([np.linspace(1.0, 0.0, n + 1), np.zeros(n + 1)], 1)
    nodes = np.vstack((x, [[0.5, -1.0]]))
    edges = np.stack([np.arange(n), np.arange(1, n + 1)], 1)
    triangles = np.column_stack((edges, np.full(n, n + 1)))
    return SimpleNamespace(mesh=SimpleNamespace(nodes=nodes, boundary_edges={"s": edges}, triangles=triangles))


def test_the_average_around_a_node_is_that_of_its_shape_function():
    body, nodes = _line(20), np.arange(21)
    assert checks.above_average(body, "s", nodes, np.full(21, 3.0)) == pytest.approx(0.0, abs=1e-14)
    spike = np.zeros(21)
    spike[10] = 1.0
    assert checks.above_average(body, "s", nodes, spike) == pytest.approx(0.5)              # (2/3 h) / h
    alternating = 1.0 + 0.3 * (-1.0) ** nodes
    assert checks.above_average(body, "s", nodes, alternating) == pytest.approx(1.3 / 1.1 - 1.0)


def test_the_distance_to_the_edge_counts_elements():
    body, nodes = _line(20), np.arange(21)
    assert checks.elements_to_edge(body, "s", nodes, np.abs(nodes - 10) <= 3) == pytest.approx(4.0)
    assert checks.elements_to_edge(body, "s", nodes, nodes < 5) == pytest.approx(5.0)       # up to a symmetry line
    assert checks.elements_to_edge(body, "s", nodes, np.ones(21, bool)) == math.inf
    assert checks.elements_to_edge(body, "s", nodes, np.zeros(21, bool)) == 0.0


# ----------------------------------------------------------------------------- strict and accept

def test_strict_stops_and_accept_lets_through(tmp_path, capsys):
    data, source = sphere(0.0025), tmp_path / "ball.json"
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--out", str(tmp_path / "plain")]) == 0
    assert CODE in capsys.readouterr().out
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "strict")]) == 3
    data["physics"]["indent"]["accept"] = {CODE: "looked at"}
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "accepted")]) == 0
