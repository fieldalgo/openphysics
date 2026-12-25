# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-POINT-STRESS``: the largest stress of a plate or shell at a point force."""
import re

import pytest

from simcase import Document, run
from simcase.mechanics_mesh_check import areas

SIDES = ("left", "right", "bottom", "top")


def solve(cells, kind="plate2d", pressure=None, force="1 N", layers=None):
    entry = {"type": f"mechanics.{kind}", "point_forces": [{"position": ["0.5 m", "0.5 m"], "force": force}]}
    entry |= {"supports": dict.fromkeys(SIDES, "simply_supported")} if kind == "plate2d" else {
        "surface": {"type": "plane"}, "held": dict.fromkeys(SIDES, ["ux", "uy", "uz"])}
    if kind == "shell3d":
        entry["point_forces"][0].update(position=["0.5 m", "0.5 m", "0 m"], force=["0 N", "0 N", force])
    entry |= {"youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "thickness": "10 mm"}
    if pressure:
        entry["gauge_pressure"] = pressure
    return run(Document.from_dict({
        "openphysics": "0.3", "name": "p", "materials": {}, "mesh": {"subdivision_count": [cells, cells], **(
            {"cell_diagonals": "alternating"} if kind == "plate2d" else {})}, "physics": {"p": entry},
        "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}}}), verbose=False)


def said(result):
    return [d.message for d in result.doc.diagnostics if d.code == "W-POINT-STRESS"]


@pytest.mark.parametrize("kind", ["plate2d", "shell3d"])
def test_every_halving_adds_the_step_that_is_named(kind):
    results = [solve(n, kind) for n in (16, 32)]
    (message,) = said(results[1])
    step = float(re.search(r"adds about ([0-9.e+-]+) Pa", message)[1])
    assert message.startswith("the largest stress is at a point force") and "no strength" in message
    assert results[1].von_mises() - results[0].von_mises() == pytest.approx(step, rel=0.1)


def test_a_stress_that_is_to_be_the_largest_on_a_finer_grid():
    """Under a pressure as well the corners' stress is larger at first, and the force's passes it."""
    loads = {"4 Pa": 1, "40 Pa": 0}
    assert {p: len(said(solve(8, pressure=p, force="-1 N"))) for p in loads} == loads


@pytest.mark.parametrize("at, force", [((0.5, 0.5), (1, 0)), ((0.5, 0.0), (0, 1)), ((0.25, 0.5), (0.6, 0.8))])
def test_a_force_along_the_surface_doubles_the_stress(at, force):
    data = {"type": "mechanics.shell3d", "surface": {"type": "plane"}, "held": {"left": ["clamped"], "right": ["clamped"]},
            "youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "thickness": "10 mm",
            "point_forces": [{"position": [f"{at[0]} m", f"{at[1]} m", "0 m"], "force": [*(f"{f} N" for f in force), "0 N"]}]}
    results = [run(Document.from_dict({
        "openphysics": "0.3", "name": "p", "materials": {}, "mesh": {"subdivision_count": [n, n]}, "physics": {"p": data},
        "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}}}), verbose=False)
        for n in (8, 16)]
    assert all("about doubles it" in said(r)[0] for r in results)
    assert results[1].von_mises() == pytest.approx(2 * results[0].von_mises(), rel=0.1)


def test_nothing_is_said_without_a_force_across_the_surface():
    assert not said(solve(8, pressure="1 kPa", force="0.001 N"))


@pytest.mark.parametrize("force", [(0, 0, -1), (0, 1, 0)])
def test_a_force_at_any_vertex_of_the_grid(force):
    """The last triangles have numbers above the number of vertices, and every triangle its own area."""
    n = 4
    for i, j in [(i, j) for i in range(1, n + 1) for j in range(n + 1)]:
        entry = {"type": "mechanics.shell3d", "surface": {"type": "plane"}, "held": {"left": ["clamped"]}, "youngs_modulus": "70 GPa",
                 "poisson_ratio": 0.3, "thickness": "10 mm",
                 "point_forces": [{"position": [f"{i / n} m", f"{j / n} m", "0 m"], "force": [f"{f} N" for f in force]}]}
        result = run(Document.from_dict({
            "openphysics": "0.3", "name": "p", "materials": {}, "mesh": {"subdivision_count": [n, n]}, "physics": {"p": entry},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}}}), verbose=False)
        assert result.von_mises() > 0.0 and len(said(result)) <= 1
    assert areas(result.mesh) == pytest.approx([0.5 / n**2] * (2 * n * n))
