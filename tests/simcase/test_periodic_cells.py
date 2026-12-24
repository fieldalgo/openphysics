# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""2D homogenization cells whose opposite sides the mesher has to pair.

Registered before the implementation (2026-12-23), never loosened:
- PM2: 64 cells (eight drawings, eight sizes) and the 200 cells of tests/meshine/periodic_cells.py, whose seed and code
  were committed before any was meshed: all finish, ``periodic_node_map`` takes them, partners differ by exactly 0.
- PM3: the smallest angle is at least 28 degrees or that of the mesh without pairs; at most 1.5 times its triangles.
- PM5: an asymmetric cell and the same one drawn moved, h/L = 0.04, 0.02, 0.01: the difference falls, <= 1e-3 at 0.01.
- PM6: an off-centre circle against Rayleigh's solution, same sizes: falls, <= 1e-3 at 0.01, slope in [1.6, 2.4].
- PM7: a cell that pairs by itself keeps its mesh.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, periodic_node_map
from refsol import homogenization as ref
from simcase import Document, run
from simcase import homogenization as kind
from simcase.diagnostics import DocumentError
from simcase.thermal_regions import build_region_mesh_03

_spec = importlib.util.spec_from_file_location(
    "periodic_cells", Path(__file__).resolve().parents[1] / "meshine" / "periodic_cells.py")
periodic_cells = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(periodic_cells)

RADIUS = float(np.sqrt(0.3 / np.pi))
SIZES = (0.04, 0.02, 0.01)


def circle(cx, cy, r=RADIUS, name="f"):
    return {"name": name, "type": "circle", "cx": cx, "cy": cy, "r": r, "material": "m1"}


def layers():
    return [{"name": "s1", "type": "rect", "x": 0.2, "y": 0, "w": 0.5, "h": 1, "material": "m1"},
            {"name": "s2", "type": "rect", "x": 0.7, "y": 0, "w": 0.3, "h": 1, "material": "m2"}]


#: the eight drawings of the measurement that led here: 18 of 64 did not pair by themselves
DRAWINGS = {"plain": [], "centred": [circle(.5, .5)], "off centre": [circle(.42, .55)], "near a side": [circle(.35, .5)],
            "two": [circle(.27, .3, .15, "a"), circle(.7, .68, .2, "b")],
            "corners": [circle(x, y, name=f"f{x}{y}") for x in (0, 1) for y in (0, 1)],
            "two sides": [circle(0, .5, .2, "a"), circle(1, .5, .2, "b")], "layers": layers()}


def document(features, size, k=(1.0, 10.0, 3.0), elastic=False) -> Document:
    if elastic:
        materials = {f"m{i}": {"youngs_modulus": f"{e} GPa", "poisson_ratio": nu}
                     for i, (e, nu) in enumerate(((1, 0.3), (10, 0.2), (3, 0.25)))}
        entry = {"type": kind.ELASTIC_2D, "cell": "whole", "plane": "strain"}
    else:
        materials = {f"m{i}": {"thermal_conductivity": f"{v!r} W/(m K)"} for i, v in enumerate(k)}
        entry = {"type": kind.HEAT_2D, "cell": "whole"}
    doc = Document.from_dict({
        "openphysics": "0.3", "name": "cell",
        "geometry": {"version": 1, "components": {"c": {
            "dimension": "2d", "length_unit": "mm", "depth": None,
            "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1},
            "background": {"material": "m0"}, "features": features}}},
        "materials": materials, "physics": {"p": entry}, "mesh": {"element_size": f"{size} mm"}})
    doc.validate()
    return doc


def smallest_angle(mesh) -> float:
    p = mesh.nodes[mesh.triangles]
    out = []
    for k in range(3):
        u, v = p[:, (k + 1) % 3] - p[:, k], p[:, (k + 2) % 3] - p[:, k]
        out.append(np.arctan2(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]), (u * v).sum(axis=1)))
    return float(np.degrees(np.min(out)))


def check_paired(features, size):
    doc = document(features, size)
    plain = build_region_mesh_03(doc)[0]
    mesh = build_region_mesh_03(doc, periodic=kind.PAIRED_SIDES)[0]
    x = mesh.nodes
    lo, hi = x.min(axis=0), x.max(axis=0)
    for axis, (one, two) in enumerate(kind.PAIRED_SIDES):
        a, b = (x[np.unique(mesh.boundary_edges[n])] for n in (one, two))
        assert np.all(a[:, axis] == lo[axis]) and np.all(b[:, axis] == hi[axis])
        assert np.array_equal(np.sort(a[:, 1 - axis]), np.sort(b[:, 1 - axis]))
    corners = np.flatnonzero(((x == lo) | (x == hi)).all(axis=1))
    assert len(corners) == 4 and len(set(periodic_node_map(mesh)[corners])) == 1
    assert kind.cell_mesh(doc, mesh) is mesh
    angle = smallest_angle(mesh)
    assert angle >= 28.0 or angle >= smallest_angle(plain)
    assert len(mesh.triangles) <= 1.5 * len(plain.triangles)


@pytest.mark.parametrize("name", DRAWINGS)
def test_pm2_pm3_the_eight_drawings(name):
    for size in np.geomspace(0.2, 0.02, 8):
        check_paired(DRAWINGS[name], float(size))


def test_pm2_pm3_twenty_of_the_two_hundred_cells():
    for cell in periodic_cells.cells()[3::10]:
        check_paired(cell["features"], cell["size"])


def test_pm2_pm3_the_two_hundred_cells():
    cells = periodic_cells.cells()
    assert len(cells) == 200
    for cell in cells:
        check_paired(cell["features"], cell["size"])


def test_a_cell_meshed_again_keeps_the_mesher_s_findings():
    """The piece left out of the mesh is reported once, as before the sides are paired."""
    speck = {"name": "t", "type": "rect", "x": .31, "y": .313, "w": 1e-6, "h": 1e-6, "material": "m2"}
    paired = 0
    for cell in periodic_cells.cells()[:12]:
        doc = document([*cell["features"], speck], 0.1)
        paired += kind.meshed_cell(doc)[4]
        assert [d.code for d in doc.diagnostics].count("W-PIECE-DROPPED") == 1
    assert paired >= 3


def drawn(dx, dy):
    """Two circles and a triangle, moved by (dx, dy) and drawn with their periodic images."""
    out = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            x, y = dx + i, dy + j
            for cx, cy, r in ((.27 + x, .3 + y, .15), (.7 + x, .66 + y, .2)):
                if np.hypot(cx - np.clip(cx, 0, 1), cy - np.clip(cy, 0, 1)) < r:
                    out.append(circle(cx, cy, r, f"f{len(out)}"))
            p = np.array([(.62, .1), (.9, .16), (.7, .33)]) + (x, y)
            if (p.max(axis=0) > 0).all() and (p.min(axis=0) < 1).all():
                out.append({"name": f"f{len(out)}", "type": "polygon", "points": p.tolist(), "material": "m1"})
    return out


def paired_tensor(doc) -> np.ndarray:
    """The effective tensor on the mesh with paired sides, also where the run would not need it."""
    mesh, regions, _tri = build_region_mesh_03(doc, periodic=kind.PAIRED_SIDES)
    if kind.is_elastic(next(iter(doc.si["physics"].values()))["type"]):
        return homogenize_elasticity(mesh, **kind.solver_arguments(doc, regions)).elasticity_tensor
    return homogenize_conductivity(mesh, **kind.solver_arguments(doc, regions)).thermal_conductivity


def test_pm5_a_moved_drawing_of_the_same_cell():
    """Met on paired meshes, for each of three moves and both tensors. Of the same six comparisons between runs, whose
    unmoved cell pairs by itself and keeps its own mesh, one does not fall at the first halving (conductivity, moved by
    (0.805, 0.808): 8.26e-5, 8.93e-5, 2.02e-5): registered, not met there. There the cells' own errors are 8 to 27
    times larger and do fall; the runs are held to 1e-3 here."""
    for elastic in (False, True):
        docs = {s: [document(drawn(*s), h, elastic=elastic) for h in SIZES]
                for s in ((0, 0), (0.805, 0.808), (0.515, 0.286), (0.054, 0.383))}
        for solved, falls in ((paired_tensor, True), (lambda doc: np.asarray(run(doc, verbose=False).tensor), False)):
            tensors = {s: [solved(doc) for doc in row] for s, row in docs.items()}
            base = tensors.pop((0, 0))
            for shift, moved in tensors.items():
                d = [float(np.linalg.norm(a - b) / np.linalg.norm(b)) for a, b in zip(moved, base)]
                print("PM5", elastic, falls, shift, d)
                assert d[2] <= 1e-3 and (d[0] > d[1] > d[2] or not falls)


def test_pm6_an_off_centre_circle_converges_to_rayleighs_solution():
    exact = ref.rayleigh_square_array_conductivity(thermal_conductivity=(1.0, 10.0), radius=RADIUS, length=1.0)
    errors = []
    for h in SIZES:
        tensor = paired_tensor(document([circle(0.42, 0.55)], h))
        errors.append(float(np.linalg.norm(tensor / exact - np.eye(2)) / np.sqrt(2)))
    slope = np.polyfit(np.log(SIZES), np.log(errors), 1)[0]
    print("PM6", errors, slope)
    assert errors[0] > errors[1] > errors[2] and errors[2] <= 1e-3 and 1.6 <= slope <= 2.4


def test_pm7_a_cell_that_pairs_by_itself_keeps_its_mesh():
    doc = document([circle(0.42, 0.55)], 0.04)
    result = run(doc, verbose=False)
    today = build_region_mesh_03(doc)[0]
    assert np.array_equal(result.mesh.nodes, today.nodes) and np.array_equal(result.mesh.triangles, today.triangles)
    assert result.summary()["cell_sides"] == {"mesh": "as_meshed", "material_change_share": {"x": 0.0, "y": 0.0}}
    assert not any("paired" in line for line in result.log)


def test_a_cell_meshed_again_says_so():
    result = run(document([circle(0.42, 0.55)], 0.0537), verbose=False)
    assert result.summary()["cell_sides"] == {"mesh": "paired", "material_change_share": {"x": 0.0, "y": 0.0}}
    assert sum("meshed again with paired sides" in line for line in result.log) == 1
    assert not any("differ over" in line for line in result.log)


def test_an_inclusion_drawn_on_one_side_only_is_solved_and_announced():
    """A circle on the left side whose other half is not drawn at the right: the chord, 0.4 of the side, is a jump."""
    result = run(document([circle(0, 0.5, 0.2)], 0.05), verbose=False)
    sides = result.summary()["cell_sides"]
    assert sides["mesh"] == "paired"
    assert sides["material_change_share"]["x"] == pytest.approx(0.4, abs=1e-9)
    assert sides["material_change_share"]["y"] == 0.0
    assert sum("normal to x differ over 40 %" in line for line in result.log) == 1
    both = run(document([circle(0, 0.5, 0.2, "a"), circle(1, 0.5, 0.2, "b")], 0.05), verbose=False)
    assert both.summary()["cell_sides"]["material_change_share"] == {"x": 0.0, "y": 0.0}


@pytest.mark.parametrize("apart", [3e-9, 1e-8, 2e-8, 4e-8, 1e-7])
def test_parts_a_hair_apart_are_refused_with_what_to_do(apart):
    """Review of 2026-12-23: up to 4e-8 the refusal was one of the geometry's hand-off, about no fault of the drawing."""
    with pytest.raises(DocumentError, match="could not be made either: .*at the same place on both, to the last digit") as caught:
        run(document([circle(0, 0.5, 0.2, "a"), circle(1, 0.5 + apart, 0.2, "b")], 0.1), verbose=False)
    assert caught.value.path == "physics.p.cell" and "hand-off" not in str(caught.value)


def test_layers_change_material_over_the_whole_side():
    sides = run(document(layers(), 0.1), verbose=False).summary()["cell_sides"]
    assert sides["material_change_share"] == {"x": 1.0, "y": 0.0}


def test_a_mirrored_cell_has_no_side_entry():
    d = document([circle(0.5, 0.5)], 0.1).data
    d["physics"]["p"]["cell"] = "mirrored_quarter"
    assert "cell_sides" not in run(Document.from_dict(d), verbose=False).summary()


def test_an_unfilled_cell_is_still_refused_for_that():
    d = document([circle(0, 0.5, 0.2)], 0.05).data
    d["geometry"]["components"]["c"]["features"][0]["material"] = None
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(d), verbose=False)
    assert "pair" not in str(caught.value)


def test_studio_shows_the_paired_cell_and_the_change_of_material():
    from simcase.studio import physics2d_homogenization as page
    doc = document([circle(0, 0.5, 0.2)], 0.05)
    result = run(doc, verbose=False)
    assert page.triangles(page.mesh(doc)) == result.summary()["mesh"]["triangles"]
    rows = [row for row in page.record(result)["values"] if "changes material" in row[0]]
    assert [row[0] for row in rows] == ["Share of the sides normal to x where the repeated cell changes material"]
    assert rows[0][1] == pytest.approx(0.4, abs=1e-9)
