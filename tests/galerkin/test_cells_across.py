# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CellsAcrossWarning of the 3D flow solvers: a passage between facing no-slip walls with too few cells across.

The square duct's flow rate comes from its Fourier series. The rule and its thresholds were registered before the code;
docs/packages/galerkin/stokes3d.md (Limits) has the measurements.
"""
import warnings

import numpy as np
import pytest

from galerkin import _blocked_passages, _cells_across
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import CellsAcrossWarning, solve_stokes_3d
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

REST = (0.0, 0.0, 0.0)


def channel(nodes, tets, length, slip=None):
    """A Mesh3D along z with the tags ends, wall (and slip, the faces ``slip`` picks by their corners), in which every
    tetrahedron with four wall vertices is split at its centroid."""
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    x = nodes[faces]
    tags = {"in": np.all(np.abs(x[:, :, 2]) < 1e-12, axis=1), "out": np.all(np.abs(x[:, :, 2] - length) < 1e-12, axis=1)}
    if slip is not None:
        tags["slip"] = np.all(slip(x), axis=1)
    tags["wall"] = ~np.any(list(tags.values()), axis=0)
    wall = np.zeros(len(nodes), dtype=bool)
    wall[faces[tags["wall"]]] = True
    locked = wall[tets].all(axis=1)
    centre = len(nodes) + np.arange(np.count_nonzero(locked))
    parts = [tets[~locked]]
    for k in range(4):
        part = tets[locked].copy()
        part[:, k] = centre
        parts.append(part)
    return Mesh3D(np.vstack([nodes, nodes[tets[locked]].mean(axis=1)]), np.vstack(parts),
                  tagged_faces={k: faces[v] for k, v in tags.items()})


def grid(x, y, z):
    """Kuhn tetrahedra on the given grid lines."""
    box = box_mesh(1, 1, 1, len(x) - 1, len(y) - 1, len(z) - 1)
    index = np.rint(box.nodes*[len(x) - 1, len(y) - 1, len(z) - 1]).astype(int)
    return np.column_stack([np.asarray(line, dtype=float)[i] for line, i in zip((x, y, z), index.T)]), box.tets


def lines(n, length=1.0):
    return np.linspace(0, length, n + 1)


def data(mesh):
    held = {"wall": REST}
    if "slip" in mesh.tagged_faces:
        held["slip"] = (0.0, None, None)
    return {"dynamic_viscosity": 1.0, "prescribed_velocity": held, "traction": {"in": (0.0, 0.0, 1.0), "out": REST}}


def solved(mesh, solve=solve_stokes_3d, **more):
    """The result and the cells-across warnings of one solve."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve(mesh, **data(mesh), **more)
    return result, [w for w in caught if issubclass(w.category, CellsAcrossWarning)]


def found(mesh):
    """What the check finds, without a solve."""
    quadratic = QuadraticMesh3D(mesh)
    nodes = np.unique(quadratic.tagged_faces["wall"])
    return _cells_across.coarse_passage(quadratic, (3*nodes[:, None] + np.arange(3)).ravel(),
                                        [np.zeros(3*quadratic.num_nodes)])


def exact_flow_rate(length):
    n = np.arange(1, 200, 2)
    return (1 - 192/np.pi**5*np.sum(np.tanh(n*np.pi/2)/n**5))/(12*length)


@pytest.mark.parametrize("n, warns, low, high", [(1, True, -0.38, -0.30), (2, False, -0.07, -0.02)])
def test_a_square_duct_warns_with_one_cell_across_and_not_with_two(n, warns, low, high):
    result, caught = solved(channel(*grid(lines(n), lines(n), lines(4*n, 4.0)), 4.0))
    assert low < result.volumetric_flow_rate["out"]/exact_flow_rate(4.0) - 1 < high
    assert len(caught) == warns
    if warns:
        assert "about 1.0 cells across (gap 1 m near" in str(caught[0].message)
        assert caught[0].filename == __file__                         # points at the caller


def test_every_3d_flow_solver_warns_once():
    mesh = channel(*grid(lines(1), lines(1), lines(2, 2.0)), 2.0)
    assert len(solved(mesh, solve_navier_stokes_3d, mass_density=1.0)[1]) == 1
    more = {"mass_density": 1.0, "time": [0.0, 0.1, 0.2], "initial_velocity": np.zeros_like}
    assert len(solved(mesh, solve_transient_navier_stokes_3d, **more)[1]) == 1


@pytest.mark.parametrize("across, along, cells", [
    ([0, 0.1, 0.9, 1], [0, 0.1, 0.9, 1], 1.25),                       # flow rate -10 %: the largest cell, not the mean
    ([0, 0.3, 1], [0, 0.3, 1], 1/0.7),                                 # -8 %
    ([0, 1], [0, 0.25, 0.5, 0.75, 1], 1.0),                           # -14 %: fine in one direction only
    ([0, 0.2, 0.8, 1], [0, 0.2, 0.8, 1], None),                       # -2.5 %
    ([0, 0.5, 1], [0, 0.5, 1], None),
])
def test_the_largest_cell_across_counts(across, along, cells):
    hit = found(channel(*grid(across, along, lines(4, 2.0)), 2.0))
    assert hit is None if cells is None else hit[0] == pytest.approx(cells)


def test_the_count_does_not_depend_on_the_unit_of_length():
    nodes, tets = grid([0, 0.3, 1], [0, 0.3, 1], lines(4, 2.0))
    assert found(channel(nodes*1e-6, tets, 2e-6))[0] == pytest.approx(1/0.7)


@pytest.mark.parametrize("n, warns", [(1, True), (2, False)])
def test_a_neck_between_chambers_is_found(n, warns):
    nodes, tets = grid(lines(3*n, 3.0), lines(3*n, 3.0), lines(5*n, 5.0))
    x, y, z = nodes[tets].mean(axis=1).T
    keep = (z < 2) | (z > 3) | ((x > 1) & (x < 2) & (y > 1) & (y < 2))
    used, tets = np.unique(tets[keep], return_inverse=True)
    hit = found(channel(nodes[used], tets.reshape(-1, 4), 5.0))
    assert (hit is not None) == warns
    if warns:
        assert hit[1] == pytest.approx(1.0) and 2 < hit[2][2] < 3 and 1 < hit[2][0] < 2


@pytest.mark.parametrize("n, warns", [(1, True), (2, False)])
def test_a_resolved_duct_does_not_hide_the_coarse_one_beside_it(n, warns):
    """Two ducts of one height joined by chambers: n cells across the left one's width, five across the other's."""
    x = np.concatenate([np.linspace(0, 1, n + 1), 1.2 + np.linspace(0, 1, 6)])
    nodes, tets = grid(x, lines(4), lines(8, 4.0))
    centre, _, z = nodes[tets].mean(axis=1).T
    tets = tets[(z < 1) | (z > 3) | (centre < 1) | (centre > 1.2)]
    used, tets = np.unique(tets, return_inverse=True)
    hit = found(channel(nodes[used], tets.reshape(-1, 4), 4.0))
    assert (hit is not None) == warns
    if warns:
        assert 0 < hit[2][0] < 1 and hit[0] == pytest.approx(1.0)


def test_a_symmetry_plane_is_not_a_wall():
    """Half of a duct: one cell between a wall and the symmetry plane is two cells across."""
    nodes, tets = grid(lines(1, 0.5), lines(2), lines(4, 2.0))
    assert found(channel(nodes, tets, 2.0, slip=lambda x: x[:, :, 0] < 1e-12)) is None
    assert found(channel(nodes, tets, 2.0)) is not None


def test_a_sharp_edge_is_not_a_narrow_passage(monkeypatch):
    """Two walls that meet at 11 degrees: near the edge the gap is below any cell size."""
    nodes, tets = grid(lines(8, 1.0), lines(2), lines(4, 1.0))
    x, y, z = nodes.T
    wedge = np.column_stack([x, (0.2*x)*(y - 0.5), z])
    used = ~np.isclose(x, 0) | np.isclose(y, 0)                        # one node per level on the edge
    index = np.arange(len(nodes))
    lookup = {(round(a, 9), round(c, 9)): i for i, (a, b, c) in enumerate(nodes) if np.isclose(a, 0) and np.isclose(b, 0)}
    for i in np.flatnonzero(~used):
        index[i] = lookup[(round(x[i], 9), round(z[i], 9))]
    tets = index[tets]
    tets = tets[[len(set(t)) == 4 for t in tets.tolist()]]
    kept, tets = np.unique(tets, return_inverse=True)
    mesh = channel(wedge[kept], tets.reshape(-1, 4), 1.0)
    assert found(mesh) is None
    monkeypatch.setattr(_cells_across, "_towards_a_tip", lambda sharp, start, *rest: np.zeros(len(start), dtype=bool))
    assert found(mesh) is not None


def test_an_inlet_is_not_a_wall_and_a_sliding_wall_is():
    quadratic = QuadraticMesh3D(box_mesh(1, 1, 1, 2, 2, 2))
    every = np.arange(3*quadratic.num_nodes)
    along_x = np.tile([1.0, 0.0, 0.0], quadratic.num_nodes)
    walls = _cells_across.wall_faces(quadratic, every, [along_x])
    ends = {tuple(sorted(f[:3].tolist())) for tag in ("x0", "x1") for f in quadratic.tagged_faces[tag]}
    assert len(walls) == 4*8 and not ends & {tuple(sorted(f)) for f in walls.tolist()}


# -- passages that the mesh blocks, or that hang on a few velocity nodes --------------------------------------

def triangular(n, length=3.0, layers=4):
    """A right-angled triangular duct with legs 1: Kuhn boxes of 1/n cut along x = y, the half x > y kept."""
    nodes, tets = grid(lines(n), lines(n), lines(layers, length))
    x, y, _ = nodes[tets].mean(axis=1).T
    used, tets = np.unique(tets[x > y], return_inverse=True)
    return nodes[used], tets.reshape(-1, 4)


def noticed(mesh):
    """The warning's text without a solve."""
    quadratic = QuadraticMesh3D(mesh)
    nodes = np.unique(quadratic.tagged_faces["wall"])
    return _blocked_passages.notice(quadratic, (3*nodes[:, None] + np.arange(3)).ravel(), ["wall"],
                                    [np.zeros(3*quadratic.num_nodes)])


def test_a_triangular_duct_with_one_cell_across_is_blocked():
    result, caught = solved(channel(*triangular(1), 3.0))
    fine, silent = solved(channel(*triangular(4), 3.0))
    assert abs(result.volumetric_flow_rate["out"]) < 1e-9*fine.volumetric_flow_rate["out"]
    assert len(caught) == 1 and "a passage is blocked by the mesh near (" in str(caught[0].message)
    assert not silent


def test_a_few_free_nodes_are_reported():
    """Two cells along each leg: three free midpoints in every section, 7 % below the finer mesh."""
    result, caught = solved(channel(*triangular(2), 3.0))
    fine, _ = solved(channel(*triangular(6), 3.0))
    assert -0.10 < result.volumetric_flow_rate["out"]/fine.volumetric_flow_rate["out"] - 1 < -0.04
    assert len(caught) == 1 and "only 3 free velocity nodes near" in str(caught[0].message)


def with_side_passage(through):
    """A resolved square duct (three cells) along z and a triangular one with one cell across beside it: ``through``
    joins it to the duct at both ends, else at one end only."""
    x = np.concatenate([lines(3), [1.3, 1.8]])
    y = np.array([0, 1/3, 5/6, 1.0])
    nodes, tets = grid(x, y, lines(9, 3.0))
    cx, cy, cz = nodes[tets].mean(axis=1).T
    level = np.floor(cz*3).astype(int)
    side = (cx > 1.3) & (cy > 1/3) & (cy < 5/6) & (level >= 1) & (level <= 7) & (cx - 1.3 > cy - 1/3)
    mouths = (cx > 1) & (cy > 1/3) & (cy < 5/6) & ((level == 1) | (through & (level == 7)))
    used, tets = np.unique(tets[(cx < 1) | side | mouths], return_inverse=True)
    return channel(nodes[used], tets.reshape(-1, 4), 3.0)


def test_a_blocked_side_passage_is_found_and_a_dead_end_is_not():
    assert "blocked by the mesh" in noticed(with_side_passage(True))
    assert "blocked by the mesh" not in (noticed(with_side_passage(False)) or "")


def chambers(step):
    """The 3 x 3-cell square duct along z (9 layers) and two chambers beside it, of cells ``step`` wide beyond x = 1 and
    y = 1, each open to the duct through a wide mouth: a lower one (x 1 to 1 + 3 step, y 0 to 1 + step, layers 1-3)
    through the duct's face x = 1, an upper one (x 0 to 1 + step, y 1 to 1 + 3 step, layers 4-7) through its face y = 1.
    They touch in one cell face, x and y 1 to 1 + step at z = 4/3, whose corner is on the duct's corner edge: the loop
    through them is one cell across there only, and that section has one free velocity node."""
    x = np.concatenate([lines(3), 1 + step*np.arange(1, 4)])
    nodes, tets = grid(x, x, lines(9, 3.0))
    c = nodes[tets].mean(axis=1)
    i, j, k = (np.searchsorted(line, c[:, n]) - 1 for n, line in enumerate((x, x, lines(9, 3.0))))
    keep = (((i <= 2) & (j <= 2)) | ((i >= 3) & (j <= 3) & (k >= 1) & (k <= 3))
            | ((i <= 3) & (j >= 3) & (k >= 4) & (k <= 7)))
    used, tets = np.unique(tets[keep], return_inverse=True)
    return channel(nodes[used], tets.reshape(-1, 4), 3.0)


def test_a_loop_blocked_at_one_section_beside_a_corner_is_found():
    """The two sides of the section are one piece of fluid, through the duct right beside it: still a blocked loop."""
    text = noticed(chambers(0.25))
    assert text.startswith("the whole flow through a passage crosses a section with only 1 free velocity node near "
                           "(1.125, 1.125, 1.333) m")


def test_a_symmetric_quarter_counts_as_the_whole_duct():
    """One cell in a quarter of a square duct has 2 free nodes in its section; the duct of 2 x 2 cells has 8."""
    nodes, tets = grid(lines(1, 0.5), lines(1, 0.5), lines(4, 2.0))
    mesh = channel(nodes, tets, 2.0, slip=lambda x: x[:, :, 0] < 1e-12)
    faces = np.vstack([mesh.tagged_faces["wall"], mesh.tagged_faces["slip"]])
    on_y = np.all(mesh.nodes[faces][:, :, 1] < 1e-12, axis=1)
    on_x = np.all(mesh.nodes[faces][:, :, 0] < 1e-12, axis=1)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={
        "in": mesh.tagged_faces["in"], "out": mesh.tagged_faces["out"], "x": faces[on_x], "y": faces[on_y & ~on_x],
        "wall": faces[~on_x & ~on_y]})
    with warnings.catch_warnings():
        warnings.simplefilter("error", CellsAcrossWarning)
        solve_stokes_3d(mesh, dynamic_viscosity=1.0, traction={"in": (0.0, 0.0, 1.0)},
                        prescribed_velocity={"wall": REST, "x": (0.0, None, None), "y": (None, 0.0, None)})


def test_a_closed_cavity_has_no_blocked_passage():
    nodes, tets = grid(lines(3), lines(3), lines(3))
    mesh = channel(nodes, tets, -1.0)                                      # no ends: every face is a wall
    quadratic = QuadraticMesh3D(mesh)
    lid = np.where(quadratic.nodes[:, 2:] > 1 - 1e-12, [1.0, 0.0, 0.0], 0.0)
    held = np.unique(quadratic.tagged_faces["wall"])
    assert _blocked_passages.notice(quadratic, (3*held[:, None] + np.arange(3)).ravel(), ["wall"], [lid.ravel()]) is None


@pytest.mark.parametrize("degrees", [60, 45, 30])
def test_a_rhombic_duct_one_cell_across_warns(degrees):
    """Flow rate -48 to -51 % (post hoc, 2026-12-23). Below 60 degrees only the free velocity nodes give it away."""
    x, tets = grid(lines(1), lines(1), lines(2, 2.0))
    angle = np.radians(degrees)
    mesh = channel(np.column_stack([x[:, 0] + x[:, 1]*np.cos(angle), x[:, 1]*np.sin(angle), x[:, 2]]), tets, 2.0)
    _, [warning] = solved(mesh)
    assert ("free velocity node" in str(warning.message)) == (degrees < 60)
    assert "at least 3 cells" in str(warning.message)
