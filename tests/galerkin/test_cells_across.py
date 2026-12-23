# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CellsAcrossWarning of the 3D flow solvers: a passage between facing no-slip walls with too few cells across.

The square duct's flow rate comes from its Fourier series. The rule and its thresholds were registered before the code;
docs/packages/galerkin/stokes3d.md (Limits) has the measurements.
"""
import warnings

import numpy as np
import pytest

from galerkin import _cells_across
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
