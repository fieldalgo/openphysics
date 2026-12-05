# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``to_fem2d`` keeps a physical curve that lies inside the mesh as a boundary group.

Unlike ``to_fem3d``, which moves surface groups inside the mesh to
``interior_faces``, ``to_fem2d`` leaves a physical curve whose every segment is
shared by two triangles (an interface between two surfaces) in
``boundary_edges`` and ``boundary_nodes``. ``galerkin.from_mesher`` accepts such
a mesh and keeps the curve, so its nodes can hold a prescribed value (an internal
electrode, a prescribed temperature). Natural conditions (heat flux, convection,
traction) on it are refused by the solvers, which need edges with one triangle.
"""

import numpy as np
import pytest

from gmshio import find_gmsh, generate, to_fem2d

needs_gmsh = pytest.mark.skipif(find_gmsh() is None, reason="gmsh executable not found")

# two unit squares side by side, fragmented so that they share the edge x = 1
TWO_SQUARES = "\n".join([
    'SetFactory("OpenCASCADE");',
    "Rectangle(1) = {0, 0, 0, 1, 1};",
    "Rectangle(2) = {1, 0, 0, 1, 1};",
    "v() = BooleanFragments{ Surface{1}; Delete; }{ Surface{2}; Delete; };",
    'Physical Surface("left") = {1};',
    'Physical Surface("right") = {2};',
    "s() = Abs(Boundary{ Surface{1}; });",
    "t() = Abs(Boundary{ Surface{2}; });",
    "seam() = {};",
    "For i In {0:#s()-1}",
    "  For j In {0:#t()-1}",
    "    If (s(i) == t(j))",
    "      seam() += s(i);",
    "    EndIf",
    "  EndFor",
    "EndFor",
    "walls() = s();",
    "walls() -= seam();",
    "walls() += t();",
    "walls() -= seam();",
    'Physical Curve("walls") = {walls()};',
    'Physical Curve("seam") = {seam()};',
    ""])


@pytest.fixture(scope="module")
def fem():
    return to_fem2d(generate(TWO_SQUARES, dim=2, clmax=0.25, verbosity=0))


def _owners(triangles):
    """Number of triangles on each edge, keyed by the sorted node pair."""
    count = {}
    for t in np.asarray(triangles).tolist():
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            key = (min(a, b), max(a, b))
            count[key] = count.get(key, 0) + 1
    return count


@needs_gmsh
def test_an_interior_curve_stays_in_boundary_edges_and_nodes(fem):
    assert list(fem.boundary_edges) == ["walls", "seam"]
    assert list(fem.boundary_nodes) == ["walls", "seam"]
    owners = _owners(fem.triangles)
    seam = fem.boundary_edges["seam"]
    assert len(seam) > 1
    assert all(owners[tuple(sorted(e))] == 2 for e in seam.tolist())
    assert all(owners[tuple(sorted(e))] == 1 for e in fem.boundary_edges["walls"].tolist())
    seam_points = fem.nodes[fem.boundary_nodes["seam"]]
    assert np.allclose(seam_points[:, 0], 1.0)
    assert np.isclose(seam_points[:, 1].min(), 0.0) and np.isclose(seam_points[:, 1].max(), 1.0)
    assert np.array_equal(fem.boundary_nodes["seam"], np.unique(seam))


@needs_gmsh
def test_from_mesher_keeps_the_curve_and_its_nodes_take_a_prescribed_value(fem):
    galerkin = pytest.importorskip("galerkin")
    mesh = galerkin.from_mesher(fem)
    assert sorted(mesh.boundary_edges) == ["seam", "walls"]
    seam = mesh.boundary["seam"]
    assert np.array_equal(seam, fem.boundary_nodes["seam"])
    ground = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0) | np.isclose(mesh.nodes[:, 0], 2.0))
    result = galerkin.solve_electrostatics(mesh, relative_permittivity=1.0,
                                           conductors={"seam": (seam, 1.0)}, ground=ground)
    potential = np.asarray(result.electric_potential)
    assert np.allclose(potential[seam], 1.0)
    # V depends on x only: linear from 0 at x = 0 and x = 2 to 1 at x = 1
    assert np.allclose(potential, 1.0 - np.abs(mesh.nodes[:, 0] - 1.0), atol=1e-12)


@needs_gmsh
def test_natural_conditions_on_the_interior_curve_are_refused(fem):
    pytest.importorskip("galerkin")
    from galerkin import from_mesher
    from galerkin.elasticity import solve_elasticity
    from galerkin.thermal import solve_steady_heat
    mesh = from_mesher(fem)
    left = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    pins = {int(n): 300.0 for n in left}
    for natural in ({"convection": {"seam": (10.0, 400.0)}}, {"inward_heat_flux": {"seam": 100.0}}):
        with pytest.raises(ValueError, match="exactly one incident triangle"):
            solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=pins, **natural)
    fixed = {(int(n), c): 0.0 for n in left for c in (0, 1)}
    with pytest.raises(ValueError, match="exterior triangle edges"):
        solve_elasticity(mesh, youngs_modulus=1e9, poisson_ratio=0.3, plane="strain",
                         prescribed_displacement=fixed, traction={"seam": np.array([1e6, 0.0])})
