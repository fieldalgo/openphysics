# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""curved_edges="from-mesh": the circles meshine records (TriMesh.boundary_curves), carried by
galerkin.from_mesher into Mesh.boundary_curves, give the same doubles as the circles given by
hand; a mesh without them is refused, and keeps its other behaviour."""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import annulus_mesh, capacitance_matrix, from_mesher, solve_electrostatics
from meshine import Circle, Domain, box_sides, generate, rectangle


def _coax():
    domain = Domain(size=0.4)
    domain.add_region("dielectric", Circle((0.0, 0.0), 3.0, n=24), holes=[Circle((0.0, 0.0), 1.0, n=16)])
    return from_mesher(generate(domain, boundary_names=lambda p: "inner" if np.hypot(*p) < 2 else "outer"))


def _wire_in_box():
    domain = Domain(size=0.5)
    domain.add_region("air", rectangle(-2.0, -2.0, 2.0, 2.0), holes=[Circle((0.5, 0.0), 0.6, n=16)])
    sides = box_sides(-2.0, 2.0, -2.0, 2.0)
    return from_mesher(generate(domain, boundary_names=lambda p: "wire" if np.hypot(p[0] - 0.5, p[1]) < 1.0
                                else sides(p)))


def test_coax_from_mesh_equals_the_circles_by_hand():
    mesh = _coax()
    assert mesh.boundary_curves == {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}
    kwargs = dict(relative_permittivity=2.0, conductors={"inner": mesh.boundary["inner"]},
                  ground=mesh.boundary["outer"], element_order=2)
    from_mesh = capacitance_matrix(mesh, curved_edges="from-mesh", **kwargs)
    by_hand = capacitance_matrix(mesh, curved_edges={"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)},
                                 **kwargs)
    straight = capacitance_matrix(mesh, **kwargs)
    exact = 2*np.pi*epsilon_0*2.0/np.log(3.0)
    assert np.array_equal(from_mesh, by_hand)
    assert abs(from_mesh[0, 0]/exact - 1) < 1e-4 < abs(straight[0, 0]/exact - 1)


def test_a_wire_in_a_box_curves_only_the_wire():
    mesh = _wire_in_box()
    assert mesh.boundary_curves == {"wire": ((0.5, 0.0), 0.6)}
    sides = np.unique(np.concatenate([mesh.boundary[k] for k in ("left", "right", "bottom", "top")]))
    kwargs = dict(relative_permittivity=1.0, conductors={"wire": (mesh.boundary["wire"], 1.0)}, ground=sides,
                  element_order=2)
    from_mesh = solve_electrostatics(mesh, curved_edges="from-mesh", **kwargs)
    by_hand = solve_electrostatics(mesh, curved_edges={"wire": ((0.5, 0.0), 0.6)}, **kwargs)
    assert np.array_equal(from_mesh.electric_potential, by_hand.electric_potential)
    assert from_mesh.charge_per_depth == by_hand.charge_per_depth


def test_meshes_without_curves_and_bad_values():
    mesh = annulus_mesh(1.0, 3.0, 2, 8)
    assert mesh.boundary_curves is None
    kwargs = dict(relative_permittivity=1.0, conductors={"inner": (mesh.boundary["inner"], 1.0)},
                  ground=mesh.boundary["outer"], element_order=2)
    with pytest.raises(ValueError, match='"from-mesh" needs a mesh with boundary_curves'):
        solve_electrostatics(mesh, curved_edges="from-mesh", **kwargs)
    with pytest.raises(ValueError, match='or "from-mesh"'):
        solve_electrostatics(mesh, curved_edges="from_mesh", **kwargs)
    plain = from_mesher({"nodes": mesh.nodes, "triangles": mesh.triangles,
                         "boundary_edges": mesh.boundary_edges})
    assert plain.boundary_curves is None
    assert np.array_equal(solve_electrostatics(plain, **kwargs).electric_potential,
                          solve_electrostatics(mesh, **kwargs).electric_potential)
