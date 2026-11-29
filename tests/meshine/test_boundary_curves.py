# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""TriMesh.boundary_curves: the circle of every boundary name that lies wholly on one Circle.

Metadata only: the nodes and triangles that generate gives are those of a domain whose
metadata is ignored (checked here by meshing the same domain twice and by the recorded
circles, whose nodes lie on them).
"""
import numpy as np

from meshine import Circle, Domain, box_sides, generate, rectangle


def _coax(size=0.4):
    domain = Domain(size=size)
    domain.add_region("dielectric", Circle((0.0, 0.0), 3.0, n=24), holes=[Circle((0.0, 0.0), 1.0, n=16)])
    return generate(domain, boundary_names=lambda p: "inner" if np.hypot(*p) < 2 else "outer")


def test_circles_are_recorded_and_their_nodes_lie_on_them():
    mesh = _coax()
    assert mesh.boundary_curves == {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}
    for name, ((cx, cy), radius) in mesh.boundary_curves.items():
        nodes = mesh.nodes[np.unique(mesh.boundary_edges[name])]
        assert np.max(np.abs(np.hypot(nodes[:, 0] - cx, nodes[:, 1] - cy) - radius)) < 1e-12*radius


def test_the_mesh_itself_is_unchanged_by_the_metadata():
    first, second = _coax(), _coax()
    assert np.array_equal(first.nodes, second.nodes) and np.array_equal(first.triangles, second.triangles)
    assert first.boundary_curves == second.boundary_curves


def test_straight_and_mixed_names_are_left_out():
    domain = Domain(size=0.5)
    domain.add_region("air", rectangle(-2.0, -2.0, 2.0, 2.0), holes=[Circle((0.5, 0.0), 0.6, n=16)])
    sides = box_sides(-2.0, 2.0, -2.0, 2.0)
    mesh = generate(domain, boundary_names=lambda p: "wire" if np.hypot(p[0] - 0.5, p[1]) < 1.0 else sides(p))
    assert mesh.boundary_curves == {"wire": ((0.5, 0.0), 0.6)}
    mixed = generate(domain, boundary_names="outer")                 # box sides and the circle share a name
    assert mixed.boundary_curves == {}
    plain = Domain(size=0.5)
    plain.add_region("air", rectangle(0.0, 0.0, 1.0, 1.0))
    assert generate(plain).boundary_curves == {}
