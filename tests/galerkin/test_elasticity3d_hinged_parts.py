# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A part that meets the rest only along a line or at a point, with nothing else holding it, is refused
(docs/packages/galerkin/elasticity3d.md, Linear solve).

Every supported component has supports of rank 6 (the earlier check). When a component holds several
rigid parts (``rigid_bodies``: elements joined through faces, groups joined by three common nodes not on
one line, tied nodes counted as one), the displacements without strain energy are one rigid motion per
part, equal at shared nodes and zero on the prescribed components; the operator is positive definite
iff these have rank 6 x (parts). A part that fails it is refused before any operator is factored or
iterated, on both paths, with linear and ten-node tetrahedra:

    component <c> has unconstrained rigid-body modes: <k> free motion(s) of parts that meet the rest only
    along a line or at a point

Before, the factorization returned such a model without an error when it did not report the matrix as
singular: two unit cubes, one clamped on its base and the other meeting it along one edge, under a body
force, gave displacements of 1.1e10 m (linear) and 1.2e10 m (ten-node). A part held by its own supports,
by a bonded or a spring interface across a face, or by two hinges is solved as before, byte for byte.
"""
import re

import numpy as np
import pytest

import galerkin._elasticity3d as e3
import galerkin._spd_solve as spd
from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

STEEL = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
LOAD = (1e4, -2e4, -1e4)                                   # N/m^3, in no plane of a hinge
FIELDS = ("displacement", "strain", "stress", "reaction_force", "residual_force")
OFFSETS = {"one edge": (1.0, 1.0, 0.0), "one node": (1.0, 1.0, 1.0), "one face": (1.0, 0.0, 0.0)}
FREE = {"one edge": 1, "one node": 3}


def sentence(free):
    return (f"component 0 has unconstrained rigid-body modes: {free} free motion{'' if free == 1 else 's'} of "
            "parts that meet the rest only along a line or at a point")


def cubes(meeting, n=2):
    """Two unit cubes of n^3 cells (Kuhn tetrahedra); the second shifted to meet the first along one edge,
    at one node or on one face; coincident nodes merged. Returns the mesh and the base nodes of each cube."""
    offset = np.array(OFFSETS[meeting])
    a, b = box_mesh(1.0, 1.0, 1.0, n, n, n), box_mesh(1.0, 1.0, 1.0, n, n, n)
    nodes = np.vstack([a.nodes, b.nodes + offset])
    tets = np.vstack([a.tets, b.tets + a.num_nodes])
    _, first, index = np.unique(np.round(nodes * 1e9).astype(np.int64), axis=0, return_index=True, return_inverse=True)
    mesh = Mesh3D(nodes[first], index.ravel()[tets])
    x = mesh.nodes
    base_a = np.flatnonzero((x[:, 2] == 0) & (x[:, 0] <= 1) & (x[:, 1] <= 1))
    base_b = np.flatnonzero((x[:, 2] == offset[2]) & (x[:, 0] >= offset[0]) & (x[:, 1] >= offset[1]))
    return mesh, base_a, base_b


def clamp(*node_sets):
    return {(int(i), c): 0.0 for nodes in node_sets for i in nodes for c in range(3)}


def solid(mesh, quadratic):
    return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh


def lifted_clamp(solid_mesh, *node_sets):
    """The clamp of the vertices, with the mid-edge nodes between clamped vertices on a ten-node mesh."""
    if not isinstance(solid_mesh, QuadraticMesh3D):
        return clamp(*node_sets)
    points = np.vstack([solid_mesh.linear_mesh.nodes[nodes] for nodes in node_sets])
    plane = [np.isclose(solid_mesh.nodes[:, 2], z) & (solid_mesh.nodes[:, :2] >= points[:, :2].min(axis=0) - 1e-12).all(axis=1)
             & (solid_mesh.nodes[:, :2] <= points[:, :2].max(axis=0) + 1e-12).all(axis=1) for z in np.unique(points[:, 2])]
    held = np.flatnonzero(np.any(plane, axis=0))
    return clamp(held)


def nothing_factored(monkeypatch):
    monkeypatch.setattr(e3, "splu", lambda *a, **k: pytest.fail("a factorization was asked for"))
    monkeypatch.setattr(spd, "RepeatedSolve", lambda *a, **k: pytest.fail("the iteration was set up"))


def without_the_check(call):
    """The same call with the parts check switched off: the solve of the parent commit for a model it accepts."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(e3, "_check_parts_held", lambda *args: None, raising=False)
        return call()


def same_bytes(a, b):
    for key in FIELDS:
        assert getattr(a, key).tobytes() == getattr(b, key).tobytes(), key


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "ten-node"])
@pytest.mark.parametrize("meeting", ["one edge", "one node"])
def test_a_part_on_a_hinge_is_refused_before_any_factorization(monkeypatch, meeting, quadratic):
    mesh, base_a, _ = cubes(meeting)
    body = solid(mesh, quadratic)
    support = lifted_clamp(body, base_a)
    assert e3.rigid_bodies(body) == 2 and 3 * body.num_nodes - len(support) <= spd.ITERATIVE_ABOVE    # the direct path
    nothing_factored(monkeypatch)
    with pytest.raises(ValueError, match=f"^{re.escape(sentence(FREE[meeting]))}$"):
        solve_elasticity_3d(body, prescribed_displacement=support, body_force_density=LOAD, **STEEL)


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "ten-node"])
def test_a_thermoelastic_part_on_a_hinge_is_refused(quadratic):
    mesh, base_a, _ = cubes("one edge")
    body = solid(mesh, quadratic)
    with pytest.raises(ValueError, match=f"^{re.escape(sentence(1))}$"):
        solve_thermoelasticity_3d(body, temperature=np.full(mesh.num_nodes, 350.0), stress_free_temperature=300.0,
                                  linear_expansion_coefficient=1.2e-5, prescribed_displacement=lifted_clamp(body, base_a),
                                  **STEEL)


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "ten-node"])
@pytest.mark.parametrize("meeting", ["one edge", "one node", "one face"])
def test_a_part_held_by_its_own_supports_or_by_a_face_is_solved_as_before(meeting, quadratic):
    mesh, base_a, base_b = cubes(meeting)
    body = solid(mesh, quadratic)
    support = lifted_clamp(body, base_a, base_b) if meeting != "one face" else lifted_clamp(body, base_a)

    def call():
        return solve_elasticity_3d(body, prescribed_displacement=support, body_force_density=LOAD, **STEEL)
    assert e3.rigid_bodies(body) == (1 if meeting == "one face" else 2)
    result = call()
    assert np.abs(result.displacement).max() < 1e-3                     # m: held (about 1e-6 m), far from 1e10 m
    same_bytes(result, without_the_check(call))


def test_bodies_joined_by_a_spring_interface_across_a_face_are_one_part_and_solved_as_before():
    lower, upper = box_mesh(1.0, 1.0, 0.5, 2, 2, 1), box_mesh(1.0, 1.0, 0.5, 2, 2, 1)
    shift = lower.num_nodes
    faces = {"lower_" + tag: tris for tag, tris in lower.tagged_faces.items()}
    faces.update({"upper_" + tag: tris + shift for tag, tris in upper.tagged_faces.items()})
    mesh = Mesh3D(np.vstack([lower.nodes, upper.nodes + [0, 0, 0.5]]), np.vstack([lower.tets, upper.tets + shift]),
                  tagged_faces=faces)
    support = clamp(np.unique(faces["lower_z0"]))
    pair = ("lower_z1", "upper_z0")

    def call():
        return solve_elasticity_3d(mesh, prescribed_displacement=support, body_force_density=LOAD,
                                   interface_normal_stiffness={pair: 1e12}, interface_tangential_stiffness={pair: 1e12},
                                   **STEEL)
    assert e3.rigid_bodies(mesh) == 2                                   # two bodies without the interface
    system = e3.ElasticEquilibrium(mesh, prescribed_displacement=support, interface_normal_stiffness={pair: 1e12},
                                   interface_tangential_stiffness={pair: 1e12}, **STEEL)
    merged = np.unique(system.dofs[::3] // 3).size                      # spring nodes are not tied in the operator
    assert merged == mesh.num_nodes and system.spring is not None
    same_bytes(call(), without_the_check(call))


def test_a_ring_of_two_edge_hinges_is_held_and_solved_as_before():
    """Two tetrahedra, each hinged on a different edge of a clamped cube and hinged to each other: the two
    hinge lines are parallel and apart, which fixes both turns. Three rigid parts, one component, rank 18."""
    cube = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    nodes, tets = [tuple(p) for p in cube.nodes], [tuple(t) for t in cube.tets]
    index = {tuple(np.round(p, 12)): i for i, p in enumerate(nodes)}
    h = 0.5
    for part in ([(1, 1, 1), (1 - h, 1, 1), (1 - h / 2, 1 + h, 1 + h), (1 - h / 2, 1 + 2 * h, 1 + h)],
                 [(1, 0, 1), (1 - h, 0, 1), (1 - h / 2, 1 + h, 1 + h), (1 - h / 2, 1 + 2 * h, 1 + h)]):
        ids = []
        for point in part:
            key = tuple(np.round(point, 12))
            if key not in index:
                index[key] = len(nodes)
                nodes.append(tuple(map(float, point)))
            ids.append(index[key])
        tets.append(tuple(ids))
    mesh = Mesh3D(np.array(nodes), np.array(tets))
    support = clamp(np.flatnonzero(mesh.nodes[:, 2] == 0))

    def call():
        return solve_elasticity_3d(mesh, prescribed_displacement=support, body_force_density=LOAD, **STEEL)
    assert e3.rigid_bodies(mesh) == 3
    result = call()
    assert np.abs(result.displacement).max() < 1e-3
    same_bytes(result, without_the_check(call))
