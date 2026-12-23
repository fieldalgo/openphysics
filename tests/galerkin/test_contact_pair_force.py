# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d and contact3d: the contact force of a pair is that pair's alone when a body is in several.

One flat block is pressed at its left by a tool and has a second tool above its right that does not touch, or touches
less. The forces of the pairs must add up to the nodal contact force of the block, which includes all of them.
"""
import numpy as np
import pytest

from galerkin import contact2d as c2, contact3d as c3
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh

MM, UM = 1e-3, 1e-6


def solve_2d(kind, depths):
    """A block of 16 x 4 mm under two rigid cylinders (R = 50 mm) that end at slave nodes, as dual multipliers need."""
    mesh = rectangle_mesh(16 * MM, 4 * MM, 64, 16)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["bottom"]) for c in (0, 1)}
    body = c2.ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)
    x = np.linspace(-3.5 * MM, 3.5 * MM, 71)
    pairs = [c2.ContactPair2D((0, "top"), c2.RigidSurface2D(
        np.c_[at + x, 4 * MM + 50 * MM - np.sqrt((50 * MM)**2 - x**2)], prescribed_displacement=[.2 * abs(d), -d]))
        for at, d in zip((4 * MM, 12 * MM), depths)]
    steps = [c2.ContactLoadStep2D([body], pairs)]
    if kind == "frictionless":
        r = c2.solve_frictionless_contact_2d([body], pairs, plane="strain")
    elif kind == "large":
        r = c2.solve_large_sliding_contact_2d(steps, plane="strain").steps[0]
    else:
        solve = c2.solve_large_sliding_frictional_contact_2d if "large" in kind else c2.solve_frictional_contact_2d
        r = solve(steps, plane="strain", friction_coefficient=.3, multipliers="dual" if "dual" in kind else "standard").steps[0]
    return [s.contact_force_per_depth for s in r.contact], r.contact_force_per_depth[0].sum(axis=0)


def solve_3d(kind, depths):
    """A block of 8 x 4 x 4 mm under two rigid planes, each over one half."""
    mesh = box_mesh(8 * MM, 4 * MM, 4 * MM, 8, 4, 4)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    body = c3.ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)

    def plane(x0, d):
        nodes = [[x0 + a * MM, b * MM, 4 * MM] for a, b in ((0, 0), (0, 4), (3, 4), (3, 0))]
        return c3.RigidSurface3D(nodes, [[0, 1, 2], [0, 2, 3]], prescribed_displacement=[.2 * abs(d), 0, -d])
    pairs = [c3.ContactPair3D((0, "z1"), plane(x0, d)) for x0, d in zip((0.0, 5 * MM), depths)]
    r = (c3.solve_frictionless_contact_3d([body], pairs) if kind == "frictionless" else
         c3.solve_frictional_contact_3d([c3.ContactLoadStep3D([body], pairs)], friction_coefficient=.3).steps[0])
    return [s.contact_force for s in r.contact], r.contact_force[0].sum(axis=0)


CASES = [(solve_2d, k) for k in ("frictionless", "friction", "friction dual", "large", "large friction")] + [
    (solve_3d, k) for k in ("frictionless", "friction")]


@pytest.mark.parametrize("solve, kind", CASES)
def test_a_pair_that_does_not_touch_has_no_force(solve, kind):
    (pressed, idle), total = solve(kind, (20 * UM, -100 * UM))
    assert np.all(idle == 0) and pressed[-1] < 0
    assert pressed == pytest.approx(total, rel=1e-12)


@pytest.mark.parametrize("solve, kind", CASES)
def test_the_forces_of_the_pairs_add_up_to_the_nodal_force(solve, kind):
    (hard, soft), total = solve(kind, (20 * UM, 8 * UM))
    assert hard + soft == pytest.approx(total, rel=1e-12)
    assert hard[-1] < 1.5 * soft[-1] < 0


def test_a_body_that_is_slave_of_one_pair_and_master_of_the_other():
    """Three stacked cubes, 1 % compressed: each interface carries the same uniform pressure, and the middle body's sum is 0."""
    def cube(z, tag, down):
        m = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
        m = type(m)(m.nodes + [0, 0, z], m.tets, tagged_faces=m.tagged_faces)
        sides = {(int(k), c): 0.0 for t, c in (("x0", 0), ("x1", 0), ("y0", 1), ("y1", 1)) for k in np.unique(m.tagged_faces[t])}
        return m, {**sides, **{(int(k), 2): down for k in (np.unique(m.tagged_faces[tag]) if tag else ())}}
    parts = [cube(0.0, "z0", 0.0), cube(1.0, None, 0.0), cube(2.0, "z1", -.03)]
    middle = parts[1][1]
    middle[(int(np.argmin(np.abs(parts[1][0].nodes - [.5, .5, 1.5]).sum(axis=1))), 2)] = -.015    # its centre
    bodies = [c3.ElasticBody3D(m, youngs_modulus=1e9, poisson_ratio=0.0, prescribed_displacement=u) for m, u in parts]
    r = c3.solve_frictionless_contact_3d(bodies, [c3.ContactPair3D((1, "z0"), (0, "z1")), c3.ContactPair3D((1, "z1"), (2, "z0"))])
    assert r.contact[0].contact_force == pytest.approx([0, 0, 1e7], rel=1e-9, abs=1)
    assert r.contact[1].contact_force == pytest.approx([0, 0, -1e7], rel=1e-9, abs=1)
