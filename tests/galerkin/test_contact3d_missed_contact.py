# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact3d: a contact patch between the slave nodes, or on one or two of them, is refused or reported.

A rigid sphere (R = 50 mm) over a block of 8 x 8 x 4 mm, off a node. Hertz gives 3.66 N at 5 um.
"""
import warnings

import numpy as np
import pytest

from galerkin.contact3d import (CoarseContactWarning, ContactLoadStep3D, ContactPair3D, ContactPressureWarning, ElasticBody3D, MissedContactError,
                                MissedContactWarning, RigidSurface3D, solve_frictional_contact_3d,
                                solve_frictionless_contact_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

MM, UM = 1e-3, 1e-6


def block(h, z0=0.0, tag="z0"):
    m = box_mesh(8 * MM, 8 * MM, 4 * MM, round(8 * MM / h), round(8 * MM / h), round(4 * MM / h))
    m = Mesh3D(m.nodes + [0, 0, z0], m.tets, tagged_faces=m.tagged_faces)
    return m, lambda shift=0.0: ElasticBody3D(
        m, youngs_modulus=1e9, poisson_ratio=.3,
        prescribed_displacement={(int(k), c): shift * (c == 2) for k in np.unique(m.tagged_faces[tag]) for c in range(3)})


def sphere(bottom, down, at=(4.3 * MM, 4.2 * MM), radius=50 * MM):
    n, g = 21, np.linspace(-2.5 * MM, 2.5 * MM, 21)
    x, y = np.meshgrid(g, g, indexing="ij")
    i = np.arange(n * n).reshape(n, n)
    a, b, c, d = (i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel())
    nodes = np.c_[x.ravel() + at[0], y.ravel() + at[1], (bottom + radius - np.sqrt(radius**2 - x**2 - y**2)).ravel()]
    return RigidSurface3D(nodes, np.r_[np.c_[a, c, b], np.c_[a, d, c]], prescribed_displacement=[0, 0, -down])


def press(h, down, gap=0.0):
    _, body = block(h)
    return solve_frictionless_contact_3d([body()], [ContactPair3D((0, "z1"), sphere(4 * MM + gap, down))])


@pytest.mark.parametrize("h, down", [(2 * MM, 5 * UM), (1 * MM, 2 * UM)])
def test_a_sphere_pressed_between_the_nodes_is_refused(h, down):
    with pytest.raises(MissedContactError, match=f"contact force is 0 N.*overlap by {down:.3g} m") as refused:
        press(h, down)
    assert isinstance(refused.value, ValueError)


def test_an_overlap_in_the_geometry_or_small_against_the_approach_is_reported():
    with pytest.warns(MissedContactWarning, match="overlap by 5e-06 m .* closing by 0 m"):
        assert not np.any(press(2 * MM, 0.0, gap=-5 * UM).contact[0].contact_force)
    with pytest.warns(MissedContactWarning, match="overlap by 2e-06 m .* closing by 5e-06 m"):
        press(2 * MM, 5 * UM, gap=3 * UM)


def test_open_contact_is_silent_and_a_patch_of_one_node_is_reported():
    """Hertz gives 3.66 N at 5 um; one active node of the 1 mm mesh gives a fraction of it."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert not np.any(press(2 * MM, .5 * UM, gap=1 * UM).contact[0].contact_force)
    with pytest.warns(MissedContactWarning, match="missed: with 1 active slave node, .* overlap by 4.82e-06 m") as caught:
        assert -1.5 < press(1 * MM, 5 * UM).contact[0].contact_force[2] < -.3
    assert len(caught) == 1 and caught[0].filename == __file__


@pytest.mark.parametrize("cells, category", [(4, ContactPressureWarning), (3, CoarseContactWarning),
                                             (1, CoarseContactWarning)])
def test_the_edge_of_a_patch_is_not_at_a_symmetry_plane(cells, category):
    """A quarter of the sphere's contact, its axis on the corner of the block: 3 elements are enough for the force, 6 for the
    largest pressure."""
    size = 2 * MM
    m = box_mesh(size, size, size, 8, 8, 8)
    fixed = {(int(k), c): 0.0 for tag, cs in (("z0", (0, 1, 2)), ("x0", (0,)), ("y0", (1,)))
             for k in np.unique(m.tagged_faces[tag]) for c in cs}
    down = (cells * size / 8)**2 / (50 * MM)                                   # Hertz: a = sqrt(R down) spans ``cells`` cells
    body = ElasticBody3D(m, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_frictionless_contact_3d([body], [ContactPair3D((0, "z1"), sphere(size, down, at=(0.0, 0.0)))])
    assert [w.category for w in caught] == [category]


@pytest.mark.parametrize("up", [0.0, 1 * UM])
def test_flat_bodies_that_touch_or_part_are_silent(up):
    (_, low), (_, top) = block(2 * MM), block(4 * MM / 3, 4 * MM, "z1")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = solve_frictionless_contact_3d([low(), top(up)], [ContactPair3D((0, "z1"), (1, "z0"))])
    assert np.abs(r.contact[0].contact_force).max() < 1e-6


def test_an_elastic_master_is_judged_too():
    """The same sphere as the bottom of an elastic plate, pushed down through its own prescribed displacement."""
    (_, low), (m, _) = block(2 * MM), block(1 * MM)
    x = m.nodes.copy()
    r2 = (x[:, 0] - 4 * MM)**2 + (x[:, 1] - 4 * MM)**2                       # apex on a master node
    x[:, 2] = 4 * MM + x[:, 2] + (50 * MM - np.sqrt((50 * MM)**2 - r2)) * (1 - x[:, 2] / (4 * MM))
    x[:, :2] += .7 * MM                                                      # and off the slave nodes
    cap = Mesh3D(x, m.tets, tagged_faces=m.tagged_faces)
    held = {(int(k), c): -5 * UM * (c == 2) for k in np.unique(m.tagged_faces["z1"]) for c in range(3)}
    with pytest.raises(MissedContactError, match="overlap by 5e-06 m near \\(0.0047, 0.0047, 0.004\\)"):
        solve_frictionless_contact_3d([low(), ElasticBody3D(cap, youngs_modulus=1e9, poisson_ratio=.3,
                                                            prescribed_displacement=held)],
                                      [ContactPair3D((0, "z1"), (1, "z0"))])


def test_a_load_path_is_refused_only_when_no_step_finds_contact():
    def path(h, factors):
        _, body = block(h)
        return solve_frictional_contact_3d(
            [ContactLoadStep3D([body()], [ContactPair3D((0, "z1"), sphere(4 * MM, 5 * UM * s))]) for s in factors],
            friction_coefficient=.3)
    with pytest.raises(MissedContactError, match="step 0.*no step finds contact"):
        path(2 * MM, (.5, 1.))
    with pytest.warns(MissedContactWarning, match="without force but with an overlap: 0\\)"):
        steps = path(1 * MM, (.2, 1.)).steps
    assert not np.any(steps[0].contact[0].contact_force) and steps[1].contact[0].contact_force[2] < -.3


def test_a_second_bump_of_the_same_pair_between_the_nodes_is_reported():
    """A rigid surface of a flat pad, which finds its nodes, and a sphere that comes down between the nodes and is missed."""
    m = box_mesh(16 * MM, 8 * MM, 4 * MM, 16, 8, 4)
    held = {(int(k), c): 0.0 for k in np.unique(m.tagged_faces["z0"]) for c in range(3)}
    body = ElasticBody3D(m, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)
    pad = np.array([[2, 2, 4], [2, 6, 4], [6, 6, 4], [6, 2, 4]]) * MM
    bump = sphere(4 * MM, 0.0, at=(12.3 * MM, 4.2 * MM))

    def press(nodes, faces):
        return solve_frictionless_contact_3d([body], [ContactPair3D(
            (0, "z1"), RigidSurface3D(nodes, faces, prescribed_displacement=[0, 0, -2 * UM]))]).contact[0].contact_force[2]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        alone = press(pad, [[0, 1, 2], [0, 2, 3]])
    with pytest.warns(MissedContactWarning, match="part of the contact is missed.* overlap by 2.01e-06 m near .0.0123, 0.0042, 0.004. m"):
        both = press(np.r_[pad, bump.nodes], np.r_[[[0, 1, 2], [0, 2, 3]], bump.triangles + 4])
    assert both == pytest.approx(alone, rel=1e-9) and alone < -10


@pytest.mark.parametrize("friction", [False, True])
@pytest.mark.parametrize("reversed_winding, x0", [(True, 0.0), (False, 9 * MM)])
def test_surfaces_that_do_not_face_each_other_are_reported(friction, reversed_winding, x0):
    _, body = block(2 * MM)
    nodes = [[x0, 0, 4 * MM], [x0, 8 * MM, 4 * MM], [x0 + 8 * MM, 8 * MM, 4 * MM], [x0 + 8 * MM, 0, 4 * MM]]
    faces = [[0, 2, 1], [0, 3, 2]] if reversed_winding else [[0, 1, 2], [0, 2, 3]]
    pair = [ContactPair3D((0, "z1"), RigidSurface3D(nodes, faces, prescribed_displacement=[0, 0, -10 * UM]))]
    with pytest.warns(MissedContactWarning, match="no part of the slave surface faces the master surface") as caught:
        if friction:
            solve_frictional_contact_3d([ContactLoadStep3D([body()], pair)], friction_coefficient=.3)
        else:
            solve_frictionless_contact_3d([body()], pair)
    assert len(caught) == 1


@pytest.mark.parametrize("along, pinned", [(17, 0), (150, 1)])
def test_the_facets_of_a_hollow_surface_are_named(along, pinned):
    """A shaft crest (R = 10 mm) under a hole with 20 um clearance, moved half of it: no contact. The hole has facets of about 1 mm.
    With about as many cells the shaft misses them; a finer shaft is pressed against their chords."""
    radius, clearance, n = 10 * MM, 20 * UM, along
    m = box_mesh(8 * MM, 1 * MM, 4 * MM, n, 1, 2)
    x = m.nodes - [4 * MM, 0, 4 * MM]
    x[:, 2] += (np.sqrt(radius**2 - x[:, 0]**2) - radius) * (1 + x[:, 2] / (4 * MM))
    m = Mesh3D(x, m.tets, tagged_faces=m.tagged_faces)
    held = {(int(k), c): 0.0 for k in np.unique(m.tagged_faces["z0"]) for c in range(3)}
    turn = np.linspace(-.45, .45, 10)
    hole = radius + clearance
    nodes = np.array([[hole * np.sin(t), y, hole * np.cos(t) - radius] for y in (-1 * MM, 2 * MM) for t in turn])
    i = np.arange(9)
    faces = np.r_[np.c_[i, i + 10, i + 11], np.c_[i, i + 11, i + 1]]                        # normals down, toward the shaft
    body = ElasticBody3D(m, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)
    pair = ContactPair3D((0, "z1"), RigidSurface3D(nodes, faces, prescribed_displacement=[0, 0, -10 * UM]))
    with pytest.warns((MissedContactWarning, CoarseContactWarning), match="no deeper than the flat facets of the hollow surface"):
        force = np.linalg.norm(solve_frictionless_contact_3d([body], [pair]).contact[0].contact_force)
    assert (force > 0) == bool(pinned)
