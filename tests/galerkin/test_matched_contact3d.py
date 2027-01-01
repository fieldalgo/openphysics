# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.matched_contact3d: contact on faces that match node for node, bodies held by supports and contacts together.

Every value is closed: a uniform compression (P1 holds it exactly and the vertex pressures reproduce a constant
pressure exactly), two blocks pulled apart, two materials in series, the statics of a block pressed off its middle,
and the holding checks (free motions named by body and kind, a load that lifts, a body that the contacts leave loose
after the solve). Where every body is held by its own supports the answer is that of galerkin.contact3d on the same
mesh. Tolerances: 1e-9 relative for exact values; 1e-8 for the cross-check of two solvers.
"""
import warnings

import numpy as np
import pytest

from galerkin.contact3d import ContactPair3D, ElasticBody3D, solve_frictionless_contact_3d
from galerkin.matched_contact3d import (ContactHoldingError, CurvedContactWarning, MatchedContact3DResult,
                                        solve_matched_contact_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

E, NU, P = 2e11, 0.3, 1e6


def block(lo, size, cells, **tags):
    """A box at ``lo``; extra tags take (tag, test(face centroids) -> bool) subsets out of its faces."""
    m = box_mesh(*size, *cells)
    nodes = m.nodes + np.asarray(lo, float)
    faces = dict(m.tagged_faces)
    for name, (tag, keep) in tags.items():
        f = np.asarray(faces[tag])
        inside = keep(nodes[f].mean(axis=1))
        faces[name], faces[tag] = f[inside], f[~inside]
    return Mesh3D(nodes, m.tets, tagged_faces=faces)


def nodes_of(mesh, tag):
    return np.unique(mesh.tagged_faces[tag])


def hold(mesh, tag, *components, value=0.0):
    return {(int(i), c): value for i in nodes_of(mesh, tag) for c in components}


def body(mesh, prescribed, traction=None, young=E, poisson=NU, force=None):
    return ElasticBody3D(mesh, youngs_modulus=young, poisson_ratio=poisson, prescribed_displacement=prescribed,
                         traction=traction, body_force_density=force)


def symmetric(mesh):
    """Symmetry planes at x = 0 and y = 0 of a box at the origin."""
    return {**hold(mesh, "x0", 0), **hold(mesh, "y0", 1)}


def column(count, cells=(3, 2), base=True, load=-P, young=(E,) * 3, poisson=NU, height=(1.0,) * 3):
    """``count`` blocks stacked along z on symmetry planes, the lowest held at z = 0 when ``base``; the top pressed."""
    meshes, z = [], 0.0
    for k in range(count):
        meshes.append(block((0, 0, z), (1, 1, height[k]), (*cells, 2 + k)))
        z += height[k]
    bodies = []
    for k, m in enumerate(meshes):
        held = symmetric(m)
        if k == 0 and base:
            held.update(hold(m, "z0", 2))
        bodies.append(body(m, held, {"z1": (0.0, 0.0, load)} if k == count - 1 else None, young[k], poisson))
    pairs = [ContactPair3D((k + 1, "z0"), (k, "z1")) for k in range(count - 1)]
    return meshes, bodies, pairs


def uniaxial(points, young, poisson, z0=0.0, shift=0.0):
    return np.column_stack([-poisson * -P * points[:, 0] / young, -poisson * -P * points[:, 1] / young,
                            -P * (points[:, 2] - z0) / young + shift])


def test_uniform_compression_is_exact_and_the_slave_can_be_either_side():
    meshes, bodies, pairs = column(2)
    for swap in (False, True):
        use = [ContactPair3D(p.master, p.slave) for p in pairs] if swap else pairs
        r = solve_matched_contact_3d(bodies, use)
        assert isinstance(r, MatchedContact3DResult)
        c = r.contact[0]
        assert c.pressing.all()
        np.testing.assert_allclose(c.contact_pressure, P, rtol=1e-9)
        np.testing.assert_allclose(c.normal_force, P, rtol=1e-9)
        np.testing.assert_allclose(c.contact_force, (0, 0, -P if swap else P), atol=1e-9 * P)   # on the slave
        for m, u in zip(meshes, r.displacement):
            np.testing.assert_allclose(u, uniaxial(m.nodes, E, NU), atol=1e-9 * P / E)
        for s in r.stress:
            np.testing.assert_allclose(s[:, 2, 2], -P, rtol=1e-9)
        assert r.complementarity_residual <= 1e-9 * P * P / E


def test_blocks_pulled_apart_carry_nothing():
    meshes, _, pairs = column(2, load=0.0)
    lift = 1e-5
    bodies = [body(meshes[0], {**symmetric(meshes[0]), **hold(meshes[0], "z0", 2)}),
              body(meshes[1], {**symmetric(meshes[1]), **hold(meshes[1], "z1", 2, value=lift)})]
    r = solve_matched_contact_3d(bodies, pairs)
    c = r.contact[0]
    assert not c.pressing.any() and not c.touching.any()
    assert np.all(c.contact_pressure == 0) and c.normal_force == 0 and c.contact_area == 0
    np.testing.assert_allclose(c.gap, lift, rtol=1e-9)
    for s in r.stress:
        assert np.abs(s).max() <= 1e-9 * E * lift


def test_two_materials_in_series():
    h1, h2, e1, e2 = 0.6, 1.4, 7e10, 2e11
    meshes, bodies, pairs = column(2, young=(e1, e2), poisson=0.0, height=(h1, h2))
    r = solve_matched_contact_3d(bodies, pairs)
    top = nodes_of(meshes[1], "z1")
    np.testing.assert_allclose(r.displacement[1][top, 2], -P * (h1 / e1 + h2 / e2), rtol=1e-9)
    np.testing.assert_allclose(r.contact[0].contact_pressure, P, rtol=1e-9)


def test_two_blocks_held_only_at_their_sides_move_together_along_z():
    _, bodies, pairs = column(2, base=False)
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == "free" and not e.one_way and e.bodies == (0, 1)
    assert e.free.shape == (1, 2, 6)
    np.testing.assert_allclose(e.free[0], [[0, 0, 1, 0, 0, 0]] * 2, atol=1e-9)


def test_three_blocks_on_a_held_floor_each_carry_the_load():
    _, bodies, pairs = column(3)
    r = solve_matched_contact_3d(bodies, pairs)
    for c in r.contact:
        np.testing.assert_allclose(c.normal_force, P, rtol=1e-9)
        np.testing.assert_allclose(c.contact_pressure, P, rtol=1e-9)


def plate_and_block(block_held, top=-P):
    plate = block((0, 0, -0.5), (1, 1, 0.5), (3, 2, 2))
    up = block((0, 0, 0), (1, 1, 1), (3, 2, 3))
    bodies = [body(plate, {**symmetric(plate), **hold(plate, "z0", 2)}), body(up, block_held(up), {"z1": (0.0, 0.0, top)})]
    return [plate, up], bodies, [ContactPair3D((1, "z0"), (0, "z1"))]


def test_a_block_on_a_plate_is_free_to_slide_and_turn_and_held_with_symmetry_planes():
    _, bodies, pairs = plate_and_block(lambda m: {})
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == "free" and e.bodies == (1,)
    assert e.free.shape == (3, 2, 6)
    np.testing.assert_allclose(e.free[:, 0], 0)
    np.testing.assert_allclose(e.free[:, 1], [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1]], atol=1e-9)
    np.testing.assert_allclose(e.centroids[1], (0.5, 0.5, 0.5), atol=1e-12)
    _, bodies, pairs = plate_and_block(symmetric)
    r = solve_matched_contact_3d(bodies, pairs)
    np.testing.assert_allclose(r.contact[0].contact_pressure, P, rtol=1e-9)


def test_a_block_pulled_off_is_refused_before_the_solve():
    _, bodies, pairs = plate_and_block(symmetric, top=P)
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == "lifts" and e.one_way and e.bodies == (1,)
    np.testing.assert_allclose(e.free[0, 1], [0, 0, 1, 0, 0, 0], atol=1e-9)


def walls(which, push, poisson):
    """A block between walls across x (``which``: 0 the wall at x < 1, 1 the one at x > 2), held at their feet, on a
    floor held at every node, the block held along y, pressed down and pushed along x by a body force ``push`` (N/m^3).
    With nu = 0 the block then shortens without widening: the walls touch it without pressing."""
    cells = (2, 2, 2)
    inner = lambda c: (c[:, 0] > 1) & (c[:, 0] < 2)                                     # noqa: E731
    floor = block((0, 0, 0), (3, 1, 1), (6, 2, 2), under=("z1", inner))
    box = block((1, 0, 1), (1, 1, 1), cells)
    meshes = [floor, box]
    bodies = [body(floor, {(i, c): 0.0 for i in range(floor.num_nodes) for c in range(3)}, poisson=poisson),
              body(box, {**hold(box, "y0", 1), **hold(box, "y1", 1)}, {"z1": (0.0, 0.0, -P)}, poisson=poisson,
                   force=(push, 0.0, 0.0))]
    pairs = [ContactPair3D((1, "z0"), (0, "under"))]
    for k in which:
        wall = block((0 if k == 0 else 2, 0, 1), (1, 1, 1), cells)
        meshes.append(wall)
        bodies.append(body(wall, hold(wall, "z0", 0, 1, 2), poisson=poisson))
        pairs.append(ContactPair3D((1, "x0" if k == 0 else "x1"), (len(bodies) - 1, "x1" if k == 0 else "x0")))
    return meshes, bodies, pairs


@pytest.mark.parametrize("poisson", [0.0, 0.3])
def test_a_block_between_two_walls_is_held(poisson):
    _, bodies, pairs = walls((0, 1), 0.0, poisson)
    r = solve_matched_contact_3d(bodies, pairs)
    np.testing.assert_allclose(r.contact[0].normal_force, P, rtol=1e-9)
    for c in r.contact[1:]:
        assert np.all(c.contact_pressure >= 0)
        if poisson == 0:
            assert not c.pressing.any() and c.touching.all()
        else:
            assert c.pressing.any()
    np.testing.assert_allclose(r.contact[1].contact_force[0], -r.contact[2].contact_force[0], rtol=1e-9)


def test_a_block_beside_one_wall_is_unfixed_lifted_or_held_by_the_sideways_load():
    _, bodies, pairs = walls((0,), 0.0, 0.3)
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == "unfixed" and e.one_way and e.bodies == (1,)
    np.testing.assert_allclose(e.free[0], [[0] * 6, [1, 0, 0, 0, 0, 0], [0] * 6], atol=1e-9)
    _, bodies, pairs = walls((0,), P, 0.3)                                              # away from the wall at x < 1
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    assert info.value.reason == "lifts"
    np.testing.assert_allclose(info.value.free[0, 1], [1, 0, 0, 0, 0, 0], atol=1e-9)
    _, bodies, pairs = walls((0,), -P, 0.3)                                             # toward it: 1 m^3 of block
    r = solve_matched_contact_3d(bodies, pairs)
    np.testing.assert_allclose(r.contact[1].contact_force[0], P, rtol=1e-9)
    np.testing.assert_allclose(r.contact[0].normal_force, P, rtol=1e-9)


def tipping(strip):
    """A block 2 long resting on a held plate over x < 1 only, held along y by a plane and along x on the line
    z = 0.5, x = 0.5 (free to tip about y), pressed on the strip of its top face between ``strip``."""
    under = lambda c: c[:, 0] < 1                                                       # noqa: E731
    plate = block((0, 0, -0.5), (2, 1, 0.5), (8, 2, 2), rest=("z1", under))
    up = block((0, 0, 0), (2, 1, 1), (8, 2, 4), rest=("z0", under),
               load=("z1", lambda c: (c[:, 0] > strip[0]) & (c[:, 0] < strip[1])))
    line = np.flatnonzero((np.abs(up.nodes[:, 2] - 0.5) < 1e-12) & (np.abs(up.nodes[:, 0] - 0.5) < 1e-12))
    held = {**hold(up, "y0", 1), **{(int(i), 0): 0.0 for i in line}}
    bodies = [body(plate, hold(plate, "z0", 0, 1, 2)), body(up, held, {"load": (0.0, 0.0, -P)})]
    return up, bodies, [ContactPair3D((1, "rest"), (0, "rest"))]


def test_a_block_pressed_inside_its_base_rests_with_the_statics_of_the_load():
    up, bodies, pairs = tipping((0.5, 0.75))
    r = solve_matched_contact_3d(bodies, pairs)
    load = r.applied_force[1][:, 2]
    c = r.contact[0]
    force = r.contact_force[1][:, 2]
    np.testing.assert_allclose(force.sum(), -load.sum(), rtol=1e-9)
    np.testing.assert_allclose(up.nodes[:, 0] @ force / force.sum(), up.nodes[:, 0] @ load / load.sum(), atol=1e-9)
    np.testing.assert_allclose(c.normal_force, -load.sum(), rtol=1e-9)
    assert c.pressing.any() and np.all(c.contact_pressure >= 0)


def test_a_block_pressed_outside_its_base_tips_over():
    _, bodies, pairs = tipping((1.5, 1.75))
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == "lifts" and e.bodies == (1,)
    assert abs(e.free[0, 1, 4]) > 0                                                     # it turns about y


def test_bodies_held_by_their_own_supports_match_contact3d():
    lower = block((0, 0, 0), (1, 1, 0.5), (4, 3, 2))
    upper = block((0, 0, 0.5), (1, 1, 0.5), (4, 3, 2))
    top = nodes_of(upper, "z1")
    down = {(int(i), c): (-2e-6 * upper.nodes[i, 0] if c == 2 else 0.0) for i in top for c in range(3)}
    bodies = [body(lower, hold(lower, "z0", 0, 1, 2)), body(upper, down)]
    pair = ContactPair3D((1, "z0"), (0, "z1"))
    mine = solve_matched_contact_3d(bodies, [pair])
    theirs = solve_frictionless_contact_3d(bodies, [pair])
    c, t = mine.contact[0], theirs.contact[0]
    assert c.pressing.any() and not c.pressing.all()
    where = {int(n): k for k, n in enumerate(t.nodes)}
    scale = c.contact_pressure.max()
    np.testing.assert_allclose(c.contact_pressure, [t.contact_pressure[where[int(n)]] for n in c.nodes], atol=1e-8 * scale)
    for a, b in zip(mine.displacement, theirs.displacement):
        np.testing.assert_allclose(a, b, atol=1e-8 * np.abs(b).max())


def test_normals_off_the_facets_warn_of_a_curved_face():
    _, bodies, pairs = column(2)
    tilt = lambda points, facet: (facet + [1e-3, 0, 0]) / np.linalg.norm(facet + [1e-3, 0, 0], axis=1)[:, None]  # noqa: E731
    with pytest.warns(CurvedContactWarning):
        solve_matched_contact_3d(bodies, pairs, normals=[tilt])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solve_matched_contact_3d(bodies, pairs, normals=[lambda points, facet: facet])


@pytest.mark.parametrize("normal, message", [(lambda p, f: -f, "point out of the slave"),
                                             (lambda p, f: 2 * f, "unit vectors"),
                                             (lambda p, f: f[:1], r"\(Q, 3\)")])
def test_bad_normals_are_refused(normal, message):
    _, bodies, pairs = column(2)
    with pytest.raises(ValueError, match=message):
        solve_matched_contact_3d(bodies, pairs, normals=[normal])


def test_faces_that_do_not_match_are_refused():
    lower = block((0, 0, 0), (1, 1, 0.5), (4, 3, 2))
    upper = block((0, 0, 0.5), (1, 1, 0.5), (3, 3, 2))
    bodies = [body(lower, hold(lower, "z0", 0, 1, 2)), body(upper, hold(upper, "z1", 0, 1, 2))]
    with pytest.raises(ValueError, match="node for node"):
        solve_matched_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])


def test_a_body_in_no_pair_must_hold_itself():
    meshes, bodies, pairs = column(2)
    loose = block((5, 0, 0), (1, 1, 1), (1, 1, 1))
    with pytest.raises(ValueError, match="body 2: it is in no contact pair"):
        solve_matched_contact_3d(bodies + [body(loose, {})], pairs)
