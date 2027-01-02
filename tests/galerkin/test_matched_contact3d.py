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
import galerkin.matched_contact3d as matched
from galerkin.matched_contact3d import (ContactConvergenceError, ContactHoldingError, CurvedContactWarning,
                                        MatchedContact3DResult, patch_normals, solve_matched_contact_3d)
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
    np.testing.assert_allclose(e.free[0, 1], [0, 0, 0, 0, 1, 0], atol=1e-9)              # it turns about y, about its edge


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


def test_a_normals_callable_can_ask_each_points_face():
    """A callable with ``takes_faces`` is also given each point's slave face, an index into the slave tag's faces: every
    point lies on the triangle of its index, and a callable without the attribute is called as before."""
    meshes, bodies, pairs = column(2)
    slave = meshes[1]
    tri = slave.nodes[np.asarray(slave.tagged_faces["z0"])[:, :3]]
    seen = {}

    def normals(points, facet, faces):
        seen["faces"] = faces
        a, b, c = tri[faces, 0], tri[faces, 1], tri[faces, 2]
        n = np.cross(b - a, c - a)
        v0, v1, v2 = b - a, c - a, points - a
        d00, d01, d11 = (np.einsum("ij,ij->i", u, w) for u, w in ((v0, v0), (v0, v1), (v1, v1)))
        d20, d21 = np.einsum("ij,ij->i", v2, v0), np.einsum("ij,ij->i", v2, v1)
        det = d00 * d11 - d01 * d01
        s, t = (d11 * d20 - d01 * d21) / det, (d00 * d21 - d01 * d20) / det
        seen["inside"] = bool(np.all(np.minimum(np.minimum(s, t), 1 - s - t) > 0))
        seen["on"] = float(np.abs(np.einsum("ij,ij->i", points - a, n / np.linalg.norm(n, axis=1)[:, None])).max())
        return facet
    normals.takes_faces = True
    asked = solve_matched_contact_3d(bodies, pairs, normals=[normals])
    plain = solve_matched_contact_3d(bodies, pairs)
    assert seen["inside"] and seen["on"] < 1e-12
    assert sorted(set(seen["faces"].tolist())) == list(range(len(tri)))
    np.testing.assert_array_equal(asked.contact[0].contact_pressure, plain.contact[0].contact_pressure)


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


def round_core_in_ring(edges=32, uneven=0.3, radius=1.0, outside=2.0, length=0.25):
    """A core of ``radius`` in a ring to ``outside``, one layer of prisms cut in three: rings of points round the axis
    (``edges`` round the circle between them, spaced unevenly by about ``uneven``) triangulated in the plane. Tags:
    "rim" (the ring's outside), "inside" (the ring's face on the core), "core" (the core's face on the ring),
    "ends" and "rest"."""
    from scipy.spatial import Delaunay
    n = edges // 8
    h = 2 * np.pi * radius / edges
    inner = max(1, round(radius / h))
    radii = [radius * k / inner for k in range(1, inner + 1)]
    outer = max(1, round(np.log(outside / radius) / np.log(1 + 2 * np.pi / edges)))
    radii += [radius * (outside / radius) ** (k / outer) for k in range(1, outer + 1)]
    plane = [np.zeros((1, 2))]
    for k, r in enumerate(radii):
        count = edges if r >= radius * (1 - 1e-12) else max(6, round(2 * np.pi * r / h))
        angle = 2 * np.pi * (np.arange(count) + (0.5 * ((len(radii) - 1 - k) % 2) if k else 0.0)) / count
        angle = angle + uneven / (3 * n) * (np.sin(3 * n * angle + 1.0) + np.sin(5 * angle)) / 2
        plane.append(r * np.column_stack([np.cos(angle), np.sin(angle)]))
    plane = np.vstack(plane)
    tri = Delaunay(plane).simplices
    p = plane[tri]
    flat = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1) ** 2
    tri = np.sort(tri[flat > 1e-6], axis=1)
    size = len(plane)
    nodes = np.vstack([np.column_stack([plane, np.full(size, z)]) for z in (0.0, length)])
    A, B = tri, tri + size
    tets = np.vstack([np.column_stack(c) for c in ((A[:, 0], A[:, 1], A[:, 2], B[:, 2]), (A[:, 0], A[:, 1], B[:, 1], B[:, 2]),
                                                   (A[:, 0], B[:, 0], B[:, 1], B[:, 2]))])
    vol = np.einsum("ti,ti->t", np.cross(nodes[tets[:, 1]] - nodes[tets[:, 0]], nodes[tets[:, 2]] - nodes[tets[:, 0]]),
                    nodes[tets[:, 3]] - nodes[tets[:, 0]])
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    ring = np.linalg.norm(nodes[:, :2], axis=1)[tets].max(axis=1) > radius * (1 + 1e-9)
    meshes = []
    for part in (~ring, ring):
        used, local = np.unique(tets[part], return_inverse=True)
        x, t = nodes[used], local.reshape(-1, 4)
        faces = np.vstack([t[:, f] for f in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1])])
        key = np.sort(faces, axis=1)
        _, first, count = np.unique(key, axis=0, return_index=True, return_counts=True)
        faces = faces[first[count == 1]]
        r = np.linalg.norm(x[faces][:, :, :2], axis=2)
        z = x[faces][:, :, 2]
        tags = {"ends": np.ptp(z, axis=1) < 1e-12}
        tags["rim"] = ~tags["ends"] & np.all(r > outside * (1 - 1e-9), axis=1)
        tags["inside" if part is ring else "core"] = ~tags["ends"] & np.all(np.abs(r - radius) < 1e-9, axis=1)
        meshes.append(Mesh3D(x, t, tagged_faces={k: faces[v] for k, v in tags.items() if v.any()}))
    return meshes


def radial(points, facet):
    n = np.column_stack([points[:, 0], points[:, 1], np.zeros(len(points))])
    return n / np.linalg.norm(n, axis=1)[:, None]


def pin_in_ring(turn_held):
    core, ring = round_core_in_ring()
    flat = {(i, 2): 0.0 for i in range(core.num_nodes)}
    if turn_held:
        flat[(int(np.argmax(core.nodes[:, 0])), 1)] = 0.0                              # one node on the x axis, along y
    bodies = [body(core, flat, young=2e10),
              body(ring, {**{(i, 2): 0.0 for i in range(ring.num_nodes)}, **hold(ring, "rim", 0, 1)},
                   None)]
    return core, ring, bodies, [ContactPair3D((0, "core"), (1, "inside"))]


@pytest.mark.parametrize("slave, sign", [("core", -1.0), ("inside", 1.0)])
def test_a_normal_of_the_wrong_sign_on_a_pin_or_its_hole_is_refused(slave, sign):
    """A cylinder's normal of the wrong sign, on the pin (inward) or on its hole (away from the axis), has a cosine
    with the facets' near -1, below FACING: refused, as on a plane."""
    _, _, bodies, pairs = pin_in_ring(True)
    if slave == "inside":
        pairs = [ContactPair3D((1, "inside"), (0, "core"))]
    with pytest.raises(ValueError, match="point out of the slave"):
        solve_matched_contact_3d(bodies, pairs, normals=[lambda p, f: sign * radial(p, f)])


def test_a_normal_just_past_a_right_angle_from_its_facet_is_taken():
    """A normal past a right angle from its facet is taken where the pair's normals point out on the whole: a sliver
    triangle near a cone's apex lies just past 90 degrees from the surface whose normal is right. Here some points of a
    column's contact take a normal 93 degrees from their facet's."""
    _, bodies, pairs = column(2)
    tilt = np.radians(93.0)

    def normals(points, facet):
        n = np.array(facet, dtype=float)
        some = np.arange(len(n)) % 7 == 0
        side = np.cross(n[some], [1.0, 0.0, 0.0])
        side /= np.linalg.norm(side, axis=1)[:, None]
        n[some] = np.cos(tilt) * n[some] + np.sin(tilt) * side
        seen.append(float(np.einsum("ij,ij->i", n, facet).min()))
        return n
    seen = []
    solve_matched_contact_3d(bodies, pairs, normals=[normals])
    assert -0.06 < seen[0] < 0


def test_a_round_pin_turning_in_its_hole_is_free_with_the_true_normal():
    core, _, bodies, pairs = pin_in_ring(False)
    with pytest.raises(ContactHoldingError) as info:
        with pytest.warns(CurvedContactWarning):
            solve_matched_contact_3d(bodies, pairs, normals=[radial])
    e = info.value
    assert e.reason == "free" and e.bodies == (0,) and e.free.shape == (1, 2, 6)
    np.testing.assert_allclose(e.free[0], [[0, 0, 0, 0, 0, 1], [0] * 6], atol=1e-9)    # the core turns about z


def test_a_round_pin_held_against_turning_is_solved_and_warned_of_rough_pressures():
    core, ring, bodies, pairs = pin_in_ring(True)
    push = 1e7                                                                          # N/m^3 along x on the core
    bodies[0] = body(core, bodies[0].prescribed_displacement, young=2e10, force=(push, 0.0, 0.0))
    with pytest.warns(CurvedContactWarning):
        r = solve_matched_contact_3d(bodies, pairs, normals=[radial])
    c = r.contact[0]
    assert c.pressing.any() and not c.pressing.all() and np.all(c.contact_pressure >= 0)
    load = r.applied_force[0].sum(axis=0)
    np.testing.assert_allclose(c.contact_force[0], -load[0], rtol=1e-9)                 # only the contact takes x
    assert c.contact_area < c.paired_area


def _held_pair():
    lower = block((0, 0, 0), (1, 1, 0.5), (4, 3, 2))
    upper = block((0, 0, 0.5), (1, 1, 0.5), (4, 3, 2))
    top = nodes_of(upper, "z1")
    down = {(int(i), c): (-2e-6 * upper.nodes[i, 0] if c == 2 else 0.0) for i in top for c in range(3)}
    return [body(lower, hold(lower, "z0", 0, 1, 2)), body(upper, down)], [ContactPair3D((1, "z0"), (0, "z1"))]


def test_a_solve_whose_sets_do_not_settle_takes_the_set_of_the_least_energy(monkeypatch):
    """Bodies held by their supports, partly pressing: stopped by the set limit after one set, the solve takes the set
    of the least energy (the pressures >= 0 of the contact rows' own problem), solves it and judges it as any other;
    the displacement and pressures are those of the settled solve within 1e-9, and the sets tried are the one before
    the limit and the one accepted."""
    bodies, pairs = _held_pair()
    settled = solve_matched_contact_3d(bodies, pairs)
    assert settled.iterations > 2
    monkeypatch.setattr(matched, "SET_LIMIT", 1)
    finished = solve_matched_contact_3d(bodies, pairs)
    assert finished.iterations == 2
    np.testing.assert_array_equal(finished.contact[0].pressing, settled.contact[0].pressing)
    scale = settled.contact[0].contact_pressure.max()
    np.testing.assert_allclose(finished.contact[0].contact_pressure, settled.contact[0].contact_pressure,
                               atol=1e-9 * scale)
    for a, b in zip(finished.displacement, settled.displacement):
        np.testing.assert_allclose(a, b, atol=1e-9 * np.abs(b).max())


@pytest.mark.parametrize("case", ["held", "tipping", "corner"])
def test_a_solve_that_settles_never_takes_the_least_energy_set(monkeypatch, case):
    """The least-energy set is taken only where the solve would have been refused: a solve that settles runs the code
    it ran before the least-energy set was added, and here the set is never asked for."""
    def refuse(*args, **kwargs):
        raise AssertionError("the least-energy set was asked for")
    monkeypatch.setattr(matched._Once, "_least", refuse)
    if case == "held":
        bodies, pairs = _held_pair()
    elif case == "tipping":
        _, bodies, pairs = tipping((0.5, 0.75))
    else:
        _, bodies, pairs = corner()
    assert solve_matched_contact_3d(bodies, pairs).iterations >= 1


def test_a_cycle_of_the_sets_takes_the_least_energy_set(monkeypatch):
    """A set that comes back (here made so by a stand-in for GMRES on the first four sets: every vertex leaves, then
    every vertex comes back, at both tolerances) takes the least-energy set, which settles the held pair as its own
    solve does, within 1e-9."""
    bodies, pairs = _held_pair()
    settled = solve_matched_contact_3d(bodies, pairs)
    real, calls = matched.spla.gmres, []

    def gmres(operator, b, *args, **kwargs):
        calls.append(1)
        if len(calls) <= 4:
            return -np.ones_like(b), 0
        return real(operator, b, *args, **kwargs)
    monkeypatch.setattr(matched.spla, "gmres", gmres)
    asked = []
    least = matched._Once._least
    monkeypatch.setattr(matched._Once, "_least", lambda self, *a: asked.append(1) or least(self, *a))
    finished = solve_matched_contact_3d(bodies, pairs)
    assert asked == [1]
    np.testing.assert_array_equal(finished.contact[0].pressing, settled.contact[0].pressing)
    for a, b in zip(finished.displacement, settled.displacement):
        np.testing.assert_allclose(a, b, atol=1e-9 * np.abs(b).max())


@pytest.mark.parametrize("young", [2e8, 5e6])
def test_a_stiff_and_a_soft_block_pulled_apart_settle_where_gmres_does_not_converge(young):
    """A steel block and a soft one (E ``young``, nu 0.45), each held at its side x = 0, the soft one pulled off by
    0.1 MPa: GMRES does not converge on a set's pressures (refused before); the least-energy set has every sign right
    and is taken without it. The pair parts: no pressure, and each block as it is alone."""
    from galerkin.elasticity3d import solve_elasticity_3d
    lower = block((0, 0, 0), (1, 1, 0.5), (6, 4, 3))
    upper = block((0, 0, 0.5), (1, 1, 0.5), (6, 4, 3))
    held = hold(upper, "x0", 0, 1, 2)
    bodies = [body(lower, hold(lower, "x0", 0, 1, 2)), body(upper, held, {"z1": (0.0, 0.0, 1e5)}, young, 0.45)]
    r = solve_matched_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])
    assert not r.contact[0].pressing.any() and r.contact[0].normal_force == 0.0
    alone = solve_elasticity_3d(upper, youngs_modulus=young, poisson_ratio=0.45, prescribed_displacement=held,
                                traction={"z1": (0.0, 0.0, 1e5)})
    np.testing.assert_allclose(r.displacement[1], alone.displacement, atol=1e-9 * np.abs(alone.displacement).max())


def test_the_least_energy_set_is_not_sought_above_its_rows(monkeypatch):
    """With fewer rows allowed than the pair has (``finish_rows``), a solve stopped at the set limit is refused as
    before, the least-energy set not sought."""
    bodies, pairs = _held_pair()
    monkeypatch.setattr(matched, "SET_LIMIT", 1)
    with pytest.raises(ContactConvergenceError, match="did not settle within 1 iterations"):
        solve_matched_contact_3d(bodies, pairs, finish_rows=3)


def test_a_set_that_does_not_settle_within_the_limit_is_refused_with_its_history(monkeypatch):
    _, bodies, pairs = tipping((0.5, 0.75))
    settled = solve_matched_contact_3d(bodies, pairs)
    assert settled.iterations > 1
    monkeypatch.setattr(matched, "SET_LIMIT", settled.iterations - 1)
    with pytest.raises(ContactConvergenceError, match="did not settle") as info:
        solve_matched_contact_3d(bodies, pairs)
    history = info.value.active_set_history
    assert len(history) == settled.iterations - 1 and len(history[0]) == 1
    assert len(history[0][0]) == len(settled.contact[0].nodes)                            # every vertex pressed at the start


# ---- what a CAD structural study passes: groups of several materials, loads per tetrahedron, several pairs -------------

def test_a_bonded_group_of_two_materials_is_one_body():
    """The lower body is two bonded regions (one mesh, shared nodes), E1 below E2, nu = 0: three layers in series."""
    e1, e2, e3 = 7e10, 1.2e11, 2e11
    lower = block((0, 0, 0), (1, 1, 1), (3, 2, 4))
    region = (lower.nodes[lower.tets].mean(axis=1)[:, 2] > 0.5).astype(int)
    lower = Mesh3D(lower.nodes, lower.tets, tagged_faces=lower.tagged_faces, regions=region, region_names=("soft", "hard"))
    upper = block((0, 0, 1), (1, 1, 1), (3, 2, 3))
    bodies = [body(lower, {**symmetric(lower), **hold(lower, "z0", 2)}, young={"soft": e1, "hard": e2}, poisson=0.0),
              body(upper, symmetric(upper), {"z1": (0.0, 0.0, -P)}, young=e3, poisson=0.0)]
    r = solve_matched_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])
    top = nodes_of(upper, "z1")
    np.testing.assert_allclose(r.displacement[1][top, 2], -P * (0.5 / e1 + 0.5 / e2 + 1 / e3), rtol=1e-9)
    np.testing.assert_allclose(r.contact[0].contact_pressure, P, rtol=1e-9)


def test_weight_given_per_tetrahedron_rests_on_the_contact():
    """A block held along z by the contact alone under its own weight, of two densities (one value per tetrahedron)."""
    _, bodies, pairs = plate_and_block(symmetric, top=0.0)
    up = bodies[1].mesh
    density = np.where(up.nodes[up.tets].mean(axis=1)[:, 0] < 0.5, 7800.0, 2700.0)
    weight = np.column_stack([np.zeros((len(density), 2)), -9.81 * density])
    bodies[1] = body(up, symmetric(up), force=weight)
    r = solve_matched_contact_3d(bodies, pairs)
    total = -r.applied_force[1][:, 2].sum()
    np.testing.assert_allclose(total, 9.81 * density @ np.abs(np.linalg.det(up.nodes[up.tets[:, 1:]] - up.nodes[up.tets[:, :1]])) / 6, rtol=1e-12)
    np.testing.assert_allclose(r.contact[0].normal_force, total, rtol=1e-9)
    assert r.contact[0].pressing.all()


def corner(load=P):
    """A block in a corner: on a floor (z) and against a wall (x), both held at every node, held along y by planes at
    both its y faces; pressed on its free faces x1 and z1. Two pairs on one body, the vertices of their common edge
    on both contact areas."""
    floor = block((0, 0, -1), (2, 1, 1), (4, 2, 2), under=("z1", lambda c: c[:, 0] > 1))
    wall = block((0, 0, 0), (1, 1, 1), (2, 2, 2))
    box = block((1, 0, 0), (1, 1, 1), (2, 2, 2))
    everything = lambda m: {(i, c): 0.0 for i in range(m.num_nodes) for c in range(3)}   # noqa: E731
    bodies = [body(floor, everything(floor)), body(wall, everything(wall)),
              body(box, {**hold(box, "y0", 1), **hold(box, "y1", 1)}, {"x1": (-load, 0.0, 0.0), "z1": (0.0, 0.0, -load)},
                   poisson=0.0)]
    return box, bodies, [ContactPair3D((2, "z0"), (0, "under")), ContactPair3D((2, "x0"), (1, "x1"))]


def test_a_block_in_a_corner_presses_both_contacts_with_the_load():
    box, bodies, pairs = corner()
    r = solve_matched_contact_3d(bodies, pairs)
    for c in r.contact:
        assert c.pressing.all()
        np.testing.assert_allclose(c.contact_pressure, P, rtol=1e-9)
        np.testing.assert_allclose(c.normal_force, P, rtol=1e-9)
    edge = set(r.contact[0].nodes) & set(r.contact[1].nodes)                           # on both contact areas
    assert len(edge) == 3
    np.testing.assert_allclose(r.stress[2][:, 0, 0], -P, rtol=1e-9)
    np.testing.assert_allclose(r.stress[2][:, 2, 2], -P, rtol=1e-9)


def test_one_pair_on_two_separate_faces_and_a_body_in_no_pair():
    """A block standing on two separate strips of one floor (one pair, two faces apart), and beside them a third body
    held by its own supports, whose answer is that of galerkin.elasticity3d alone."""
    from galerkin.elasticity3d import solve_elasticity_3d
    feet = lambda c: (c[:, 0] < 0.34) | (c[:, 0] > 0.66)                                # noqa: E731
    floor = block((0, 0, -0.5), (1, 1, 0.5), (3, 2, 2), feet=("z1", feet))
    up = block((0, 0, 0), (1, 1, 1), (3, 2, 3), feet=("z0", feet))
    alone = block((3, 0, 0), (1, 1, 1), (2, 2, 2))
    own = {**hold(alone, "x0", 0, 1, 2)}
    bodies = [body(floor, {**symmetric(floor), **hold(floor, "z0", 2)}), body(up, symmetric(up), {"z1": (0.0, 0.0, -P)}),
              body(alone, own, {"x1": (0.0, 0.0, -P)})]
    r = solve_matched_contact_3d(bodies, [ContactPair3D((1, "feet"), (0, "feet"))])
    c = r.contact[0]
    np.testing.assert_allclose(c.paired_area, 2 / 3, rtol=1e-12)
    np.testing.assert_allclose(c.normal_force, P, rtol=1e-9)                            # the load on the 1 x 1 top
    ref = solve_elasticity_3d(alone, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=own,
                              traction={"x1": (0.0, 0.0, -P)})
    np.testing.assert_allclose(r.displacement[2], ref.displacement, atol=1e-9 * np.abs(ref.displacement).max())


# ---- normals of CAD faces ----------------------------------------------------------------------------------------------

def _patch(kind, u, v):
    """Points and exact unit normals of a cylinder, cone, sphere, torus or plane at parameters u, v."""
    c, s_ = np.cos(u), np.sin(u)
    if kind == "cylinder":
        return np.column_stack([2 * c, 2 * s_, v]), np.column_stack([c, s_, 0 * u])
    if kind == "cone":
        n = np.column_stack([c, s_, -0.4 * np.ones_like(u)])
        return np.column_stack([(1 + 0.4 * v) * c, (1 + 0.4 * v) * s_, v]), n / np.linalg.norm(n, axis=1)[:, None]
    if kind == "sphere":
        n = np.column_stack([np.cos(v) * c, np.cos(v) * s_, np.sin(v)])
        return 3 * n, n
    if kind == "torus":
        n = np.column_stack([np.cos(v) * c, np.cos(v) * s_, np.sin(v)])
        return np.column_stack([3 * c, 3 * s_, 0 * u]) + 0.7 * n, n
    return np.column_stack([u, v, 0 * u]), np.tile([0.0, 0.0, 1.0], (len(u), 1))


def _angle(a, b):
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.abs(np.einsum("ij,ij->i", a, b))).max()


def test_patch_normals_are_second_order_on_a_sphere():
    """Quadratic triangles through exact points of a sphere: the normal's error falls as the square of the size."""
    errors = []
    for n in (8, 16):
        t = np.linspace(0, 1, n + 1)
        a, b = np.meshgrid(t, t, indexing="ij")
        grid = lambda i, j: (0.8 * a[i, j] - 0.4, 0.8 * b[i, j] - 0.4)                  # noqa: E731
        uv = []
        for i in range(n):
            for j in range(n):
                for tri in (((i, j), (i + 1, j), (i + 1, j + 1)), ((i, j), (i + 1, j + 1), (i, j + 1))):
                    c = np.array([grid(*k) for k in tri])
                    uv.append(np.vstack([c, (c[[0, 1, 2]] + c[[1, 2, 0]]) / 2]))
        uv = np.array(uv)
        nodes = _patch("sphere", uv[..., 0].ravel(), uv[..., 1].ravel())[0].reshape(-1, 6, 3)
        bary = np.array([[0.2, 0.3, 0.5], [0.6, 0.2, 0.2]])
        flat = np.einsum("qk,fki->qfi", bary, nodes[:, :3]).reshape(-1, 3)
        exact = flat / np.linalg.norm(flat, axis=1)[:, None]                             # the sphere's normal at the foot
        errors.append(_angle(patch_normals(nodes)(flat, exact), exact))
    assert errors[0] < 1e-2 and 3.0 < errors[0] / errors[1] < 5.0


def test_a_round_pin_with_its_cylinders_normals_turns_freely():
    """The pin of the tests above given its cylinder's exact normals (radial from the z axis): its turning is found
    free."""
    core, _, bodies, pairs = pin_in_ring(False)
    vertices = core.nodes[np.unique(core.tagged_faces["core"])]
    radius = np.hypot(vertices[:, 0], vertices[:, 1])
    assert np.ptp(radius) <= 1e-12 * radius.max()                                        # the face is on that cylinder

    def normal(points, facet_normals):
        across = np.asarray(points, dtype=float) * (1.0, 1.0, 0.0)
        return across / np.linalg.norm(across, axis=1)[:, None]
    with pytest.raises(ContactHoldingError) as info, pytest.warns(CurvedContactWarning):
        solve_matched_contact_3d(bodies, pairs, normals=[normal])
    np.testing.assert_allclose(info.value.free[0], [[0, 0, 0, 0, 0, 1], [0] * 6], atol=1e-9)


def _certificate_properties(bodies, pairs, reason="lifts"):
    """A one-way row ("lifts", or "unfixed" one way) checked on itself: (largest support motion, smallest relative
    normal motion at a contact vertex, the load's work, largest relative normal motion), the motions relative to the
    largest rigid displacement of any node."""
    from galerkin import _elasticity3d
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(bodies, pairs)
    e = info.value
    assert e.reason == reason and e.one_way and len(e.free) == 1
    move = [e.free[0, b, :3] + np.cross(e.free[0, b, 3:], b_.mesh.nodes - e.centroids[b]) for b, b_ in enumerate(bodies)]
    big = max(np.abs(m).max() for m in move)
    support = max((abs(move[b][n, c]) for b, b_ in enumerate(bodies) for n, c in b_.prescribed_displacement), default=0.0)
    closing, opening = np.inf, -np.inf
    for pair in pairs:
        (si, st), (mi, _) = pair.slave, pair.master
        faces = bodies[si].mesh.tagged_faces[st]
        p = bodies[si].mesh.nodes[faces]
        n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        n /= np.linalg.norm(n, axis=1)[:, None]
        for k in range(3):                                                             # at every vertex of every face
            x = p[:, k]
            other = e.free[0, mi, :3] + np.cross(e.free[0, mi, 3:], x - e.centroids[mi])
            relative = np.einsum("ij,ij->i", other - move[si][faces[:, k]], n)
            closing, opening = min(closing, float(relative.min())), max(opening, float(relative.max()))
    work = 0.0
    for b, b_ in enumerate(bodies):
        gradients, volumes = _elasticity3d.element_geometry(b_.mesh)
        load = np.asarray(_elasticity3d.applied_load(b_.mesh, volumes, b_.body_force_density, b_.traction)).reshape(-1, 3)
        work += float((move[b] * load).sum())
    return support / big, closing / big, work, opening / big


@pytest.mark.parametrize("case", ["pulled off", "tipped outside its base", "pushed away from one wall"])
def test_the_lifts_certificate_moves_no_support_closes_no_contact_and_does_work(case):
    bodies, pairs = {"pulled off": lambda: plate_and_block(symmetric, top=P)[1:],
                     "tipped outside its base": lambda: tipping((1.5, 1.75))[1:],
                     "pushed away from one wall": lambda: walls((0,), P, 0.3)[1:]}[case]()
    support, closing, work, _ = _certificate_properties(bodies, pairs)
    assert support <= 1e-12
    assert closing >= -1e-12
    assert work > 0


def test_an_unfixed_one_way_motion_is_returned_in_its_free_sense():
    """The block beside one wall, no sideways load: the row is the motion away from the wall, signed so that it opens
    the wall's contact; it moves no support and closes no contact vertex, and the load does no work along it."""
    bodies, pairs = walls((0,), 0.0, 0.3)[1:]
    support, closing, work, opening = _certificate_properties(bodies, pairs, reason="unfixed")
    assert support <= 1e-12 and closing >= -1e-12 and opening > 0.5
    assert abs(work) <= 1e-9 * P


# ---- second order: the body's mesh a QuadraticMesh3D or a CurvedMesh3D -----------------------------------------------

def _second(meshes):
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    return [QuadraticMesh3D(m) for m in meshes]


def test_second_order_uniform_compression_is_exact():
    linear, _, pairs = column(2)
    meshes = _second(linear)
    bodies = [body(meshes[0], {**symmetric(meshes[0]), **hold(meshes[0], "z0", 2)}),
              body(meshes[1], symmetric(meshes[1]), {"z1": (0.0, 0.0, -P)})]
    r = solve_matched_contact_3d(bodies, pairs)
    c = r.contact[0]
    assert c.pressing.all() and len(c.nodes) == len(np.unique(linear[1].tagged_faces["z0"]))   # at the vertices
    np.testing.assert_allclose(c.contact_pressure, P, rtol=1e-9)
    for m, u in zip(meshes, r.displacement):
        np.testing.assert_allclose(u, uniaxial(m.nodes, E, NU), atol=1e-9 * P / E)
    for s in r.stress:
        np.testing.assert_allclose(s[:, 2, 2], -P, rtol=1e-9)


def test_second_order_materials_in_series_and_free_blocks():
    h1, h2, e1, e2 = 0.6, 1.4, 7e10, 2e11
    linear, _, pairs = column(2, height=(h1, h2))
    meshes = _second(linear)
    bodies = [body(meshes[0], {**symmetric(meshes[0]), **hold(meshes[0], "z0", 2)}, young=e1, poisson=0.0),
              body(meshes[1], symmetric(meshes[1]), {"z1": (0.0, 0.0, -P)}, young=e2, poisson=0.0)]
    r = solve_matched_contact_3d(bodies, pairs)
    top = np.unique(meshes[1].tagged_faces["z1"])
    np.testing.assert_allclose(r.displacement[1][top, 2], -P * (h1 / e1 + h2 / e2), rtol=1e-9)
    loose = [body(m, symmetric(m), {"z1": (0.0, 0.0, -P)} if k else None) for k, m in enumerate(meshes)]
    with pytest.raises(ContactHoldingError) as info:
        solve_matched_contact_3d(loose, pairs)
    np.testing.assert_allclose(info.value.free[0], [[0, 0, 1, 0, 0, 0]] * 2, atol=1e-9)


def test_second_order_curved_core_in_a_ring_gives_lames_pressure():
    """A core (E 20 GPa) in a ring (200 GPa) under outside pressure, plane strain, 32 edges round the circle, the edge
    nodes on the circles (CurvedMesh3D) and the cylinder's true normal: every vertex pressure within 5 % of Lame's
    compound-cylinder pressure (the criterion registered for the contact study's second-order curved case, 0.3 to
    0.4 % measured there), and no warning of rough pressures."""
    from galerkin.curved_mesh3d import CurvedMesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    ec, er, a, b = 2e10, 2e11, 1.0, 2.0
    k = (1 + NU) * a / (b ** 2 - a ** 2) / er
    closed = k * P * b ** 2 * (2 - 2 * NU) / (k * (a ** 2 * (1 - 2 * NU) + b ** 2) + a * (1 + NU) * (1 - 2 * NU) / ec)
    meshes = []
    for m in round_core_in_ring(uneven=0.0):
        q = QuadraticMesh3D(m)
        ends = q.linear_mesh.nodes[q.edges]
        middle = ends.mean(axis=1)
        r_ = np.linalg.norm(ends[:, :, :2], axis=2)
        for radius in (a, b):                                                         # edges along a circle follow it
            on = np.all(np.abs(r_ - radius) < 1e-9, axis=1)
            middle[on, :2] *= radius / np.linalg.norm(middle[on, :2], axis=1)[:, None]
        meshes.append(CurvedMesh3D(q, middle))
    core, ring = meshes
    plane = lambda m: {(i, 2): 0.0 for i in range(m.num_nodes)}                          # noqa: E731
    rim = np.unique(ring.tagged_faces["rim"])
    x = ring.nodes
    held = {**plane(ring), **{(int(i), 0): 0.0 for i in rim if abs(x[i, 0]) < 1e-9},
            **{(int(i), 1): 0.0 for i in rim if abs(x[i, 1]) < 1e-9}}
    c_x = core.nodes
    one = int(np.flatnonzero((np.abs(c_x[:, 1]) < 1e-9) & (c_x[:, 0] > 0.5))[0])
    bodies = [body(core, {**plane(core), (one, 1): 0.0}, young=ec),
              body(ring, held, {"rim": lambda points, normals: -P * normals}, young=er)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", CurvedContactWarning)
        r = solve_matched_contact_3d(bodies, [ContactPair3D((0, "core"), (1, "inside"))], normals=[radial])
    c = r.contact[0]
    assert c.pressing.all()
    assert np.abs(c.contact_pressure / closed - 1).max() <= 0.05


def test_contact3d_still_takes_four_node_bodies_only():
    linear, _, _ = column(2)
    q = _second(linear)
    bodies = [body(q[0], {(int(i), c): 0.0 for i in np.unique(q[0].tagged_faces["z0"]) for c in range(3)}),
              body(q[1], {(int(i), c): 0.0 for i in np.unique(q[1].tagged_faces["z1"]) for c in range(3)})]
    with pytest.raises(ValueError, match="ten-node meshes are solved by galerkin.matched_contact3d"):
        solve_frictionless_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])

def test_a_pressing_patch_is_judged_by_the_rules_of_contact3d():
    """warn_patch applies galerkin.contact3d's patch rules (patch_warnings, shared with PatchCheck.report) to a finished
    solve on matching meshes: a patch two vertices across is thin (CoarseContactWarning), one a few elements from its
    middle to its edge is coarse, one wide enough for the force but not for the pressure gives ContactPressureWarning,
    and a patch that covers the whole face says nothing."""
    import warnings
    from galerkin.contact3d import CoarseContactWarning, ContactPressureWarning
    from galerkin._contact_patch import warn_patch
    n = 41
    xs, ys = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    points = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(n * n)]) * 1e-3
    at = lambda i, j: i * n + j                                                      # noqa: E731
    facets = np.array([t for i in range(n - 1) for j in range(n - 1)
                       for t in ([at(i, j), at(i + 1, j), at(i + 1, j + 1)], [at(i, j), at(i + 1, j + 1), at(i, j + 1)])])
    nodes = np.arange(n * n)
    middle = points[at(n // 2, n // 2)]

    def said(radius):
        active = np.linalg.norm(points - middle, axis=1) <= radius * 1e-3
        pressure = np.where(active, 1.0, 0.0)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            warn_patch(0, points, facets, nodes, active, pressure, pressure)
        return [w.category for w in caught]
    assert said(0.5) == [CoarseContactWarning]                     # one vertex: fewer than 3 across
    assert said(2.5) == [CoarseContactWarning]                     # about 2.5 elements from its middle to its edge
    assert said(4.5) == [ContactPressureWarning]                   # enough for the force, not for the largest pressure
    assert said(12.5) == []
    assert said(100.0) == []                                       # the whole face presses


def test_the_weight_for_bodies_held_by_contact_changes_time_not_the_answer(monkeypatch):
    """The smaller weight of the gaps is taken when a rigid motion is held by contact alone; with the ordinary one the
    answer is the same within the pressures' tolerance, and held bodies never take it."""
    _, bodies, pairs = tipping((0.5, 0.75))
    small = solve_matched_contact_3d(bodies, pairs)
    monkeypatch.setattr(matched, "CONTACT_HELD_WEIGHT", 1.0)
    ordinary = solve_matched_contact_3d(bodies, pairs)
    a, b = small.contact[0], ordinary.contact[0]
    assert np.array_equal(a.pressing, b.pressing)
    np.testing.assert_allclose(a.contact_pressure, b.contact_pressure, atol=1e-8 * b.contact_pressure.max())
    monkeypatch.setattr(matched, "CONTACT_HELD_WEIGHT", float("nan"))               # held bodies must not read it
    _, held, held_pairs = column(2)
    r = solve_matched_contact_3d([body(held[0].mesh, {**held[0].prescribed_displacement}),
                                  body(held[1].mesh, {**held[1].prescribed_displacement,
                                                      **hold(held[1].mesh, "z1", 2, value=-1e-6)})], held_pairs)
    assert np.all(np.isfinite(r.contact[0].contact_pressure))


@pytest.mark.parametrize("case", ["held", "held by contact"])
def test_second_order_without_a_factor_gives_the_factors_answer(case):
    """before_factorization answering False: each set's ten-node system is solved by MINRES with the two-level
    cycle (no factor); the same sets, the pressures within 1e-8 of the largest and the displacements within 1e-8 of
    the largest, as with the factor. The question is asked once, with the free unknowns."""
    pytest.importorskip("pyamg")
    if case == "held":
        linear, _, pairs = column(2)
        meshes = _second(linear)
        lift = {(int(i), 2): -1e-6 * (meshes[1].nodes[i, 0] - 0.4) for i in np.unique(meshes[1].tagged_faces["z1"])}
        bodies = [body(meshes[0], {**symmetric(meshes[0]), **hold(meshes[0], "z0", 2)}),
                  body(meshes[1], {**symmetric(meshes[1]), **lift})]
    else:
        up, linear_bodies, pairs = tipping((0.5, 0.75))
        bodies = []
        for b in linear_bodies:
            q = _second([b.mesh])[0]
            held = {}
            for (node, comp), value in b.prescribed_displacement.items():
                held[(node, comp)] = value
            if b is linear_bodies[0]:
                held = hold(q, "z0", 0, 1, 2)
            else:
                held.update({(int(i), 1): 0.0 for i in np.unique(q.tagged_faces["y0"])})
            bodies.append(ElasticBody3D(q, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held, traction=b.traction))
    asked = []
    direct = solve_matched_contact_3d(bodies, pairs)
    iterated = solve_matched_contact_3d(bodies, pairs, before_factorization=lambda n: asked.append(n) or False)
    assert len(asked) == 1 and asked[0] > 0
    a, b = direct.contact[0], iterated.contact[0]
    assert np.array_equal(a.pressing, b.pressing) and a.pressing.any()
    assert case != "held" or not a.pressing.all()                                     # part of the face lifts
    np.testing.assert_allclose(b.contact_pressure, a.contact_pressure, atol=1e-8 * a.contact_pressure.max())
    for u, v in zip(direct.displacement, iterated.displacement):
        np.testing.assert_allclose(v, u, atol=1e-8 * np.abs(u).max())
    same = solve_matched_contact_3d(bodies, pairs, before_factorization=lambda n: True)      # factored: the same bits
    for u, v in zip(direct.displacement, same.displacement):
        assert np.array_equal(u, v)
    assert direct.factorized and direct.inner_iterations == 0 and same.factorized
    assert not iterated.factorized and iterated.inner_iterations > 0


class _Ticks:
    """A clock for ``matched.time``: each reading one second later."""

    def __init__(self):
        self.now = 0.0

    def monotonic(self):
        self.now += 1.0
        return self.now


@pytest.mark.parametrize("route", ["factored", "iterated"])
def test_a_duration_stops_the_solve_and_says_how_far_it_came(monkeypatch, route):
    """duration: the solve stops itself between the solves with the contact's matrix and between their iterations,
    raising ContactTimeLimitError with the seconds used, sets, solves, iterations and the set's size; a limit it keeps
    gives the same bits as none."""
    linear, bodies, pairs = column(2)
    kwargs = {}
    if route == "iterated":
        pytest.importorskip("pyamg")
        meshes = _second(linear)
        lift = {(int(i), 2): -1e-6 for i in np.unique(meshes[1].tagged_faces["z1"])}
        bodies = [body(meshes[0], {**symmetric(meshes[0]), **hold(meshes[0], "z0", 2)}),
                  body(meshes[1], {**symmetric(meshes[1]), **lift})]
        kwargs = dict(before_factorization=lambda n: False)
    free = solve_matched_contact_3d(bodies, pairs, **kwargs)
    kept = solve_matched_contact_3d(bodies, pairs, duration=1e6, **kwargs)
    for u, v in zip(free.displacement, kept.displacement):
        assert np.array_equal(u, v)
    with pytest.raises(matched.ContactTimeLimitError, match="time limit of 0 s") as stopped:
        solve_matched_contact_3d(bodies, pairs, duration=0, **kwargs)
    assert stopped.value.sets <= 1 and stopped.value.inner_solves == 0 and stopped.value.duration >= 0
    monkeypatch.setattr(matched, "time", _Ticks())
    with pytest.raises(matched.ContactTimeLimitError) as stopped:
        solve_matched_contact_3d(bodies, pairs, duration=5 if route == "factored" else 60, **kwargs)
    e = stopped.value
    assert e.duration >= 5 and e.sets >= 1 and e.set_size > 0 and len(e.history) == e.sets
    assert e.inner_solves >= 1 and (e.inner_iterations > 0) == (route == "iterated")
    for bad, kind in ((-1.0, ValueError), (float("inf"), ValueError), ("10", TypeError), (True, TypeError)):
        with pytest.raises(kind, match="duration"):
            solve_matched_contact_3d(bodies, pairs, duration=bad)


def test_the_conical_rule_is_exact_to_its_degree_with_positive_weights_inside():
    """The volume rule of a contact solve's curved elements: n^3 points exact to degree 2 n - 1 on the tetrahedron
    (every monomial of the barycentric coordinates against its closed form), every weight positive, every point inside;
    the contact solve's curved bulk takes n = 3 (27 points, degree 5) where curved elements alone take degree 3."""
    import itertools
    import math
    from galerkin._curved_bulk3d import CurvedBulk
    from galerkin.core.quadrature import tetrahedron_conical_rule
    from galerkin.matched_contact3d import VOLUME_RULE_N, ContactCurvedBulk
    for n in (1, 2, 3, 4):
        bary, weights = tetrahedron_conical_rule(n)
        assert bary.shape == (n ** 3, 4) and weights.min() > 0 and bary.min() > 0
        np.testing.assert_allclose(bary.sum(axis=1), 1.0, atol=1e-15)
        for e in itertools.product(range(2 * n), repeat=4):
            if sum(e) > 2 * n - 1:
                continue
            exact = math.prod(math.factorial(k) for k in e) * 6 / math.factorial(sum(e) + 3)
            assert abs(weights @ np.prod(bary ** np.array(e), axis=1) - exact) < 1e-15, (n, e)
    assert VOLUME_RULE_N == 3
    np.testing.assert_array_equal(ContactCurvedBulk.bary, tetrahedron_conical_rule(3)[0])
    assert len(CurvedBulk.weights) == 8                                                  # curved elements alone: unchanged


def test_normals_pointing_out_on_the_whole_are_taken_though_some_points_turn_far():
    """The engine checks the sign once for a pair, by the area: normals whose area-weighted cosine with the faces'
    normals is positive are taken even where some points lie far past a right angle from their facet (here 140 degrees
    at every seventh point, as slivers at a cone's apex can), and the same normals turned over are refused."""
    _, bodies, pairs = column(2)
    tilt = np.radians(140.0)

    def turned(points, facet):
        n = np.array(facet, dtype=float)
        some = np.arange(len(n)) % 7 == 0
        side = np.cross(n[some], [1.0, 0.0, 0.0])
        side /= np.linalg.norm(side, axis=1)[:, None]
        n[some] = np.cos(tilt) * n[some] + np.sin(tilt) * side
        return n
    solve_matched_contact_3d(bodies, pairs, normals=[turned])
    with pytest.raises(ValueError, match="point out of the slave"):
        solve_matched_contact_3d(bodies, pairs, normals=[lambda p, f: -turned(p, f)])
