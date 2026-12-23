# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The geometry and pair forces of contact between deformable bodies (galerkin._pair_contact), in isolation.

Closest points against brute-force sampling, the outward winding of tagged faces, the momentum of the pair forces,
ties and pseudo-normals at shared edges, the node exactly on a surface, the rim, the thin-body rules, the order of
the declaration, and the Gershgorin frequency against the exact eigenvalue of the pair springs.
"""

import numpy as np
import pytest

from galerkin import _pair_contact as pc
from galerkin.mesh3d import box_mesh


def _two_blocks(nx_lower=2, nx_upper=3, overlap=1e-3, shift=(0.0, 0.0)):
    """A lower block [0, 1]^2 x [0, 0.5] and an upper block shifted up by 0.5 - overlap, as one mesh."""
    lower = box_mesh(1.0, 1.0, 0.5, nx_lower, nx_lower, 1)
    upper = box_mesh(1.0, 1.0, 0.5, nx_upper, nx_upper, 1)
    nodes = np.concatenate([lower.nodes, upper.nodes + [shift[0], shift[1], 0.5 - overlap]])
    off = lower.num_nodes
    tets = np.concatenate([lower.tets, upper.tets + off])
    tagged = {"lower_top": lower.tagged_faces["z1"], "upper_bottom": upper.tagged_faces["z0"] + off}
    from galerkin.mesh3d import Mesh3D
    mesh = Mesh3D(nodes, tets, tagged_faces=tagged)
    mass = np.zeros(mesh.num_nodes)
    vol = np.abs(np.einsum("ti,ti->t", np.cross(nodes[tets[:, 1]] - nodes[tets[:, 0]],
                                                nodes[tets[:, 2]] - nodes[tets[:, 0]]),
                           nodes[tets[:, 3]] - nodes[tets[:, 0]]))/6
    np.add.at(mass, tets, np.repeat(vol[:, None]/4, 4, axis=1))
    return mesh, mass


def test_closest_points_against_sampling():
    rng = np.random.default_rng(1)
    a, b, c = (rng.standard_normal((300, 3)) for _ in range(3))
    p = 1.5*rng.standard_normal((300, 3))
    w, feature = pc.closest_points(p, a, b, c)
    assert np.allclose(w.sum(axis=1), 1.0) and np.all(w >= -1e-12)
    x = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
    d = np.linalg.norm(p - x, axis=1)
    s = np.linspace(0, 1, 121)
    u, v = np.meshgrid(s, s)
    keep = (u + v) <= 1
    u, v = u[keep], v[keep]
    for i in range(300):
        q = a[i] + u[:, None]*(b[i] - a[i]) + v[:, None]*(c[i] - a[i])
        assert d[i] <= np.min(np.linalg.norm(q - p[i], axis=1)) + 1e-12
    # the features: a vertex has one weight 1, an edge one weight 0
    assert np.all(np.isclose(w[(feature >= 1) & (feature <= 3)].max(axis=1), 1.0))
    assert np.all(np.isclose(w[feature >= 4].min(axis=1), 0.0))


def test_tagged_faces_are_wound_outward():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    for tag, axis, sign in (("z0", 2, -1), ("z1", 2, 1), ("x0", 0, -1)):
        n, _, _, _ = pc._Tag(mesh.tagged_faces[tag], mesh.num_nodes).frame(mesh.nodes)
        assert np.allclose(n[:, axis], sign)


def _contact(mesh, mass, pairs=None, kappa=1.0):
    return pc.PairContact(mesh, mass, pairs or {("lower_top", "upper_bottom"): 0.0}, kappa, 1e4)


def _pressed(mesh, depth, noise=0.0, seed=0):
    """A displacement that moves the upper block down by depth, with optional noise everywhere."""
    u = noise*np.random.default_rng(seed).standard_normal((mesh.num_nodes, 3))
    u[mesh.nodes[:, 2] > 0.50005, 2] -= depth                  # the upper block only (it starts at 0.5001 or above)
    return u


def _approach(c, mesh, depth, noise=0.0):
    """Start apart (state from the separated mesh) and press to depth in one step: (state, step outputs)."""
    z = np.zeros((mesh.num_nodes, 3))
    state = c.step(z, z, c.initial_state())[0]
    u = _pressed(mesh, depth, noise)
    return c.step(z, u, state), u


def test_pair_forces_conserve_momentum_and_moment():
    mesh, mass = _two_blocks(shift=(0.13, -0.07), overlap=-1e-4)
    c = _contact(mesh, mass)
    (state, f, energy, _, gap, omega), u = _approach(c, mesh, 1.1e-3, noise=1e-5)
    f = f.reshape(-1, 3)
    formed = state["status"] == pc.PAIRED
    assert formed.sum() > 10 and energy > 0 and gap < 0
    assert np.linalg.norm(f.sum(axis=0)) <= 1e-12*np.abs(f).sum()
    x = mesh.nodes + u
    moment = np.cross(x, f).sum(axis=0)
    assert np.linalg.norm(moment) <= 1e-12*np.abs(f).sum()*np.abs(x).max()


def test_the_declaration_order_does_not_change_a_bit():
    mesh, mass = _two_blocks(shift=(0.1, 0.2), overlap=-1e-4)
    one = _contact(mesh, mass, {("lower_top", "upper_bottom"): 0.3})
    two = _contact(mesh, mass, {("upper_bottom", "lower_top"): 0.3})
    a = _approach(one, mesh, 1.1e-3, noise=1e-5)[0]
    b = _approach(two, mesh, 1.1e-3, noise=1e-5)[0]
    assert np.any(a[0]["status"] == pc.PAIRED)
    assert np.array_equal(a[1], b[1]) and a[2] == b[2] and a[3] == b[3] and a[5] == b[5]


def test_a_node_over_a_shared_edge_takes_the_lowest_triangle_and_the_edge_normal():
    # a flat 2-triangle square as the master tag and one slave node just below its diagonal
    from galerkin.mesh3d import Mesh3D
    nodes = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, -1.0],      # master pyramid
                      [0.5, 0.5, -1e-3], [0.6, 0.5, 0.5], [0.5, 0.6, 0.5], [0.5, 0.5, 0.8]], float)
    tets = np.array([[0, 1, 2, 4], [0, 2, 3, 4], [5, 6, 7, 8]])
    tagged = {"m": np.array([[0, 1, 2], [0, 2, 3]]), "s": np.array([[5, 7, 6]])}
    mesh = Mesh3D(nodes, tets, tagged_faces=tagged)
    mass = np.ones(len(nodes))
    c = pc.PairContact(mesh, mass, {("m", "s"): 0.0}, 1.0, 1.0)
    tri, masters, phi, gap, normal, edge = c._project(nodes, nodes, 0.0)
    slot = int(np.flatnonzero((c.node == 5) & (c.pass_of == 1))[0])       # pass s -> m: node 5 against m
    assert tri[slot] == 0                                                   # equal distance to both: the lowest
    assert np.isclose(gap[slot], -1e-3)
    assert np.allclose(normal[slot], [0, 0, 1.0])                          # pushed out of the master, upward


def test_a_node_exactly_on_the_surface_takes_the_pseudo_normal_and_zero_gap():
    mesh, mass = _two_blocks(nx_lower=2, nx_upper=2, overlap=0.0)
    c = _contact(mesh, mass)
    tri, masters, phi, gap, normal, edge = c._project(mesh.nodes, mesh.nodes, 0.0)
    on = (tri >= 0) & (gap == 0.0)
    assert on.sum() >= 9
    assert np.all(np.isclose(np.abs(normal[on][:, 2]), 1.0))


def test_a_node_beside_the_rim_gets_no_pair():
    mesh, mass = _two_blocks(nx_lower=2, nx_upper=2, overlap=-1e-4, shift=(0.6, 0.0))
    c = _contact(mesh, mass)
    state = _approach(c, mesh, 1.1e-3)[0][0]
    upper_slots = np.flatnonzero(c.pass_of == 1)          # upper_bottom nodes against lower_top
    x = mesh.nodes[c.node[upper_slots]]
    beyond = x[:, 0] > 1.0 + 1e-9
    assert beyond.any()
    assert not np.any(state["status"][upper_slots][beyond] == pc.PAIRED)
    assert np.all(state["status"][upper_slots][~beyond] == pc.PAIRED)


def test_thin_bodies_a_deep_first_detection_does_not_form_a_pair_and_a_deep_pair_stops():
    # 0.05 apart (beyond the capture box: not detected), then 0.2 deep in one step: a first detection deeper than
    # 0.25 of the 0.5 edges forms no pair
    mesh, mass = _two_blocks(nx_lower=2, nx_upper=2, overlap=-0.05)
    c = _contact(mesh, mass)
    z = np.zeros((mesh.num_nodes, 3))
    state = c.step(z, z, c.initial_state())[0]
    assert np.all(state["status"] == pc.NONE)
    state = c.step(z, _pressed(mesh, 0.25), state)[0]
    assert not np.any(state["status"] == pc.PAIRED) and np.any(state["status"] == pc.REJECTED)
    # a pair formed while shallow and driven deeper than half an edge stops by name
    mesh, mass = _two_blocks(nx_lower=2, nx_upper=2, overlap=-1e-4)
    c = _contact(mesh, mass)
    (state, *_), u = _approach(c, mesh, 0.01)
    assert np.any(state["status"] == pc.PAIRED)
    with pytest.raises(pc.PairTooDeep):
        c.step(u, _pressed(mesh, 0.3), state)


def test_the_gershgorin_frequency_bounds_the_pair_springs():
    mesh, mass = _two_blocks(shift=(0.11, 0.05), overlap=-1e-4)
    c = _contact(mesh, mass)
    (state, f, energy, _, gap, omega_sq), u = _approach(c, mesh, 1.1e-3)
    formed = np.flatnonzero(state["status"] == pc.PAIRED)
    n = mesh.num_nodes
    K = np.zeros((n, n))
    for s in formed:
        idx = np.concatenate([[c.node[s]], state["masters"][s]])
        b = np.concatenate([[1.0], -state["phi"][s]])
        K[np.ix_(idx, idx)] += c.k[s]*np.outer(b, b)
    lam = np.linalg.eigvalsh(K/np.sqrt(np.outer(mass, mass)))[-1]
    assert omega_sq >= lam*(1 - 1e-12) and omega_sq <= 8*lam
