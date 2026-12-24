"""3D contact that the slave surface does not resolve, a body turned by large sliding, and mesh lines that coincide.

F1: a rigid sphere (R 50, pressed 0.02, contact radius a = 1) on a block 10 x 10 x 5. With slave faces of 2.5a and
more the solve finds no contact while the sphere is inside the block (ContactPenetrationWarning); with 1a to 2a a
patch of one to four nodes carries up to 1.9 times the Hertz force where 0.5a gives 1.33 (ContactPatchWarning); 0.5a
is silent.
F2: a wheel sector rolled on a rigid plane by the large-sliding solver (linear in the strain): ContactRotationWarning.
F3: blocks whose mesh lines coincide settle on a fixed clip topology, checked on the topology clipped again.
"""
import warnings

import numpy as np
import pytest

from galerkin.contact3d import (ContactLoadStep3D, ContactPair3D, ContactPatchWarning, ContactPenetrationWarning,
                                ContactRotationWarning, ElasticBody3D, RigidSurface3D, solve_frictionless_contact_3d,
                                solve_large_sliding_contact_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

R, DEPTH, E, NU = 50.0, 0.02, 1e9, 0.3
P_HERTZ = 4 / 3 * E / (1 - NU ** 2) * np.sqrt(R) * DEPTH ** 1.5


def _block(n):
    m = box_mesh(10.0, 10.0, 5.0, n, n, max(2, n // 2))
    mesh = Mesh3D(m.nodes + np.array([-5.0, -5.0, -5.0]), m.tets, tagged_faces=m.tagged_faces)
    fixed = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    return ElasticBody3D(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed)


def _cap(cx=0.0, cy=0.0):
    g = np.linspace(-2.5, 2.5, 41)
    X, Y = np.meshgrid(g + cx, g + cy, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    nodes = np.column_stack([pts, R - np.sqrt(R ** 2 - ((pts - [cx, cy]) ** 2).sum(axis=1)) - DEPTH])
    k = lambda i, j: i * len(g) + j
    I, J = (v.ravel() for v in np.meshgrid(np.arange(len(g) - 1), np.arange(len(g) - 1), indexing="ij"))
    tris = np.concatenate([np.stack([k(I, J), k(I + 1, J + 1), k(I, J + 1)], 1),
                           np.stack([k(I, J), k(I + 1, J), k(I + 1, J + 1)], 1)])
    up = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])[:, 2] > 0
    tris[up] = tris[up][:, [0, 2, 1]]
    return RigidSurface3D(nodes, tris)


def _sphere(n, cx=0.0, cy=0.0, large=False):
    body, pair = _block(n), ContactPair3D((0, "z1"), _cap(cx, cy))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if large:
            force = solve_large_sliding_contact_3d([ContactLoadStep3D([body], [pair])]).steps[0].contact[0].contact_force
        else:
            force = solve_frictionless_contact_3d([body], [pair]).contact[0].contact_force
    return -force[2] / P_HERTZ, {w.category for w in caught}


@pytest.mark.parametrize("large", [False, True])
def test_a_sphere_between_coarse_slave_nodes_is_not_felt_and_warns(large):
    ratio, said = _sphere(4, large=large)                   # slave faces 2.5a
    assert abs(ratio) < 1e-12                                # inside the block, no force: the failure the warning names
    assert ContactPenetrationWarning in said


def test_a_patch_of_few_nodes_warns():
    ratio, said = _sphere(6)                                 # slave faces 1.67a: one active node, 1.87 P_Hertz
    assert ratio > 1.5
    assert said == {ContactPatchWarning}


def test_a_resolved_sphere_is_silent():
    ratio, said = _sphere(20)                                # 0.5a: 9 to 12 active nodes
    assert 1.3 < ratio < 1.4                                 # the thin block (5 a) is stiffer than the half-space
    assert not said & {ContactPatchWarning, ContactPenetrationWarning}


def _wheel(phi_end, steps):
    g = box_mesh(1.0, 0.2, 1.0, 20, 2, 4)
    a = 0.6 * (g.nodes[:, 0] * 2 - 1)
    y0 = 1 - np.cos(a)
    p = np.column_stack([np.sin(a), g.nodes[:, 1] - 0.1, y0 + (0.35 - y0) * g.nodes[:, 2]])
    mesh = Mesh3D(p, g.tets, tagged_faces=g.tagged_faces)
    top = np.unique(mesh.tagged_faces["z1"])

    def held(phi, d):
        c, s = np.cos(phi), np.sin(phi)
        x = (p[top] - [0, 0, 1]) @ np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]).T + [phi, 0, 1 - d]
        return {(int(i), k): float(v) for i, row in zip(top, x - p[top]) for k, v in enumerate(row)}

    plane = RigidSurface3D([[-3, -1, 0], [3, -1, 0], [3, 1, 0], [-3, 1, 0]], [[0, 1, 2], [0, 2, 3]])
    path = [(0.0, 0.01)] + [(phi_end * k / steps, 0.01) for k in range(1, steps + 1)]
    return [ContactLoadStep3D([ElasticBody3D(mesh, youngs_modulus=1e6, poisson_ratio=0.3,
                                             prescribed_displacement=held(phi, d))],
                              [ContactPair3D((0, "z0"), plane)]) for phi, d in path]


def test_a_rolled_body_warns_and_a_pressed_one_does_not():
    with warnings.catch_warnings():
        warnings.simplefilter("error", ContactRotationWarning)
        warnings.simplefilter("ignore", ContactPatchWarning)
        solve_large_sliding_contact_3d(_wheel(0.0, 1))
    with pytest.warns(ContactRotationWarning, match="turns by 0.0"):
        warnings.simplefilter("ignore", ContactPatchWarning)
        solve_large_sliding_contact_3d(_wheel(0.05, 2))


def _stacked(shift):
    def box(lo, size, cells):
        m = box_mesh(*size, *cells)
        return Mesh3D(m.nodes + np.asarray(lo, float), m.tets, tagged_faces=m.tagged_faces)
    lo = box((-1.0, -1.0, -0.5), (2.0, 2.0, 0.5), (8, 8, 2))
    up = box((-0.5 + shift, -0.5, 0.0), (1.0, 1.0, 0.5), (4, 4, 2))
    fl = {(int(i), c): 0.0 for i in np.unique(lo.tagged_faces["z0"]) for c in range(3)}
    fu = {(int(i), c): (-1e-3 if c == 2 else 0.0) for i in np.unique(up.tagged_faces["z1"]) for c in range(3)}
    bodies = [ElasticBody3D(up, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fu),
              ElasticBody3D(lo, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fl)]
    return solve_large_sliding_contact_3d([ContactLoadStep3D(bodies, [ContactPair3D((0, "z0"), (1, "z1"))])]).steps[0]


def test_coinciding_mesh_lines_settle_on_a_fixed_topology():
    exact, offset = _stacked(0.0), _stacked(1e-9)
    assert exact.frozen_topology_steps >= 1 and offset.frozen_topology_steps == 0
    scale = max(np.abs(u).max() for u in offset.displacement)
    assert max(np.abs(a - b).max() for a, b in zip(exact.displacement, offset.displacement)) <= 1e-8 * scale
