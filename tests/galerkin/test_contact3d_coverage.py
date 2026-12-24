"""Large-sliding 3D contact that the slave surface does not resolve, a turned body, and mesh lines that coincide.

F1: a rigid sphere (R 50, pressed 0.02, contact radius a = 1) on a block 10 x 10 x 5. With slave faces of 2.5a the
large-sliding solve finds no contact while the sphere is inside the block: refused (MissedContactError); with 1.67a a patch of
one node carries 1.9 times the Hertz force where 0.5a gives 1.33 (CoarseContactWarning); 0.5a is silent. (The
small-sliding solvers have their own check, tests/galerkin/test_contact3d.py.)
F2: a wheel sector rolled on a rigid plane by the large-sliding solver (linear in the strain): ContactRotationWarning.
F3: blocks whose mesh lines coincide settle on a fixed clip topology, checked on the topology clipped again.
"""
import warnings

import numpy as np
import pytest

from galerkin.contact3d import (CoarseContactWarning, ContactLoadStep3D, ContactPair3D, ContactRotationWarning,
                                ElasticBody3D, MissedContactError, MissedContactWarning, RigidSurface3D, solve_large_sliding_contact_3d,
                                solve_large_sliding_frictional_contact_3d)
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


def _sphere(n, cx=0.0, cy=0.0):
    body, pair = _block(n), ContactPair3D((0, "z1"), _cap(cx, cy))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        force = solve_large_sliding_contact_3d([ContactLoadStep3D([body], [pair])]).steps[0].contact[0].contact_force
    return -force[2] / P_HERTZ, {w.category for w in caught}


def test_a_sphere_between_coarse_slave_nodes_that_is_not_felt_is_refused():
    body, pair = _block(4), ContactPair3D((0, "z1"), _cap())   # slave faces 2.5a: inside the block, no force
    with pytest.raises(MissedContactError, match=r"^contact pair 0, step 0: .*no step finds contact"):
        solve_large_sliding_contact_3d([ContactLoadStep3D([body], [pair])])


def test_a_patch_of_few_nodes_warns():
    ratio, said = _sphere(6)                                 # slave faces 1.67a: one active node, 1.87 P_Hertz
    assert ratio > 1.5
    assert said == {CoarseContactWarning}


def test_a_resolved_sphere_is_silent():
    ratio, said = _sphere(20)                                # 0.5a: 9 to 12 active nodes
    assert 1.3 < ratio < 1.4                                 # the thin block (5 a) is stiffer than the half-space
    assert not said & {CoarseContactWarning, MissedContactWarning}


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
        warnings.simplefilter("ignore", CoarseContactWarning)
        solve_large_sliding_contact_3d(_wheel(0.0, 1))
    with pytest.warns(ContactRotationWarning, match="as a whole 0.0"):
        warnings.simplefilter("ignore", CoarseContactWarning)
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
    assert exact.fixed_topology and not offset.fixed_topology
    scale = max(np.abs(u).max() for u in offset.displacement)
    assert max(np.abs(a - b).max() for a, b in zip(exact.displacement, offset.displacement)) <= 1e-8 * scale


def test_the_frictional_solver_refuses_it_too():
    body, pair = _block(4), ContactPair3D((0, "z1"), _cap())
    with pytest.raises(MissedContactError):
        solve_large_sliding_frictional_contact_3d([ContactLoadStep3D([body], [pair])], friction_coefficient=0.3)


def _down(nodes, tris):
    nodes, tris = np.asarray(nodes, float), np.asarray(tris)
    up = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])[:, 2] > 0
    tris[up] = tris[up][:, [0, 2, 1]]
    return nodes, tris


def test_a_ridge_without_a_vertex_inside_the_block_is_refused():
    """A rigid ridge along y, apex 0.02 deep between two node lines, slopes 0.1, ends 25 m outside the block: no
    master vertex lies inside, only its edge and faces."""
    h = 10.0 / 8
    x0 = -5 + 4 * h + h / 2
    nodes, tris = _down([[x, y, -0.02 + 0.1 * abs(x - x0)] for x in (x0 - 25, x0, x0 + 25) for y in (-30, 30)],
                        [[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3]])
    with pytest.raises(MissedContactError):
        solve_large_sliding_contact_3d([ContactLoadStep3D([_block(8)], [ContactPair3D(
            (0, "z1"), RigidSurface3D(nodes, tris))])])


def test_a_line_contact_one_node_wide_warns():
    """A rigid cylinder (R 10, 0.02 deep) with its axis over a node line: 9 active nodes in one line, 1.19e8 N."""
    x = np.linspace(-3, 3, 241)
    nodes = [[xi, yi, 10 - np.sqrt(100 - xi * xi) - 0.02] for xi in x for yi in (-6.0, 6.0)]
    tris = [t for i in range(len(x) - 1) for t in ([2 * i, 2 * i + 2, 2 * i + 3], [2 * i, 2 * i + 3, 2 * i + 1])]
    nodes, tris = _down(nodes, tris)
    m = box_mesh(10.0, 10.0, 5.0, 16, 8, 6)
    mesh = Mesh3D(m.nodes + np.array([-5.0, -5.0, -5.0]), m.tets, tagged_faces=m.tagged_faces)
    body = ElasticBody3D(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement={
        (int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)})
    with pytest.warns(CoarseContactWarning, match="one slave node wide"):
        solve_large_sliding_contact_3d([ContactLoadStep3D([body], [ContactPair3D((0, "z1"), RigidSurface3D(nodes, tris))])])


def test_a_bent_strip_warns_although_it_does_not_turn_as_a_whole():
    """A strip 1 x 0.1 x 0.05 clamped at both ends, pressed by one thickness at mid-span by a rigid cylinder (R 0.3):
    its elements turn by 0.15 rad, the body as a whole by 1.4e-4 rad."""
    m = box_mesh(1.0, 0.1, 0.05, 40, 4, 2)
    mesh = Mesh3D(m.nodes + np.array([-0.5, -0.05, -0.05]), m.tets, tagged_faces=m.tagged_faces)
    ends = np.unique(np.concatenate([mesh.tagged_faces["x0"].ravel(), mesh.tagged_faces["x1"].ravel()]))
    body = ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=0.0,
                         prescribed_displacement={(int(i), c): 0.0 for i in ends for c in range(3)})
    x = np.linspace(-0.25, 0.25, 101)
    nodes = [[xi, yi, 0.3 - np.sqrt(0.09 - xi * xi)] for xi in x for yi in (-0.1, 0.1)]
    tris = [t for i in range(len(x) - 1) for t in ([2 * i, 2 * i + 2, 2 * i + 3], [2 * i, 2 * i + 3, 2 * i + 1])]
    nodes, tris = _down(nodes, tris)
    steps = [ContactLoadStep3D([body], [ContactPair3D((0, "z1"), RigidSurface3D(
        nodes, tris, prescribed_displacement=(0, 0, -0.05 * k / 4)))]) for k in range(1, 5)]
    with pytest.warns(ContactRotationWarning, match="95th percentile"):
        solve_large_sliding_contact_3d(steps)


def test_a_ridge_deeper_than_one_slave_face_is_refused():
    """The same ridge 1.5 deep with slopes 4 on 8 x 8 cells (slave faces 1.25): its overlap crosses the slave faces
    deeper than one face size, and was dropped."""
    h = 10.0 / 8
    x0 = -5 + 4 * h + h / 2
    nodes, tris = _down([[x, y, -1.5 + 4 * abs(x - x0)] for x in (x0 - 25, x0, x0 + 25) for y in (-30, 30)],
                        [[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3]])
    with pytest.raises(MissedContactError):
        solve_large_sliding_contact_3d([ContactLoadStep3D([_block(8)], [ContactPair3D(
            (0, "z1"), RigidSurface3D(nodes, tris))])])
