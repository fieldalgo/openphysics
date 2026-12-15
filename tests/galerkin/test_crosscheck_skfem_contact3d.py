# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact3d against stored scikit-fem values (same meshes, same discretisation).

The record reference_values/scikit-fem/contact3d_mortar.json holds an independent solve written before this engine
existed, by a separate author, from the written case definition only: scikit-fem 12.0.2's P1 tetrahedral stiffness
(PyPI wheel) and an independently written 3D mortar assembly (projection, clipping, degree-2 fan rule); the
active-set rule is the same written rule. Cases: a two-material nonmatching patch (Q2), a quarter Hertz block under
a rigid paraboloid (H6, its prescribed displacements stored with the record) and a curved elastic master (L).
Registered criterion (before any engine value): displacement, multipliers and contact force each within 1e-8
relative, and the same final active set. The meshes are rebuilt here and checked through their SHA-256 first.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.contact3d import ContactPair3D, ElasticBody3D, RigidSurface3D, solve_frictionless_contact_3d
from galerkin.mesh3d import Mesh3D, box_mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
P = 1e6


@pytest.fixture(scope="module")
def record():
    return load_reference(HERE / "contact3d_mortar.json")


def sha256(nodes, cells):
    return hashlib.sha256(np.ascontiguousarray(nodes, "<f8").tobytes()
                          + np.ascontiguousarray(cells, "<i8").tobytes()).hexdigest()


def mapped(cells, mapping):
    """Kuhn box of the unit cube with cells (nx, ny, nz), nodes mapped."""
    m = box_mesh(1.0, 1.0, 1.0, *cells)
    nodes = mapping(m.nodes)
    return Mesh3D(nodes, m.tets, tagged_faces=m.tagged_faces)


def held(mesh, tag, values):
    return {(int(i), c): float(values[i, c]) for i in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def case_q2():
    lo = mapped((5, 4, 3), lambda s: s * [1, 1, .5])
    up = mapped((3, 5, 2), lambda s: s * [1, 1, .5] + [0, 0, .5])
    u_lo = np.column_stack([.3 * P * lo.nodes[:, 0] / 1e9, .3 * P * lo.nodes[:, 1] / 1e9, -P * lo.nodes[:, 2] / 1e9])
    u_up = np.column_stack([.2 * P * up.nodes[:, 0] / 3e9, .2 * P * up.nodes[:, 1] / 3e9,
                            -P * (up.nodes[:, 2] - .5) / 3e9 - P * .5 / 1e9])
    bodies = [ElasticBody3D(lo, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held(lo, "z0", u_lo)),
              ElasticBody3D(up, youngs_modulus=3e9, poisson_ratio=.2, prescribed_displacement=held(up, "z1", u_up))]
    return bodies, ContactPair3D((0, "z1"), (1, "z0")), None


def case_h6(record):
    h = record.inputs["H6"]["hertz"]
    a, R, delta, side, n, H = h["a"], h["R"], h["delta"], h["side"], h["n"], h["rigid_spacing"]
    block = mapped((n, n, n), lambda s: (s - [0, 0, 1]) * side)
    rows = record.arrays["H6_prescribed_displacement"]
    fixed = {(int(i), int(c)): float(v) for i, c, v in rows}
    m = int(np.ceil(1.4 * side / H)) + 1
    g = -0.2 * side + 0.37 * H + H * np.arange(m)
    gx, gy = np.meshgrid(g, g, indexing="ij")
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    nodes = np.column_stack([pts, (pts ** 2).sum(axis=1) / (2 * R) - delta])
    k = lambda i, j: i * m + j  # noqa: E731
    i, j = (v.ravel() for v in np.meshgrid(np.arange(m - 1), np.arange(m - 1), indexing="ij"))
    tris = np.concatenate([np.stack([k(i, j), k(i, j + 1), k(i + 1, j + 1)], 1),
                           np.stack([k(i, j), k(i + 1, j + 1), k(i + 1, j)], 1)])
    up = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])[:, 2] > 0
    tris[up] = tris[up][:, [0, 2, 1]]
    assert sha256(nodes, tris) == record.inputs["H6"]["rigid_sha256"]
    body = ElasticBody3D(block, youngs_modulus=h["E"], poisson_ratio=h["nu"], prescribed_displacement=fixed)
    return [body], ContactPair3D((0, "z1"), RigidSurface3D(nodes, tris)), a


def case_l():
    lo = mapped((6, 6, 3), lambda s: s * [1, 1, .5] - [0, 0, .5])

    def lens(s):
        bottom = 0.1 * ((s[:, 0] - .5) ** 2 + (s[:, 1] - .5) ** 2)
        return np.column_stack([s[:, 0], s[:, 1], bottom + (0.5 - bottom) * s[:, 2]])
    up = mapped((5, 7, 3), lens)
    bodies = [ElasticBody3D(lo, youngs_modulus=1e9, poisson_ratio=.3,
                            prescribed_displacement=held(lo, "z0", np.zeros((lo.num_nodes, 3)))),
              ElasticBody3D(up, youngs_modulus=2e9, poisson_ratio=.25,
                            prescribed_displacement=held(up, "z1", np.tile([0, 0, -.02], (up.num_nodes, 1))))]
    return bodies, ContactPair3D((0, "z1"), (1, "z0")), None


@pytest.mark.parametrize("case", ["Q2", "H6", "L"])
def test_matches_stored_scikit_fem_values(record, case):
    bodies, pair, _ = {"Q2": case_q2, "L": case_l}[case]() if case != "H6" else case_h6(record)
    shas = record.inputs[case]["mesh_sha256"]
    assert [sha256(b.mesh.nodes, b.mesh.tets) for b in bodies] == shas
    result = solve_frictionless_contact_3d(bodies, [pair])
    a = record.arrays
    for k, u in enumerate(result.displacement):
        stored = a[f"{case}_displacement_body{k}"]
        assert stored.shape == (len(u), 6)
        assert np.abs(u - stored[:, 3:]).max() <= 1e-8 * np.abs(stored[:, 3:]).max()
    c = result.contact[0]
    slave_nodes = bodies[0].mesh.nodes
    stored = a[f"{case}_contact_pressure"]
    mine = dict(zip(map(tuple, np.round(slave_nodes[c.nodes], 14)), c.contact_pressure))
    assert len(mine) == len(stored)
    lam = np.array([mine[tuple(xyz)] for xyz in np.round(stored[:, :3], 14)])
    assert np.abs(lam - stored[:, 3]).max() <= 1e-8 * stored[:, 3].max()
    force = a[f"{case}_contact_force_on_slave"]
    assert np.linalg.norm(c.contact_force - force) <= 1e-8 * np.linalg.norm(force)
    act = a[f"{case}_active"]
    assert ({tuple(x) for x in np.round(slave_nodes[c.active], 14)}
            == {tuple(x) for x in np.round(act[act[:, 3] == 1, :3], 14)})
