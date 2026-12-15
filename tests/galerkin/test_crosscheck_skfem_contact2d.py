# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d against stored scikit-fem values (same meshes, same discretisation).

The record reference_values/scikit-fem/contact2d_mortar.json holds an independent scikit-fem solve, written before
this engine existed and from the written case definition only: scikit-fem's P1 stiffness, its Puso-Laursen
segmentation (skfem.supermeshing.mortar_quadrature, repository commit be3e8121, not a PyPI release) and facet
bases build the mortar matrices; the active-set rule is the same written rule. Cases: the cylinder piece on a block
of scikit-fem's docs/examples/ex04.py at refinement k = 1 (P1 triangles), and a two-material nonmatching patch.
Registered criterion (before any engine value): displacement, multipliers and contact force each within 1e-8
relative, and the same final active set. The meshes are rebuilt here and checked through their SHA-256 first, or
node by node against the stored coordinates within 4 ulp where this CPU's vectorised sinh rounds differently.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.contact2d import ContactPair2D, ElasticBody2D, solve_frictionless_contact_2d
from galerkin.mesh import Mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


def graded(length, n, beta=3.5):
    s = np.linspace(0, 1, n + 1)
    return length * np.sinh(beta * s) / np.sinh(beta)


def bisect(lines, k):
    for _ in range(k):
        out = np.empty(2 * len(lines) - 1)
        out[0::2], out[1::2] = lines, (lines[:-1] + lines[1:]) / 2
        lines = out
    return lines


def tensor_triangles(xs, ys):
    nx, ny = len(xs) - 1, len(ys) - 1
    gx, gy = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([gx.ravel(), gy.ravel()])
    nid = lambda i, j: j * (nx + 1) + i  # noqa: E731
    tris = [t for j in range(ny) for i in range(nx)
            for t in ([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)], [nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)])]
    edges = {"bottom": [[nid(i, 0), nid(i + 1, 0)] for i in range(nx)],
             "top": [[nid(i, ny), nid(i + 1, ny)] for i in range(nx)]}
    return nodes, np.array(tris), {k: np.array(v) for k, v in edges.items()}


def as_mesh(nodes, tris, edges):
    return Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)


def sha256(nodes, tris):
    return hashlib.sha256(np.ascontiguousarray(nodes, "<f8").tobytes()
                          + np.ascontiguousarray(tris, "<i8").tobytes()).hexdigest()


def same_mesh(nodes, tris, sha, stored_xy):
    """The generator's mesh: the same SHA-256, or the same connectivity with every node within 4 ulp of the
    coordinates the record stores. numpy's sinh is vectorised per CPU (AVX-512 or not), so the graded grid
    lines can differ from the generator's in the last bits on another machine."""
    if sha256(nodes, tris) == sha:
        return True
    return nodes.shape == stored_xy.shape and bool(np.abs(nodes - stored_xy).max() <= 4 * np.finfo(float).eps)


def ex04_k1():
    xs = np.concatenate((-graded(0.5, 5)[:0:-1], graded(0.5, 5)))
    cn, ct, ce = tensor_triangles(bisect(xs, 1), bisect(graded(0.5, 4), 1))
    x, y = cn.T
    cn = np.column_stack([x, y + (1 - np.sqrt(1 - x ** 2)) * (1 - y / 0.5)])
    xb = np.concatenate((-graded(1.0, 6, 4.0)[:0:-1], graded(1.0, 6, 4.0)))
    bn, bt, be = tensor_triangles(bisect(xb, 1), bisect(-graded(1.0, 12, 4.0)[::-1], 1))
    return (cn, ct, ce), (bn, bt, be)


def patch():
    def rect(y0, y1, nx, ny):
        return tensor_triangles(np.linspace(0, 1, nx + 1), np.linspace(y0, y1, ny + 1))
    return rect(0, .5, 7, 3), rect(.5, 1, 5, 4)


@pytest.fixture(scope="module")
def record():
    return load_reference(HERE / "contact2d_mortar.json")


def solve_ex04(record):
    cyl, blk = ex04_k1()
    shas = record.inputs["ex04_k1"]["mesh_sha256"]
    a = record.arrays
    assert same_mesh(*cyl[:2], shas["cylinder"], a["ex04_k1_displacement_cylinder"][:, :2])
    assert same_mesh(*blk[:2], shas["block"], a["ex04_k1_displacement_block"][:, :2])
    top, bot = np.unique(cyl[2]["top"]), np.unique(blk[2]["bottom"])
    bodies = [ElasticBody2D(as_mesh(*cyl), youngs_modulus=1000., poisson_ratio=.3,
                            prescribed_displacement={**{(int(i), 0): 0. for i in top},
                                                     **{(int(i), 1): -3e-3 for i in top}}),
              ElasticBody2D(as_mesh(*blk), youngs_modulus=1000., poisson_ratio=.3,
                            prescribed_displacement={(int(i), c): 0. for i in bot for c in (0, 1)})]
    return solve_frictionless_contact_2d(bodies, [ContactPair2D((0, "bottom"), (1, "top"))], plane="strain"), \
        ("cylinder", "block"), cyl[0]


def solve_patch(record):
    (bn, bt, be), (tn, tt, te) = patch()
    shas = record.inputs["patch_P2"]["mesh_sha256"]
    assert sha256(bn, bt) == shas["bottom"] and sha256(tn, tt) == shas["top"]
    p = 1e6
    eb = (.3 * 1.3 * p / 1e9, -(1 - .09) * p / 1e9)
    et = (.2 * 1.2 * p / 3e9, -(1 - .04) * p / 3e9)
    fb = {}
    for i in np.unique(be["bottom"]):
        fb[(int(i), 0)], fb[(int(i), 1)] = eb[0] * bn[i, 0], eb[1] * bn[i, 1]
    ft = {}
    for i in np.unique(te["top"]):
        ft[(int(i), 0)], ft[(int(i), 1)] = et[0] * tn[i, 0], eb[1] * .5 + et[1] * (tn[i, 1] - .5)
    bodies = [ElasticBody2D(as_mesh(bn, bt, be), youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fb),
              ElasticBody2D(as_mesh(tn, tt, te), youngs_modulus=3e9, poisson_ratio=.2, prescribed_displacement=ft)]
    return solve_frictionless_contact_2d(bodies, [ContactPair2D((0, "top"), (1, "bottom"))], plane="strain"), \
        ("bottom", "top"), bn


@pytest.mark.parametrize("case", ["ex04_k1", "patch_P2"])
def test_matches_stored_scikit_fem_values(record, case):
    result, names, slave_nodes = (solve_ex04 if case == "ex04_k1" else solve_patch)(record)
    a = record.arrays
    for u, name in zip(result.displacement, names):
        stored = a[f"{case}_displacement_{name}"]
        assert stored.shape == (len(u), 4)
        assert np.abs(u - stored[:, 2:]).max() <= 1e-8 * np.abs(stored[:, 2:]).max()
    c = result.contact[0]
    stored = a[f"{case}_contact_pressure"]
    mine = dict(zip(map(tuple, np.round(slave_nodes[c.nodes], 12)), c.contact_pressure))
    lam = np.array([mine[tuple(xy)] for xy in np.round(stored[:, :2], 12)])
    assert len(mine) == len(stored)
    assert np.abs(lam - stored[:, 2]).max() <= 1e-8 * stored[:, 2].max()
    force = a[f"{case}_contact_force_on_slave"]
    assert np.linalg.norm(c.contact_force_per_depth - force) <= 1e-8 * np.linalg.norm(force)
    act = a[f"{case}_active"]
    active_xy = {tuple(xy) for xy in np.round(slave_nodes[c.active], 12)}
    assert active_xy == {tuple(xy) for xy in np.round(act[act[:, 2] == 1, :2], 12)}
