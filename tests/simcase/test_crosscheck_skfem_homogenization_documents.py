# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""H7 (registered 2026-12-23): homogenization documents against scikit-fem on the mesh the run saves, <= 1e-9.

scikit-fem (BSD-3-Clause) runs live and only here: its own P1 assembly (``MeshTri``, ``ElementTriP1``, ``asm``). The
periodic tie, the unit loads and the tensor are written here from the definition, with galerkin's homogenization module
not imported: every boundary node is folded onto the lower-left sides by its coordinates, one independent node is held,
and the tensor is the area mean of the stress (or flux) of the total field, not the engine's energy form.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from simcase import Document, run

skfem = pytest.importorskip("skfem")

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _run(name):
    d = json.loads((EXAMPLES / f"homogenization_{name}.json").read_text(encoding="utf-8"))
    r = run(Document.from_dict(d), verbose=False)
    a = r.arrays()
    return r, a["node_coordinates"], a["triangles"], a["triangle_regions"]


def _tie(nodes):
    """(N, independent) matrix: each node takes the value of its image on the lower-left sides."""
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    size = hi - lo
    folded = (nodes - lo) / size
    folded[np.abs(folded - 1) < 1e-9] = 0.0
    keys = [tuple(k) for k in np.round(folded * 1e9).astype(np.int64)]
    index = {k: i for i, k in enumerate(dict.fromkeys(keys))}
    # a tie joins two or four boundary nodes; every tied group must hold as many nodes as its position asks for
    column = np.array([index[k] for k in keys])
    edges = (np.abs(folded) < 1e-9).sum(axis=1)
    assert np.array_equal(np.bincount(column)[column], 2 ** edges)
    return sp.csr_array((np.ones(len(nodes)), (np.arange(len(nodes)), column)), shape=(len(nodes), len(index)))


def _solve(a, r, load):
    k, f = (r.T @ a @ r).tocsr(), -(r.T @ (a @ load))
    held = np.arange(2 if load.shape[1] == 3 else 1)                              # one node: the constant mode
    free = np.setdiff1d(np.arange(k.shape[0]), held)
    x = np.zeros((k.shape[0], load.shape[1]))
    x[free] = spsolve(k[free][:, free].tocsc(), f[free]).reshape(len(free), -1)
    return load + r @ x


def _basis(nodes, tris, components):
    mesh = skfem.MeshTri(nodes.T, tris.T)
    assert np.array_equal(np.sort(mesh.t.T, axis=1), np.sort(tris, axis=1))      # same triangles in the same order
    element = skfem.ElementTriP1() if components == 1 else skfem.ElementVector(skfem.ElementTriP1())
    return skfem.Basis(mesh, element, intorder=0)


def test_h7_conductivity_of_the_via_sheet():
    run_, nodes, tris, regions = _run("via_sheet")
    names = run_.summary()["region_names"]
    k = np.array([{"glass": 1.1, "copper": 390.0}[run_.region_materials[n]] for n in names])[regions]
    basis = _basis(nodes, tris, 1)

    @skfem.BilinearForm
    def form(u, v, w):
        return k[:, None] * (u.grad[0] * v.grad[0] + u.grad[1] * v.grad[1])
    total = _solve(form.assemble(basis).tocsr(), _tie(nodes), nodes)
    area = np.prod(np.ptp(nodes, axis=0))
    mean = np.array([[float(((k[:, None] * basis.interpolate(total[:, j]).grad[i]) * basis.dx).sum()) / area
                      for j in range(2)] for i in range(2)])
    error = np.linalg.norm(mean - run_.tensor) / np.linalg.norm(mean)
    print("H7 conductivity", error)
    assert error <= 1e-9


def test_h7_stiffness_of_the_fiber_composite():
    run_, nodes, tris, regions = _run("fiber_composite")
    names = run_.summary()["region_names"]
    table = {"epoxy": (3e9, 0.35), "glass": (70e9, 0.22)}
    e, nu = np.array([table[run_.region_materials[n]] for n in names]).T
    lam, mu = (e * nu / ((1 + nu) * (1 - 2 * nu)))[regions][:, None], (e / (2 * (1 + nu)))[regions][:, None]
    basis = _basis(nodes, tris, 2)
    dofs = basis.nodal_dofs.T                                                      # (N, 2): scikit-fem's own numbering

    def stress(g):
        exx, eyy, gxy = g[0][0], g[1][1], g[0][1] + g[1][0]
        return (lam + 2 * mu) * exx + lam * eyy, lam * exx + (lam + 2 * mu) * eyy, mu * gxy

    @skfem.BilinearForm
    def form(u, v, w):
        sxx, syy, sxy = stress(u.grad)
        return sxx * v.grad[0][0] + syy * v.grad[1][1] + sxy * (v.grad[0][1] + v.grad[1][0])
    x, y = (nodes - nodes.min(axis=0)).T
    unit = [(x, 0 * x), (0 * x, y), (y / 2, x / 2)]
    load = np.zeros((basis.N, 3))
    for j, (ux, uy) in enumerate(unit):
        load[dofs[:, 0], j], load[dofs[:, 1], j] = ux, uy
    tie = _tie(nodes).tocoo()
    rows = np.concatenate([dofs[tie.coords[0], c] for c in (0, 1)])
    cols = np.concatenate([2 * tie.coords[1] + c for c in (0, 1)])
    r = sp.csr_array((np.ones(len(rows)), (rows, cols)), shape=(basis.N, 2 * tie.shape[1]))
    total = _solve(form.assemble(basis).tocsr(), r, load)
    area = np.prod(np.ptp(nodes, axis=0))
    mean = np.array([[float((s * basis.dx).sum()) / area for s in stress(basis.interpolate(total[:, j]).grad)]
                     for j in range(3)]).T
    error = np.linalg.norm(mean - run_.tensor) / np.linalg.norm(mean)
    print("H7 stiffness", error)
    assert error <= 1e-9
