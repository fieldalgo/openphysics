# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""T5 (registered 2026-12-23): the final design of a ``mechanics.topology2d`` document against scikit-fem, <= 1e-9.

scikit-fem (BSD-3-Clause) runs live and only here, on the mesh the run saves: its own P1 assembly with the element
moduli of the SIMP law, its own condensation and solve. The density filter and the edge load are written here from
their definitions; no galerkin module is imported.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

skfem = pytest.importorskip("skfem")

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "topology_cantilever2d.json"


def test_t5_the_final_compliance_and_the_filter():
    a = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False).arrays()
    nodes, tris, x = a["node_coordinates"], a["triangles"], a["design_density"]
    corners = nodes[tris]
    u, v = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) / 2
    centre = corners.mean(axis=1)
    weight = np.maximum(0.0, 0.008 - np.linalg.norm(centre[:, None] - centre[None], axis=2)) * area
    rho = weight @ x / weight.sum(axis=1)
    assert np.abs(rho - a["filtered_density"]).max() <= 1e-12

    modulus = (1e-9 * 200e9 + rho ** 3 * (200e9 - 1e-9 * 200e9))[:, None]
    nu = 0.3
    mesh = skfem.MeshTri(nodes.T, tris.T)
    assert np.array_equal(np.sort(mesh.t.T, axis=1), np.sort(tris, axis=1))
    basis = skfem.Basis(mesh, skfem.ElementVector(skfem.ElementTriP1()), intorder=0)

    @skfem.BilinearForm
    def stiffness(u, v, w):
        exx, eyy, gxy = u.grad[0][0], u.grad[1][1], u.grad[0][1] + u.grad[1][0]
        c = modulus / (1 - nu ** 2)
        return (c * (exx + nu * eyy) * v.grad[0][0] + c * (eyy + nu * exx) * v.grad[1][1]
                + c * (1 - nu) / 2 * gxy * (v.grad[0][1] + v.grad[1][0]))

    @skfem.LinearForm
    def load(v, w):
        return -10e6 * v[1]
    side = mesh.facets_satisfying(lambda p: np.abs(p[0] - nodes[:, 0].max()) < 1e-12, boundaries_only=True)
    f = load.assemble(skfem.FacetBasis(mesh, basis.elem, facets=side, intorder=2))
    fixed = basis.nodal_dofs[:, np.flatnonzero(nodes[:, 0] == nodes[:, 0].min())].ravel()
    u = skfem.solve(*skfem.condense(stiffness.assemble(basis), f, D=fixed))
    error = abs(float(f @ u) / a["compliance_per_depth"][-1] - 1)
    print("T5", error)
    assert error <= 1e-9
