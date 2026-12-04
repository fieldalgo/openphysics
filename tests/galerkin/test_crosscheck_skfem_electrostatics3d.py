# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for galerkin.electrostatics3d's capacitance matrix (EC5).

Pre-registered 2026-12-04, before any code or measurement: the two-shell mesh of EC4 (meshloom's nested
spheres 0.5, 0.75 and 1.0 m at h = 0.1, eps 2 in the inner gap and 5 in the outer one). scikit-fem
assembles ElementTetP1 with eps per tetrahedron classified by its centroid radius (not by the region
names), selects each sphere's nodes by their radius, holds the potentials with condense and sums the
reaction K V over each conductor's nodes. Gate: max|C_ours - C_skfem| <= 1e-9 of max|C|. The same
space on the same mesh, so the gate is at round-off level.
"""
import numpy as np
from scipy.constants import epsilon_0

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

import test_electrostatics3d as ec

GATE = 1e-9


def test_ec5_same_mesh_capacitance_matrix():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad
    clock = Stopwatch()
    mesh, _ = ec.shells()
    with clock("openphysics"):
        ours = ec.shell_matrix()[2]
    with clock("reference"):
        refmesh = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        basis = sk.Basis(refmesh, sk.ElementTetP1())
        radius = np.linalg.norm(refmesh.p[:, refmesh.t].mean(axis=1), axis=0)
        eps = np.where(radius < ec.SHELL_RADII[1], 2.0, 5.0)

        @sk.BilinearForm
        def stiffness(u, v, w):
            return epsilon_0 * w.eps * dot(grad(u), grad(v))

        K = stiffness.assemble(basis, eps=np.broadcast_to(eps[:, None], basis.dx.shape))
        r = np.linalg.norm(refmesh.p, axis=0)
        spheres = [np.flatnonzero(np.abs(r - R) < 1e-9) for R in ec.SHELL_RADII]
        held = np.concatenate(spheres)
        reference = np.empty((2, 2))
        for j in range(2):
            volts = np.zeros(basis.N)
            volts[spheres[j]] = 1.0
            potential = sk.solve(*sk.condense(K, np.zeros(basis.N), x=volts, D=held))
            reaction = K @ potential
            reference[:, j] = [reaction[spheres[i]].sum() for i in range(2)]
        reference = 0.5 * (reference + reference.T)
    assert [len(s) for s in spheres] == [len(n) for n in (ec.shells()[1][f"sphere{i}"] for i in range(3))]
    difference = float(np.max(np.abs(ours - reference)) / np.max(np.abs(reference)))
    print("EC5", difference)
    observables = [observable("capacitance matrix", "F", "max difference over max |C|", difference, GATE)]
    emit(make_record(
        case="electrostatics3d-two-shells-0.1m", physics="3D electrostatics, Maxwell capacitance matrix",
        api="galerkin.electrostatics3d.capacitance_matrix_3d", discretization="P1 tetrahedra, meshloom",
        tool="scikit-fem", tool_discretization="ElementTetP1 on the same mesh, condense and solve",
        matched=["mesh (nodes, tetrahedra)", "element (P1)", "per-tetrahedron eps"],
        not_matched=["eps classified by centroid radius, independently of the region names",
                     "conductor nodes selected by their radius", "elimination and solver"],
        observables=observables, analytical_acceptance="tests/galerkin/test_electrostatics3d_main.py (EC3, EC4)",
        stopwatch=clock))
    assert observables[0]["passed"], observables
