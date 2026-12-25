# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``capacitance_matrix_3d(element_order=2)`` (P2-3).

Pre-registered 2026-12-25, before any code or measurement (openphysics-lab
notes/galerkin-p2-capacitance-3d-2026-12-25/00-preregistration.md): the EC4 two-shell mesh (meshloom's nested spheres
0.5, 0.75 and 1.0 m at h = 0.1, eps 2 in the inner gap and 5 in the outer one). scikit-fem assembles ElementTetP2 with
eps per tetrahedron classified by its centroid radius (not by the region names), selects each sphere's vertices by
their radius and holds, independently of galerkin's rule, the edge degrees of freedom of the mesh edges whose two
vertices lie on the same sphere; it holds the potentials with condense and sums the reaction K V over each sphere's
held degrees of freedom. Gate: max|C_ours - C_skfem| <= 1e-9 of max|C|.
"""
import numpy as np
from scipy.constants import epsilon_0

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

import test_electrostatics3d as ec
import test_electrostatics3d_p2 as p2

GATE = 1e-9


def test_p2_3_same_mesh_quadratic_capacitance_matrix():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad
    clock = Stopwatch()
    mesh, _ = ec.shells()
    with clock("openphysics"):
        ours = p2.two_shells(2)
    with clock("reference"):
        refmesh = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        basis = sk.Basis(refmesh, sk.ElementTetP2(), intorder=2)
        radius = np.linalg.norm(refmesh.p[:, refmesh.t].mean(axis=1), axis=0)
        eps = np.where(radius < ec.SHELL_RADII[1], 2.0, 5.0)

        @sk.BilinearForm
        def stiffness(u, v, w):
            return epsilon_0 * w.eps * dot(grad(u), grad(v))

        K = stiffness.assemble(basis, eps=np.broadcast_to(eps[:, None], basis.dx.shape))
        r = np.linalg.norm(refmesh.p, axis=0)
        vertex_sets = [np.flatnonzero(np.abs(r - R) < 1e-9) for R in ec.SHELL_RADII]
        on = [np.isin(np.arange(refmesh.p.shape[1]), s) for s in vertex_sets]
        edges = refmesh.edges                                         # (2, E)
        spheres = []
        for s, mask in zip(vertex_sets, on):
            held_edges = np.flatnonzero(mask[edges[0]] & mask[edges[1]])
            spheres.append(np.concatenate([basis.nodal_dofs[0, s], basis.edge_dofs[0, held_edges]]))
        held = np.concatenate(spheres)
        reference = np.empty((2, 2))
        for j in range(2):
            volts = np.zeros(basis.N)
            volts[spheres[j]] = 1.0
            potential = sk.solve(*sk.condense(K, np.zeros(basis.N), x=volts, D=held))
            reaction = K @ potential
            reference[:, j] = [reaction[spheres[i]].sum() for i in range(2)]
        reference = 0.5 * (reference + reference.T)
    difference = float(np.max(np.abs(ours - reference)) / np.max(np.abs(reference)))
    print("P2-3", difference)
    observables = [observable("capacitance matrix", "F", "max difference over max |C|", difference, GATE)]
    emit(make_record(
        case="electrostatics3d-two-shells-0.1m-p2", physics="3D electrostatics, Maxwell capacitance matrix",
        api="galerkin.electrostatics3d.capacitance_matrix_3d(element_order=2)",
        discretization="P2 (10-node) tetrahedra, meshloom", tool="scikit-fem",
        tool_discretization="ElementTetP2 on the same mesh, condense and solve",
        matched=["mesh (nodes, tetrahedra)", "element (P2)", "per-tetrahedron eps"],
        not_matched=["eps classified by centroid radius, independently of the region names",
                     "held vertices selected by their radius and held edges by their two vertices",
                     "quadrature, elimination and solver"],
        observables=observables, analytical_acceptance="tests/galerkin/test_electrostatics3d_p2.py (P2-1, P2-4)",
        stopwatch=clock))
    assert observables[0]["passed"], observables
