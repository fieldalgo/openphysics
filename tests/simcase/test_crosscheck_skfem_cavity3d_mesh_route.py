# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``em.cavity3d`` on the mesh route (QE6).

Pre-registered (2026-12-04, before any measurement): the unit cube meshed by ``mesh.element_size`` at
0.24 m, (a) empty with every wall PEC and (b) with an eps_r = 4 slab over its lower half, through
``simcase.run``. scikit-fem assembles the lowest-order Nedelec (``ElementTetN0``) curl-curl stiffness and the
eps-weighted mass on our nodes and tetrahedra, with eps per tetrahedron from its centroid (z < 0.5 m in the
slab), removes the edges on the outer boundary (found from its own boundary facets), and solves
K x = k^2 M x. Gate: every returned k^2 within 1e-9 relative of ours (sorted; the real part for (b), which
is lossless). The same lowest-order space on the same mesh, so the gate is at round-off level.

The reference's eigensolver (changed from the registered shift-invert at the target, before any gate was
read, 2026-12-04): the curl-curl pencil has a gradient null space (k^2 = 0, one mode per interior node). The
document's target k^2 = pi^2 is as far from 0 as from the first group at 2 pi^2, so shift-invert there
returns null modes, which the engine removes itself. At 0.24 m the pencil has about 500 unknowns: scipy's
dense ``eigh`` gives every eigenvalue, the null space (below 1e-8 of the largest) is dropped and counted (it
must equal the interior node count), and the ``mode_count`` physical values nearest the target are kept.
"""

import math

import numpy as np
import pytest
from scipy.linalg import eigh

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

import test_cavity3d_mesh_route as route  # noqa: E402

GATE = 1e-9


def _skfem_k2(sk, nodes, tets, eps, count, target):
    from skfem.helpers import curl, dot
    mesh = sk.MeshTet(nodes.T.copy(), tets.T.copy(), sort_t=False)
    basis = sk.Basis(mesh, sk.ElementTetN0())
    nqp = basis.X.shape[1]

    @sk.BilinearForm
    def stiffness(u, v, w):
        return dot(curl(u), curl(v))

    @sk.BilinearForm
    def mass(u, v, w):
        return w.eps * dot(u, v)

    k = stiffness.assemble(basis)
    m = mass.assemble(basis, eps=np.repeat(eps[:, None], nqp, axis=1))
    held = basis.get_dofs().all()
    free = np.setdiff1d(np.arange(basis.N), held)
    k, m = k[free][:, free].toarray(), m[free][:, free].toarray()
    values = eigh(k, m, eigvals_only=True)
    null = values < 1e-8 * values.max()
    interior = len(np.setdiff1d(np.arange(len(nodes)), np.unique(mesh.facets[:, mesh.boundary_facets()])))
    assert int(null.sum()) == interior, (int(null.sum()), interior)
    physical = values[~null]
    sigma = (2 * math.pi * target / route.C0) ** 2
    nearest = physical[np.argsort(np.abs(physical - sigma), kind="stable")[:count]]
    return np.sort(nearest), int(free.size)


@pytest.mark.parametrize("case", ["a", "b"])
def test_qe6_same_mesh_wavenumbers(case):
    sk = require_tool("scikit-fem")
    clock = Stopwatch()
    params = route.CASES[case]
    with clock("openphysics"):
        ours = run(Document.from_dict(route.cavity(**params)), verbose=False)
    nodes = np.asarray(ours.cavity.mesh.nodes, dtype=float)
    tets = np.asarray(ours.cavity.mesh.tets)
    centroid_z = nodes[tets].mean(axis=1)[:, 2]
    eps = np.where(centroid_z < 0.5, route.EPS_SLAB, 1.0) if case == "b" else np.ones(len(tets))
    count = params.get("count", 5)
    target = params.get("target", route.frequency(math.pi ** 2))
    with clock("reference"):
        reference, free = _skfem_k2(sk, nodes, tets, eps, count, target)
    k2 = np.sort(np.real(np.asarray(ours.wavenumber_squared)))
    assert free == ours.summary()["free_edges"]
    difference = float(np.max(np.abs(k2 - reference) / reference))
    observables = [observable("wavenumber squared", "1/m^2", "max relative difference", difference, GATE)]
    print("QE6", case, difference, (k2 / math.pi ** 2).round(6).tolist())
    emit(make_record(
        case=f"cavity3d-mesh-route-{'pec' if case == 'a' else 'slab'}-0.24m",
        physics="closed cavity eigenmodes, em.cavity3d on the mesh route",
        api="simcase.run (em.cavity3d, mesh.element_size)", discretization="lowest-order Nedelec tetrahedra, meshloom",
        tool="scikit-fem", tool_discretization="ElementTetN0 on the same mesh, scipy eigsh shift-invert",
        matched=["mesh (nodes, tetrahedra)", "element (lowest-order Nedelec)", "per-tetrahedron eps", "PEC edges",
                 "shift"],
        not_matched=["eps classified by centroid, independently of simcase's region mapping",
                     "PEC edges from scikit-fem's own boundary facets", "eigensolver"],
        observables=observables,
        analytical_acceptance="tests/simcase/test_cavity3d_mesh_route_main.py (QE3, QE4)",
        stopwatch=clock))
    assert observables[0]["passed"], observables
