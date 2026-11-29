# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic 3D heat: the observed order with inputs that are not in the quadratic space.

tests/galerkin/test_thermal3d_p2_order.py reaches L2 order 3 and H1 order 2 on a harmonic field
because it gives every boundary node of the quadratic space, mid-edge nodes included, its exact
value, and has no source. Two ordinary inputs fall short of that, and the order follows them, not
the element (found by the independent review of the series; measured here, Linux, 2026-11-29):

(a) Boundary values that are linear along each edge (the mid-edge nodes at the mean of their
    endpoints, which is what vertex data or a constant per tag amounts to when the true field
    curves along the face). The same field as the test:
      n = 4 -> 8 -> 16: L2 1.7438e-02, 4.5191e-03, 1.1339e-03 (orders 1.948, 1.995);
                        H1 2.3957e-01, 8.4144e-02, 2.9200e-02 (orders 1.509, 1.527).
(b) A source that is constant on each tetrahedron (the solver's input): T = sin(pi x) sin(pi y)
    sin(pi z), k = 1, Q = 3 pi^2 T sampled at the centroids, T = 0 on every face (exact data):
      n = 4 -> 8 -> 16: L2 1.6224e-02, 3.6270e-03, 8.7286e-04 (orders 2.161, 2.055);
                        H1 1.8895e-01, 4.9183e-02, 1.2456e-02 (orders 1.942, 1.981).

So: third order in L2 needs boundary data given node by node of the quadratic space where it is
not linear on a face, and no source or one that is constant where it matters; with a
piecewise-constant source the L2 order is 2, as for the linear element, with a smaller constant.
Reported, not gated.

Run from the repository root: ``python studies/thermal3d_p2_order_limits.py`` (about a minute).
"""
import sys
import numpy as np
sys.path.insert(0, "tests/galerkin")
from galerkin import QuadraticMesh3D, box_mesh, _thermal3d_p2 as p2
from galerkin.core.tets import tet_gradients
import test_thermal3d_p2_order as O

def norms(mesh, space, solution, exact, exact_gradient):
    bary, weights = O.tet_rule()
    grad, volume = tet_gradients(mesh)
    where = np.einsum("qa,tad->tqd", bary, mesh.nodes[mesh.tets])
    local = solution.full_temperature[space.tets]
    value = np.einsum("qi,ti->tq", p2.basis(bary), local)
    gradient = np.einsum("tqid,ti->tqd", p2.basis_gradients(grad, bary), local)
    w = weights[None, :] * volume[:, None]
    return (np.sqrt((w * (value - exact(where)) ** 2).sum()),
            np.sqrt((w * ((gradient - exact_gradient(where)) ** 2).sum(axis=2)).sum()))

def case_a(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n); space = QuadraticMesh3D(mesh); nv = mesh.num_nodes
    dofs = np.unique(space.lift_faces(mesh.boundary_faces()))
    values = {}
    for d in dofs.tolist():
        if d < nv:
            values[d] = float(O.exact(space.nodes[d]))
        else:
            a, b = space.edges[d - nv]
            values[d] = 0.5 * float(O.exact(space.nodes[a]) + O.exact(space.nodes[b]))
    s = p2.solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=values)
    return norms(mesh, space, s, O.exact, O.exact_gradient)

def case_b(n):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n); space = QuadraticMesh3D(mesh)
    f = lambda p: np.sin(np.pi * p[..., 0]) * np.sin(np.pi * p[..., 1]) * np.sin(np.pi * p[..., 2])
    def g(p):
        s, c = np.sin(np.pi * p), np.cos(np.pi * p)
        return np.pi * np.stack([c[..., 0] * s[..., 1] * s[..., 2], s[..., 0] * c[..., 1] * s[..., 2],
                                 s[..., 0] * s[..., 1] * c[..., 2]], axis=-1)
    source = 3 * np.pi ** 2 * f(mesh.nodes[mesh.tets].mean(axis=1))
    s = p2.solve_steady_heat(mesh, thermal_conductivity=1.0, heat_source_density=source,
                             prescribed_temperature={t: 0.0 for t in mesh.tagged_faces})
    return norms(mesh, space, s, f, g)

for name, case in (("(a) boundary mid-edge values at the endpoint mean", case_a),
                   ("(b) source constant per tetrahedron", case_b)):
    prev = None
    for n in (4, 8, 16):
        l2, h1 = case(n)
        tail = "" if prev is None else f"  (orders L2 {np.log2(prev[0] / l2):.3f}, H1 {np.log2(prev[1] / h1):.3f})"
        print(f"{name}: n = {n}: L2 {l2:.4e}, H1 {h1:.4e}{tail}", flush=True)
        prev = (l2, h1)
