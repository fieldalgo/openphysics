# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""BT4 (registered 2026-12-15): ``mechanics.buckling3d`` with a nonuniform thermal prestress against scikit-fem on
the same mesh.

The thermal column at L/b = 20 and 5 mm with a uniform source of 1e7 W/m^3, 300 K on z0 and z1 and stress free at
290 K (a 10 K rise plus a parabola). scikit-fem 12.0.2 (BSD-3-Clause, a test-only tool) solves its own heat
(``ElementTetP1`` or ``ElementTetP2``, every dof of the end faces fixed), its own thermoelastic prestress with the
same held components (element order 1: the thermal strain of the tetrahedron-mean vertex temperature, the engine's
linear rule; order 2: the P2 field at the quadrature points, integration order 4), K_sigma = int G^T diag(s0, s0, s0)
G dV from its own s0, and the three lowest positive load factors by its own eigensolve (eigsh(-K_sigma, M=K,
which="LA")). Gate: each within 1e-8 relative of the run's, element_order 1 and 2. This module's reference is the
blind generator written before the simcase change (its values were stored first and agree with this run).

Post hoc (added 2026-12-15 after the registered fault injection H4 -- mechanical loads dropped when a thermal prestress
is given -- failed no registered gate, and before this check was measured): the same column with a 1 K uniform rise
and a body force of -1e7 N/m^3 along z together, against the same scikit-fem reference with the body force added,
gate 1e-8.
"""
import numpy as np
import pytest

from crosscheck import require_tool

meshloom = pytest.importorskip("meshloom")

from simcase import Document, run  # noqa: E402
import test_mechanics_buckling3d_thermal as BT  # noqa: E402

GATE = 1e-8
E, NU, ALPHA, K, Q, L, T_FIX, T0 = 200e9, 0.3, 12e-6, 50.0, 1e7, 0.2, 300.0, 290.0


def reference(nodes, tets, order, body_force=None, uniform=None):
    sk = require_tool("scikit-fem")
    from scipy.sparse.linalg import eigsh
    from skfem.helpers import ddot, dot, grad, sym_grad, trace
    lam_, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    mesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
    ends = {z: np.flatnonzero(np.all(np.isclose(mesh.p[2, mesh.facets], z, rtol=0, atol=1e-12), axis=0))
            for z in (0.0, L)}
    element = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    scalar = sk.Basis(mesh, element, intorder=4)

    @sk.BilinearForm
    def conduction(u, v, w):
        return K * dot(grad(u), grad(v))

    @sk.LinearForm
    def source(v, w):
        return Q * v

    fixed = np.unique(np.concatenate([scalar.get_dofs(ends[z]).all() for z in (0.0, L)]))
    x = np.zeros(scalar.N)
    x[fixed] = T_FIX
    if uniform is None:
        T = sk.solve(*sk.condense(conduction.assemble(scalar), source.assemble(scalar), x=x, D=fixed))
    else:
        T = np.full(scalar.N, uniform)
    vector = sk.Basis(mesh, sk.ElementVector(element), intorder=4)
    if order == 1:
        theta = np.repeat((T[tets[:, :4]].mean(axis=1) - T0)[:, None], vector.X.shape[-1], axis=1)
    else:
        theta = np.asarray(vector.with_element(sk.ElementTetP2()).interpolate(T)) - T0
    pressure = (3 * lam_ + 2 * mu) * ALPHA * theta

    @sk.BilinearForm
    def elastic(u, v, w):
        eu, ev = sym_grad(u), sym_grad(v)
        return lam_ * trace(eu) * trace(ev) + 2 * mu * ddot(eu, ev)

    @sk.LinearForm
    def thermal(v, w):
        return w["p"] * trace(sym_grad(v))

    stiffness = elastic.assemble(vector)
    split = vector.split_indices()
    bottom, top = scalar.get_dofs(ends[0.0]).all(), scalar.get_dofs(ends[L]).all()
    held = np.unique(np.concatenate([split[c][bottom] for c in range(3)] + [split[2][top]]))
    load = thermal.assemble(vector, p=pressure)
    if body_force is not None:
        @sk.LinearForm
        def body(v, w):
            return v[2] * body_force

        load = load + body.assemble(vector)
    u = sk.solve(*sk.condense(stiffness, load, D=held))
    g = np.asarray(vector.interpolate(u).grad)
    eps = 0.5 * (g + g.transpose(1, 0, 2, 3))
    eye = np.eye(3)[:, :, None, None]
    s0 = lam_ * np.trace(eps)[None, None] * eye + 2 * mu * eps - pressure[None, None] * eye

    @sk.BilinearForm
    def geometric(u, v, w):
        return np.einsum("ij...,jk...,ik...->...", grad(u), w["s"], grad(v))

    free = np.setdiff1d(np.arange(vector.N), held)
    ks = geometric.assemble(vector, s=s0)
    theta_e, _ = eigsh(-ks[free][:, free].tocsc(), k=8, M=stiffness[free][:, free].tocsc(), which="LA",
                       v0=np.ones(len(free)))
    return np.sort(1.0 / theta_e[theta_e > 1e-10 * np.abs(theta_e).max()])[:3]


@pytest.mark.parametrize("order", [1, 2])
def test_bt4_a_nonuniform_thermal_prestress_against_skfem(order):
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    data = BT.column(20, 5.0, order, source="1e7 W/m^3", free_kelvin=290.0)
    data["physics"]["buckling"]["mode_count"] = 3
    result = run(Document.from_dict(data), verbose=False)
    want = reference(np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets), order)
    difference = np.abs(np.asarray(result.load_factor) / want - 1)
    print("BT4", order, result.load_factor.tolist(), want.tolist(), difference.tolist())
    assert np.max(difference) <= GATE


@pytest.mark.parametrize("order", [1, 2])
def test_post_hoc_a_thermal_and_a_mechanical_prestress_together_against_skfem(order):
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    global T0
    data = BT.column(20, 5.0, order, rise=1.0, free=290.0)
    data["physics"]["buckling"]["body_force_density"] = ["0 N/m^3", "0 N/m^3", "-1e7 N/m^3"]
    data["physics"]["buckling"]["mode_count"] = 3
    result = run(Document.from_dict(data), verbose=False)
    saved, T0 = T0, 290.0
    try:
        want = reference(np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets), order, body_force=-1e7,
                         uniform=291.0)
    finally:
        T0 = saved
    difference = np.abs(np.asarray(result.load_factor) / want - 1)
    print("post hoc", order, result.load_factor.tolist(), want.tolist(), difference.tolist())
    assert np.max(difference) <= GATE
