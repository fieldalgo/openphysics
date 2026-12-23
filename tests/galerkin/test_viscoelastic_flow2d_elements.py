# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct checks of amendment 3, C5, for the injections j5, j6, j9 and j10 (default run).

- j5 (SUPG removed): the constitutive residual of one triangle at a fixed random state (u, Psi, G) against a NumPy
  evaluation written here, with the SUPG weight tau_s u . grad phi (tau_s = ((2 |u_c| / h)^2 + lambda^-2)^(-1/2),
  u_c the centroid velocity, h the longest edge), 1e-12 relative.
- j6 (DEVSS-G removed): the momentum residual of the same triangle at a state with G != grad u against the same kind
  of evaluation, including 2 eta_a eps(u):eps(v) - eta_a (G + G^T):grad v, 1e-12 relative.
- j9 (force from the surface integral of the vertex stress): on C1 at Wi 0.3, force_per_depth against the momentum
  residual tested with a field built here, 1 in x on the cylinder's P2 degrees of freedom and 0 elsewhere, 1e-10
  relative (at a state that need not be converged: the identity holds for any state).
- j10 (continuation disabled): a converging solve with no failed stage records the stages lambda k / 4 exactly.

The independent evaluations use the same 36-point rule (galerkin.core.quadrature.triangle_product_rule) and
NumPy's eigh for the matrix functions (exp, and D log by the Daleckii–Krein formula).
"""
import numpy as np

import viscoelastic_flow2d_cases as vc
import galerkin._viscoelastic_flow2d as engine
import galerkin._viscoelastic_flow2d_inputs as vi
import galerkin.viscoelastic_flow2d as ve
from galerkin.core.quadrature import triangle_product_rule
from galerkin.mesh import Mesh

ETA_S, ETA_P, LAM = 0.59, 0.41, 0.7
EDGES = ((0, 1), (1, 2), (2, 0))


def _triangle_system():
    nodes = np.array([[0.1, 0.0], [1.0, 0.2], [0.3, 0.9]])
    mesh = Mesh(nodes, np.array([[0, 1, 2]]), {}, {}, np.zeros(1, dtype=int), ["fluid"])
    model = ve.OldroydB(polymer_viscosity=ETA_P, relaxation_time=LAM)
    flow, _record, eta_s, _rho, inflow = vi.prepare(
        mesh, model_record=model, model_classes=(ve.OldroydB, ve.Giesekus), solvent_viscosity=ETA_S,
        mass_density=0.0, prescribed_velocity=None, traction=None, body_force_density=None, inflow_conformation=None,
        element_order=2, coordinate_system="cartesian")
    return mesh, engine.System(flow, eta_s, ETA_P, 0.0, inflow)


def _p2(bary, grad):
    """P2 values (Q, 6) and gradients (Q, 6, 2): vertices, then the edges (0 1), (1 2), (2 0)."""
    L = bary
    values = np.concatenate([L * (2 * L - 1), np.stack([4 * L[:, i] * L[:, j] for i, j in EDGES], 1)], 1)
    gv = (4 * L - 1)[:, :, None] * grad[None]
    ge = np.stack([4 * (L[:, j, None] * grad[i] + L[:, i, None] * grad[j]) for i, j in EDGES], 1)
    return values, np.concatenate([gv, ge], 1)


def _expm(P):
    w, V = np.linalg.eigh(P)
    return V @ np.diag(np.exp(w)) @ V.T


def _dlog_at_exp(P, H):
    w, V = np.linalg.eigh(P)
    lam = np.exp(w)
    F = np.empty((2, 2))
    F[0, 0], F[1, 1] = 1 / lam[0], 1 / lam[1]
    F[0, 1] = F[1, 0] = (w[0] - w[1]) / (lam[0] - lam[1])
    return V @ (F * (V.T @ H @ V)) @ V.T


def _state(system, rng):
    x = np.zeros(system.size)
    x[:2 * system.n2] = rng.normal(size=2 * system.n2)
    x[system.o_p:system.o_s] = rng.normal(size=system.n1)
    x[system.o_s:system.o_g] = 0.6 * rng.normal(size=3 * system.n1)
    x[system.o_g:system.o_m] = rng.normal(size=4 * system.n1)            # G != grad u
    return x


def _independent(mesh, system, x):
    """(momentum (2c, 6i), constitutive (3a, 3k)) element residuals written from the equations."""
    p = mesh.nodes
    d1, d2 = p[1] - p[0], p[2] - p[0]
    det = d1[0] * d2[1] - d1[1] * d2[0]
    inv = np.array([[d2[1], -d2[0]], [-d1[1], d1[0]]]) / det
    grad = np.stack([-inv[:, 0] - inv[:, 1], inv[:, 0], inv[:, 1]])     # (3, 2) barycentric gradients
    bary, weights = triangle_product_rule()
    w = weights * abs(det) / 2
    N, dN = _p2(bary, grad)
    cells = system.cells[0]
    n2, n1 = system.n2, system.n1
    u = np.stack([x[:n2][cells], x[n2:2 * n2][cells]], 1)                 # (6, 2)
    pr = x[system.o_p:system.o_s]
    psi = x[system.o_s:system.o_g].reshape(3, n1).T
    G = x[system.o_g:system.o_m].reshape(4, n1).T
    eta_a = ETA_P
    lengths = [np.hypot(*(p[j] - p[i])) for i, j in EDGES]
    centre = _p2(np.full((1, 3), 1 / 3), grad)[0][0] @ u
    tau_s = 1 / np.sqrt((2 * np.hypot(*centre) / max(lengths)) ** 2 + 1 / LAM ** 2)
    mom = np.zeros((2, 6))
    con = np.zeros((3, 3))
    for q in range(len(w)):
        uq = N[q] @ u
        gu = u.T @ dN[q]                                                  # [c, d] = du_c/dx_d
        Pq = sum(bary[q, a] * np.array([[psi[a, 0], psi[a, 1]], [psi[a, 1], psi[a, 2]]]) for a in range(3))
        Gq = sum(bary[q, a] * G[a].reshape(2, 2) for a in range(3))
        c = _expm(Pq)
        eps = 0.5 * (gu + gu.T)
        sigma = (2 * (ETA_S + eta_a) * eps - eta_a * (Gq + Gq.T) + ETA_P / LAM * (c - np.eye(2))
                 - (bary[q] @ pr) * np.eye(2))
        mom += w[q] * (sigma @ dN[q].T)                                   # sigma_cd dN_i/dx_d
        gpsi = np.stack([sum(psi[a, k] * grad[a] for a in range(3)) for k in range(3)])   # (3k, 2)
        S = np.eye(2) - _expm(-Pq)
        D = _dlog_at_exp(Pq, Gq @ c + c @ Gq.T)
        F = LAM * (gpsi @ uq) - LAM * np.array([D[0, 0], D[0, 1], D[1, 1]]) + np.array([S[0, 0], S[0, 1], S[1, 1]])
        W = bary[q] + tau_s * (grad @ uq)                                 # (3a,)
        con += w[q] * np.outer(W, F)
    return mom, con


def test_j5_j6_element_residuals_against_an_independent_evaluation(record_property):
    mesh, system = _triangle_system()
    x = _state(system, np.random.default_rng(7))
    R = system.residual(x, engine.Model(ETA_P, LAM, 0.0), system.supg(x, LAM))
    mom, con = _independent(mesh, system, x)
    cells, n2, n1 = system.cells[0], system.n2, system.n1
    mine_mom = np.stack([R[cells], R[n2 + cells]])
    mine_con = np.stack([R[system.o_s + k * n1 + np.arange(3)] for k in range(3)], 1)     # (3a, 3k)
    e_mom = float(np.max(np.abs(mine_mom - mom)) / np.max(np.abs(mom)))
    e_con = float(np.max(np.abs(mine_con - con)) / np.max(np.abs(con)))
    record_property("momentum", e_mom)
    record_property("constitutive", e_con)
    print("C5 j5/j6: momentum", e_mom, "constitutive", e_con)
    assert e_mom <= 1e-12 and e_con <= 1e-12, (e_mom, e_con)


def test_j9_force_is_the_momentum_residual_on_the_cylinder(record_property):
    from test_viscoelastic_flow2d_cylinder import ETA_P as eta_p, ETA_S as eta_s, cylinder_mesh
    mesh = cylinder_mesh("C1")
    model = ve.OldroydB(polymer_viscosity=eta_p, relaxation_time=0.3)
    walls, inflow = vc.cylinder_conditions(model, eta_s)
    flow, record, es, _rho, inflow_data = vi.prepare(
        mesh, model_record=model, model_classes=(ve.OldroydB, ve.Giesekus), solvent_viscosity=eta_s,
        mass_density=0.0, prescribed_velocity=walls, traction=None, body_force_density=None,
        inflow_conformation=inflow, element_order=2, coordinate_system="cartesian")
    system = engine.System(flow, es, eta_p, 0.0, inflow_data)
    x = ve._start(system, eta_s + eta_p)
    x[system.o_s:system.o_g] += 0.1 * np.random.default_rng(3).normal(size=3 * system.n1)
    result = ve._result(system, record, x, (), (0.3,), list(walls))
    # 1 in x at every P2 dof of the cylinder (its edges' vertices and midpoints), the midpoints from result.edges
    edges = np.asarray(mesh.boundary_edges["cylinder"])
    midpoint = {tuple(sorted(e)): len(mesh.nodes) + k for k, e in enumerate(np.asarray(result.edges).tolist())}
    dofs = set(edges.ravel().tolist()) | {midpoint[tuple(sorted(e))] for e in edges.tolist()}
    v = np.zeros(system.size)
    v[sorted(dofs)] = 1.0
    R = system.residual(x, engine.Model(eta_p, 0.3, 0.0), system.supg(x, 0.3))
    expected = -float(R @ v)
    got = float(result.force_per_depth["cylinder"][0])
    err = abs(got - expected) / abs(expected)
    record_property("relative_difference", err)
    print("C5 j9: force", got, "residual on the cylinder field", expected, "difference", err)
    assert err <= 1e-10


def test_j10_stages_of_a_converging_solve():
    case = vc.Channel(0.5)
    mesh = vc.channel_mesh(8)
    prescribed, traction = case.conditions()
    model = ve.OldroydB(polymer_viscosity=case.eta_p, relaxation_time=case.lam)
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=case.eta_s, width=vc.H,
                                            mean_velocity=case.flow_rate() / vc.H)
    result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=case.eta_s, mass_density=0.0,
                                        prescribed_velocity=prescribed, traction=traction,
                                        inflow_conformation={"left": inflow})
    lam = case.lam
    assert result.continuation == tuple(lam * (k / 4) for k in range(1, 5)), result.continuation
