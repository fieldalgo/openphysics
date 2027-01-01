# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The part of a moving body's discrete current that a quadratic potential removes (internal).

After an em.moving_conductor3d solve, on one moving region alone: find the P2 function psi that minimises
int |J_h - sigma grad psi|^2 / sigma. J_h is the solved current, linear in each cell (J at the centroid plus
sigma (v(x) - v(c)) x B, with B constant per cell and v linear from the cell's vertex velocities). psi = 0 on the
region's faces on flux walls; its surface is free elsewhere. The exact current is orthogonal to every such gradient
(div J = 0, J.n = 0 where no current leaves), so sigma grad psi is error, and

    G = int sigma |grad psi|^2,   P = int |J_h|^2 / sigma,   gamma = G / (P - G),

gamma the relative excess of the loss that the potential's error causes. It is only that part: the error of B_h
and of a faceted surface are not in it, so a small gamma does not mean a small error.

Quadrature: the 4-point degree-2 rule, exact for these integrands. Constants on a connected body without a flux-wall
face are removed by fixing one degree of freedom on it.
"""
from __future__ import annotations

import numpy as np

#: gamma is not computed where P is below FLOOR times sigma |v x B|^2 integrated over the region (no current to judge)
FLOOR = 1e-6
#: above this many unknowns the solve uses PyAMG's conjugate gradients when PyAMG is installed (else SuperLU)
DIRECT_LIMIT = 200_000

_A4, _B4 = 0.5854101966249685, 0.1381966011250105
_QL = np.array([[_A4, _B4, _B4, _B4], [_B4, _A4, _B4, _B4], [_B4, _B4, _A4, _B4], [_B4, _B4, _B4, _A4]])
_QW = 0.25
_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def potential_error(nodes, tets, mask, J, B, sigma, vertex_velocity, zero_faces=None) -> dict:
    """``{"G", "P", "gamma", "status", "unknowns", "fixed"}`` of the tetrahedra ``mask``. J, B: (T, 3) per
    tetrahedron (J at the centroid); sigma: (T,); vertex_velocity: (T, 4, 3); zero_faces: (F, 3) node triples on flux
    walls. gamma is None with the status "below the floor" or "not usable" (P - G <= 1e-9 P, that is 0 to round-off)."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components

    T = np.asarray(tets)[mask]
    X = np.asarray(nodes, dtype=float)
    Jc, Bc = np.asarray(J, dtype=float)[mask], np.asarray(B, dtype=float)[mask]
    sig = np.asarray(sigma, dtype=float)[mask]
    vv = np.asarray(vertex_velocity, dtype=float)[mask]
    verts, vinv = np.unique(T, return_inverse=True)
    vinv = vinv.reshape(T.shape)
    e = np.sort(np.stack([T[:, [a, b]] for a, b in _EDGES], axis=1), axis=2).reshape(-1, 2)
    eu, einv = np.unique(e, axis=0, return_inverse=True)
    dofs = np.concatenate([vinv, einv.reshape(len(T), 6) + len(verts)], axis=1)
    ndof = len(verts) + len(eu)
    P = X[T]
    M = np.concatenate([P, np.ones((len(T), 4, 1))], axis=2)
    grad_lambda = np.transpose(np.linalg.inv(M)[:, :3, :], (0, 2, 1))
    vol = np.abs(np.linalg.det(M)) / 6.0
    vc = vv.mean(axis=1)
    rows, cols, vals = [], [], []
    rhs = np.zeros(ndof)
    loss = emf = 0.0
    for lam in _QL:
        vq = np.einsum("k,tkc->tc", lam, vv)
        Jq = Jc + sig[:, None] * np.cross(vq - vc, Bc)
        w = _QW * vol
        loss += float(np.sum(w * np.sum(Jq * Jq, axis=1) / sig))
        emf += float(np.sum(w * sig * np.sum(np.cross(vq, Bc) ** 2, axis=1)))
        g = np.empty((len(T), 10, 3))
        for k in range(4):
            g[:, k] = (4 * lam[k] - 1) * grad_lambda[:, k]
        for m, (a, b) in enumerate(_EDGES):
            g[:, 4 + m] = 4 * (lam[b] * grad_lambda[:, a] + lam[a] * grad_lambda[:, b])
        rows.append(np.repeat(dofs, 10, axis=1).ravel())
        cols.append(np.tile(dofs, (1, 10)).ravel())
        vals.append(np.einsum("t,tic,tjc->tij", w * sig, g, g).ravel())
        np.add.at(rhs, dofs.ravel(), (w[:, None] * np.einsum("tc,tic->ti", Jq, g)).ravel())
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(ndof, ndof))
    fixed = np.zeros(ndof, bool)
    if zero_faces is not None and len(zero_faces):
        vpos = {int(v): i for i, v in enumerate(verts)}
        epos = {(int(a), int(b)): len(verts) + i for i, (a, b) in enumerate(eu)}
        for f in np.sort(np.asarray(zero_faces).reshape(-1, 3), axis=1):
            if int(f[0]) in vpos and int(f[1]) in vpos and int(f[2]) in vpos:
                fixed[[vpos[int(v)] for v in f]] = True
                fixed[[epos[(int(f[a]), int(f[b]))] for a, b in ((0, 1), (0, 2), (1, 2))]] = True
    _ncomp, label = connected_components(K != 0, directed=False)
    for c in np.unique(label):
        on = label == c
        if not fixed[on].any():
            fixed[np.flatnonzero(on)[0]] = True
    keep = np.flatnonzero(~fixed)
    psi = np.zeros(ndof)
    solved = _solve(K[keep][:, keep].tocsr(), rhs[keep])
    if solved is None:
        return {"G": None, "P": loss, "unknowns": int(len(keep)), "fixed": int(fixed.sum()), "gamma": None,
                "status": "not computed: too large for a direct solve and PyAMG is not installed"}
    if isinstance(solved, str):
        return {"G": None, "P": loss, "unknowns": int(len(keep)), "fixed": int(fixed.sum()), "gamma": None,
                "status": solved}
    psi[keep] = solved
    G = float(psi @ (K @ psi))
    out = {"G": G, "P": loss, "unknowns": int(len(keep)), "fixed": int(fixed.sum())}
    if loss < FLOOR * emf:
        out.update(gamma=None, status="below the floor")
    elif loss - G <= 1e-9 * loss:       # P - G <= 0 up to round-off: the potential removes all of it
        out.update(gamma=None, status="not usable")
    else:
        out.update(gamma=G / (loss - G), status="ok")
    return out


def _solve(A, b):
    """psi on the free unknowns; None where the system is above DIRECT_LIMIT and PyAMG is not installed (no direct
    solve of that size after the main one), or a status text where PyAMG's residual is above 1e-8 of the right side."""
    import scipy.sparse.linalg as spla
    from galerkin.kernels import spsolve
    if A.shape[0] <= DIRECT_LIMIT:
        return spsolve(A.tocsc(), b)
    try:
        import pyamg
    except ImportError:
        return None
    ml = pyamg.smoothed_aggregation_solver(A, symmetry="symmetric")
    x = ml.solve(b, tol=1e-12, accel="cg", maxiter=500)
    scale = float(np.linalg.norm(b))
    if scale > 0 and float(np.linalg.norm(A @ x - b)) > 1e-8 * scale:
        return "not computed: the iterative solve did not converge"
    return x
