# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc diagnostics of the unmet 3D Stokes criteria (docs/packages/galerkin/stokes3d.md).

Not criteria: experiments that test a stated cause of a registered criterion that was not met.
``python tests/galerkin/stokes3d_causes.py st3 [n ...]`` prints JSON.
"""
import json
import sys

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh, splu, spilu, spsolve_triangular

import test_stokes3d as cases
from galerkin import _stokes3d_adapter as adapter
from galerkin import _stokes3d_iterative as iterative
from galerkin import stokes3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D


# -- ST-3: the first incomplete factor (drop 1e-4, fill 10) of the scalar velocity stiffness ------------------------

def manufactured_block(n):
    """The mu = 1 scalar P2 stiffness of D2 restricted to the free nodes (every component has the same ones)."""
    quad = QuadraticMesh3D(cases.cube(n))
    gradients, volumes = adapter.geometry(quad.linear_mesh)
    _, deriv = adapter.tet10_basis(stokes3d._GAUSS2)
    S = iterative.scalar_stiffness(quad, gradients, volumes, np.ones(len(volumes)), deriv)
    held = np.unique(np.concatenate([quad.tagged_faces[t] for t in cases.MANUFACTURED_WALLS]))
    free = np.setdiff1d(np.arange(quad.num_nodes), held)
    return S[free][:, free].tocsc()


def factor_record(S, drop, fill):
    """The engine's construction (spilu, symmetric ordering, L and diag U) at the given drop tolerance and fill
    factor, with its fill, its departure from symmetry and the extreme eigenvalues of (Q^T L D L^T Q)^-1 S."""
    f = spilu(S, drop_tol=drop, fill_factor=fill, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
              options=dict(Equil=False))
    assert np.array_equal(f.perm_r, f.perm_c)
    order = np.argsort(f.perm_c)
    L, U = sp.csr_matrix(f.L), sp.csr_matrix(f.U)
    d = np.asarray(U.diagonal())
    asym = sp.linalg.norm(U - sp.diags(d) @ L.T)/sp.linalg.norm(U)
    lower, upper_t = L, sp.csr_matrix(L.T)
    n = S.shape[0]

    def p_inv(x):
        z = x[order]
        y = spsolve_triangular(lower, z, lower=True, unit_diagonal=True)
        y = spsolve_triangular(upper_t, y/d, lower=False, unit_diagonal=True)
        out = np.empty_like(y)
        out[order] = y
        return out

    def p_mul(x):
        z = x[order]
        y = lower @ (d*(upper_t @ z))
        out = np.empty_like(y)
        out[order] = y
        return out

    P = LinearOperator((n, n), matvec=p_mul, dtype=float)
    Pinv = LinearOperator((n, n), matvec=p_inv, dtype=float)
    lmax = float(eigsh(S, k=1, M=P, Minv=Pinv, which="LA", tol=1e-6, return_eigenvectors=False)[0])
    s_lu = splu(S.tocsc())
    Sinv = LinearOperator((n, n), matvec=s_lu.solve, dtype=float)
    inv_min = float(eigsh(P, k=1, M=sp.csr_matrix(S), Minv=Sinv, which="LA", tol=1e-6,
                          return_eigenvectors=False)[0])
    return dict(drop=drop, fill_factor=fill, nnz_S=int(S.nnz), nnz_L=int(L.nnz), nnz_U=int(U.nnz),
                fill_ratio=float((L.nnz + U.nnz - n)/S.nnz), asymmetry=float(asym),
                lambda_min=1.0/inv_min, lambda_max=lmax, kappa=lmax*inv_min, min_d=float(d.min()))


def st3(levels=(4, 8, 16)):
    out = {}
    for n in levels:
        S = manufactured_block(n)
        out[n] = [factor_record(S, drop, fill) for drop, fill in ((1e-4, 10), (1e-4, 1000), (1e-6, 30), (0.0, 1000))]
    return out


# -- ST-1: the pressure-block scale and the spectrum of the preconditioned saddle system ------------------------

def _velocity_factor_matrix(S, drop, fill):
    """P_v of one component as an explicit sparse matrix, Q^T L D L^T Q (the engine's construction)."""
    f = spilu(S.tocsc(), drop_tol=drop, fill_factor=fill, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
              options=dict(Equil=False))
    L = sp.csr_matrix(f.L)
    inner = (L @ sp.diags(np.asarray(f.U.diagonal())) @ L.T).tocsr()
    order = np.argsort(f.perm_c)
    q = sp.csr_matrix((np.ones(len(order)), (np.arange(len(order)), order)), shape=(len(order),)*2)
    return (q.T @ inner @ q).tocsr()


def preconditioned_spectrum(n, drop, fill, scale):
    """Extreme and inner eigenvalues of P^-1 K for D2 (mu = 1) with the pressure block scaled by `scale`."""
    import test_stokes3d_minres as m
    mesh, kwargs = m._manufactured(n, False)
    K, b, free, enclosed, problem = m.system_of(mesh, kwargs)
    assert not enclosed
    quad = QuadraticMesh3D(mesh)
    _, deriv = adapter.tet10_basis(stokes3d._GAUSS2)
    S = iterative.scalar_stiffness(quad, problem.gradients, problem.volumes, problem.viscosity, deriv)
    component, node = free % 3, free//3
    blocks, cache = [None]*len(free), {}
    pv = sp.lil_matrix((len(free), len(free)))
    parts = []
    for c in range(3):
        positions = np.flatnonzero(component == c)
        nodes = node[positions]
        key = nodes.tobytes()
        if key not in cache:
            cache[key] = _velocity_factor_matrix(S[nodes][:, nodes], drop, fill)
        parts.append((positions, cache[key]))
    order = np.concatenate([pos for pos, _ in parts])
    pv = sp.block_diag([mat for _, mat in parts], format="csr")
    back = np.empty(len(order), dtype=int)
    back[order] = np.arange(len(order))
    pv = pv[back][:, back]
    lumped = np.bincount(quad.linear_mesh.tets.ravel(), weights=np.repeat(problem.volumes/(4*problem.viscosity), 4),
                         minlength=problem.nv)
    P = sp.block_diag([pv, sp.diags(lumped*scale)], format="csc")
    K = K.tocsc()
    extremes = eigsh(K, k=2, M=P, which="BE", tol=1e-8, return_eigenvectors=False)
    # shift-invert at 0: "LA" gives the positive eigenvalues nearest 0, "SA" the negative ones
    pos = eigsh(K, k=1, M=P, sigma=0.0, which="LA", tol=1e-8, return_eigenvectors=False)
    neg = eigsh(K, k=1, M=P, sigma=0.0, which="SA", tol=1e-8, return_eigenvectors=False)
    return dict(n=n, drop=drop, fill_factor=fill, scale=scale, size=int(K.shape[0]),
                negative=[float(extremes.min()), float(neg.max())], positive=[float(pos.min()), float(extremes.max())])


def minres_bound_iterations(negative, positive, tolerance=1e-10):
    """Iterations for the two-interval MINRES bound to reach `tolerance`: [-b, -a] U [c, d] enlarged to equal
    lengths (the shorter interval extended away from zero), rho = (sqrt(bd) - sqrt(ac))/(sqrt(bd) + sqrt(ac)),
    bound 2 rho^(k/2)."""
    b, a = -negative[0], -negative[1]
    c, d = positive
    length = max(b - a, d - c)
    b, d = a + length, c + length
    rho = (np.sqrt(b*d) - np.sqrt(a*c))/(np.sqrt(b*d) + np.sqrt(a*c))
    return float(2*np.log(tolerance/2)/np.log(rho))


def minres_count(n, drop, fill, scale):
    import test_stokes3d_minres as m
    saved = iterative.DROP_TOLERANCE, iterative.FILL_FACTOR, iterative.INJECT["pressure_scale"]
    iterative.DROP_TOLERANCE, iterative.FILL_FACTOR, iterative.INJECT["pressure_scale"] = drop, fill, scale
    try:
        return m.iterations_of(m._manufactured(n, False))
    finally:
        iterative.DROP_TOLERANCE, iterative.FILL_FACTOR, iterative.INJECT["pressure_scale"] = saved


def st1(levels=(4, 8), scales=(1.0, 10.0, 100.0, 1000.0)):
    out = []
    for n in levels:
        for drop, fill in ((1e-4, 10), (0.0, 1000)):
            for scale in scales:
                row = preconditioned_spectrum(n, drop, fill, scale)
                row["bound_iterations"] = minres_bound_iterations(row["negative"], row["positive"])
                row["iterations"] = minres_count(n, drop, fill, scale)
                out.append(row)
    return out


# -- ST-2: the duct flow rate -------------------------------------------------------------------------------

def interpolant_flow_rate(mesh, b):
    """Outward flux through x1 of the P2 interpolant of the exact profile: on a straight triangle the P2
    interpolant integrates to area/3 times the sum of its three edge-midpoint values (vertex weights 0)."""
    faces = np.asarray(mesh.tagged_faces["x1"])
    p = mesh.nodes[faces]
    area = 0.5*np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    mids = np.concatenate([(p[:, i] + p[:, j])/2 for i, j in ((0, 1), (1, 2), (2, 0))])
    u = cases.duct_profile(mids, b).reshape(3, -1).sum(axis=0)
    return float(np.sum(area/3*u))


def st2(levels=(2, 4, 8), widths=(0.5, 1.0), minres_levels=()):
    out = []
    for b in widths:
        exact = float(cases.duct_flow_rate(b))
        for n in levels + tuple(minres_levels):
            mesh = cases.duct_mesh(n, b)
            kwargs = dict(dynamic_viscosity=cases.MU, prescribed_velocity=cases.DUCT_WALLS, traction=cases.duct_traction(b))
            solver = "minres" if n in minres_levels else "direct"
            result = cases.solve_stokes_3d(mesh, solver=solver, **kwargs) if solver == "minres" else \
                cases.solve_stokes_3d(mesh, **kwargs)
            out.append(dict(b=b, n=n, solver=solver, solve=float(result.volumetric_flow_rate["x1"]/exact - 1),
                            interpolant=interpolant_flow_rate(mesh, b)/exact - 1))
    return out


if __name__ == "__main__":
    task, *rest = sys.argv[1:]
    if task == "st1":
        print(json.dumps(st1(tuple(int(x) for x in rest) or (4, 8)), indent=1))
    if task == "st2":
        print(json.dumps(st2(minres_levels=tuple(int(x) for x in rest)), indent=1))
    if task == "st3":
        print(json.dumps(st3(tuple(int(x) for x in rest) or (4, 8, 16)), indent=1))
