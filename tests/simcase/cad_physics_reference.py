# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent P1 solver for the CAD stage 6a corpus (cad_physics_cases.json, case IV1).

It solves, on a given tetrahedral mesh in metres, the discrete problems the route is to solve: steady
electric conduction, its Joule density, and steady or transient conduction (backward Euler with
consistent P1 capacity), with fixed values, convection and insulated faces. It uses numpy and scipy's
sparse solver only and imports nothing of the solvers it checks, so the same discrete problem solved by
both must agree to rounding. Units are SI.

A mesh is ``nodes`` (N, 3) in metres, ``tets`` (M, 4) node indices and ``region`` (M,) a body index per
tetrahedron; boundary data are lists of triangles (node indices) per face."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def gradients(nodes, tets):
    """The gradients of the four P1 hat functions of each tetrahedron (M, 4, 3) and their volumes (M,)."""
    p = nodes[tets]
    d = p[:, 1:] - p[:, :1]  # (M, 3, 3): rows are edges from vertex 0
    det = np.linalg.det(d)
    inv = np.linalg.inv(d)  # columns are the gradients of hats 1..3
    g = np.empty((len(tets), 4, 3))
    g[:, 1:] = np.transpose(inv, (0, 2, 1))
    g[:, 0] = -g[:, 1:].sum(axis=1)
    return g, np.abs(det) / 6


def stiffness(nodes, tets, coefficient):
    """sum_e coefficient_e V_e grad(phi_i) . grad(phi_j) (N, N), coefficient per tetrahedron."""
    g, vol = gradients(nodes, tets)
    local = np.einsum("eik,ejk->eij", g, g) * (coefficient * vol)[:, None, None]
    rows = np.repeat(tets, 4, axis=1).ravel()
    cols = np.tile(tets, (1, 4)).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(len(nodes),) * 2)


def capacity(nodes, tets, coefficient):
    """The consistent P1 capacity sum_e coefficient_e V_e (1 + delta_ij) / 20 (N, N)."""
    _, vol = gradients(nodes, tets)
    base = (np.ones((4, 4)) + np.eye(4)) / 20
    local = base[None] * (coefficient * vol)[:, None, None]
    rows = np.repeat(tets, 4, axis=1).ravel()
    cols = np.tile(tets, (1, 4)).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(len(nodes),) * 2)


def load(nodes, tets, density):
    """sum_e density_e V_e / 4 to each vertex (N,): a source constant on each tetrahedron."""
    _, vol = gradients(nodes, tets)
    out = np.zeros(len(nodes))
    np.add.at(out, tets, np.repeat((density * vol / 4)[:, None], 4, axis=1))
    return out


def triangle_areas(nodes, tris):
    p = nodes[np.asarray(tris)]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def convection(nodes, tris, coefficient):
    """The P1 convection term coefficient int phi_i phi_j dA over triangles (N, N), consistent:
    A (1 + delta_ij) / 12."""
    tris = np.asarray(tris)
    area = triangle_areas(nodes, tris)
    base = (np.ones((3, 3)) + np.eye(3)) / 12
    local = base[None] * (coefficient * area)[:, None, None]
    rows = np.repeat(tris, 3, axis=1).ravel()
    cols = np.tile(tris, (1, 3)).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(len(nodes),) * 2)


def convection_load(nodes, tris, coefficient, ambient):
    """coefficient ambient int phi_i dA (N,): A / 3 to each vertex."""
    tris = np.asarray(tris)
    out = np.zeros(len(nodes))
    np.add.at(out, tris, np.repeat((coefficient * ambient * triangle_areas(nodes, tris) / 3)[:, None], 3, axis=1))
    return out


def solve_fixed(matrix, rhs, fixed):
    """Solve matrix u = rhs with u[i] = value for (i, value) in fixed (a dict); returns u and the
    reaction r = matrix u - rhs (nonzero at fixed nodes: what flows in through them)."""
    n = matrix.shape[0]
    known = np.array(sorted(fixed), dtype=int)
    values = np.array([fixed[i] for i in known])
    free = np.setdiff1d(np.arange(n), known)
    u = np.zeros(n)
    u[known] = values
    a = matrix.tocsr()
    b = rhs[free] - a[free][:, known] @ values
    u[free] = spla.spsolve(a[free][:, free].tocsc(), b)
    return u, a @ u - rhs


def electric(nodes, tets, sigma, potentials):
    """Steady conduction div(sigma grad phi) = 0 with phi fixed at nodes (dict): the potential (N,), the
    reaction currents at the fixed nodes (A, positive into the body), the Joule density per tetrahedron
    sigma |grad phi|^2 (W/m^3) and the total Joule power (W)."""
    k = stiffness(nodes, tets, sigma)
    phi, reaction = solve_fixed(k, np.zeros(len(nodes)), potentials)
    g, vol = gradients(nodes, tets)
    field = np.einsum("eik,ei->ek", g, phi[tets])
    density = sigma * np.einsum("ek,ek->e", field, field)
    return phi, reaction, density, float(np.sum(density * vol))


def conduction_system(nodes, tets, k, convecting=(), source=None):
    """The steady operator and right-hand side: stiffness plus convection terms; loads from convection and
    a source per tetrahedron. convecting is a list of (triangles, coefficient, ambient)."""
    a = stiffness(nodes, tets, k)
    f = np.zeros(len(nodes)) if source is None else load(nodes, tets, source)
    for tris, h, ambient in convecting:
        a = a + convection(nodes, tris, h)
        f = f + convection_load(nodes, tris, h, ambient)
    return a, f


def steady(nodes, tets, k, fixed, convecting=(), source=None):
    """Steady conduction: temperature (N,) and reactions (W into the body at fixed nodes)."""
    a, f = conduction_system(nodes, tets, k, convecting, source)
    return solve_fixed(a, f, fixed)


def transient(nodes, tets, k, rho_c, initial, dt, steps, fixed=None, convecting=(), source=None, start="v10"):
    """Backward Euler with consistent capacity M: (M / dt + A) T_{n+1} = M / dt T_n + f, the fixed nodes at
    their values from t_0 and every other node at ``initial`` (contract version 10 section 9; start "t0"
    puts every node at ``initial`` and the fixed values from the first step instead). Returns the
    temperatures (steps + 1, N), the stored heat 1^T M (T_n - initial), which at t_0 already holds the
    fixed nodes' layer (rho c (T1 - T0) times the integral of their hat functions), and the heat let in
    up to each step (the reactions at fixed nodes, convection and source, times dt), which does not: so
    stored - stored[0] = let_in."""
    fixed = fixed or {}
    a, f = conduction_system(nodes, tets, k, convecting, source)
    m = capacity(nodes, tets, rho_c)
    t0 = np.array(initial, dtype=float)  # the uniform initial temperature the stored heat is counted from
    t = t0.copy()
    if start == "v10":  # contract version 10 section 9: fixed faces hold their value from t_0
        for i, value in fixed.items():
            t[i] = value
    else:  # "t0": every node at initial at t_0, the fixed values from the first step (TH1c and TH3c's inputs)
        assert start == "t0", start
    history, stored, let_in = [t.copy()], [float(np.ones(len(nodes)) @ (m @ (t - t0)))], [0.0]
    lhs = (m / dt + a).tocsr()
    ones = np.ones(len(nodes))
    conv = sp.csr_matrix((len(nodes),) * 2)
    conv_f = np.zeros(len(nodes))
    for tris, h, ambient in convecting:
        conv = conv + convection(nodes, tris, h)
        conv_f = conv_f + convection_load(nodes, tris, h, ambient)
    src = np.zeros(len(nodes)) if source is None else load(nodes, tets, source)
    known = np.array(sorted(fixed), dtype=int)
    values = np.array([fixed[i] for i in known])
    free = np.setdiff1d(np.arange(len(nodes)), known)
    factor = spla.splu(lhs[free][:, free].tocsc())  # one factorization for every step
    coupling = lhs[free][:, known]
    for _ in range(steps):
        rhs = m @ t / dt + f
        t = np.zeros(len(nodes))
        t[known] = values
        t[free] = factor.solve(rhs[free] - coupling @ values)
        reaction = lhs @ t - rhs
        history.append(t.copy())
        stored.append(float(ones @ (m @ (t - t0))))
        # heat in over the step, times dt: the stiffness's rows sum to zero, so summing the system's rows
        # gives 1^T M (T - T_n) / dt = (the fixed nodes' reactions) + 1^T (convection load - C T) + source
        into = float(reaction.sum()) + float(ones @ (conv_f - conv @ t)) + float(src.sum())
        let_in.append(let_in[-1] + dt * into)
    return np.array(history), np.array(stored), np.array(let_in)
