# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc diagnostics of the unmet 3D Navier-Stokes iteration criteria (docs/packages/galerkin/navier_stokes3d.md).

Not criteria: experiments that separate the two parts of the block preconditioner on the K2' measure (the first
Jacobian system, at the direct Stokes solution, solved to 1e-6 by flexible GMRES):
- E1 the velocity block alone: GMRES on F x = r_u, preconditioned by one smoothed-aggregation V-cycle or by the
  P2 -> P1 two-level cycle;
- E2 the Schur approximation alone: the outer iterations with F^-1 applied exactly (sparse LU of F), with LSC and
  with the pressure mass;
- E3 the K4' lid cavity at Re 400 with F exact.
The operators are the engine's own (galerkin._navier_stokes3d_krylov.Krylov); only the outer loop is written here.
``python tests/galerkin/navier_stokes3d_causes.py <e1|e2|e3> <case> <n> [...]`` prints one JSON line.
"""
import json
import resource
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_common as ns3d_common
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import _stokes3d_common as common
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

ETA = 1e-6
CAP = 1000


def _problem(case, n):
    if case == "m":
        velocity, _, _, force, traction = t.manufactured_ns(20.0)
        return QuadraticMesh3D(t.cases.cube(n)), 20.0, {w: velocity for w in t.cases.MANUFACTURED_WALLS}, \
            {"z1": traction}, force
    velocity, _, _, force, traction = t.beltrami(10.0)
    return QuadraticMesh3D(t.beltrami_mesh(n)), 10.0, {w: velocity for w in t.B_WALLS}, {"z1": traction}, force


def first_system(case, n):
    """(system, Jacobian, right side) of the K2' measure."""
    mesh, rho, prescribed, traction, force = _problem(case, n)
    setup = common.Setup(mesh, 1.0, prescribed, traction, force)
    system = ns3d_common.System(setup, np.full(mesh.linear_mesh.num_tets, rho))
    u_s, _, _ = system.solve(system.problem.A, setup.load)
    C = system.oseen(u_s)
    return system, system.problem.A + C + system.newton_part(u_s), setup.load + C @ u_s


def _blocks(system, schur, matrix, rhs):
    """The engine's F, B_f, K, right side and its velocity-block operators (V-cycle, two-level)."""
    krylov = kr.Krylov(system, schur)
    setup, problem, free = system.setup, system.problem, krylov.free
    matrix = sp.csr_matrix(matrix)
    u = setup.u.copy()
    F = matrix[free][:, free].tocsr()
    Bf = krylov.Bf
    b = np.concatenate([(rhs - matrix @ u)[free], -(problem.B @ u)])
    K = sp.bmat([[F, Bf.T], [Bf, None]], format="csr")
    M = sp.diags(krylov.mask)
    full = (M @ matrix @ M + sp.diags(1.0 - krylov.mask)).tobsr(blocksize=(3, 3))
    n3 = 3*problem.n2
    hierarchy = krylov.pyamg.smoothed_aggregation_solver(full, B=krylov.near_null, BH=krylov.near_null.copy(),
                                                         **kr.AMG_SETUP)
    cycle = hierarchy.aspreconditioner(cycle='V')
    pmg = krylov._p_multigrid(full)

    def lift(apply):
        def out(r_u):
            r = np.zeros(n3)
            r[free] = r_u
            return np.asarray(apply(r))[free]
        return out

    return krylov, F, Bf, K, b, {"vcycle": lift(lambda r: cycle @ r), "pmg": lift(pmg)}


def boundary_weighted(krylov, system, weight=0.1):
    """E4 (test-only variant, after the boundary-adjusted LSC of Elman et al.): D^-1 multiplied by `weight` on the
    free velocity components of every P2 node that shares a tetrahedron with a prescribed node, and the pressure
    Laplacian B D^-1 B^T rebuilt with it. Not the engine's LSC and not a solver option."""
    problem = system.problem
    held_nodes = np.unique(np.flatnonzero(krylov.mask == 0.0)//3)
    touching = np.zeros(problem.n2, dtype=bool)
    touching[held_nodes] = True
    tets = problem.mesh.tets
    adjacent = np.zeros(problem.n2, dtype=bool)
    adjacent[np.unique(tets[np.any(touching[tets], axis=1)])] = True
    scale = np.where(adjacent[krylov.free//3], weight, 1.0)
    krylov.d_inv = krylov.d_inv*scale
    laplace = (krylov.Bf @ sp.diags(krylov.d_inv) @ krylov.Bf.T).tocsr()
    if krylov.enclosed:
        raise ValueError("E4 is defined for the open K2' cases only")
    krylov.laplace = splu(laplace.tocsc(), permc_spec="COLAMD")
    return float(np.mean(scale < 1.0))


def e4(case, n, weights=(0.1,)):
    """Outer iterations of the K2' system with F exact and the boundary-weighted LSC."""
    system, J, rhs = first_system(case, n)
    out = {}
    lu = None
    for w in weights:
        krylov, F, Bf, K, b, _ = _blocks(system, "lsc", J, rhs)
        share = boundary_weighted(krylov, system, w)
        lu = lu or splu(F.tocsc(), permc_spec="COLAMD")
        out[f"weight {w}"] = dict(outer(krylov, F, Bf, K, b, lu.solve), weighted_share=share)
    return _record(case=case, n=n, **out)


def _record(**kw):
    kw["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    return kw


def e1(case, n):
    """GMRES iterations on F x = r_u (the velocity part of the K2' right side) to ETA, per velocity operator."""
    system, J, rhs = first_system(case, n)
    _, F, _, _, b, ops = _blocks(system, "lsc", J, rhs)
    r_u = b[:F.shape[0]]
    out = {}
    for name, op in ops.items():
        x, count = kr.fgmres(lambda v: F @ v, op, r_u, ETA, kr.RESTART, CAP)
        out[name] = dict(iterations=count, residual=float(np.linalg.norm(r_u - F @ x)/np.linalg.norm(r_u)))
    return _record(case=case, n=n, unknowns_velocity=int(F.shape[0]), **out)


def outer(krylov, F, Bf, K, b, velocity):
    nu = F.shape[0]

    def precondition(y):
        r_u, r_p = y[:nu], y[nu:]
        p = -krylov._schur_inverse(r_p, F)
        return np.concatenate([velocity(r_u - Bf.T @ p), p])

    x, count = kr.fgmres(lambda v: K @ v, precondition, b, ETA, kr.RESTART, CAP)
    return dict(iterations=count, residual=float(np.linalg.norm(b - K @ x)/np.linalg.norm(b)))


def e2(case, n, velocity_modes=("exact",), schurs=("lsc", "pressure_mass")):
    """Outer FGMRES iterations of the K2' system with the given velocity operators and Schur approximations."""
    system, J, rhs = first_system(case, n)
    out = {}
    lu = None
    for schur in schurs:
        krylov, F, Bf, K, b, ops = _blocks(system, schur, J, rhs)
        for mode in velocity_modes:
            if mode == "exact":
                if lu is None:
                    start = time.perf_counter()
                    lu = splu(F.tocsc(), permc_spec="COLAMD")
                    out["factor_seconds"] = time.perf_counter() - start
                velocity = lu.solve
            else:
                velocity = ops[mode]
            out[f"{mode}/{schur}"] = outer(krylov, F, Bf, K, b, velocity)
    return _record(case=case, n=n, **out)


def e3(n, modes=("exact",)):
    """The K4' lid cavity: Re 1 to 400 by continuation with solver="gmres", then the Newton system at Re 400 with
    F exact (and the given velocity operators), LSC against the pressure mass."""
    from test_navier_stokes3d_fgmres import LADDER
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    mesh = QuadraticMesh3D(t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), t.ALL_FACES))
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    velocity = None
    for re in LADDER:
        result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0/re, prescribed_velocity=walls,
                                        initial_velocity=velocity, solver="gmres")
        velocity = np.array(result.velocity)
    setup = common.Setup(mesh, 1.0/400.0, walls, None, None)
    system = ns3d_common.System(setup, np.ones(mesh.linear_mesh.num_tets))
    u = velocity.ravel()
    C = system.oseen(u)
    J, rhs = system.problem.A + C + system.newton_part(u), setup.load + C @ u
    out, lu = {}, None
    for schur in ("lsc", "pressure_mass"):
        krylov, F, Bf, K, b, ops = _blocks(system, schur, J, rhs)
        for mode in modes:
            if mode == "exact":
                lu = lu or splu(F.tocsc(), permc_spec="COLAMD")
                op = lu.solve
            else:
                op = ops[mode]
            out[f"{mode}/{schur}"] = outer(krylov, F, Bf, K, b, op)
    return _record(n=n, **out)


if __name__ == "__main__":
    task, *rest = sys.argv[1:]
    start = time.perf_counter()
    if task == "e1":
        row = e1(rest[0], int(rest[1]))
    elif task == "e2":
        row = e2(rest[0], int(rest[1]), tuple(rest[2:]) or ("exact",))
    elif task == "e4":
        row = e4(rest[0], int(rest[1]), tuple(float(w) for w in rest[2:]) or (0.1,))
    else:
        row = e3(int(rest[0]), tuple(rest[1:]) or ("exact",))
    row["seconds"] = time.perf_counter() - start
    print(json.dumps(row))
