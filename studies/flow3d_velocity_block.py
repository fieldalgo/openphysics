# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Study before a registration: preconditioners for the P2 vector velocity block of the 3D Navier-Stokes system.

This chooses candidates; it asserts nothing and is not a criterion. Cases and systems are those of
studies/navier_stokes3d_pcd.py: one Newton system per case, with the velocity block F (free components, the Jacobian
including the Newton part). For each candidate V ~ F^-1 the script reports:

- setup seconds, and the stored size of its operators (hierarchy matrices, in MiB);
- "alone": flexible-GMRES iterations and seconds for F x = r_u to 1e-6 with V as the preconditioner;
- "outer": the K2' measure (outer flexible GMRES to 1e-6 on the whole system, the engine's block preconditioner)
  with V as the velocity block and the engine's LSC or pressure mass as S^-1 (only with --outer);
- the direct reference: the sparse LU of F (factor seconds, nnz of L + U in MiB, and the outer count with it).

Candidates:
- vcycle, vcycle2: one or two V-cycles of the engine's smoothed aggregation on the 3 x 3 node blocks;
- pmg, pmg_gs4, pmg2: the engine's P2 -> P1 two-level cycle (2 block Gauss-Seidel sweeps each way); 4 sweeps; two
  cycles;
- pmg_cheb: the two-level cycle with a block-Jacobi Chebyshev smoother of degree 3 in place of Gauss-Seidel;
- pmg_schwarz: the two-level cycle with one overlapping Schwarz sweep (PyAMG's default patches) each way;
- pmg_oseen: the two-level cycle whose operators are built from A + C(u), the Oseen part without the Newton term;
- sa_theta: smoothed aggregation with strength theta = 0.25; sa_evolution: evolution strength;
- rootnode: PyAMG's root-node aggregation on the node blocks;
- air: PyAMG's AIR (approximate ideal restriction) on the scalar rows;
- rs_blockdiag: classical Ruge-Stuben per velocity component on the component-diagonal blocks of F;
- pmg_scipy: the two-level cycle with SciPy only (block sweeps as natural-order LU solves of the block-lower and
  block-upper parts, the coarse correction by a sparse LU of P^T F P);
- pmg_line: the two-level cycle with one multiplicative Schwarz sweep over the z-lines of P2 nodes (all three
  components of a line at once) each way; defined from the node coordinates, so for box meshes only.

Cases besides those of the PCD study: "stretch<a>", the plane Poiseuille flow in the box 2 x 1 x 1/a with (n, n, n)
cells, linearized at its exact velocity (Re 50).

    python studies/flow3d_velocity_block.py <case> <n> [--outer] [candidates ...]

With FLOW3D_CACHE set to a directory, the lid cavity's continuation velocity is stored there and reused.

prints one JSON line.
"""
import json
import os
import resource
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

sys.path.insert(0, "tests/galerkin")
sys.path.insert(0, "studies")

import navier_stokes3d_causes as causes  # noqa: E402
import navier_stokes3d_pcd as pcd_study  # noqa: E402
from galerkin import _navier_stokes3d_krylov as kr  # noqa: E402

ETA = 1e-6
CAP = 1000
CANDIDATES = ("vcycle", "vcycle2", "pmg", "pmg_gs4", "pmg2", "pmg_cheb", "pmg_schwarz", "pmg_oseen", "sa_theta",
              "sa_evolution", "rootnode", "air", "rs_blockdiag", "pmg_line", "pmg_scipy")


def _mib(matrices):
    return sum(m.data.nbytes + getattr(m, "indices", np.zeros(0)).nbytes + getattr(m, "indptr", np.zeros(0)).nbytes
               for m in matrices)/2**20


def _hierarchy_mib(h):
    mats = []
    for level in h.levels:
        for name in ("A", "P", "R"):
            if hasattr(level, name):
                mats.append(sp.csr_matrix(getattr(level, name)))
    return _mib(mats)


class Context:
    def __init__(self, system, J, rhs):
        self.system = system
        self.krylov, self.F, self.Bf, self.K, self.b, _ = causes._blocks(system, "lsc", J, rhs)
        krylov = self.krylov
        self.pyamg = krylov.pyamg
        self.free = krylov.free
        self.n3 = 3*system.problem.n2
        M = sp.diags(krylov.mask)
        self.full = (M @ sp.csr_matrix(J) @ M + sp.diags(1.0 - krylov.mask)).tobsr(blocksize=(3, 3))
        self.J = J

    def lift(self, apply):
        free, n3 = self.free, self.n3

        def out(r_u):
            r = np.zeros(n3)
            r[free] = r_u
            return np.asarray(apply(r))[free]
        return out

    def masked(self, matrix):
        M = sp.diags(self.krylov.mask)
        return (M @ sp.csr_matrix(matrix) @ M + sp.diags(1.0 - self.krylov.mask)).tobsr(blocksize=(3, 3))


def _sa(ctx, matrix, **changes):
    setup = dict(kr.AMG_SETUP, **changes)
    h = ctx.pyamg.smoothed_aggregation_solver(matrix, B=ctx.krylov.near_null, BH=ctx.krylov.near_null.copy(),
                                              **setup)
    return h


def _cycles(h, count):
    cycle = h.aspreconditioner(cycle='V')

    def apply(r):
        z = np.asarray(cycle @ r)
        for _ in range(count - 1):
            z = z + np.asarray(cycle @ (r - h.levels[0].A @ z))
        return z
    return apply


def _chebyshev(full, degree=3):
    """x <- x + p(D^-1 F) D^-1 (r - F x), D the 3 x 3 block diagonal, on [lmax/30, 1.1 lmax] (lmax by power
    iteration on D^-1 F, a fixed start vector)."""
    csr = full.tocsr()
    n = csr.shape[0]
    blocks = np.zeros((n//3, 3, 3))
    diag = full.tobsr(blocksize=(3, 3))
    rows = np.repeat(np.arange(n//3), np.diff(diag.indptr))
    on = diag.indices == rows
    blocks[rows[on]] = diag.data[on]
    inv = np.linalg.inv(blocks)

    def dinv(v):
        return np.einsum("kij,kj->ki", inv, v.reshape(-1, 3)).ravel()

    v = np.ones(n)/np.sqrt(n)
    lmax = 1.0
    for _ in range(30):
        w = dinv(csr @ v)
        lmax = float(np.linalg.norm(w))
        v = w/lmax
    lo, hi = lmax/30.0, 1.1*lmax
    theta, delta = (hi + lo)/2, (hi - lo)/2

    def smooth(x, r):
        res = r - csr @ x
        sigma = theta/delta
        rho = 1.0/sigma
        d = dinv(res)/theta
        for _ in range(degree):
            x = x + d
            res = res - csr @ d
            rho_new = 1.0/(2*sigma - rho)
            d = rho_new*rho*d + 2*rho_new/delta*dinv(res)
            rho = rho_new
        return x
    return smooth


def _two_level(ctx, full, smoother="gs", sweeps=2, cycles=1):
    pyamg = ctx.pyamg
    relax = pyamg.relaxation.relaxation
    P = kr.p2_to_p1_prolongation(ctx.krylov.problem)
    csr = full.tocsr()
    coarse = (P.T @ csr @ P).tobsr(blocksize=(3, 3))
    near_null = np.kron(np.ones((ctx.krylov.problem.nv, 1)), np.eye(3))
    h = pyamg.smoothed_aggregation_solver(coarse, B=near_null, BH=near_null.copy(), **kr.AMG_SETUP)
    coarse_cycle = h.aspreconditioner(cycle='V')
    cheb = _chebyshev(full) if smoother == "cheb" else None
    extra_mib = 0.0
    if smoother == "schwarz":                     # PyAMG caches the patch inverses on the matrix: build them now
        params = relax.schwarz_parameters(csr)
        extra_mib = (params[2].nbytes + params[0].nbytes)/2**20
    if smoother == "line":                        # multiplicative Schwarz over the z-lines of nodes
        subdomain, ptr = _lines(ctx)
        params = relax.schwarz_parameters(csr, subdomain=subdomain, subdomain_ptr=ptr)
        extra_mib = (params[2].nbytes + params[0].nbytes)/2**20

    def pre(z, r):
        if smoother == "gs":
            relax.block_gauss_seidel(full, z, r, iterations=sweeps, sweep='forward', blocksize=3)
        elif smoother in ("schwarz", "line"):
            relax.schwarz(csr, z, r, iterations=1, sweep='forward')
        else:
            z[:] = cheb(z, r)

    def post(z, r):
        if smoother == "gs":
            relax.block_gauss_seidel(full, z, r, iterations=sweeps, sweep='backward', blocksize=3)
        elif smoother in ("schwarz", "line"):
            relax.schwarz(csr, z, r, iterations=1, sweep='backward')
        else:
            z[:] = cheb(z, r)

    def apply(r):
        z = np.zeros_like(r)
        for _ in range(cycles):
            pre(z, r)
            z = z + P @ np.asarray(coarse_cycle @ (P.T @ (r - csr @ z)))
            post(z, r)
        return z
    return apply, _hierarchy_mib(h) + _mib([sp.csr_matrix(P)]) + extra_mib


def _two_level_scipy(ctx, full, sweeps=2):
    """The two-level cycle with SciPy only: block Gauss-Seidel sweeps as sparse LU solves of the 3 x 3 block-lower
    (forward) and block-upper (backward) parts in natural order, and the coarse correction by a sparse LU of
    P^T F P."""
    csr = full.tocsr()
    n = csr.shape[0]
    coo = csr.tocoo()
    block_row, block_col = coo.row//3, coo.col//3
    lower = sp.csr_matrix((coo.data[block_row >= block_col], (coo.row[block_row >= block_col],
                                                               coo.col[block_row >= block_col])), shape=(n, n))
    upper = sp.csr_matrix((coo.data[block_row <= block_col], (coo.row[block_row <= block_col],
                                                               coo.col[block_row <= block_col])), shape=(n, n))
    forward = splu(lower.tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0)
    backward = splu(upper.tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0)
    P = kr.p2_to_p1_prolongation(ctx.krylov.problem)
    coarse = splu((P.T @ csr @ P).tocsc(), permc_spec="COLAMD")

    def apply(r):
        z = np.zeros_like(r)
        for _ in range(sweeps):
            z = z + forward.solve(r - csr @ z)
        z = z + P @ coarse.solve(P.T @ (r - csr @ z))
        for _ in range(sweeps):
            z = z + backward.solve(r - csr @ z)
        return z
    size = sum((f.L.nnz + f.U.nnz)*12 for f in (forward, backward, coarse))/2**20
    return apply, size + _mib([sp.csr_matrix(P)])


def build_candidate(ctx, name):
    pyamg = ctx.pyamg
    if name in ("vcycle", "vcycle2"):
        h = _sa(ctx, ctx.full)
        return _cycles(h, 2 if name == "vcycle2" else 1), _hierarchy_mib(h)
    if name == "pmg":
        return _two_level(ctx, ctx.full)
    if name == "pmg_gs4":
        return _two_level(ctx, ctx.full, sweeps=4)
    if name == "pmg2":
        return _two_level(ctx, ctx.full, cycles=2)
    if name == "pmg_cheb":
        return _two_level(ctx, ctx.full, smoother="cheb")
    if name == "pmg_schwarz":
        return _two_level(ctx, ctx.full, smoother="schwarz")
    if name == "pmg_scipy":
        return _two_level_scipy(ctx, ctx.full)
    if name == "pmg_line":
        return _two_level(ctx, ctx.full, smoother="line")
    if name == "pmg_oseen":
        system = ctx.system
        u = getattr(ctx, "w", None)
        oseen = ctx.masked(system.problem.A + system.oseen(u))
        apply, mib = _two_level(ctx, oseen)
        return apply, mib
    if name == "sa_theta":
        h = _sa(ctx, ctx.full, strength=('symmetric', {'theta': 0.25}))
        return _cycles(h, 1), _hierarchy_mib(h)
    if name == "sa_evolution":
        h = _sa(ctx, ctx.full, strength=('evolution', {'k': 2, 'proj_type': 'l2', 'epsilon': 4.0}))
        return _cycles(h, 1), _hierarchy_mib(h)
    if name == "rootnode":
        h = pyamg.rootnode_solver(ctx.full, B=ctx.krylov.near_null, BH=ctx.krylov.near_null.copy(),
                                  symmetry='nonsymmetric', strength=('symmetric', {'theta': 0.0}),
                                  presmoother=('gauss_seidel', {'sweep': 'forward'}),
                                  postsmoother=('gauss_seidel', {'sweep': 'backward'}), max_coarse=10,
                                  coarse_solver='splu', keep=False)
        return _cycles(h, 1), _hierarchy_mib(h)
    if name == "air":
        h = pyamg.air_solver(ctx.full.tocsr(), max_coarse=10, coarse_solver='splu', keep=False)
        return _cycles(h, 1), _hierarchy_mib(h)
    if name == "rs_blockdiag":
        csr = ctx.full.tocsr()
        idx = [np.arange(c, ctx.n3, 3) for c in range(3)]
        hs = [pyamg.ruge_stuben_solver(csr[i][:, i].tocsr(), max_coarse=10, coarse_solver='splu', keep=False)
              for i in idx]
        cycles = [h.aspreconditioner(cycle='V') for h in hs]

        def apply(r):
            z = np.zeros_like(r)
            for i, c in zip(idx, cycles):
                z[i] = np.asarray(c @ r[i])
            return z
        return apply, sum(_hierarchy_mib(h) for h in hs)
    raise ValueError(name)


def build(case, n):
    """pcd_study.build, with the cavity's continuation velocity cached in $FLOW3D_CACHE (if set) as <case>_<n>.npy."""
    if case.startswith("stretch"):
        return _stretched(float(case.removeprefix("stretch")), n)
    cache = os.environ.get("FLOW3D_CACHE")
    if not case.startswith("cavity") or not cache:
        return pcd_study.build(case, n)
    path = os.path.join(cache, f"{case}_{n}.npy")
    if not os.path.exists(path):
        out = pcd_study.build(case, n)
        np.save(path, out[3])
        return out
    from galerkin import _stokes3d_common as common
    from galerkin.mesh3d import box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    t = pcd_study.t
    re = float(case.removeprefix("cavity"))
    mesh = QuadraticMesh3D(t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), t.ALL_FACES))
    walls = {g: t._lid if g == "y1" else (0.0, 0.0, 0.0) for g in t.ALL_FACES}
    setup = common.Setup(mesh, 1.0/re, walls, None, None)
    velocity = np.load(path)
    system, J, rhs = pcd_study._linearized(setup, 1.0, velocity)
    return system, J, rhs, velocity, (), tuple(walls)


def velocity_mass(problem, density):
    """The consistent P2 vector mass int rho N_a N_b on matching components, node-major (3 n2 x 3 n2)."""
    from galerkin import _stokes3d_adapter as adapter
    from galerkin import _stokes3d_common as common
    points, weights = common.duffy(4)
    values, _ = adapter.tet10_basis(points)
    local = np.einsum("q,qa,qb,t->tab", weights, values, values, 6*problem.volumes*density)
    tets = problem.mesh.tets
    rows = np.repeat(tets, 10, axis=1).ravel()
    cols = np.tile(tets, (1, 10)).ravel()
    scalar = sp.csr_matrix((local.ravel(), (rows, cols)), shape=(problem.n2, problem.n2))
    return sp.kron(scalar, sp.eye(3), format="csr")


def _stretched(aspect, n):
    """The plane Poiseuille flow in the box 2 x 1 x 1/aspect with (n, n, n) cells (y/z cell ratio aspect), mu = 0.05,
    G = 1 (Re 50), linearized at its exact velocity."""
    from galerkin import _stokes3d_common as common
    from galerkin.mesh3d import box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D

    def traction(sign):
        def f(x):
            p = 2.0 - x[:, 0]
            shear = (1 - 2*x[:, 1])/2
            return np.column_stack([p, -shear, 0*p]) if sign < 0 else np.column_stack([-p, shear, 0*p])
        return f
    mesh = QuadraticMesh3D(box_mesh(2.0, 1.0, 1.0/aspect, n, n, n))
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    setup = common.Setup(mesh, 0.05, walls, {"x0": traction(-1), "x1": traction(+1)}, None)
    y = mesh.nodes[:, 1]
    w = np.column_stack([10.0*y*(1 - y), 0*y, 0*y]).ravel()
    system, J, rhs = pcd_study._linearized(setup, 1.0, w)
    return system, J, rhs, w, ("x1",), tuple(walls)


def _lines(ctx):
    """The degrees of freedom of each z-line of P2 nodes (same x and y), all three components: Schwarz subdomains."""
    nodes = ctx.system.problem.mesh.nodes
    keys = np.round(nodes[:, :2], 9)
    _, line = np.unique(keys, axis=0, return_inverse=True)
    order = np.argsort(line, kind="stable")
    dofs = (3*order[:, None] + np.arange(3)[None, :]).ravel()
    counts = np.bincount(line.ravel())*3
    ptr = np.concatenate([[0], np.cumsum(counts)])
    subdomain = np.concatenate([np.sort(dofs[ptr[i]:ptr[i + 1]]) for i in range(len(counts))])
    return subdomain.astype(np.int32), ptr.astype(np.int32)


def run(case, n, names, outer):
    """``case`` may end in @<cfl>: the transient step's matrix J + M/dt, dt = cfl h / max|w| with h = 1/n."""
    t0 = time.perf_counter()
    base, _, cfl = case.partition("@")
    system, J, rhs, w, _, _ = build(base, n)
    if cfl:
        speed = float(np.max(np.linalg.norm(np.asarray(w).reshape(-1, 3), axis=1)))
        dt = float(cfl)/(n*speed)
        J = J + velocity_mass(system.problem, system.density)/dt
    ctx = Context(system, J, rhs)
    ctx.w = w
    row = {"case": case, "n": n, "dt": dt if cfl else None, "velocity_unknowns": int(ctx.F.shape[0]), "unknowns": int(ctx.K.shape[0]),
           "build_seconds": time.perf_counter() - t0}
    r_u = ctx.b[:ctx.F.shape[0]]
    F = ctx.F
    t = time.perf_counter()
    lu = splu(F.tocsc(), permc_spec="COLAMD")
    row["direct"] = {"factor_seconds": time.perf_counter() - t,
                     "factor_mib": (lu.L.nnz + lu.U.nnz)*12/2**20}
    if outer:
        for schur in ("lsc", "pressure_mass"):
            krylov, _, Bf, K, b, _ = causes._blocks(system, schur, J, rhs)
            t = time.perf_counter()
            res = causes.outer(krylov, F, Bf, K, b, lu.solve)
            row["direct"][f"outer_{schur}"] = {**res, "seconds": time.perf_counter() - t}
    del lu
    for name in names:
        out = {}
        t = time.perf_counter()
        try:
            apply, mib = build_candidate(ctx, name)
        except Exception as exc:                                         # a candidate that cannot be built
            row[name] = {"setup_failed": f"{type(exc).__name__}: {exc}"}
            continue
        out["setup_seconds"] = time.perf_counter() - t
        out["operator_mib"] = mib
        op = ctx.lift(apply)
        t = time.perf_counter()
        x, count = kr.fgmres(lambda v: F @ v, op, r_u, ETA, kr.RESTART, CAP)
        out["alone"] = {"iterations": count, "seconds": time.perf_counter() - t,
                        "residual": float(np.linalg.norm(r_u - F @ x)/np.linalg.norm(r_u))}
        if outer:
            for schur in ("lsc", "pressure_mass"):
                krylov, _, Bf, K, b, _ = causes._blocks(system, schur, J, rhs)
                t = time.perf_counter()
                res = causes.outer(krylov, F, Bf, K, b, op)
                out[f"outer_{schur}"] = {**res, "seconds": time.perf_counter() - t}
        row[name] = out
    row["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    row["seconds"] = time.perf_counter() - t0
    return row


if __name__ == "__main__":
    args = sys.argv[1:]
    outer = "--outer" in args
    args = [a for a in args if a != "--outer"]
    case, n, *names = args
    print(json.dumps(run(case, int(n), tuple(names) or CANDIDATES, outer)), flush=True)
