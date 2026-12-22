# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Study before a registration: Schur-complement approximations for the 3D Navier-Stokes GMRES preconditioner.

This chooses a candidate; it asserts nothing and is not a criterion. Measure (the K2' measure of
docs/packages/galerkin/navier_stokes3d.md): outer flexible-GMRES iterations to 1e-6 on one Newton system, with the
engine's block upper-triangular preconditioner and its velocity operators (galerkin._navier_stokes3d_krylov).
Only the Schur approximation S^-1 is swapped:

- "lsc", "pressure_mass": the engine's;
- "lsc_bw<w>": LSC with D^-1 scaled by w on velocity nodes next to prescribed ones (boundary-adjusted LSC);
- "pcd_n", "pcd_out", "pcd_in": pressure convection-diffusion, S^-1 = M_p^-1 F_p A_p^-1 on the P1 pressure space,
  F_p = mu A_p + rho N_p(w) with w the velocity the Newton system is linearized at (tetrahedron mean of the vertex
  values), M_p the consistent P1 mass. Boundary conditions on A_p and F_p: Neumann everywhere ("pcd_n"); Dirichlet on
  the pressure vertices of the outflow (traction) faces ("pcd_out"); Dirichlet on the inflow vertices, prescribed
  faces with w . n < 0 ("pcd_in"); Dirichlet on the outflow vertices and the Robin term -rho int (w . n) p q on the
  inflow faces of F_p ("pcd_robin", after Elman and Tuminaro's boundary conditions for PCD). Neumann on walls in every variant. A Dirichlet vertex keeps only its diagonal entry
  in A_p and in F_p (so the two keep the ratio mu of their scales). With no Dirichlet vertex the first vertex is pinned that way; on an enclosed flow the
  operator also acts on mean-free vectors, as the engine's LSC does.

Velocity operators: "exact" (sparse LU of F, so only the Schur error remains), "vcycle" (the engine's single
smoothed-aggregation V-cycle) and "pmg" (its P2 -> P1 two-level cycle).

Cases: "m" (manufactured, rho = 20) and "b" (Beltrami, rho = 10) at the direct Stokes solution; "duct" (developing
duct, 2 x 1 x 1, (2n, n, n), mu = 0.02, inflow x0, outflow x1) at the direct Stokes solution; "cavity100" and
"cavity400" (lid cavity, all walls prescribed) at the solution reached by continuation with solver="gmres".

    python studies/navier_stokes3d_pcd.py <case> <n> [velocity modes ...]

prints one JSON line.
"""
import json
import resource
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

sys.path.insert(0, "tests/galerkin")

import navier_stokes3d_causes as causes  # noqa: E402
import test_navier_stokes3d as t  # noqa: E402
from galerkin import _navier_stokes3d_common as ns3d_common  # noqa: E402
from galerkin import _navier_stokes3d_krylov as kr  # noqa: E402
from galerkin import _stokes3d_common as common  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

ETA = 1e-6
CAP = 1000
SCHURS = ("lsc", "pressure_mass", "lsc_bw0.1", "pcd_n", "pcd_out", "pcd_in", "pcd_robin")
NORMALS = {"x0": (-1, 0, 0), "x1": (1, 0, 0), "y0": (0, -1, 0), "y1": (0, 1, 0), "z0": (0, 0, -1), "z1": (0, 0, 1)}


def _linearized(setup, rho, u):
    system = ns3d_common.System(setup, np.full(setup.problem.mesh.linear_mesh.num_tets, rho))
    C = system.oseen(u)
    return system, system.problem.A + C + system.newton_part(u), setup.load + C @ u


def build(case, n):
    """(system, Jacobian, right side, w, outflow tags, prescribed tags)."""
    if case in ("m", "b"):
        system, J, rhs = causes.first_system(case, n)
        u_s, _, _ = system.solve(system.problem.A, system.setup.load)
        walls = t.cases.MANUFACTURED_WALLS if case == "m" else t.B_WALLS
        return system, J, rhs, u_s, ("z1",), tuple(walls)
    if case == "duct":
        mesh = QuadraticMesh3D(t.cases.split_locked(box_mesh(2.0, 1.0, 1.0, 2*n, n, n), ("x0", "y0", "y1", "z0", "z1")))
        walls = {"x0": t._inflow, **{w: (0.0, 0.0, 0.0) for w in ("y0", "y1", "z0", "z1")}}
        setup = common.Setup(mesh, 0.02, walls, None, None)
        stokes = ns3d_common.System(setup, np.ones(mesh.linear_mesh.num_tets))
        u_s, _, _ = stokes.solve(stokes.problem.A, setup.load)
        system, J, rhs = _linearized(setup, 1.0, u_s)
        return system, J, rhs, u_s, ("x1",), tuple(walls)
    re = float(case.removeprefix("cavity"))
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    mesh = QuadraticMesh3D(t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), t.ALL_FACES))
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    velocity = None
    for step in (1.0, 10.0, 50.0, 100.0, 200.0, 300.0, 400.0):
        if step > re:
            break
        result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0/step,
                                        prescribed_velocity=walls, initial_velocity=velocity, solver="gmres")
        velocity = np.array(result.velocity)
    setup = common.Setup(mesh, 1.0/re, walls, None, None)
    system, J, rhs = _linearized(setup, 1.0, velocity.ravel())
    return system, J, rhs, velocity.ravel(), (), tuple(walls)


def _p1(problem, density):
    """P1 pressure operators on the linear mesh: Laplacian A_p, consistent mass M_p and the convection builder."""
    linear = problem.mesh.linear_mesh
    tets, grads, vol = linear.tets, problem.gradients, problem.volumes
    rows = np.repeat(tets, 4, axis=1).ravel()
    cols = np.tile(tets, (1, 4)).ravel()
    nv = problem.nv
    lap = np.einsum("tai,tbi,t->tab", grads, grads, vol)
    mass = vol[:, None, None]*(np.ones((4, 4)) + np.eye(4))/20.0
    A = sp.csr_matrix((lap.ravel(), (rows, cols)), shape=(nv, nv))
    M = sp.csr_matrix((mass.ravel(), (rows, cols)), shape=(nv, nv))

    def convection(w):
        W = w.reshape(-1, 3)[:nv]
        mean = W[tets].mean(axis=1)                                                    # (T, 3)
        local = np.einsum("t,td,tbd->tb", density*vol/4.0, mean, grads)               # row-independent
        local = np.broadcast_to(local[:, None, :], (len(tets), 4, 4))
        return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(nv, nv))

    return A, M, convection


def _vertices_of(linear, tags):
    if not tags:
        return np.zeros(0, dtype=int)
    return np.unique(np.concatenate([np.asarray(linear.tagged_faces[g]).ravel() for g in tags]))


def _inflow(linear, w, tags):
    W = w.reshape(-1, 3)[:linear.num_nodes]
    scale = float(np.max(np.abs(W))) or 1.0
    out = []
    for g in tags:
        faces = np.asarray(linear.tagged_faces[g])
        flux = W[faces].mean(axis=1) @ np.asarray(NORMALS[g], dtype=float)
        out.append(faces[flux < -1e-12*scale].ravel())
    return np.unique(np.concatenate(out)) if out else np.zeros(0, dtype=int)


def _robin(system, w, tags):
    """-rho int_inflow (w . n) phi_i phi_j dS on the P1 pressure space (w . n < 0 on inflow faces)."""
    linear = system.problem.mesh.linear_mesh
    nv = linear.num_nodes
    W = w.reshape(-1, 3)[:nv]
    rho = float(np.max(system.density))
    rows, cols, vals = [], [], []
    for g in tags:
        faces = np.asarray(linear.tagged_faces[g])
        p = linear.nodes[faces]
        area = 0.5*np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        flux = W[faces].mean(axis=1) @ np.asarray(NORMALS[g], dtype=float)
        weight = np.where(flux < 0.0, -rho*flux*area, 0.0)
        local = weight[:, None, None]*(np.ones((3, 3)) + np.eye(3))/12.0
        rows.append(np.repeat(faces, 3, axis=1).ravel())
        cols.append(np.tile(faces, (1, 3)).ravel())
        vals.append(local.ravel())
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nv, nv))


class PCD:
    def __init__(self, system, w, dirichlet, robin=None):
        problem = system.problem
        self.enclosed = system.setup.enclosed
        mu = np.broadcast_to(np.asarray(problem.viscosity, dtype=float), problem.volumes.shape)
        A, M, convection = _p1(problem, system.density)
        lap = np.einsum("tai,tbi,t->tab", problem.gradients, problem.gradients, problem.volumes*mu)
        tets = problem.mesh.linear_mesh.tets
        rows = np.repeat(tets, 4, axis=1).ravel()
        cols = np.tile(tets, (1, 4)).ravel()
        Fp = sp.csr_matrix((lap.ravel(), (rows, cols)), shape=A.shape) + convection(w)
        if robin is not None:
            Fp = Fp + robin
        self.pinned = len(dirichlet) == 0
        fixed = np.array([0]) if self.pinned else np.asarray(dirichlet)
        self.fixed = fixed
        keep = np.ones(A.shape[0])
        keep[fixed] = 0.0
        K, held = sp.diags(keep), 1.0 - keep
        self.A = splu((K @ A @ K + sp.diags(held*A.diagonal())).tocsc(), permc_spec="COLAMD")
        self.Fp = (K @ Fp @ K + sp.diags(held*Fp.diagonal())).tocsr()
        self.M = splu(M.tocsc(), permc_spec="COLAMD")
        self.keep = keep
        self.dirichlet_count = 0 if self.pinned else len(fixed)

    def __call__(self, r):
        """Dirichlet rows are identity rows of A_p and F_p, so the operator is nonsingular on an open flow; on an
        enclosed flow (pressure constant in the kernel) the input and output are mean-free."""
        if self.enclosed:
            r = r - np.mean(r)
        y = self.A.solve(r)
        z = self.M.solve(self.Fp @ y)
        return z - np.mean(z) if self.enclosed else z


def schur_operator(krylov, system, name, w, outflow, prescribed):
    if name in ("lsc", "pressure_mass"):
        return None, {}
    if name.startswith("lsc_bw"):
        share = causes.boundary_weighted(krylov, system, float(name.removeprefix("lsc_bw")))
        return None, {"weighted_share": share}
    linear = system.problem.mesh.linear_mesh
    if name == "pcd_n":
        dirichlet = np.zeros(0, dtype=int)
    elif name == "pcd_out":
        dirichlet = _vertices_of(linear, outflow)
    elif name == "pcd_in":
        dirichlet = _inflow(linear, w, prescribed)
    else:
        dirichlet = _vertices_of(linear, outflow)
        pcd = PCD(system, w, dirichlet, robin=_robin(system, w, prescribed))
        return pcd, {"dirichlet_vertices": pcd.dirichlet_count}
    pcd = PCD(system, w, dirichlet)
    return pcd, {"dirichlet_vertices": pcd.dirichlet_count}


def run(case, n, modes):
    start = time.perf_counter()
    system, J, rhs, w, outflow, prescribed = build(case, n)
    row = {"case": case, "n": n, "setup_seconds": time.perf_counter() - start}
    lu = None
    for name in SCHURS:
        if name.startswith("lsc_bw") and system.setup.enclosed:
            row[name] = "not defined (enclosed)"
            continue
        krylov, F, Bf, K, b, ops = causes._blocks(system, "lsc" if name.startswith("lsc") else "pressure_mass", J, rhs)
        pcd, extra = schur_operator(krylov, system, name, w, outflow, prescribed)
        if pcd is not None:
            krylov._schur_inverse = lambda r, F, pcd=pcd: pcd(r)
        for mode in modes:
            if mode == "exact":
                if lu is None:
                    t0 = time.perf_counter()
                    lu = splu(F.tocsc(), permc_spec="COLAMD")
                    row["factor_seconds"] = time.perf_counter() - t0
                velocity = lu.solve
            else:
                velocity = ops[mode]
            t0 = time.perf_counter()
            result = causes.outer(krylov, F, Bf, K, b, velocity)
            result["seconds"] = round(time.perf_counter() - t0, 2)
            row[f"{mode}/{name}"] = {**result, **extra}
        row["unknowns"] = int(K.shape[0])
    row["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    row["seconds"] = time.perf_counter() - start
    return row


if __name__ == "__main__":
    case, n, *modes = sys.argv[1:]
    print(json.dumps(run(case, int(n), tuple(modes) or ("exact", "vcycle", "pmg"))), flush=True)
