# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored references of geometry stage 5 slice 6: the C9 block-loaded cavity and the box via under a heat spreader.

Each reference has its own mesh and its own solve, both independent of the product's path (the
meshloom route and galerkin's solvers):

- the mesh comes from Gmsh, run as a separate process (the command ``gmshio.gmsh_command()`` gives:
  ``GMSH_EXECUTABLE``, ``gmsh`` on PATH, or this interpreter running the ``gmsh`` wheel's launcher,
  so the environment's ``bin`` need not be on PATH) on a ``.geo`` script that this file writes
  (OpenCASCADE boxes, fragmented into one conforming mesh). Gmsh is never imported here; its
  ``.msh`` output is read by gmshio's own parser;
- the solve is scikit-fem: its lowest-order Nedelec element (``ElementTetN0``) for the cavity's
  curl-curl eigenproblem, and its quadratic Lagrange element (``ElementTetP2``) for steady heat.

Three mesh levels at ratio 2 give each quantity an observed order and, when the order lies in the
pre-registered range, a Richardson extrapolation with its error estimate (``richardson`` below).
The records are ``openphysics.reference-values/1``. Run from the repository root.

- Compare (the default): ``python studies/geometry3d_slice6_reference_values.py [--cases c9 hs1]``
  regenerates each record at its stored levels into a temporary directory, prints a per-array
  difference against the stored record and exits nonzero on any difference. It writes nothing.
- ``--write DIR [--levels H1 H2 H3] [--product-commit SHA]`` writes new records into DIR; it refuses
  to overwrite a record that exists in tests/ (use --restamp, or a reviewed rebaseline).
- ``--restamp --reason TEXT --review TEXT --approval TEXT`` changes provenance only in the stored records
  (the generator's hash and its fixed texts) through studies/reference_restamp.py: it refuses a record
  whose hashes do not follow from its values or do not join its last regeneration entry, adds no entry
  when nothing changed, and otherwise appends one restamp entry.
Fewer than three levels are refused up front, except C9's stored two levels 0.12 and 0.06 m.
"""
import argparse
import datetime
import hashlib
import json
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse.linalg as sla

import gmshio
import skfem
from skfem import Basis, BilinearForm, ElementTetN0, ElementTetP2, FacetBasis, MeshTet, LinearForm, asm
from skfem.helpers import curl, dot, grad

SCHEMA = "openphysics.reference-values/1"
GENERATOR = "studies/geometry3d_slice6_reference_values.py"
CONSUMER = "tests/simcase/test_reference_geometry3d_slice6.py"
RECORD_DIR = "tests/simcase/reference_values/skfem"

#: The pre-registered Richardson rule (ratio 2): trusted observed-order range per quantity family.
TRUSTED_ORDER = {"c9": (1.0, 2.5), "hs1": (1.0, 4.5)}
LEVELS = {"c9": [0.12, 0.06, 0.03], "hs1": [0.2, 0.1, 0.05]}

C9_DOCUMENT = {
    "openphysics": "0.3", "name": "C9 block-loaded cavity",
    "geometry": {"version": 1, "components": {"c9": {
        "dimension": "3d", "length_unit": "m",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
        "background": {"material": None},
        "features": [{"name": "block", "type": "box", "xmin": 0.25, "xmax": 0.75, "ymin": 0.25, "ymax": 0.75,
                      "zmin": 0, "zmax": 0.5, "material": None}]}}},
    "mesh": {"element_size": "<h> m"}}
C9_INPUTS = {"document": C9_DOCUMENT, "eps_r": {"block": 4.0, "background": 1.0}, "mu_r": 1.0,
             "boundary": "PEC (tangential E = 0) on every face", "kept_modes": 4,
             "quantity": "the first four k^2 (1/m^2), ascending"}

HS1_DOCUMENT = {
    "openphysics": "0.3", "name": "HS1 box via under a heat spreader",
    "geometry": {"version": 1, "components": {"hs": {
        "dimension": "3d", "length_unit": "m",
        "domain": {"xmin": -1, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 1.2},
        "background": {"material": None},
        "features": [
            {"name": "stack", "type": "layers", "z0": 0, "layers": [
                {"name": "slab", "thickness": 1, "material": "slab"},
                {"name": "spreader", "thickness": 0.2, "material": "spreader"}]},
            {"name": "via", "type": "box", "xmin": -0.3, "xmax": 0.3, "ymin": -0.3, "ymax": 0.3,
             "zmin": 0, "zmax": 1, "material": "copper"}]}}},
    "materials": {"slab": {"thermal_conductivity": "1 W/(m K)"},
                  "copper": {"thermal_conductivity": "100 W/(m K)"},
                  "spreader": {"thermal_conductivity": "400 W/(m K)"}},
    "mesh": {"element_size": "<h> m"}}
HS1_INPUTS = {
    "document": HS1_DOCUMENT, "thermal_conductivity_W_per_m_K": {"slab": 1.0, "via": 100.0, "spreader": 400.0},
    "load_cases": {
        "HS1-Q": {"prescribed_temperature": {"z0": "300 K", "z1": "301 K"}, "other faces": "insulated",
                  "quantity": "Q: the heat flow into the domain through z1 (W), the reaction on z1"},
        "HS1-T": {"prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"via": "1e3 W/m^3"},
                  "other faces": "insulated",
                  "quantity": "dT_max = T_max - 300 K (K), the largest P2 nodal value; and HS1-Tm (registered "
                              "2026-11-29 after dT_max's monotonicity and order failed on our path): Tm, the "
                              "volume mean of T - 300 K over the region via (K)"}}}

C9_GEO = """SetFactory("OpenCASCADE");
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {0.25, 0.25, 0, 0.5, 0.5, 0.5};
BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; }
e = 1e-6;
blk() = Volume In BoundingBox{0.25 - e, 0.25 - e, -e, 0.75 + e, 0.75 + e, 0.5 + e};
all() = Volume{:};
bg() = all();
bg() -= blk();
Physical Volume("block") = blk();
Physical Volume("background") = bg();
"""

HS1_GEO = """SetFactory("OpenCASCADE");
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Box(1) = {-1, -1, 0, 2, 2, 1};
Box(2) = {-0.3, -0.3, 0, 0.6, 0.6, 1};
Box(3) = {-1, -1, 1, 2, 2, 0.2};
BooleanFragments{ Volume{1}; Delete; }{ Volume{2, 3}; Delete; }
e = 1e-6;
via() = Volume In BoundingBox{-0.3 - e, -0.3 - e, -e, 0.3 + e, 0.3 + e, 1 + e};
spr() = Volume In BoundingBox{-1 - e, -1 - e, 1 - e, 1 + e, 1 + e, 1.2 + e};
all() = Volume{:};
slab() = all();
slab() -= via();
slab() -= spr();
Physical Volume("via") = via();
Physical Volume("spreader") = spr();
Physical Volume("slab") = slab();
"""


def gmsh_mesh(geo_text, h, workdir, name):
    """Run Gmsh on geo_text at -clmax h; return (MeshTet, region name per element, seconds)."""
    geo = Path(workdir) / f"{name}.geo"
    msh = Path(workdir) / f"{name}.msh"
    geo.write_text(geo_text, encoding="utf-8")
    start = time.perf_counter()
    cmd = [*gmshio.gmsh_command(), "-3", str(geo), "-format", "msh41", "-clmax", repr(float(h)), "-v", "1",
           "-o", str(msh)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not msh.exists():
        raise SystemExit("gmsh failed:\n" + proc.stdout + proc.stderr)
    fem = gmshio.to_fem3d(gmshio.read_msh(msh))
    seconds = time.perf_counter() - start
    if (fem.regions < 0).any():
        raise SystemExit(f"{name}: {int((fem.regions < 0).sum())} tetrahedra outside every physical volume")
    mesh = MeshTet(np.ascontiguousarray(fem.nodes.T), np.ascontiguousarray(fem.tetrahedra.T))
    regions = np.array(fem.region_names)[fem.regions]
    return mesh, regions, seconds


def element_field(basis, per_element):
    """A piecewise-constant coefficient as the (elements, quadrature points) array scikit-fem accepts."""
    return np.repeat(np.asarray(per_element, dtype=float)[:, None], basis.X.shape[1], axis=1)


@BilinearForm
def curl_curl(u, v, w):
    return dot(curl(u), curl(v))


@BilinearForm
def eps_mass(u, v, w):
    return w.eps * dot(u, v)


@BilinearForm
def conduction(u, v, w):
    return w.k * dot(grad(u), grad(v))


@LinearForm
def source(v, w):
    return w.q * v


#: Shift below every physical k^2 of C9: with eps_r <= 4 the first k^2 is at least 2 pi^2 / 4 = 4.93
#: (Rayleigh quotient), and the gradient null space sits at 0. In shift-invert, which="LA" then
#: returns the eigenvalues just above the shift and none of the null space (their transformed values
#: are negative).
C9_SIGMA = 4.0
C9_SEARCHED = 6
C9_NULL_CUT = 1e-6
#: SuperLU column ordering of K - sigma M, chosen before the h = 0.03 run from the h = 0.06 factor
#: (23,656 unknowns): MMD_AT_PLUS_A 14.2M LU nonzeros against COLAMD's 31.3M. Memory, not time, is
#: the limit, and K - sigma M is symmetric, the case MMD on A^T + A is for.
C9_ORDERING = "MMD_AT_PLUS_A"
#: ARPACK's start vector and any restart vector come from this seed, so a run repeats bit for bit on
#: one machine (without it SciPy draws them from operating-system entropy and the last digits of k^2
#: moved from run to run, 2026-12-05).
C9_SEED = 0


#: C9's finest levels on the 16 GB machine where the records were generated (2026-11-29), measured
#: by this generator and kept here because a later run on the same machine would repeat them. The
#: precedence was fixed before any value at 0.04 or 0.03 existed: 0.03 finished -> the registered
#: levels; else 0.12/0.06/0.04 under the unequal-ratio rule; else two levels, which cannot gate.
C9_FINEST_ATTEMPTS = {
    "h=0.03 m": {
        "status": "not run",
        "statement": "h = 0.03 (the registered finest level) was not run: predicted 31-40 GB of factor memory on "
                     "a 16 GB machine; the first attempt (COLAMD) was stopped unfinished at about 20 min and 4.3 GB",
        "mesh": {"tetrahedra": 171792, "edges": 211284, "unknowns": 187455},
    },
    "h=0.04 m": {
        "status": "stopped by the memory rule, did not finish",
        "statement": "h = 0.04 (the fallback finest level) was stopped by the 80 % RSS rule: RSS 13331.3 MB passed "
                     "80 % of 16087 MB after about 49 min of the MMD_AT_PLUS_A factor; no value exists",
        "mesh": {"tetrahedra": 73833, "edges": 92435, "unknowns": 79067},
        "predictions": {
            "first, WRONG": "92-107 M LU nonzeros at 12 B each: peak RSS 1.5-3 GB; numeric factor 20-70 min",
            "corrected during the run, EXCEEDED": "about 90 B per nonzero (measured at h = 0.06): 8.5-10 GB",
            "measured": "more than 13,331 MB, still in the factor at about 49 min",
        },
    },
    "machine for the registered levels (estimates, not measurements)": (
        "at least about 125 B per LU nonzero (13.3 GB over at most 107 M nonzeros): h = 0.03 with 0.34-0.44 G "
        "nonzeros needs about 45-55 GB plus margin; h = 0.04 at least 16-20 GB plus margin"),
    "what would make C9 gate": (
        "a third level: the registered levels on a larger machine, or a reference that does not need a full "
        "sparse factor; neither is planned here"),
}


def current_rss_mb():
    for line in open("/proc/self/status"):
        if line.startswith("VmRSS:"):
            return round(int(line.split()[1]) / 1024, 1)
    return None


def start_rss_watch(log, limit_fraction=0.8, period_s=2.0):
    """Sample RSS every period_s into log; end the process, writing nothing, above limit_fraction of MemTotal."""
    import os
    import threading
    total = next(int(l.split()[1]) for l in open("/proc/meminfo") if l.startswith("MemTotal:")) / 1024
    limit = limit_fraction * total
    log["mem_total_mb"], log["limit_mb"], log["samples"] = round(total, 1), round(limit, 1), []
    t0 = time.perf_counter()

    def watch():
        while True:
            rss = current_rss_mb()
            log["samples"].append([round(time.perf_counter() - t0, 1), rss])
            log["peak_mb"] = max(log.get("peak_mb", 0), rss)
            if rss > limit:
                print(f"RSS {rss} MB passed {limit_fraction:.0%} of {total:.0f} MB; stopped, nothing written",
                      file=sys.stderr, flush=True)
                os._exit(3)
            time.sleep(period_s)
    threading.Thread(target=watch, daemon=True).start()


def cavity_eigenvalues(mesh, eps_per_element, count=C9_SEARCHED, sigma=C9_SIGMA):
    basis = Basis(mesh, ElementTetN0())
    stiffness = asm(curl_curl, basis)
    mass = asm(eps_mass, basis, eps=element_field(basis, eps_per_element))
    interior = basis.complement_dofs(basis.get_dofs())
    K = stiffness[interior][:, interior].tocsc()
    M = mass[interior][:, interior].tocsc()
    print(f"  factoring: {mesh.t.shape[1]} tetrahedra, {len(interior)} unknowns, {K.nnz} nonzeros in K, "
          f"RSS {current_rss_mb()} MB", flush=True)
    start = time.perf_counter()
    lu = sla.splu((K - sigma * M).tocsc(), permc_spec=C9_ORDERING)
    factor = {"ordering": C9_ORDERING, "lu_nonzeros": int(lu.L.nnz + lu.U.nnz),
              "factor_s": round(time.perf_counter() - start, 1), "rss_mb_after_factor": current_rss_mb()}
    print(f"  LU {factor}", flush=True)
    opinv = sla.LinearOperator(K.shape, matvec=lu.solve, dtype=float)
    v0 = np.random.default_rng(C9_SEED).uniform(-1.0, 1.0, K.shape[0])
    values = sla.eigsh(K, k=count, M=M, sigma=sigma, which="LA", OPinv=opinv, return_eigenvectors=False, tol=1e-12,
                       v0=v0, rng=np.random.default_rng(C9_SEED))
    values = np.sort(values)
    null = int(np.sum(np.abs(values) < C9_NULL_CUT * values[values > C9_NULL_CUT].min()))
    return values, null, int(basis.N), int(len(interior)), factor


def solve_c9(h, workdir):
    mesh, regions, mesh_s = gmsh_mesh(C9_GEO, h, workdir, f"c9_{h}")
    eps = np.where(regions == "block", C9_INPUTS["eps_r"]["block"], C9_INPUTS["eps_r"]["background"])
    start = time.perf_counter()
    values, null, total, unknowns, factor = cavity_eigenvalues(mesh, eps)
    seconds = time.perf_counter() - start
    if null:
        raise SystemExit(f"C9 h={h}: {null} null-space eigenvalues among the {C9_SEARCHED} returned; nothing written")
    block_volume = float(np.sum(mesh_volumes(mesh)[regions == "block"]))
    return {"values": values[:4], "searched": values, "tetrahedra": int(mesh.t.shape[1]), "edges": total,
            "unknowns": unknowns, "mesh_s": mesh_s, "solve_s": seconds, "block_volume": block_volume,
            "factor": factor}


def mesh_volumes(mesh):
    p = mesh.p.T[mesh.t.T]
    d1, d2, d3 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    return np.abs(np.einsum("ij,ij->i", d1, np.cross(d2, d3))) / 6.0


#: The reference's linear solve: conjugate gradients with the Jacobi preconditioner on the condensed
#: system for theta = T - 300 K (the constant 300 K lies in the null space of K, so the system is the
#: same and the right side is O(1 K)). The stop, re-registered on 2026-11-29 before it was relied on, after
#: the registered "true relative residual <= 1e-12" was measured FAILED for HS1-T at h = 0.05 (6.70e-12
#: against its float64 rounding level 1.08e-11), is the normwise backward error
#: |b - A u| / (| |A| |u| | + |b|) <= tolerance (2-norms), computed after CG returns; CG restarts from
#: its last iterate until it holds. Each solve also logs the true relative residual |b - A u| / |b| and
#: its rounding level eps | |A| |u| | / |b|; if the final true relative residual exceeds 10 times its
#: rounding level, no record is written.
CG_TOLERANCES = (1e-10, 1e-12)
CG_RESTARTS = 20
ROUNDING_GUARD = 10.0


def solve_measures(A, b, x):
    r = np.linalg.norm(b - A @ x)
    scale = np.linalg.norm(abs(A) @ np.abs(x))
    norm_b = np.linalg.norm(b)
    return {"true_relative_residual": float(r / norm_b),
            "rounding_level": float(np.finfo(float).eps * scale / norm_b),
            "backward_error": float(r / (scale + norm_b))}


def conjugate_gradients(A, b, target, x0=None, guard=False):
    """Jacobi-CG until the backward error is at most target; with guard, also until the true relative residual
    is within ROUNDING_GUARD times its rounding level (CG's own tolerance tightens tenfold per restart)."""
    import scipy.sparse as sp
    jacobi = sp.diags(1.0 / A.diagonal())
    x = np.zeros_like(b) if x0 is None else x0.copy()
    iterations, count, rtol, stop_met_at = 0, [0], target / 2, None
    for _ in range(CG_RESTARTS):
        count[0] = 0
        x, info = sla.cg(A, b, x0=x, rtol=rtol, atol=0.0, M=jacobi, maxiter=50 * A.shape[0],
                         callback=lambda xk: count.__setitem__(0, count[0] + 1))
        iterations += count[0]
        measures = solve_measures(A, b, x)
        guarded = measures["true_relative_residual"] <= ROUNDING_GUARD * measures["rounding_level"]
        if measures["backward_error"] <= target and stop_met_at is None:
            stop_met_at = iterations
        if measures["backward_error"] <= target and (guarded or not guard):
            return x, {"iterations": iterations, **measures, "cg_info": int(info), "final_cg_rtol": rtol,
                       "stop_met_at_iterations": stop_met_at,
                       "ended_by": "the stop" if stop_met_at == iterations else "the guard"}
        rtol = max(rtol / 10, 1e-16)
    raise SystemExit(f"CG did not reach a backward error of {target}" + (
        f" with the true relative residual within {ROUNDING_GUARD:g} times its rounding level" if guard else "")
        + f" ({measures} after {iterations} iterations); nothing written")


def heat(mesh, k_per_element, q_per_element, fixed, direct=False):
    """P2 steady conduction for theta = T - 300 K. fixed: {face: temperature in K}.

    Returns the solutions T at each CG tolerance (and by SuperLU when direct), K, f, the DOFs per face,
    the basis and the solve log."""
    basis = Basis(mesh, ElementTetP2())
    K = asm(conduction, basis, k=element_field(basis, k_per_element))
    f = asm(source, basis, q=element_field(basis, q_per_element))
    faces = {"z0": lambda x: np.isclose(x[2], 0.0), "z1": lambda x: np.isclose(x[2], 1.2)}
    dofs = {name: basis.get_dofs(faces[name]).all() for name in faces}
    theta = np.zeros(basis.N)
    D = np.unique(np.concatenate([dofs[name] for name in fixed]))
    for name, value in fixed.items():
        theta[dofs[name]] = value - 300.0
    I = basis.complement_dofs(D)
    A = K[I][:, I].tocsr()
    b = f[I] - K[I][:, D] @ theta[D]
    solutions, log, x = {}, {}, None
    for target in CG_TOLERANCES:
        start = time.perf_counter()
        x, entry = conjugate_gradients(A, b, target, x0=x, guard=target == CG_TOLERANCES[-1])
        entry["seconds"] = round(time.perf_counter() - start, 2)
        log[f"cg {target:g}"] = entry
        if target == CG_TOLERANCES[-1] and entry["true_relative_residual"] > ROUNDING_GUARD * entry["rounding_level"]:
            raise SystemExit(f"final CG solve: true relative residual {entry['true_relative_residual']:.2e} is more "
                             f"than {ROUNDING_GUARD:g} times its rounding level {entry['rounding_level']:.2e}; "
                             "nothing written")
        t = theta.copy()
        t[I] = x
        solutions[target] = t + 300.0
    if direct:
        start = time.perf_counter()
        t = theta.copy()
        t[I] = sla.spsolve(A.tocsc(), b)
        log["superlu"] = {"seconds": round(time.perf_counter() - start, 2), **solve_measures(A, b, t[I])}
        solutions["direct"] = t + 300.0
    return solutions, K, f, dofs, basis, log


def via_mean_rise(basis, temperature, regions):
    """HS1-Tm: the volume mean of T - 300 K over the region "via", by the P2 basis's own quadrature."""
    via = np.flatnonzero(regions == "via")
    sub = basis.with_elements(via)
    rise = sub.interpolate(temperature - 300.0)
    weights = sub.dx                                   # (elements, quadrature points): det J times weights
    return float(np.sum(rise.value * weights) / np.sum(weights))


def solve_hs1(h, workdir, direct=False):
    mesh, regions, mesh_s = gmsh_mesh(HS1_GEO, h, workdir, f"hs1_{h}")
    conductivity = HS1_INPUTS["thermal_conductivity_W_per_m_K"]
    k = np.array([conductivity[r] for r in regions])
    zero = np.zeros(len(k))
    q_source = np.where(regions == "via", 1e3, 0.0)
    start = time.perf_counter()
    us, K, f, dofs, basis, log_q = heat(mesh, k, zero, {"z0": 300.0, "z1": 301.0}, direct=direct)
    vs, K2, f2, dofs2, basis_t, log_t = heat(mesh, k, q_source, {"z0": 300.0}, direct=direct)
    seconds = time.perf_counter() - start
    final = CG_TOLERANCES[-1]
    Q = {key: float((K @ u - f)[dofs["z1"]].sum()) for key, u in us.items()}
    dT = {key: float(v.max() - 300.0) for key, v in vs.items()}
    Tm = {key: via_mean_rise(basis_t, v, regions) for key, v in vs.items()}
    u, v = us[final], vs[final]
    via_volume = float(np.sum(mesh_volumes(mesh)[regions == "via"]))
    return {"Q": Q[final], "Q_z0": float((K @ u - f)[dofs["z0"]].sum()), "dT_max": dT[final],
            "Q_by_solve": {str(key): val for key, val in Q.items()},
            "dT_max_by_solve": {str(key): val for key, val in dT.items()},
            "Tm": Tm[final], "Tm_by_solve": {str(key): val for key, val in Tm.items()},
            "solve_log": {"HS1-Q": log_q, "HS1-T": log_t},
            "source_total": float(f2.sum()), "z0_reaction_T": float((K2 @ v - f2)[dofs2["z0"]].sum()),
            "tetrahedra": int(mesh.t.shape[1]), "unknowns": int(basis.N), "mesh_s": mesh_s, "solve_s": seconds,
            "via_volume": via_volume}


def richardson(q, family, h=None):
    """The pre-registered rule on three levels, coarse to fine.

    Registered: ratio 2 (h1 = 2 h2 = 4 h3). Fallback for C9 at h = 0.12, 0.06, 0.04, registered
    on 2026-11-29 before any value at 0.04 or 0.03 existed: the same rule with the unequal
    ratio, p solving R(p) = (h1^p - h2^p) / (h2^p - h3^p) = d12 / d23 by bisection on [0.01, 10], and,
    with no trusted order, e_R = 3 |f3 - f2| / |f3| / (r - 1), r = h2 / h3 (the accepted form at r = 2)."""
    q1, q2, q3 = (float(x) for x in q)
    h1, h2, h3 = (float(x) for x in (h if h is not None else (4.0, 2.0, 1.0)))
    d12, d23 = q1 - q2, q2 - q3
    low, high = TRUSTED_ORDER[family]
    r = h2 / h3
    ratio2 = abs(h1 / h2 - 2) < 1e-12 and abs(r - 2) < 1e-12
    out = {"q": [q1, q2, q3], "h": [h1, h2, h3], "trusted_order": [low, high],
           "rule": "ratio 2 (registered)" if ratio2 else "unequal-ratio fallback (accepted 2026-11-29)"}

    def R(p):
        return (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p)

    reason = None
    if d12 != 0 and d23 != 0 and np.sign(d12) == np.sign(d23):
        target = d12 / d23
        a, b = 0.01, 10.0
        if not (R(a) <= target <= R(b)):
            out["observed_order"] = None
            reason = f"d12 / d23 = {target:.4g} outside R([0.01, 10]) = [{R(a):.4g}, {R(b):.4g}]"
        else:
            while b - a > 1e-12:
                m = (a + b) / 2
                a, b = (m, b) if R(m) < target else (a, m)
            p = (a + b) / 2
            out["observed_order"], out["d12_over_d23"] = p, target
            if low <= p <= high:
                star = q3 - d23 * h3 ** p / (h2 ** p - h3 ** p)
                out.update(q_star=star, e_R=abs(star - q3) / abs(star), extrapolated=True,
                           note="asymptotic: same-sign differences and the order in the trusted range")
                return out
            reason = f"observed order {p:.3f} outside [{low}, {high}]"
    else:
        out["observed_order"] = None
        reason = "the two differences change sign (or one is zero)"
    out.update(q_star=q3, e_R=3 * abs(q3 - q2) / abs(q3) / (r - 1), extrapolated=False,
               note=f"not in the asymptotic range: {reason}; q* = q3, e_R = 3 |q3 - q2| / |q3| / (r - 1), r = {r:g}")
    return out


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False,
                      ensure_ascii=False).encode("utf-8")


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode("utf-8") + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def text_digest(path):
    data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def spec(name, unit, array, dtype="<f8"):
    array = np.ascontiguousarray(array, dtype=dtype)
    return {"name": name, "unit": unit, "dtype": dtype, "shape": list(array.shape), "data": array.ravel().tolist()}


def rss_mb():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)


def references(discretization, settings, skfem_arrays):
    return [
        {"tool": "gmsh", "version": gmshio.gmsh_version(), "build": "PyPI wheel gmsh-4.15.2, the gmsh command",
         "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "GPL-2.0-or-later",
         "source": "https://gmsh.info",
         "install": {"kind": "pip", "command": "python -m pip install gmsh==4.15.2", "lock": None},
         "settings": {"command": "gmsh -3 case.geo -format msh41 -clmax h -v 1 -o case.msh",
                      "kernel": "OpenCASCADE, BooleanFragments into one conforming mesh", "size": "uniform -clmax h; sizes from points, curvature and boundary extension off", "geo": settings["geo"]},
         "discretization": {"kind": "unstructured linear tetrahedra (Gmsh default 3D Delaunay)"},
         "arrays": ["tetrahedra"], "execution": "separate-process",
         "independence": {"product_loaded": False, "inputs_from_product": True,
                          "note": "the .msh is read by gmshio's parser (first-party); no product mesher or solver"}},
        {"tool": "scikit-fem", "version": skfem.__version__, "build": "PyPI wheel scikit-fem-12.0.2",
         "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "BSD-3-Clause",
         "source": "https://github.com/kinnala/scikit-fem",
         "install": {"kind": "pip", "command": "python -m pip install scikit-fem==12.0.2", "lock": None},
         "settings": settings["solve"], "discretization": discretization, "arrays": list(skfem_arrays),
         "execution": "in-process", "independence": {"product_loaded": False, "inputs_from_product": True}},
    ]


def environment():
    return {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
            "cpu": platform.processor() or platform.machine(), "dtype": "float64",
            "backend/device": f"cpu, SciPy {scipy.__version__} SuperLU"}


#: Why a field is null, by its last key (the loader requires every null to be explained).
NULL_REASONS = {
    "compile_s": "no compile step; source: generator",
    "threads": "BLAS threads left at the default and not logged; source: generator",
    "lock": "no hash-pinned lock beside the generator; the versions are the repository's pinned environment; "
            "source: generator",
    "product_commit": "not given with --product-commit; source: generator",
    "material": "null in the case document itself (a region with no material; the record's inputs give the "
                "coefficient by region); source: the case document",
    "observed_order": "no observed order: the differences change sign, one is zero, or their ratio has no root "
                      "of R(p) on [0.01, 10]; source: generator",
}


def _null_paths(value, path=""):
    if value is None:
        yield path
    elif isinstance(value, dict):
        for key, child in value.items():
            yield from _null_paths(child, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _null_paths(child, f"{path}[{index}]")


def _plain(value):
    """Record strings without a space before a slash (the loader reads " /x" as an absolute path)."""
    if isinstance(value, str):
        return value.replace(" / ", "/").replace(" /", "/")
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_plain(v) for v in value]
    return value


def record(case, physics, inputs, refs, values, self_check, cost, args, matched, not_matched, richardson_out,
           failed=(), levels=None, role=None, not_run=()):
    stored = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in values}
    values_sha256 = values_digest(stored)
    full_inputs = _plain({**inputs, "levels_h_m": levels if levels is not None else LEVELS[case.split("_")[0]],
                          "richardson": richardson_out})
    content_sha256 = hashlib.sha256(canonical_json({"inputs": full_inputs, "values_sha256": values_sha256})).hexdigest()
    out = _plain({
        "schema": SCHEMA, "case": case, "physics": physics, "comparison": "different-discretization",
        "role": role or ("converged code-to-code reference with an independent mesh and solve, extrapolated by the "
                         "pre-registered Richardson rule with its error estimate e_R"),
        "references": refs,
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": f"python {GENERATOR} --write OUTPUT_DIR --cases {case.split('_')[0]} --levels "
                                 + " ".join(f"{h:g}" for h in (levels or LEVELS[case.split('_')[0]])),
                      "product_commit": args.product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": environment(), "cost": cost,
        "matched": matched, "not_matched": not_matched, "reference_self_check": self_check,
        "failed_or_discarded": list(failed),
        "not_run": list(not_run) + ["macOS and Windows", "a repeated run for determinism"],
        "consumers": [CONSUMER], "provenance_status": "complete", "regeneration": [],
    })
    out.update(inputs=full_inputs, values=values, values_sha256=values_sha256, content_sha256=content_sha256)
    nulls = sorted(set(_null_paths(out)))
    unexplained = [n for n in nulls if n.rsplit(".", 1)[-1].split("[")[0] not in NULL_REASONS]
    if unexplained:
        raise SystemExit(f"null fields without a reason: {unexplained}; nothing written")
    out["not_recorded"] = {n: NULL_REASONS[n.rsplit(".", 1)[-1].split("[")[0]] for n in nulls}
    return out


def run_c9(args, workdir):
    levels = LEVELS["c9"]
    rss_log = {}
    start_rss_watch(rss_log)
    wall = time.perf_counter()
    results, per_level = [], {}
    for h in levels:
        r = solve_c9(h, workdir)
        results.append(r)
        per_level[f"h={h} m"] = {"tetrahedra": r["tetrahedra"], "edges": r["edges"], "unknowns": r["unknowns"],
                                 "factor": r["factor"],
                                 "mesh_s": round(r["mesh_s"], 1), "solve_s": round(r["solve_s"], 1),
                                 "peak_rss_mb_so_far": rss_mb()}
        print(f"C9 h={h}: k2 {r['values'].tolist()} searched {r['searched'].tolist()} {per_level[f'h={h} m']}",
              flush=True)
    k2 = np.array([r["values"] for r in results])           # (levels, 4)
    two_levels = len(levels) == 2
    if two_levels:
        # C9 under the fixed precedence: two levels, no extrapolation, e_R = 3 |q2 - q1|/|q2| (ratio 2).
        rich = {f"k2_{i + 1}": {"q": k2[:, i].tolist(), "h": list(levels), "observed_order": None,
                                "q_star": float(k2[1, i]), "e_R": 3 * abs(k2[1, i] - k2[0, i]) / abs(k2[1, i]),
                                "extrapolated": False, "rule": "two levels: cannot gate",
                                "note": "two levels only, no extrapolation; q* = q(0.06), e_R = 3 |q(0.06) - "
                                        "q(0.12)| / |q(0.06)|; cannot gate under rule 4"}
                for i in range(4)}
    else:
        rich = {f"k2_{i + 1}": richardson(k2[:, i], "c9", levels) for i in range(4)}
    # self-check: the empty cavity (eps_r = 1) on the coarsest Gmsh mesh against 2 pi^2, 3 pi^2 (x3), 5 pi^2 ...
    mesh, regions, _ = gmsh_mesh(C9_GEO, levels[0], workdir, "c9_empty")
    empty, _, _, _, _ = cavity_eigenvalues(mesh, np.ones(mesh.t.shape[1]), count=4, sigma=10.0)
    exact = np.pi ** 2 * np.array([2.0, 3.0, 3.0, 3.0])
    self_check = [
        f"empty cavity (eps_r = 1) on the h = {levels[0]} m Gmsh mesh: k^2 {np.round(empty, 5).tolist()} against "
        f"pi^2 (2, 3, 3, 3), largest relative error {np.max(np.abs(empty - exact) / exact):.2e}",
        f"no null-space eigenvalue among the {C9_SEARCHED} returned at any level (shift {C9_SIGMA}, which=LA)",
        "block volume per level: " + ", ".join(f"{r['block_volume']:.12f}" for r in results) + " (exact 0.125)",
    ]
    values = [spec("grid_h_m", "m", np.array(levels)), spec("k2", "1/m^2", k2),
              spec("tetrahedra", "1", np.array([r["tetrahedra"] for r in results]), dtype="<i8"),
              spec("k2_reference", "1/m^2", np.array([rich[f"k2_{i + 1}"]["q_star"] for i in range(4)])),
              spec("k2_e_R", "1", np.array([rich[f"k2_{i + 1}"]["e_R"] for i in range(4)]))]
    cost = {"compile_s": None, "compute_s": round(sum(r["mesh_s"] + r["solve_s"] for r in results), 1),
            "wall_time_s": round(time.perf_counter() - wall, 1), "peak_rss_mb": rss_mb(), "threads": None,
            "not_measured": ["BLAS thread count"], "per_level": per_level,
            "rss_watch": {k: v for k, v in rss_log.items() if k != "samples"},
            "rss_samples_s_mb_every_60_s": rss_log["samples"][::30]}
    refs = references({"kind": "lowest-order Nedelec edge elements (ElementTetN0) on Gmsh tetrahedra",
                       "levels_h_m": levels},
                      {"geo": C9_GEO, "solve": {
                          "forms": "curl-curl stiffness; eps_r-weighted mass by physical volume",
                          "boundary": "PEC by removing every boundary edge DOF (basis.get_dofs())",
                          "eigen": "scipy.sparse.linalg.eigsh shift-invert, OPinv = SuperLU of K - sigma M",
                          "ordering": C9_ORDERING, "sigma": C9_SIGMA, "which": "LA",
                          "k": C9_SEARCHED, "tol": 1e-12, "kept": "the four smallest",
                          "v0": f"numpy default_rng({C9_SEED}).uniform(-1, 1, n); restart vectors from "
                                f"rng=default_rng({C9_SEED})",
                          "null_cut": f"|k^2| < {C9_NULL_CUT} x the smallest positive k^2 counted as null space"}},
                      ["grid_h_m", "k2", "k2_reference", "k2_e_R"])
    inputs = dict(C9_INPUTS)
    if two_levels:
        inputs["status"] = "cannot gate"
        inputs["finest_level_attempts"] = C9_FINEST_ATTEMPTS
    return record("c9_block_cavity", "em.cavity3d PEC eigenmodes of the C9 block-loaded cavity: the first four k^2",
                  inputs, refs, values, self_check, cost, args,
                  ["geometry: the unit cube and the block [0.25,0.75]^2 x [0,0.5]", "eps_r 4 in the block, 1 outside",
                   "PEC on every face", "the quantity: the first four k^2, ascending"],
                  ["mesher: Gmsh Delaunay against the meshloom route", "element: lowest-order Nedelec here",
                   "eigen solver"], rich, levels=list(levels),
                  role=("two-level code-to-code reference with an independent mesh and solve; it CANNOT GATE: no "
                        "third level finished, so there is no extrapolation and 3 e_R exceeds every design value"
                        if two_levels else None),
                  not_run=([v["statement"] for k, v in C9_FINEST_ATTEMPTS.items() if isinstance(v, dict)]
                           if two_levels else ()))


def run_hs1(args, workdir):
    levels = LEVELS["hs1"]
    wall = time.perf_counter()
    results, per_level = [], {}
    for h in levels:
        r = solve_hs1(h, workdir, direct=h >= 0.1)
        results.append(r)
        per_level[f"h={h} m"] = {"tetrahedra": r["tetrahedra"], "unknowns_P2": r["unknowns"],
                                 "mesh_s": round(r["mesh_s"], 1), "solve_s_both_load_cases": round(r["solve_s"], 1),
                                 "peak_rss_mb_so_far": rss_mb(), "solve_log": r["solve_log"],
                                 "Q_by_solve_W": r["Q_by_solve"], "dT_max_by_solve_K": r["dT_max_by_solve"]}
        print(f"HS1 h={h}: Q {r['Q']!r} (z0 {r['Q_z0']!r}) dT_max {r['dT_max']!r} source {r['source_total']!r} "
              f"z0 reaction {r['z0_reaction_T']!r} {per_level[f'h={h} m']}", flush=True)
    Q = np.array([r["Q"] for r in results])
    dT = np.array([r["dT_max"] for r in results])
    Tm = np.array([r["Tm"] for r in results])
    rich = {"Q": richardson(Q, "hs1", levels), "dT_max": richardson(dT, "hs1", levels),
            "Tm": richardson(Tm, "hs1", levels)}
    # self-check: uniform k = 1 on the coarsest mesh, 300/301 K: Q = 1 * 4 m^2 * 1 K / 1.2 m exactly for P2
    mesh, regions, _ = gmsh_mesh(HS1_GEO, levels[0], workdir, "hs1_uniform")
    us, K, f, dofs, _, _ = heat(mesh, np.ones(mesh.t.shape[1]), np.zeros(mesh.t.shape[1]),
                                {"z0": 300.0, "z1": 301.0})
    q_uniform = float((K @ us[CG_TOLERANCES[-1]] - f)[dofs["z1"]].sum())
    self_check = [
        f"uniform k = 1 W/(m K) on the h = {levels[0]} m mesh, 300 K / 301 K: Q {q_uniform!r} W against 4/1.2 = "
        f"{4 / 1.2!r} W, relative {abs(q_uniform - 4 / 1.2) / (4 / 1.2):.1e}",
        "HS1-Q conservation, Q(z1) + Q(z0) per level (W): " + ", ".join(f"{r['Q'] + r['Q_z0']:.2e}" for r in results),
        "HS1-T: assembled source total and the z0 reaction per level (W): " + ", ".join(
            f"{r['source_total']:.10f} / {-r['z0_reaction_T']:.10f}" for r in results) + " (exact 360)",
        "via volume per level: " + ", ".join(f"{r['via_volume']:.12f}" for r in results) + " (exact 0.36)",
    ]
    self_check.append("linear-solve stop: passes the RE-REGISTERED criterion (normwise backward error <= 1e-12 at "
                      "every level and both load cases, final true relative residual within 10 times its rounding "
                      "level), not the registered one (true relative residual <= 1e-12), which failed for HS1-T at "
                      "h = 0.05 m; per-solve values in cost.per_level[*].solve_log")
    for h, r in zip(levels, results):
        parts = []
        for case, log in r["solve_log"].items():
            e = log[f"cg {CG_TOLERANCES[-1]:g}"]
            ended = f"{e['ended_by']}; stop met at {e['stop_met_at_iterations']} of {e['iterations']} iterations"
            parts.append(f"{case} true relative residual {e['true_relative_residual']:.2e}, rounding level "
                         f"{e['rounding_level']:.2e}, backward error {e['backward_error']:.2e} (ended by {ended})")
        self_check.append(f"final solve at h = {h} m: " + "; ".join(parts))
    ended = [log[f"cg {CG_TOLERANCES[-1]:g}"]["ended_by"] for r in results for log in r["solve_log"].values()]
    self_check.append(f"what ended the final solves: {ended.count('the guard')} of {len(ended)} by the guard "
                      f"(true relative residual within 10 times its rounding level), {ended.count('the stop')} by "
                      "the backward-error stop (<= 1e-12)")
    lo, hi = (str(t) for t in CG_TOLERANCES)
    for name, key in (("Q", "Q_by_solve"), ("dT_max", "dT_max_by_solve"), ("Tm", "Tm_by_solve")):
        bound = rich[name]["e_R"] / 100
        for h, r in zip(levels, results):
            by = r[key]
            change = abs(by[lo] - by[hi]) / abs(by[hi])
            line = (f"{name} at h = {h} m: relative change between CG stopped at {lo} and at {hi}: {change:.2e} "
                    f"against e_R / 100 = {bound:.2e}: {'holds' if change <= bound else 'FAILS'}")
            if "direct" in by:
                gap = abs(by["direct"] - by[hi]) / abs(by[hi])
                line += (f"; SuperLU against CG {hi}: {gap:.2e}: {'holds' if gap <= bound else 'FAILS'}")
            self_check.append(line)
            print(line, flush=True)
    values = [spec("grid_h_m", "m", np.array(levels)), spec("Q", "W", Q), spec("dT_max", "K", dT),
              spec("tetrahedra", "1", np.array([r["tetrahedra"] for r in results]), dtype="<i8"),
              spec("Q_reference", "W", np.array([rich["Q"]["q_star"]])),
              spec("dT_max_reference", "K", np.array([rich["dT_max"]["q_star"]])),
              spec("Tm", "K", Tm), spec("Tm_reference", "K", np.array([rich["Tm"]["q_star"]])),
              spec("e_R", "1", np.array([rich["Q"]["e_R"], rich["dT_max"]["e_R"], rich["Tm"]["e_R"]]))]
    cost = {"compile_s": None, "compute_s": round(sum(r["mesh_s"] + r["solve_s"] for r in results), 1),
            "wall_time_s": round(time.perf_counter() - wall, 1), "peak_rss_mb": rss_mb(), "threads": None,
            "not_measured": ["BLAS thread count"], "per_level": per_level}
    refs = references({"kind": "quadratic Lagrange tetrahedra (ElementTetP2) on Gmsh tetrahedra",
                       "levels_h_m": levels},
                      {"geo": HS1_GEO, "solve": {
                          "forms": "k grad u . grad v by physical volume; source q v",
                          "boundary": "Dirichlet on the z = 0 and z = 1.2 P2 DOFs as each load case says; "
                                      "other faces natural (insulated)",
                          "unknown": "theta = T - 300 K",
                          "linear solver": "scipy.sparse.linalg.cg, Jacobi preconditioner, on the condensed system; "
                                           "stopped on the normwise backward error |b - A u| / (| |A| |u| | + |b|) "
                                           "<= 1e-12 (2-norms; re-registered 2026-11-29 after the registered true "
                                           "relative residual <= 1e-12 failed for HS1-T at h = 0.05: 6.70e-12 "
                                           "against its rounding level 1.08e-11), restarted from the last iterate "
                                           "until it holds; per solve the true relative residual, its rounding "
                                           "level eps | |A| |u| | / |b| and the backward error are logged, and no "
                                           "record is written if the final true relative residual exceeds 10 times "
                                           "its rounding level; also stopped at 1e-10 for the "
                                           "sensitivity check, and SuperLU (spsolve) at h >= 0.1 m for the "
                                           "direct-against-iterative check; per-level iterations and residuals in "
                                           "cost.per_level",
                          "Q": "the sum of the reaction K u - f over the z = 1.2 DOFs",
                          "dT_max": "the largest P2 nodal value minus 300 K",
                          "Tm": "the volume mean of T - 300 K over the region via, by the P2 basis quadrature",
                          "e_R order": ["Q", "dT_max", "Tm"]}},
                      ["grid_h_m", "Q", "dT_max", "Q_reference", "dT_max_reference", "Tm", "Tm_reference", "e_R"])
    return record("hs1_box_via", "thermal.steady3d, box via under a heat spreader: Q (HS1-Q), dT_max and Tm (HS1-T)",
                  HS1_INPUTS, refs, values, self_check, cost, args,
                  ["geometry: slab, via and spreader as in the document", "conductivities by region",
                   "both load cases' boundary conditions and the via source"],
                  ["mesher: Gmsh Delaunay against the meshloom route", "element: quadratic Lagrange here",
                   "T_max sampled at P2 nodes here"], rich,
                  failed=FAILED_OR_DISCARDED["hs1"])


#: The failure texts each record carries (provenance: outside its content hash).
FAILED_OR_DISCARDED = {"c9": [], "hs1": ["the registered linear-solve stop, true relative residual <= 1e-12: HS1-T at h = 0.05 m "
                          "reached 6.70e-12 against its float64 rounding level 1.08e-11 (generator refusal: 3.49e-12 "
                          "after 211 iterations); re-registered on 2026-11-29 at about 14:23Z as the backward-error "
                          "stop, after that refusal and before the stored records were generated (16:45:44Z and "
                          "16:47:30Z); trial records at other levels had been written before it",
                          "our path's dT_max on the main tier (h = 0.2, 0.1, 0.05 m): its registered monotonicity and "
                          "order gates FAILED (errors 5.482e-4, 7.721e-4, 8.001e-5 against this record's dT_max; over "
                          "the two levels the 3 e_R rule keeps, the error rises; order -0.494). Our reading, not a "
                          "proven mechanism: a P1 nodal maximum is a sampled quantity; all three signed errors are "
                          "negative; the maximum's node moves between levels; this record's own P2 sequence is "
                          "monotone. dT_max is a regression guard from then on, and Tm was registered to gate"]}


RECORD_FILES = {"c9": "c9_block_cavity.json", "hs1": "heat_spreader_box_via.json"}
STORED = Path(__file__).resolve().parents[1] / RECORD_DIR
C9_TWO_LEVELS = [0.12, 0.06]


def check_levels(case, levels):
    if len(levels) >= 3 or (case == "c9" and list(levels) == C9_TWO_LEVELS):
        return
    raise SystemExit(f"{case}: {len(levels)} levels given ({levels}); the Richardson rule needs three, and two are "
                     f"accepted only for C9's stored levels {C9_TWO_LEVELS}; nothing run")


def generate(case, args, workdir, levels):
    check_levels(case, levels)
    LEVELS[case] = sorted(levels, reverse=True)
    return run_c9(args, workdir) if case == "c9" else run_hs1(args, workdir)


def compare(case, fresh, stored):
    """Per-array difference of a fresh record against the stored one; True when every array is identical."""
    new = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in fresh["values"]}
    old = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in stored["values"]}
    same = set(new) == set(old)
    for name in sorted(set(new) | set(old)):
        if name not in new or name not in old:
            print(f"{case} {name}: only in the {'stored' if name in old else 'fresh'} record")
            continue
        if new[name].shape != old[name].shape:
            print(f"{case} {name}: shape {new[name].shape} against stored {old[name].shape}")
            same = False
            continue
        diff = np.abs(new[name].astype(float) - old[name].astype(float))
        scale = np.maximum(np.abs(old[name].astype(float)), np.finfo(float).tiny)
        identical = bool(np.array_equal(new[name], old[name]))
        same = same and identical
        print(f"{case} {name}: {'identical' if identical else 'DIFFERS'}; max |diff| {diff.max():.3e}, "
              f"max relative {np.max(diff / scale):.3e}")
    return same


def restamp(case, args):
    """The provenance-only restamp of one stored record, by studies/reference_restamp.py."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("reference_restamp", Path(__file__).with_name("reference_restamp.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.restamp_record(
        STORED / RECORD_FILES[case], generator_sha256=text_digest(__file__),
        failed_or_discarded=_plain(list(FAILED_OR_DISCARDED[case])), reason=args.reason, review=args.review,
        approval=args.approval, tool_version=f"gmsh {gmshio.gmsh_version()}, scikit-fem {skfem.__version__}",
        date=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cases", nargs="+", default=["c9", "hs1"], choices=["c9", "hs1"])
    parser.add_argument("--write", type=Path, default=None, metavar="DIR", help="write new records into DIR")
    parser.add_argument("--levels", type=float, nargs="+", default=None, help="levels for --write")
    parser.add_argument("--restamp", action="store_true", help="provenance-only update of the stored records")
    parser.add_argument("--reason", default=None, help="why (required with --restamp)")
    parser.add_argument("--review", default=None, help="the review of the restamp (required with --restamp)")
    parser.add_argument("--approval", default=None, help="who approved it and when (required with --restamp)")
    parser.add_argument("--product-commit", default=None, help="the repository commit this generator was read from")
    args = parser.parse_args(argv)
    if args.restamp:
        if args.write or args.levels:
            raise SystemExit("--restamp takes neither --write nor --levels")
        for case in args.cases:
            restamp(case, args)
        return
    if args.levels and not args.write:
        raise SystemExit("--levels is for --write; compare mode uses each record's stored levels")
    if gmshio.gmsh_command() is None:
        raise SystemExit("Gmsh was not found (GMSH_EXECUTABLE, gmsh on PATH, or the gmsh wheel in this Python)")
    if args.levels:
        for case in args.cases:
            check_levels(case, sorted(args.levels, reverse=True))
    with tempfile.TemporaryDirectory(prefix="slice6_") as workdir:
        differs = []
        for case in args.cases:
            if args.write:
                target = args.write / RECORD_FILES[case]
                if target.resolve() == (STORED / RECORD_FILES[case]).resolve() and target.exists():
                    raise SystemExit(f"{target.name} exists in tests/; use --restamp, or a reviewed rebaseline")
                levels = args.levels or (C9_TWO_LEVELS if case == "c9" else LEVELS[case])
                out = generate(case, args, workdir, levels)
                args.write.mkdir(parents=True, exist_ok=True)
                target.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
                print(f"wrote {target}: {out['cost']['wall_time_s']} s, peak {out['cost']['peak_rss_mb']} MB",
                      file=sys.stderr)
                continue
            stored = json.loads((STORED / RECORD_FILES[case]).read_text(encoding="utf-8"))
            fresh = generate(case, args, workdir, stored["inputs"]["levels_h_m"])
            if not compare(case, fresh, stored):
                differs.append(case)
        if differs:
            raise SystemExit(f"differences against the stored records: {differs}")


if __name__ == "__main__":
    main()
