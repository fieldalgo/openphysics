# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Long-double refined references for the retried derivative checks of 3D magnetostatics.

The same SuperLU factors with three steps of iterative refinement, residuals in np.longdouble; the rounding
scale rho of a quantity is the float64 direct method's error against that reference (at least 4 eps).
Meshes are checked against their registered sha256.
"""
import hashlib

import numpy as np
import scipy.sparse.linalg as sla
from magnetostatics3d_cases import BOX_WALLS, toroid_field, toroid_mesh
from scipy.constants import mu_0

from galerkin.core.tets import tet_gradients
from galerkin.edge3d import assemble_curlcurl_3d
from galerkin.magnetostatics3d import _curls, curl_current_density, solve_magnetostatics_3d
from galerkin.mesh3d import box_mesh

LD = np.longdouble
EPS = np.finfo(float).eps
CAP = 1e-11                     # rho above this: the row is not decidable
SEED = 20261209
EPS_LD = float(np.finfo(np.longdouble).eps)
HASHES = {
    "toroid12": "f2b4e88783506055f65b0b3662056ff0118a18a3a8fcbf95bd4549f95a07e723",
}


def mesh_hash(mesh):
    d = hashlib.sha256()
    d.update(np.ascontiguousarray(mesh.nodes, dtype=float).tobytes())
    d.update(np.ascontiguousarray(mesh.tets, dtype=np.int64).tobytes())
    return d.hexdigest()


def checked(mesh, key):
    got = mesh_hash(mesh)
    if got != HASHES[key]:
        raise RuntimeError(f"mesh {key}: sha256 {got} is not the registered {HASHES[key]}")
    return mesh


# ---- refinement ----------------------------------------------------------------------------------------

def factor(K, cot):
    Kcc = K[cot][:, cot].tocsc()
    lu = sla.splu(Kcc, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    return Kcc, lu


def refine(lu, Kcc, rhs):
    """(x in long double, convergence record): three refinement steps, residuals in long double."""
    KL = Kcc.astype(LD)
    bL = np.asarray(rhs, dtype=LD)
    x = lu.solve(np.asarray(rhs, dtype=float)).astype(LD)
    corrections = []
    for _ in range(3):
        r = bL - KL @ x
        dx = lu.solve(np.asarray(r, dtype=float)).astype(LD)
        x = x + dx
        corrections.append(float(np.max(np.abs(dx)) / max(float(np.max(np.abs(x))), 1e-300)))
    residual = float(np.max(np.abs(bL - KL @ x)) / max(float(np.max(np.abs(bL))), 1e-300))
    converged = corrections[2] <= 1e-3 * corrections[1] or corrections[2] == 0.0
    converged = bool(converged and residual <= EPS)
    return x, {"corrections": corrections, "residual": residual, "converged": converged}


def rho(e64):
    return max(float(e64), 4 * EPS)


def rel(a, ref):
    a, ref = np.asarray(a, dtype=LD), np.asarray(ref, dtype=LD)
    return float(np.max(np.abs(a - ref)) / np.max(np.abs(ref)))


# ---- cases -------------------------------------------------------------------------------------------

def box_case(orientation, mu1=1.0, mu2=20.0, b0=0.5):
    mesh = checked(box_mesh(1.0, 1.0, 1.0, 8, 8, 8), "box8")
    first = mesh.nodes[mesh.tets].mean(axis=1)[:, 0] < 0.5
    walls = BOX_WALLS if orientation == "normal" else ["x0", "x1", "y0", "y1"]
    return dict(kind="box", orientation=orientation, mesh=mesh, first=first, walls=walls, mu=(mu1, mu2), b0=b0)


def box_wall_numbers(orientation, b0):
    if orientation == "normal":
        return lambda p: b0 * 0.5 * np.stack([0 * p[:, 0], -p[:, 2], p[:, 1]], axis=1)
    return lambda p: b0 * np.stack([0 * p[:, 0], p[:, 0], 0 * p[:, 0]], axis=1)


def toroid_case(n, key, core_values=None, current=2.0, seed=SEED):
    mesh = checked(toroid_mesh(n), key)
    c = mesh.nodes[mesh.tets].mean(axis=1)
    rho_ = np.hypot(c[:, 0], c[:, 1])
    core = (rho_ > 0.2) & (rho_ < 0.5) & (c[:, 2] > 0) & (c[:, 2] < 0.6)
    J = curl_current_density(mesh, toroid_field)
    weights = np.random.default_rng(seed).uniform(0.5, 1.5, (mesh.num_tets, 3))
    mur = np.ones(mesh.num_tets) if core_values is None else np.where(core, *core_values)
    return dict(kind="toroid", mesh=mesh, core=core, J=J, weights=weights, current=current, mur=mur,
                values=core_values)


def numpy_solve(case):
    if case["kind"] == "box":
        mu1, mu2 = case["mu"]
        return solve_magnetostatics_3d(case["mesh"], current_density=np.zeros((case["mesh"].num_tets, 3)),
                                       relative_permeability=np.where(case["first"], mu1, mu2),
                                       flux_walls=case["walls"],
                                       wall_vector_potential=box_wall_numbers(case["orientation"], case["b0"]))
    return solve_magnetostatics_3d(case["mesh"], current_density=case["current"] * case["J"],
                                   relative_permeability=case["mur"], flux_walls=BOX_WALLS)


def reference(case):
    """NumPy result, refined potential (long double), convergence record, the factors."""
    res = numpy_solve(case)
    K = res.stiffness.tocsr()
    gauge = res.gauge
    cot = gauge.cotree_edges
    Kcc, lu = factor(K, cot)
    a = np.asarray(res.vector_potential, dtype=float)
    b = np.asarray(res.load, dtype=float)
    rhs = b[cot] - K[cot][:, gauge.wall_edges] @ a[gauge.wall_edges]
    x, record = refine(lu, Kcc, rhs)
    a_ref = a.astype(LD)
    a_ref[cot] = x
    return dict(res=res, K=K, cot=cot, Kcc=Kcc, lu=lu, a=a, a_ref=a_ref, record=record)


def flux(res, a):
    g, _ = tet_gradients(res.mesh)
    curls = _curls(g, res.space.signs)
    if np.asarray(a).dtype == LD:
        curls = curls.astype(LD)
    return np.einsum("te,ted->td", np.asarray(a)[res.space.tet_edges], curls)


def tangent(ref, rhs_full, refined):
    """da on all edges (zero off the cotree) from a tangent right-hand side; plain or refined."""
    cot = ref["cot"]
    if refined:
        x, record = refine(ref["lu"], ref["Kcc"], np.asarray(rhs_full[cot], dtype=float))
        da = np.zeros(len(rhs_full), dtype=LD)
        da[cot] = x
        return da, record
    da = np.zeros(len(rhs_full))
    da[cot] = ref["lu"].solve(np.asarray(rhs_full[cot], dtype=float))
    return da, None


def region_dK(res, mask, mu):
    """dK/dmu for the tetrahedra of mask at permeability mu."""
    return assemble_curlcurl_3d(res.space, np.where(mask, -1.0 / (mu_0 * mu * mu), 0.0)).tocsr()


def toroid_direct(case, ref):
    """{objective: {input: (float64 direct, refined direct)}} and the refinement records of the tangents.

    Inputs: mu_core, mu_rest, I. Objectives: W, L = 2W/I^2, wB = sum(w * B)."""
    res, K = ref["res"], ref["K"]
    I = case["current"]
    mc, mr = case["values"]
    core = case["core"]
    a, aL = ref["a"], ref["a_ref"]
    b = np.asarray(res.load, dtype=float)
    g, _ = tet_gradients(case["mesh"])
    curls = _curls(g, res.space.signs)
    W64 = 0.5 * a @ (K @ a)
    WL = 0.5 * aL @ (K.astype(LD) @ aL)
    out, records = {"W": {}, "L": {}, "wB": {}}, {}
    for name, mask, mu in (("mu_core", core, mc), ("mu_rest", ~core, mr), ("I", None, None)):
        if mask is not None:
            dK = region_dK(res, mask, mu)
            rhs64, rhsL = -(dK @ a), -(dK.astype(LD) @ aL)
            ex64, exL = 0.5 * a @ (dK @ a), 0.5 * aL @ (dK.astype(LD) @ aL)
        else:
            rhs64, rhsL = b / I, b.astype(LD) / LD(I)
            ex64, exL = 0.0, LD(0)
        da64, _ = tangent(ref, rhs64, False)
        daL, records[name] = tangent(ref, rhsL, True)
        dW64 = ex64 + (K @ a) @ da64
        dWL = exL + (K.astype(LD) @ aL) @ daL
        dB64 = np.einsum("te,ted->td", da64[res.space.tet_edges], curls)
        dBL = np.einsum("te,ted->td", daL[res.space.tet_edges], curls.astype(LD))
        out["W"][name] = (float(dW64), dWL)
        corr64 = 4 * W64 / I ** 3 if mask is None else 0.0
        corrL = 4 * WL / LD(I) ** 3 if mask is None else LD(0)
        out["L"][name] = (float(2 * dW64 / I ** 2 - corr64), 2 * dWL / LD(I) ** 2 - corrL)
        out["wB"][name] = (float(np.sum(case["weights"] * dB64)), np.sum(case["weights"].astype(LD) * dBL))
    return out, records, float(W64), WL


def refine_r3(lu, Kcc, rhs):
    """refine with the retry's convergence rule: the last correction <= eps max|x| and the componentwise
    backward error max|r| / max(|K||x| + |b|) <= 16 eps_ld (80-bit long double)."""
    x, record = _refine_plain(lu, Kcc, rhs)
    bL = np.asarray(rhs, dtype=LD)
    r = bL - Kcc.astype(LD) @ x
    scale = abs(Kcc).astype(LD) @ np.abs(x) + np.abs(bL)
    backward = float(np.max(np.abs(r)) / np.max(scale))
    return x, dict(record, backward_error=backward,
                   converged_r3=bool(record["corrections"][-1] <= EPS and backward <= 16 * EPS_LD))


_refine_plain = refine
refine = refine_r3


def retry_case():
    """toroid_mesh(12), core mu 30, rest 1, I = 1.5 A, weights seed 20261209."""
    return toroid_case(12, "toroid12", core_values=(30.0, 1.0), current=1.5, seed=SEED)
