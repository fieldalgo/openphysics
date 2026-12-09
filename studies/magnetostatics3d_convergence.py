# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Convergence series of 3D magnetostatics (galerkin.magnetostatics3d) against the pre-registered cases.

Cases T1-T5 of docs/packages/galerkin/magnetostatics_3d.md: each row is one mesh with its size,
unknowns, wall time, peak memory, the relative error against the independent reference and the
structural checks (energy vs linkage, symmetry, compatibility). Per series: observed orders between
neighbours (h = (volume / tetrahedra)^(1/3)) and a three-point extrapolation Q = Q_inf + C h^p fitted
to the last three meshes. T5 separates the flux-wall truncation (box half-widths, error ~ L^-3) from
the mesh error (sizes scaled together at one box).

Run from the repository root:  python studies/magnetostatics3d_convergence.py [--only T1,T4,C] [--out FILE]
(``C``: the compatibility-residual scale of the ring's DC source against incompatible sources.)
Writes JSON (default studies/magnetostatics3d_convergence_results.json). Needs Gmsh for T2-T5.
"""
import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy.constants import mu_0
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests" / "galerkin"))

from magnetostatics3d_cases import (  # noqa: E402
    BOX_WALLS, coax_bracket, coax_mesh, faces_between, ring_cut_faces, rings_mesh, sphere_box_mesh,
    sphere_fields, toroid_field, toroid_inductance, toroid_mesh, torus_mutual_inductance,
    torus_self_inductance)

from galerkin.core.tets import tet_gradients  # noqa: E402
from galerkin.magnetostatics3d import (  # noqa: E402
    conduction_current_density, curl_current_density, inductance_matrix_3d, region_permeability,
    solve_magnetostatics_3d)


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def mesh_size(mesh):
    _, vol = tet_gradients(mesh)
    return float((vol.sum() / mesh.num_tets) ** (1.0 / 3.0)), vol


def orders(h, err):
    return [float(np.log(abs(err[i] / err[i + 1])) / np.log(h[i] / h[i + 1])) for i in range(len(h) - 1)]


def extrapolate(h, q):
    """Fit q = q_inf + C h^p through the last three points; returns (q_inf, p) or (None, None)."""
    if len(h) < 3:
        return None, None
    (h1, h2, h3), (q1, q2, q3) = h[-3:], q[-3:]

    def gap(p):
        return (q1 - q2) / (h1 ** p - h2 ** p) - (q2 - q3) / (h2 ** p - h3 ** p)
    grid = np.linspace(0.2, 6.0, 300)
    vals = [gap(p) for p in grid]
    roots = [brentq(gap, a, b) for a, b, u, v in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]) if u * v < 0]
    if not roots:
        return None, None
    p = roots[0]
    c = (q2 - q3) / (h2 ** p - h3 ** p)
    return float(q3 - c * h3 ** p), float(p)


def summary(rows, key, ref):
    h = [r["h"] for r in rows]
    q = [r[key] for r in rows]
    err = [x / ref - 1 for x in q]
    q_inf, p = extrapolate(h, q)
    return {"quantity": key, "reference": ref, "final_relative_error": err[-1],
            "observed_orders": orders(h, err), "extrapolated": q_inf, "extrapolation_order": p,
            "extrapolated_relative_error": None if q_inf is None else q_inf / ref - 1}


def t1(sizes):
    ref = toroid_inductance()
    rows = []
    for n in sizes:
        t0 = time.time()
        mesh = toroid_mesh(n)
        h, _ = mesh_size(mesh)
        res = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, toroid_field),
                                      flux_walls=BOX_WALLS)
        rows.append({"n": n, "h": h, "tets": mesh.num_tets, "unknowns": len(res.gauge.cotree_edges),
                     "L": res.source_work, "relative_error": res.source_work / ref - 1,
                     "energy_vs_linkage": abs(2 * res.magnetic_energy / res.source_work - 1),
                     "compatibility": res.compatibility, "seconds": time.time() - t0, "peak_mb": peak_mb()})
        print("T1", rows[-1], flush=True)
    gap = mu_0 * 0.6 * np.log(0.5 / 0.2) / (2 * np.pi)
    return {"rows": rows, "summary": summary(rows, "L", ref), "toroid_formula_gap_share": gap}


def t2(sizes, a=0.1, b=0.3, c=0.4, length=0.1):
    sys.path.insert(0, str(ROOT / "tests" / "galerkin"))
    from test_magnetostatics3d import _two_d_coax
    ref = mu_0 / (2 * np.pi) * coax_bracket(a, b, c)
    rows = []
    for lc in sizes:
        t0 = time.time()
        mesh = coax_mesh(a, b, c, length, lc, max(1, round(length / lc)))
        h, _ = mesh_size(mesh)
        Ji, _ = conduction_current_density(mesh, "inner", current=1.0, terminals=(
            faces_between(mesh, "z0", 0, a), faces_between(mesh, "z1", 0, a)))
        Jo, _ = conduction_current_density(mesh, "outer", current=1.0, terminals=(
            faces_between(mesh, "z1", b, c), faces_between(mesh, "z0", b, c)))
        link, energy, res = inductance_matrix_3d(mesh, current_densities=[Ji + Jo], currents=[1.0],
                                                 flux_walls=["z0", "z1"])
        two_d = _two_d_coax(mesh, a, b, 1.0)
        rows.append({"clmax": lc, "h": h, "tets": mesh.num_tets, "unknowns": len(res.gauge.cotree_edges),
                     "L_per_length": link[0, 0] / length, "relative_error": link[0, 0] / length / ref - 1,
                     "two_d_L_per_length": two_d, "two_d_relative_error": two_d / ref - 1,
                     "three_d_vs_two_d": link[0, 0] / length / two_d - 1,
                     "energy_vs_linkage": abs(energy[0, 0] / link[0, 0] - 1),
                     "compatibility": res.compatibility, "seconds": time.time() - t0, "peak_mb": peak_mb()})
        print("T2", rows[-1], flush=True)
    return {"rows": rows, "summary": summary(rows, "L_per_length", ref),
            "summary_2d": summary(rows, "two_d_L_per_length", ref)}


def t4(sizes, radius=0.3, half=0.6, mur=4.0):
    b_in, a_out, b_out = sphere_fields(radius, mur)
    qa, qb = 0.5854101966249685, 0.1381966011250105
    Q = np.full((4, 4), qb)
    np.fill_diagonal(Q, qa)
    rows = []
    for lc in sizes:
        t0 = time.time()
        mesh = sphere_box_mesh(radius, half, lc)
        h, vol = mesh_size(mesh)
        res = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)),
                                      relative_permeability=region_permeability(mesh, {"sphere": mur}),
                                      flux_walls=["box"], wall_vector_potential=a_out)
        B = res.magnetic_flux_density
        inside = mesh.regions == 0
        pts = np.einsum("qa,tad->tqd", Q, mesh.nodes[mesh.tets])
        exact = np.empty_like(pts)
        exact[inside] = [0.0, 0.0, b_in]
        exact[~inside] = b_out(pts[~inside].reshape(-1, 3)).reshape(-1, 4, 3)
        err = np.sqrt(np.sum(vol[:, None] * np.sum((B[:, None, :] - exact) ** 2, axis=2)) / 4)
        norm = np.sqrt(np.sum(vol[:, None] * np.sum(exact ** 2, axis=2)) / 4)
        mean = np.sum(vol[inside] * B[inside, 2]) / vol[inside].sum()
        rows.append({"clmax": lc, "h": h, "tets": mesh.num_tets, "unknowns": len(res.gauge.cotree_edges),
                     "mean_Bz_inside": mean, "relative_error": mean / b_in - 1, "L2_B_relative_error": err / norm,
                     "seconds": time.time() - t0, "peak_mb": peak_mb()})
        print("T4", rows[-1], flush=True)
    h = [r["h"] for r in rows]
    return {"rows": rows, "summary": summary(rows, "mean_Bz_inside", b_in),
            "L2_orders": orders(h, [r["L2_B_relative_error"] for r in rows])}


def t5_row(half, s, L_ref, M_ref, major=0.5, minor=0.05, dz=0.2, near=0.04, far=0.4):
    """One T5 mesh: both rings, their 2x2 matrix, errors and checks."""
    t0 = time.time()
    mesh = rings_mesh(major, minor, half, near * s, far * s, dz)
    h, _ = mesh_size(mesh)
    J = [conduction_current_density(mesh, name, current=1.0, cut_faces=ring_cut_faces(mesh, name))[0]
         for name in ("ring1", "ring2")]
    try:
        link, energy, res = inductance_matrix_3d(mesh, current_densities=J, currents=[1.0, 1.0],
                                                 flux_walls=["box"])
    except ValueError as err:                 # a refused load is recorded with its residual
        row = {"half_width": half, "scale": s, "near": near * s, "far": far * s, "h": h,
               "tets": mesh.num_tets, "refused": str(err), "seconds": time.time() - t0, "peak_mb": peak_mb()}
        print("T5", row, flush=True)
        return row
    ev = np.linalg.eigvalsh(0.5 * (link + link.T))
    row = {"half_width": half, "scale": s, "near": near * s, "far": far * s, "h": h,
           "tets": mesh.num_tets, "unknowns": len(res.gauge.cotree_edges),
           "L11": link[0, 0], "L22": link[1, 1], "M": link[0, 1],
           "L11_error": link[0, 0] / L_ref - 1, "L22_error": link[1, 1] / L_ref - 1, "M_error": link[0, 1] / M_ref - 1,
           "symmetry": abs(link[0, 1] - link[1, 0]) / np.abs(link).max(),
           "energy_vs_linkage": float(np.abs(energy - link).max() / np.abs(link).max()),
           "min_eigenvalue_ratio": float(ev.min() / ev.max()), "compatibility": res.compatibility,
           "seconds": time.time() - t0, "peak_mb": peak_mb()}
    print("T5", row, flush=True)
    return row


def t5(boxes, scales, major=0.5, minor=0.05, dz=0.2, near=0.04, far=0.4, box_for_h=2.0, scale_for_box=0.625):
    L_ref = torus_self_inductance(major, minor)
    M_ref = torus_mutual_inductance(major, minor, dz)

    def run(half, s):
        return t5_row(half, s, L_ref, M_ref, major, minor, dz, near, far)

    box_rows = [r for r in (run(half, scale_for_box) for half in boxes) if "refused" not in r]
    all_h = [run(box_for_h, s) for s in scales]
    h_rows = [r for r in all_h if "refused" not in r]
    out = {"L_reference": L_ref, "M_reference": M_ref, "box_rows": box_rows, "h_rows": h_rows,
           "refused_rows": [r for r in all_h if "refused" in r]}
    # truncation: e(L) = e_inf + c L^-3 through the two largest boxes
    for key in ("L11_error", "M_error"):
        (l1, e1), (l2, e2) = [(r["half_width"], r[key]) for r in box_rows[-2:]]
        c = (e1 - e2) / (l1 ** -3 - l2 ** -3)
        out[f"{key}_box_coefficient"] = c
        out[f"{key}_truncation_at_box_for_h"] = c * box_for_h ** -3
    # graded meshes: the mean size is dominated by the far field, so the h-series uses the common
    # scale factor of the near and far sizes as its h
    scaled = [dict(r, h=r["scale"]) for r in h_rows]
    for key, ref in (("L11", L_ref), ("M", M_ref)):
        s = summary(scaled, key, ref)
        trunc = out[f"{key}_error_box_coefficient" if key == "M" else "L11_error_box_coefficient"] * box_for_h ** -3
        s["extrapolated_relative_error_without_truncation"] = (
            None if s["extrapolated"] is None else s["extrapolated"] / ref - 1 - trunc)
        out[f"summary_{key}"] = s
    return out


def compatibility_scale(boxes, scales, major=0.5, minor=0.05, near=0.04, far=0.4, box_for_h=2.0,
                        scale_for_box=0.625, leak=1e-3):
    """The compatibility residual of the cut-driven DC source against deliberately incompatible ones.

    Per mesh (one ring): the DC source; the analytic DC density I/(rho C) phi_hat sampled at the
    centroids (divergence free in the continuum, not discretely); the DC source with its current
    raised by ``leak`` on the y > 0 half (a net current of leak * I appearing at two planes).
    The residual of solve_magnetostatics_3d's check is computed without solving.
    """
    from galerkin.core.spaces import EdgeSpace3D
    from galerkin.magnetostatics3d import _gauge, _load, compatibility_residual
    C = 2 * np.pi * (major - np.sqrt(major ** 2 - minor ** 2))
    rows = []
    for half, s in [(b, scale_for_box) for b in boxes] + [(box_for_h, s) for s in scales]:
        t0 = time.time()
        mesh = rings_mesh(major, minor, half, near * s, far * s)
        space = EdgeSpace3D(mesh)
        gauge = _gauge(space, mesh.tagged_faces["box"])
        J, _ = conduction_current_density(mesh, "ring1", current=1.0, cut_faces=ring_cut_faces(mesh, "ring1"))
        ring = mesh.regions == 1
        cen = mesh.nodes[mesh.tets].mean(axis=1)
        rho = np.hypot(cen[:, 0], cen[:, 1])
        analytic = np.zeros_like(J)
        analytic[ring] = np.stack([-cen[ring, 1], cen[ring, 0], 0 * rho[ring]], 1) / (rho[ring] ** 2 * C)[:, None]
        leaky = J.copy()
        leaky[ring & (cen[:, 1] > 0)] *= 1 + leak
        vals = {name: compatibility_residual(gauge, _load(space, j)[:, 0])
                for name, j in (("dc", J), ("analytic_centroid", analytic), ("leak", leaky))}
        rows.append({"half_width": half, "scale": s, "near": near * s, "tets": mesh.num_tets,
                     "box_over_near": half / (near * s), **vals, "seconds": time.time() - t0})
        print("C", rows[-1], flush=True)
    return {"leak": leak, "rows": rows}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="T1,T2,T4,T5")
    ap.add_argument("--out", default=str(ROOT / "studies" / "magnetostatics3d_convergence_results.json"))
    args = ap.parse_args(argv)
    cases = set(args.only.split(","))
    out = {}
    if "T1" in cases:
        out["T1"] = t1([14, 28, 42])
    if "T2" in cases:
        out["T2"] = t2([0.1, 0.05, 0.035, 0.025, 0.0175])
    if "T4" in cases:
        out["T4"] = t4([0.15, 0.1, 0.07, 0.05])
    if "T5" in cases:
        out["T5"] = t5([1.0, 1.5, 2.0, 3.0], [1.0, 0.8, 0.625])
    if "C" in cases:
        out["compatibility_scale"] = compatibility_scale([1.0, 1.5, 2.0, 3.0], [1.0, 0.8, 0.625, 0.5, 0.4167])
    Path(args.out).write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps({k: v.get("summary", v.get("summary_L11")) for k, v in out.items() if k != "compatibility_scale"},
                     indent=1, default=float))


if __name__ == "__main__":
    main()
