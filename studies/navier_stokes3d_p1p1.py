# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heavy rows of the stabilised P1/P1 registration of solve_navier_stokes_3d (element_order=1; criteria S1-S17)
and the Taylor-Hood rows they are compared with. Each call runs one row in one process and prints one JSON line. It
asserts nothing; the docs page holds the verdicts. Run from the repository root.

    python studies/navier_stokes3d_p1p1.py <row> <element> <solver> <arguments...>

element: p1 (element_order=1) or th (Taylor-Hood); solver: direct or gmres. Rows:

    orders <M|B> <rho> <n>     errors (velocity L2, H1, pressure L2; collapsed 5 x 5 x 5 rule) of the manufactured
                               (M) or Beltrami (B) case (S1, S2, S11)
    size <n>                   M at rho = 20: peak RSS, wall time and errors (S6, S11)
    duct <n> [rho]             the square duct of test_stokes3d.py: flow rate against the series, the section flow
                               rate at x = L/2 (S4, S9) and the flow-rate spread along x
                               (galerkin.navier_stokes3d.flow_rate_spread: 21 planes)
    st3 <m>                    Schaefer-Turek 3D-1Z on st3_mesh(m): c_D, c_L, Delta P, the section deficits at
                               x = 0.45, 0.50, 0.55 and 1.0 and the flow-rate spread along x (S5, S9, S11); with p1
                               also the residual-force balance (S17)
    cavity <Re> <n> [ref.json] the registered lid-driven cube; for Re > 100 a continuation 100 -> 400 -> 1000
                               through initial_velocity inside the row. The extrema of u on the vertical centreline
                               (x = z = 0.5) and of v on the horizontal centreline (y = 0.5, z = 0.5), both profiles at
                               101 points, the mid-plane y = 0.5 fluxes (S9), the GMRES iterations (S7), and with
                               ref.json (a cavity row's JSON line, the Taylor-Hood row of the same mesh for S8) the
                               sign changes of u - u_ref and v - v_ref along the profiles
    units <M|cavity>           S16: M (rho = 20) at n = 8 or the cavity at Re 100, n = 8, in SI and with lengths x10,
                               density x1000, speed x0.5 (Re kept): the largest nondimensional differences
    balance <st3|duct>         S17: 3D-1Z at m = 4 or the duct at n = 8 (p1 only): the residual forces per tag and the
                               balance against int rho (u . grad) u, int f and the tractions
    inject <name> <row> ...    a row above with a test hook of galerkin._navier_stokes3d_p1.INJECT (S14): supg (SUPG
                               removed), tau100 (tau_M x 100), extra_density (SUPG and PSPG times rho), lsic (LSIC
                               removed), pspg (PSPG removed)

Every row records the worktree's git SHA (and whether it is dirty), OPENBLAS_CORETYPE, the unknowns, the wall time
and the peak RSS of the process. The GMRES counts are galerkin.navier_stokes3d.LAST's (the Stokes start apart). A
refusal (ValueError) or no convergence is recorded in the row's "error" (with the residual history) rather than raised.
"""
import json
import os
import resource
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "tests/galerkin")

import navier_stokes3d_p1_cases as pc  # noqa: E402
import published_benchmark_cases as published  # noqa: E402
import test_stokes3d as cases  # noqa: E402
from galerkin import _navier_stokes3d_p1 as p1  # noqa: E402
from galerkin import navier_stokes3d as ns3d  # noqa: E402
from galerkin.navier_stokes import NavierStokesConvergenceError  # noqa: E402
from galerkin.navier_stokes3d import section_flow_rate, solve_navier_stokes_3d  # noqa: E402

INJECTIONS = {"supg": ("supg", False), "tau100": ("tau_m_factor", 100.0), "extra_density": ("extra_density", True),
              "lsic": ("lsic", False), "pspg": ("pspg", False)}
CONTINUATION = (100.0, 400.0, 1000.0)


def _git():
    def run(*args):
        return subprocess.run(["git", *args], capture_output=True, text=True).stdout.strip()
    return {"sha": run("rev-parse", "HEAD"), "dirty": bool(run("status", "--porcelain", "--untracked-files=no"))}


def _solve(element, solver, mesh, kwargs, **extra):
    start = time.perf_counter()
    result = solve_navier_stokes_3d(mesh, element_order=pc.ORDER[element], solver=solver, **kwargs, **extra)
    seconds = time.perf_counter() - start
    gmres = {"start_iterations": ns3d.LAST.get("gmres_start_iterations"),
             "iterations": list(ns3d.LAST.get("gmres_iterations", []))}
    counts = gmres["iterations"]
    gmres["mean_iterations"] = float(np.mean(counts)) if counts else None
    return result, {"seconds": seconds, "unknowns": pc.unknowns(result), "nonlinear_steps": result.iteration_count,
                    "final_residual": result.newton_residuals[-1] if result.newton_residuals else None,
                    "gmres": gmres if solver == "gmres" else None}


def _spread(result, axis=0, sections=21):
    """(max Q - min Q) / max |Q| over the flow rates Q_k through ``sections`` planes x_k = a + (k + 1/2)(b - a)/sections
    along axis (the definition of galerkin.navier_stokes3d.flow_rate_spread), and the Q_k."""
    mesh = result.mesh
    nodes = getattr(mesh, "linear_mesh", mesh).nodes[:, axis]
    a, b = float(nodes.min()), float(nodes.max())
    q = np.array([section_flow_rate(result, axis, offset=a + (k + 0.5)*(b - a)/sections) for k in range(sections)])
    return float((q.max() - q.min())/np.max(np.abs(q))), q.tolist()


def orders(element, solver, case, rho, n):
    mesh, kwargs, exact = (pc.manufactured if case == "M" else pc.beltrami)(int(n), float(rho))
    result, row = _solve(element, solver, mesh, kwargs)
    u, g, p = pc.errors(result, *exact)
    return dict(row, case=case, rho=float(rho), n=int(n), velocity_l2=u, velocity_h1=g, pressure_l2=p)


def size(element, solver, n):
    return dict(orders(element, solver, "M", 20.0, n), measure="size")


def duct(element, solver, n, rho=1.0):
    mesh, kwargs, _ = pc.duct(int(n), float(rho))
    result, row = _solve(element, solver, mesh, kwargs)
    series = cases.duct_flow_rate(1.0)
    outlet = result.volumetric_flow_rate["x1"]
    section = section_flow_rate(result, 0, offset=cases.L/2)
    spread, flows = _spread(result)
    return dict(row, n=int(n), rho=float(rho), series=series, outlet=outlet, outlet_error=(outlet - series)/series,
                section=section, section_vs_outlet=(section - outlet)/outlet, section_error=(section - series)/series,
                flow_rate_spread=spread, section_flows=flows)


def _p1_balance(mesh, kwargs, result):
    parts = p1.residual_forces(mesh, result.velocity, result.pressure, **kwargs)
    balance = parts["prescribed"] + parts["convection"] - parts["body"] - parts["traction"]
    largest = max(float(np.max(np.abs(v))) for v in (*parts["forces"].values(), parts["traction"], parts["body"],
                                                      parts["convection"]))
    problem = p1.Problem(mesh, np.ones(mesh.num_tets))
    faces = mesh.outward_boundary_faces()
    _, values, weights, normals = problem.face_rule(faces)
    u = np.einsum("qn,fnd->fqd", values, result.velocity[faces])
    flux = np.einsum("fq,fqd,fq->d", weights, u, np.einsum("fqd,fd->fq", u, normals))*kwargs["mass_density"]
    return parts, {"relative_balance": float(np.max(np.abs(balance))/largest),
                   "forces": {t: f.tolist() for t, f in parts["forces"].items()},
                   "convection": parts["convection"].tolist(), "momentum_flux": flux.tolist(),
                   "momentum_flux_gap": float(np.max(np.abs(flux - parts["convection"]))/largest)}


def st3(element, solver, m):
    mesh, kwargs, (front, rear) = pc.st3(int(m))
    result, row = _solve(element, solver, mesh, kwargs)
    scale = 2/(published.ST3_UMEAN**2*2*published.ST3_RADIUS*published.ST3_H)
    if element == "p1":
        parts, balance = _p1_balance(mesh, kwargs, result)
        force = parts["forces"]["cylinder"][:2]
        row["balance"] = balance
    else:
        force = published.cylinder_forces_3d(result)
    inflow = -result.volumetric_flow_rate["inlet"]
    sections = {x: section_flow_rate(result, 0, offset=x) for x in (0.45, 0.50, 0.55, 1.0)}
    row["flow_rate_spread"], row["section_flows"] = _spread(result)
    return dict(row, m=int(m), tetrahedra=int(mesh.num_tets), drag=float(scale*force[0]), lift=float(scale*force[1]),
                dp=float(result.pressure[front] - result.pressure[rear]), inflow=inflow,
                outflow=result.volumetric_flow_rate["outlet"],
                deficits={str(x): (q - inflow)/inflow for x, q in sections.items()})


def _profiles(result):
    s = np.linspace(0.0, 1.0, 101)
    vertical = np.column_stack([np.full(101, 0.5), s, np.full(101, 0.5)])        # x = z = 0.5, along y
    horizontal = np.column_stack([s, np.full(101, 0.5), np.full(101, 0.5)])      # y = z = 0.5, along x
    u = pc.velocity_at(result, vertical)[:, 0]
    v = pc.velocity_at(result, horizontal)[:, 1]
    return s, u, v


def cavity(element, solver, reynolds, n, reference=None):
    reynolds, n = float(reynolds), int(n)
    stages, start, result, total = [], None, None, 0.0
    for re in [r for r in CONTINUATION if r <= reynolds] if reynolds in CONTINUATION else [reynolds]:
        mesh, kwargs, _ = pc.cavity(re, n)
        try:
            result, row = _solve(element, solver, mesh, kwargs, initial_velocity=start)
        except NavierStokesConvergenceError as exc:
            stages.append({"reynolds": re, "converged": False, "error": str(exc), "history": list(exc.history)})
            return {"reynolds": reynolds, "n": n, "converged": False, "stages": stages, "seconds": total,
                    "unknowns": 4*mesh.num_nodes if element == "p1" else None}
        total += row["seconds"]
        stages.append(dict(row, reynolds=re, converged=True))
        start = np.array(result.velocity)
    s, u, v = _profiles(result)
    net, up, down = pc.section_parts(result, 1, 0.5)
    out = {"reynolds": reynolds, "n": n, "converged": True, "stages": stages, "seconds": total,
           "unknowns": pc.unknowns(result), "u_min": float(u.min()), "u_min_at": float(s[np.argmin(u)]),
           "v_min": float(v.min()), "v_min_at": float(s[np.argmin(v)]), "v_max": float(v.max()),
           "v_max_at": float(s[np.argmax(v)]), "profile_s": s.tolist(), "profile_u": u.tolist(),
           "profile_v": v.tolist(), "midplane_net": net, "midplane_up": up, "midplane_down": down,
           "midplane_net_over_down": net/abs(down) if down else None}
    if reference:
        with open(reference) as handle:
            ref = json.loads(handle.readline())
        out["reference"] = {"element": ref.get("element"), "n": ref.get("n"), "reynolds": ref.get("reynolds"),
                            "sha": ref.get("git", {}).get("sha")}
        if "profile_u" in ref:
            out["sign_changes_u"] = pc.sign_changes(u, ref["profile_u"])
            out["sign_changes_v"] = pc.sign_changes(v, ref["profile_v"])
        else:
            out["reference"]["unusable"] = "the reference row has no profiles (it did not converge)"
    return out


def units(element, solver, case):
    if case == "M":
        mesh, kwargs, _ = pc.manufactured(8, 20.0)
    else:
        mesh, kwargs, _ = pc.cavity(100.0, 8)
    fields, rows = [], []
    for length, density, speed in ((1.0, 1.0, 1.0), (10.0, 1000.0, 0.5)):
        moved, scaled = pc.scaled(mesh, kwargs, length, density, speed)
        result, row = _solve(element, solver, moved, scaled)
        stress = density*speed**2
        entry = [result.velocity/speed, result.pressure/stress]
        if element == "p1":
            forces = p1.residual_forces(moved, result.velocity, result.pressure, **scaled)["forces"]
            entry.append(np.array([forces[t] for t in sorted(forces)])/(stress*length**2))
        fields.append(entry)
        rows.append(row)
    names = ("velocity", "pressure", "forces")
    diff = {names[k]: float(np.max(np.abs(a - b))/np.max(np.abs(b))) for k, (a, b) in enumerate(zip(*fields))}
    return {"case": case, "n": 8, "differences": diff, "runs": rows, "unknowns": rows[0]["unknowns"],
            "seconds": sum(r["seconds"] for r in rows)}


def balance(element, solver, case):
    if element != "p1":
        raise SystemExit("balance is the P1/P1 residual-force identity (S17): element p1 only")
    mesh, kwargs, _ = pc.st3(4) if case == "st3" else pc.duct(8)
    result, row = _solve(element, solver, mesh, kwargs)
    _, out = _p1_balance(mesh, kwargs, result)
    return dict(row, case=case, **out)


ROWS = {"orders": orders, "size": size, "duct": duct, "st3": st3, "cavity": cavity, "units": units,
        "balance": balance}


def main(argv):
    injection = None
    if argv[0] == "inject":
        injection, argv = argv[1], argv[2:]
        key, value = INJECTIONS[injection]
        p1.INJECT[key] = value
    name, element, solver, *rest = argv
    if element not in pc.ORDER or solver not in ("direct", "gmres"):
        raise SystemExit(__doc__)
    if injection and element != "p1":
        raise SystemExit("the injections are hooks of the P1/P1 element: element p1 only")
    start = time.perf_counter()
    try:
        row = ROWS[name](element, solver, *rest)
    except (ValueError, NavierStokesConvergenceError) as exc:          # a refusal or no convergence is an outcome
        row = {"error": f"{type(exc).__name__}: {exc}", "history": list(getattr(exc, "history", []))}
    row = {"row": name, "element": element, "solver": solver, "arguments": rest, "injection": injection, **row,
           "process_seconds": time.perf_counter() - start, "git": _git(),
           "openblas_coretype": os.environ.get("OPENBLAS_CORETYPE"),
           "peak_gib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20}
    print(json.dumps(row, default=float), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
