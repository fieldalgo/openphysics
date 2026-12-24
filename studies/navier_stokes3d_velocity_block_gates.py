# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heavy rows of the velocity_block="two_level" registration (docs/packages/galerkin/navier_stokes3d.md,
Velocity block): VB1 at the finest n, VB2, VB3, VB4 and VB11, and VB2 for VB7 on the second BLAS kernel. Each call runs one case in one
process and prints one JSON line. It asserts nothing; the docs page holds the verdicts.

    python studies/navier_stokes3d_velocity_block_gates.py solve <case> <n> <block>
        block: vcycle (today's default), two_level, exact (the two-level path with F^-1 by sparse LU: VB3's
        reference), no_coarse (two_level with the coarse correction removed: VB11)
        case: m (rho = 20), b (rho = 10), duct (2 x 1 x 1, (2n, n, n), mu = 0.02), cavity (lid, Re 100)
    python studies/navier_stokes3d_velocity_block_gates.py inertia <n> <block> <re> [direct]
        the duct with its inflow scaled to the Reynolds number re (re = 50 is the duct above); block vcycle or
        two_level, or direct for the sparse LU solve
    python studies/navier_stokes3d_velocity_block_gates.py transient <n> <block> <re> <dt> <steps>
        the duct from rest with the inflow of Reynolds number re from the first step on, <steps> BDF2 steps of dt
    python studies/navier_stokes3d_velocity_block_gates.py contrast <n> <block> <contrast> <schur>
        Stokes flow (rho = 0) of the manufactured field on the two-region cube, mu = 1 for x < 1/2 and <contrast>
        beyond; schur lsc or pressure_mass
    python studies/navier_stokes3d_velocity_block_gates.py agreement <case> <n>
        VB1 at a ladder's finest n: two_level against the single V-cycle and the direct solve (one process, the
        direct solve last; about 10 GiB at n = 16)
    python studies/navier_stokes3d_velocity_block_gates.py memory <n> <block>
        VB4: the manufactured case, peak RSS, wall time, the velocity block's setup time and stored size, and the
        size of flexible GMRES' two bases (V and Z, restart 50)

The measure is the G2 measure: the mean GMRES iterations per linear solve of the full nonlinear solve, with the
Stokes start excluded.
"""
import json
import resource
import sys
import time

import numpy as np
from scipy.sparse.linalg import splu

sys.path.insert(0, "tests/galerkin")
sys.path.insert(0, "tests/_support")

import test_navier_stokes3d as t  # noqa: E402
from galerkin import _navier_stokes3d_krylov as kr  # noqa: E402
from galerkin import navier_stokes3d as ns3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.navier_stokes import NavierStokesConvergenceError  # noqa: E402
from galerkin.navier_stokes3d import solve_navier_stokes_3d  # noqa: E402

SETUP = {"seconds": 0.0, "count": 0, "mib": 0.0}
ORIGINAL = kr.Krylov._p_multigrid


def _instrument(block):
    """Wrap the two-level builder to time it and size its operators; swap it for an LU (exact) when asked."""
    original = kr.Krylov._p_multigrid

    def timed(self, full):
        start = time.perf_counter()
        if block == "exact":
            lu = splu(full.tocsc(), permc_spec="COLAMD")
            apply = lu.solve
            SETUP["mib"] = max(SETUP["mib"], (lu.L.nnz + lu.U.nnz)*12/2**20)
        else:
            apply = original(self, full)
        SETUP["seconds"] += time.perf_counter() - start
        SETUP["count"] += 1
        return apply

    kr.Krylov._p_multigrid = timed
    if block == "no_coarse":
        kr.INJECT["coarse"] = False


def _run(case, n, block):
    kwargs = {"solver": "gmres"} if block == "vcycle" else {"solver": "gmres", "velocity_block": "two_level"}
    if block == "direct":
        kwargs = {}
    elif block != "vcycle":
        _instrument(block)
    if case == "m":
        return t.solve_m(n, 20.0, **kwargs)[0]
    if case == "b":
        return t.solve_b(n, 10.0, **kwargs)[0]
    if case == "duct":
        mesh = t.cases.split_locked(box_mesh(2.0, 1.0, 1.0, 2*n, n, n), ("x0", "y0", "y1", "z0", "z1"))
        walls = {"x0": t._inflow, **{w: (0.0, 0.0, 0.0) for w in ("y0", "y1", "z0", "z1")}}
        return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.02, prescribed_velocity=walls,
                                      **kwargs)
    mesh = t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), t.ALL_FACES)
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls,
                                  **kwargs)


def _duct_walls(re):
    scale = re/50.0
    return {"x0": lambda x: scale*t._inflow(x), **{w: (0.0, 0.0, 0.0) for w in ("y0", "y1", "z0", "z1")}}


def _duct_mesh(n):
    return t.cases.split_locked(box_mesh(2.0, 1.0, 1.0, 2*n, n, n), ("x0", "y0", "y1", "z0", "z1"))


def _block_kwargs(block):
    return {"direct": {}, "vcycle": {"solver": "gmres"},
            "two_level": {"solver": "gmres", "velocity_block": "two_level"}}[block]


def _failure(exc):
    return {"error": type(exc).__name__, "message": str(exc)[:400]}


def inertia(n, block, re):
    """The duct at Reynolds number re (peak inflow re/50 m/s, mu = 0.02, rho = 1): the mean count or the error."""
    mesh = _duct_mesh(n)
    row = {"row": "inertia", "n": n, "block": block, "re": re, "cell_reynolds": re/n}
    start = time.perf_counter()
    try:
        result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.02,
                                        prescribed_velocity=_duct_walls(re), **_block_kwargs(block))
    except NavierStokesConvergenceError as exc:
        row.update(_failure(exc), seconds=time.perf_counter() - start)
        return row
    counts = list(ns3d.LAST["gmres_iterations"]) if block != "direct" else []
    row.update(seconds=time.perf_counter() - start, unknowns=3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
               mean_iterations=float(np.mean(counts)) if counts else None, iterations=counts,
               start_iterations=ns3d.LAST.get("gmres_start_iterations") if block != "direct" else None,
               nonlinear_steps=result.iteration_count)
    return row


def transient(n, block, re, dt, steps):
    """The duct from rest, inflow of Reynolds number re from the first step, BDF2 with dt: counts or the error."""
    from galerkin import transient_navier_stokes3d as tns
    walls = _duct_walls(re)
    walls = {tag: (lambda f: (lambda x, _t: f(x)))(v) if callable(v) else v for tag, v in walls.items()}
    row = {"row": "transient", "n": n, "block": block, "re": re, "dt": dt, "steps": steps}
    start = time.perf_counter()
    try:
        result = tns.solve_transient_navier_stokes_3d(
            _duct_mesh(n), mass_density=1.0, dynamic_viscosity=0.02, time=np.arange(steps + 1)*dt,
            initial_velocity=lambda x: np.zeros((len(x), 3)), prescribed_velocity=walls, **_block_kwargs(block))
    except tns.TransientNavierStokes3DConvergenceError as exc:
        row.update(_failure(exc), time_index=exc.time_index, seconds=time.perf_counter() - start,
                   iterations=list(tns.LAST.get("gmres_iterations", [])))
        return row
    counts = list(tns.LAST["gmres_iterations"]) if block != "direct" else []
    row.update(seconds=time.perf_counter() - start, mean_iterations=float(np.mean(counts)) if counts else None,
               iterations=counts, newton_solves=result.iteration_count)
    return row


def contrast(n, block, ratio, schur):
    """Stokes flow (rho = 0) of the manufactured field u = w/mu on the two-region cube, mu = 1 | ratio."""
    velocity, _, _, force, traction_z1, *_ = t.cases.manufactured(lambda x: np.where(x[:, 0] > 0.5, ratio, 1.0))
    kwargs = _block_kwargs(block)
    if block != "direct":
        kwargs["schur_complement"] = schur
    row = {"row": "contrast", "n": n, "block": block, "contrast": ratio, "schur": schur}
    start = time.perf_counter()
    try:
        result = solve_navier_stokes_3d(t.cases._two_regions(n), mass_density=0.0,
                                        dynamic_viscosity={"a": 1.0, "b": ratio},
                                        prescribed_velocity={tag: velocity for tag in t.cases.MANUFACTURED_WALLS},
                                        traction={"z1": traction_z1}, body_force_density=force, **kwargs)
    except NavierStokesConvergenceError as exc:
        row.update(_failure(exc), seconds=time.perf_counter() - start)
        return row
    row.update(seconds=time.perf_counter() - start, start_iterations=ns3d.LAST.get("gmres_start_iterations"),
               iterations=list(ns3d.LAST.get("gmres_iterations", [])), nonlinear_steps=result.iteration_count)
    return row


def solve(case, n, block):
    start = time.perf_counter()
    result = _run(case, n, block)
    counts = list(ns3d.LAST["gmres_iterations"])
    return {"row": "solve", "case": case, "n": n, "block": block, "seconds": time.perf_counter() - start,
            "unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
            "mean_iterations": float(np.mean(counts)) if counts else 0.0, "iterations": counts,
            "start_iterations": ns3d.LAST.get("gmres_start_iterations"), "nonlinear_steps": result.iteration_count,
            "block_setup_seconds": SETUP["seconds"], "block_builds": SETUP["count"]}


def memory(n, block):
    row = solve("m", n, block)
    unknowns = row["unknowns"]
    row["row"] = "memory"
    # flexible GMRES keeps V (restart + 1 vectors) and Z (restart vectors); SciPy's GMRES of the V-cycle keeps V
    vectors = 2*kr.RESTART + 1 if block != "vcycle" else kr.RESTART + 1
    row["krylov_bases_mib"] = vectors*unknowns*8/2**20
    return row


def _rel(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))/np.max(np.abs(np.asarray(b))))


def agreement(case, n):
    """VB1 at a ladder's finest n: two_level against the single V-cycle and against the direct solve."""
    two = _run(case, n, "two_level")
    residual = two.newton_residuals[-1]
    kr.Krylov._p_multigrid = ORIGINAL
    vcycle = _run(case, n, "vcycle")
    direct = _run(case, n, "direct")
    return {"row": "agreement", "case": case, "n": n, "final_residual": residual,
            "velocity_vcycle": _rel(two.velocity, vcycle.velocity), "pressure_vcycle": _rel(two.pressure, vcycle.pressure),
            "velocity_direct": _rel(two.velocity, direct.velocity), "pressure_direct": _rel(two.pressure, direct.pressure)}


if __name__ == "__main__":
    task, *rest = sys.argv[1:]
    if task == "solve":
        row = solve(rest[0], int(rest[1]), rest[2])
    elif task == "inertia":
        row = inertia(int(rest[0]), rest[1], float(rest[2]))
    elif task == "transient":
        row = transient(int(rest[0]), rest[1], float(rest[2]), float(rest[3]), int(rest[4]))
    elif task == "contrast":
        row = contrast(int(rest[0]), rest[1], float(rest[2]), rest[3])
    elif task == "agreement":
        row = agreement(rest[0], int(rest[1]))
    else:
        row = memory(int(rest[0]), rest[1])
    row["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    print(json.dumps(row), flush=True)
