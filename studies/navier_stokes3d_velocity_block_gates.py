# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heavy rows of the velocity_block="two_level" registration (docs/packages/galerkin/navier_stokes3d.md,
Velocity block): VB1 at the finest n, VB2, VB3, VB4 and VB11, and VB2 for VB7 on the second BLAS kernel. Each call runs one case in one
process and prints one JSON line. It asserts nothing; the docs page holds the verdicts.

    python studies/navier_stokes3d_velocity_block_gates.py solve <case> <n> <block>
        block: vcycle (today's default), two_level, exact (the two-level path with F^-1 by sparse LU: VB3's
        reference), no_coarse (two_level with the coarse correction removed: VB11)
        case: m (rho = 20), b (rho = 10), duct (2 x 1 x 1, (2n, n, n), mu = 0.02), cavity (lid, Re 100)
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

import test_navier_stokes3d as t  # noqa: E402
from galerkin import _navier_stokes3d_krylov as kr  # noqa: E402
from galerkin import navier_stokes3d as ns3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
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
    elif task == "agreement":
        row = agreement(rest[0], int(rest[1]))
    else:
        row = memory(int(rest[0]), rest[1])
    row["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    print(json.dumps(row), flush=True)
