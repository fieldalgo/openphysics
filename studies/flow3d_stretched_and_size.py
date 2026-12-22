# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two measurements for the 3D Stokes and Navier-Stokes iterative solvers. They are not criteria, and they change
no limit.

- stretch: the plane Poiseuille flow (exact for P2-P1 and for Navier-Stokes) in the box 2 x 1 x 1/a with (8, 8, 8)
  cells, so the y/z cell aspect ratio is a = 1, 4, 16, 64. No-slip on y, slip on z, closed-form tractions on x, mu =
  0.05, G = 1, so Re = rho u_max H / mu = 50 at rho = 1. Two solvers are run:
  `solve_navier_stokes_3d(solver="gmres")` (LSC, rho = 1) and `solve_stokes_3d(solver="minres-amg")`. The script
  reports the iterations, the velocity and pressure max errors against the exact flow (relative to the peak velocity
  and to the pressure drop), the wall time and the peak memory. A solver that stops (its iteration cap) is recorded
  with its own error message. For the Navier-Stokes rows the Stokes start is the measure, because the exact flow
  needs no further step.
- size: `solve_stokes_3d(solver="minres-amg")` on channel C of docs/packages/galerkin/stokes3d.md (3 x 1 x 0.5,
  (3n, n, n/2) cells, no-slip on y, slip on z, mu = 0.5, G = 2). The script reports the unknowns, the iterations,
  the errors, the wall time and the peak memory. Above the refusal limit of 1,071,949 unknowns, the limit is
  raised inside this process only, to measure; the product limit is unchanged.

    python studies/flow3d_stretched_and_size.py stretch <gmres|minres-amg> <a>
    python studies/flow3d_stretched_and_size.py size <n>

Each call prints one JSON line. Run one call per process, so that the peak memory is the row's own.
"""
import json
import resource
import sys
import time

import numpy as np

from galerkin.mesh3d import box_mesh


def poiseuille(length, mu, g):
    """prescribed_velocity and traction of the plane Poiseuille flow u = g/(2 mu) y (1 - y), p = g (length - x)."""
    def traction(sign):
        def t(x):
            p = g*(length - x[:, 0])
            shear = g*(1 - 2*x[:, 1])/2                       # mu du/dy
            return np.column_stack([p, -shear, 0*p]) if sign < 0 else np.column_stack([-p, shear, 0*p])
        return t
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return dict(dynamic_viscosity=mu, prescribed_velocity=walls, traction={"x0": traction(-1), "x1": traction(+1)})


def errors(result, length, mu, g):
    nodes = result.mesh.nodes
    exact = g/(2*mu)*nodes[:, 1]*(1 - nodes[:, 1])
    peak = g/(8*mu)
    velocity = np.max(np.abs(np.asarray(result.velocity) - np.column_stack([exact, 0*exact, 0*exact])))/peak
    pressure = np.max(np.abs(np.asarray(result.pressure) - g*(length - result.mesh.linear_mesh.nodes[:, 0])))/(g*length)
    return float(velocity), float(pressure)


def stretch(solver, aspect):
    mu, g = 0.05, 1.0
    mesh = box_mesh(2.0, 1.0, 1.0/aspect, 8, 8, 8)
    kwargs = poiseuille(2.0, mu, g)
    start = time.perf_counter()
    if solver == "gmres":
        from galerkin import navier_stokes3d as ns3d
        result = ns3d.solve_navier_stokes_3d(mesh, mass_density=1.0, solver="gmres", **kwargs)
        counts = list(ns3d.LAST["gmres_iterations"])
        extra = {"start_iterations": ns3d.LAST.get("gmres_start_iterations"), "gmres_iterations": counts,
                 "nonlinear_steps": result.iteration_count}
    else:
        from galerkin import _stokes3d_iterative as it
        from galerkin.stokes3d import solve_stokes_3d
        result = solve_stokes_3d(mesh, solver="minres-amg", **kwargs)
        extra = {"minres_iterations": it.LAST.get("iterations"), "true_residual": it.LAST.get("residual")}
    velocity, pressure = errors(result, 2.0, mu, g)
    return {"row": "stretch", "solver": solver, "aspect": aspect, "seconds": time.perf_counter() - start,
            "velocity_error": velocity, "pressure_error": pressure, **extra}


def size(n):
    from galerkin import _stokes3d_iterative as it
    from galerkin import stokes3d
    mu, g = 0.5, 2.0
    mesh = box_mesh(3.0, 1.0, 0.5, 3*n, n, n//2)
    unknowns = 3*(6*n + 1)*(2*n + 1)*(n + 1) + (3*n + 1)*(n + 1)*(n//2 + 1)
    stokes3d.MAX_AMG_UNKNOWNS = max(stokes3d.MAX_AMG_UNKNOWNS, unknowns)      # this process only, to measure
    start = time.perf_counter()
    result = stokes3d.solve_stokes_3d(mesh, solver="minres-amg", **poiseuille(3.0, mu, g))
    velocity, pressure = errors(result, 3.0, mu, g)
    return {"row": "size", "n": n, "unknowns": unknowns, "seconds": time.perf_counter() - start,
            "minres_iterations": it.LAST.get("iterations"), "true_residual": it.LAST.get("residual"),
            "velocity_error": velocity, "pressure_error": pressure}


if __name__ == "__main__":
    task, *rest = sys.argv[1:]
    try:
        row = stretch(rest[0], int(rest[1])) if task == "stretch" else size(int(rest[0]))
    except Exception as exc:                                          # the solver's own stop, recorded as is
        row = {"row": task, "args": rest, "stopped": f"{type(exc).__name__}: {exc}"}
    row["peak_gib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20
    print(json.dumps(row), flush=True)
