# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Generate the stored Clawpack values of the four-quadrant Riemann problem (Lax and Liu 1998, configuration 3)
for tests/galerkin/test_compressible_flow_clawpack.py (gate X1).

Run in its own environment, never by the tests (requirements.txt here; Clawpack builds from its sdist and needs
gfortran):

    python -I generate_lax_liu3.py [cells per side, a multiple of 400, default 1200]

PyClaw ClawSolver2D with the HLLE Riemann solver of clawpack.riemann (euler_hlle_2D), no transverse corrections
(as PyClaw's own HLLE quadrants example), the default minmod limiter, desired CFL 0.4, extrapolation boundaries,
gamma = 1.4, on [0, 1]^2 to t = 0.3. The quadrant states, (rho, u, v, p), with the interfaces at x = y = 0.5:
upper right (1.5, 0, 0, 1.5), upper left (0.5323, 1.206, 0, 0.3), lower left (0.138, 1.206, 1.206, 0.029),
lower right (0.5323, 0, 1.206, 0.3), at the precision of PyClaw's quadrants example. The density is stored as the
averages of blocks of cells on a 400 x 400 grid (3 x 3 blocks for 1200 cells per side), float32, with the run's
record.
"""
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RHO_MID, SPEED = 0.532258064516129, 1.206045378311055
STATES = {"upper_right": (1.5, 0.0, 0.0, 1.5), "upper_left": (RHO_MID, SPEED, 0.0, 0.3),
          "lower_left": (0.137992831541219, SPEED, SPEED, 0.029032258064516), "lower_right": (RHO_MID, 0.0, SPEED, 0.3)}
END_TIME, GAMMA, STORED = 0.3, 1.4, 400


def main(cells=1200):
    block = cells // STORED
    if block * STORED != cells:
        raise ValueError(f"cells per side must be a multiple of {STORED}")
    import clawpack
    from clawpack import pyclaw, riemann
    from clawpack.riemann.euler_4wave_2D_constants import density, energy, num_eqn, x_momentum, y_momentum
    solver = pyclaw.ClawSolver2D(riemann.euler_hlle_2D)
    solver.transverse_waves = 0
    solver.cfl_desired, solver.cfl_max = 0.4, 0.5
    solver.all_bcs = pyclaw.BC.extrap
    domain = pyclaw.Domain([0.0, 0.0], [1.0, 1.0], [cells, cells])
    solution = pyclaw.Solution(num_eqn, domain)
    solution.problem_data["gamma"] = GAMMA
    x, y = domain.grid.p_centers
    right, top = x >= 0.5, y >= 0.5
    masks = {"upper_right": right & top, "upper_left": ~right & top, "lower_left": ~right & ~top,
             "lower_right": right & ~top}
    rho, u, v, p = (sum(STATES[k][q] * masks[k] for k in STATES) for q in range(4))
    solution.q[density] = rho
    solution.q[x_momentum], solution.q[y_momentum] = rho * u, rho * v
    solution.q[energy] = 0.5 * rho * (u * u + v * v) + p / (GAMMA - 1.0)
    claw = pyclaw.Controller()
    claw.tfinal, claw.num_output_times, claw.keep_copy, claw.output_format = END_TIME, 1, True, None
    claw.solution, claw.solver = solution, solver
    start = time.perf_counter()
    claw.run()
    seconds = time.perf_counter() - start
    final = claw.frames[-1].q[density]                     # (cells, cells), index [i, j] = (x_i, y_j)
    coarse = final.reshape(STORED, block, STORED, block).mean(axis=(1, 3))
    np.savez_compressed(HERE / "lax_liu3_density.npz", density=coarse.astype(np.float32))
    record = {"tool": "clawpack", "version": clawpack.__version__, "solver": "pyclaw.ClawSolver2D(euler_hlle_2D)",
              "transverse_waves": 0, "limiter": "minmod (default)", "cfl_desired": 0.4, "boundaries": "extrap",
              "cells_per_side": cells, "block_average": block, "stored_grid": list(coarse.shape),
              "layout": "density[i, j] at x = (i + 1/2)/n, y = (j + 1/2)/n of the stored grid",
              "end_time": END_TIME, "gamma": GAMMA, "states": STATES, "steps": int(solver.status["numsteps"]),
              "seconds": round(seconds, 1), "python": platform.python_version(), "numpy": np.__version__,
              "platform": platform.platform(), "min_density": float(final.min()),
              "max_density": float(final.max())}
    (HERE / "lax_liu3_record.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1200)
