# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered 3D phase-field fracture runs that are too long for CI (docs/packages/galerkin/phase_field_fracture3d.md).

Each case appends one JSON line to --out with the command, the date, the versions, the wall time and its numbers;
it asserts nothing (the gates and their verdicts are on the docs page). Run from the repository root, one thread:

    OPENBLAS_NUM_THREADS=1 python studies/phase_field_fracture3d_gates.py t4 --out runs.jsonl
    ... t4 [--model AT2] [--seed initial] [--steps 60]
                                            the opening bar of amendment 4 at c = l/4 (Gc_eff, T4); --seed
                                            prescribed is the registered case, which measures no growth
    ... t5mesh                              the penny-crack mesh of amendment 2 (B3), built and counted
    ... cost [--cells 20 32 44] [--split none] [--solver auto]
                                            one load step below cracking of a unit cube on a uniform Kuhn mesh
                                            (48k, 197k, 511k tetrahedra): time, iterations, solver, memory
"""
import argparse
import json
import platform
import resource
import sys
import time
import warnings

import numpy as np
import scipy

sys.path[:0] = ["tests/galerkin", "tests/_support"]

from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.phase_field_fracture3d import (PhaseFieldConvergenceError, PhaseFieldStrengthWarning,  # noqa: E402
                                             solve_phase_field_fracture_3d)
from phase_field3d_meshes import E, GC, NU  # noqa: E402

#: amendment 2, B3: the penny-crack mesh is run only at or below this many tetrahedra
T5_TETS = 50_000


def _solve(mesh, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PhaseFieldStrengthWarning)
        return solve_phase_field_fracture_3d(mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC,
                                             **kw)


def t4(args):
    """Amendment 4 (post hoc): a bar 2 l x l/2 x 10 l on c = l/4 (Kuhn), the bottom held, the top pulled along z.
    --seed "initial": initial_damage --seed-value (0.9) on the node layer z = 5 l, a section that breaks under the
    load (Gc_eff = the last fracture energy / (cross-section Gc)); --seed "prescribed": the registered case, d = 1
    held on the layers z = 5 l and 5 l + c, which leaves nothing to grow (its fracture energy is that of the held
    row at every load)."""
    ell = 1e-3
    c = ell / 4
    mesh = box_mesh(args.width * ell, args.width * ell / 4, 10 * ell, int(4 * args.width), int(args.width), 40)
    z = mesh.nodes[:, 2]
    seed = np.flatnonzero(np.isclose(z, 5 * ell, atol=1e-9 * c) | np.isclose(z, 5 * ell + c, atol=1e-9 * c))
    ec = np.sqrt(3 * GC / (8 * E * ell)) if args.model == "AT1" else np.sqrt(GC / (3 * E * ell))
    held = {("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0, ("z1", 0): 0.0, ("z1", 1): 0.0,
            ("z1", 2): 3 * ec * 10 * ell}
    kw = {}
    if args.seed == "initial":
        start = np.zeros(len(mesh.nodes))
        start[seed[np.isclose(z[seed], 5 * ell, atol=1e-9 * c)]] = args.seed_value
        kw["initial_damage"] = start
    else:
        kw["prescribed_damage"] = {int(n): 1.0 for n in seed}
    r = _solve(mesh, length_scale=ell, model=args.model, prescribed_displacement=held,
               load_factors=list(np.linspace(0, 1, args.steps + 1)[1:]), staggered_iteration_limit=20000, **kw)
    area = args.width * ell * args.width * ell / 4
    reaction = np.array([h[mesh.boundary["z1"], 2].sum() for h in r.reaction_force_history])
    excess = r.fracture_energy / (area * GC) - 1
    return dict(seed=args.seed, model=args.model, tets=mesh.num_tets, linear_solver=r.linear_solver,
                excess=float(excess[-1]), excess_first=float(excess[0]), excess_range=float(np.ptp(excess)),
                peak_reaction=float(np.abs(reaction).max()),
                last_reaction_ratio=float(abs(reaction[-1]) / np.abs(reaction).max()),
                peak_step=int(np.argmax(np.abs(reaction))), largest_step_iterations=int(r.staggered_iterations.max()),
                max_damage_off_seed=float(np.delete(r.damage, seed).max()))


def _graded(fine_lo, fine_hi, h, lo, hi, coarse):
    """Coordinates on [lo, hi]: spacing h on [fine_lo, fine_hi], growing by 1.5 up to `coarse` outside."""
    inner = list(np.arange(fine_lo, fine_hi + h / 2, h))
    left, x, s = [], fine_lo, h
    while x - lo > 1e-12:
        s = min(1.5 * s, coarse)
        x = max(lo, x - s)
        left.append(x)
    right, x, s = [], fine_hi, h
    while hi - x > 1e-12:
        s = min(1.5 * s, coarse)
        x = min(hi, x + s)
        right.append(x)
    return np.array(left[::-1] + inner + right)


def t5_mesh(a=1.0, ratio=0.1):
    """The penny-crack 1/8 model of amendment 2 (B3) on a structured (r, theta, z) grid: spacing l/4 in r on
    [a - l/2, a + 3 l] and in z on [0, 2 l], the angular spacing at r = a + 3 l kept to 0.35 l so the longest edge
    of a Kuhn tetrahedron there is at most l/2, coarser outside; a cylinder of radius 6 a and height 6 a."""
    ell = ratio * a
    rs = _graded(a - ell / 2, a + 3 * ell, ell / 4, 0.0, 6 * a, a)
    zs = _graded(0.0, 2 * ell, ell / 4, 0.0, 6 * a, a)
    n_theta = int(np.ceil((a + 3 * ell) * (np.pi / 2) / (0.35 * ell)))
    # every (r, theta, z) cell is six Kuhn tetrahedra (the cells at the axis collapse; counted as built)
    cells = (len(rs) - 1) * n_theta * (len(zs) - 1)
    return dict(ell=ell, radial_nodes=len(rs), axial_nodes=len(zs), angular_cells=n_theta, tets=6 * cells)


def t5mesh(args):
    out = t5_mesh()
    out["limit"] = T5_TETS
    out["run"] = out["tets"] <= T5_TETS
    return out


def cost(args):
    out = []
    for n in args.cells:
        ell = 2.5 * np.sqrt(3) / n
        mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
        held = {("z0", 0): 0.0, ("z0", 1): 0.0, ("z0", 2): 0.0, ("z1", 2): 1e-4}
        start = time.perf_counter()
        try:
            r = _solve(mesh, length_scale=ell, split=args.split, prescribed_displacement=held, load_factors=[1.0],
                       staggered_iteration_limit=args.limit, linear_solver=args.solver)
            iterations, solver, stopped = int(r.staggered_iterations[-1]), r.linear_solver, False
            linear = int(r.linear_iterations[-1])
        except PhaseFieldConvergenceError:
            iterations, solver, stopped, linear = args.limit, None, True, None
        wall = time.perf_counter() - start
        out.append(dict(cells=n, requested_solver=args.solver, tets=mesh.num_tets, nodes=len(mesh.nodes), wall_s=wall,
                        staggered_iterations=iterations,
                        per_iteration_s=wall / iterations, linear_solver=solver, linear_iterations=linear,
                        stopped_at_limit=stopped, peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=["t4", "t5mesh", "cost"])
    parser.add_argument("--out", required=True)
    parser.add_argument("--model", default="AT2")
    parser.add_argument("--steps", type=int, default=60)
    parser.add_argument("--seed", choices=["initial", "prescribed"], default="initial")
    parser.add_argument("--seed-value", type=float, default=0.9)
    parser.add_argument("--width", type=float, default=2.0, help="bar width in l (the depth is a quarter of it)")
    parser.add_argument("--cells", type=int, nargs="+", default=[20, 32, 44])
    parser.add_argument("--solver", default="auto")
    parser.add_argument("--split", default="none")
    parser.add_argument("--limit", type=int, default=2000)
    args = parser.parse_args()
    start = time.time()
    numbers = {"t4": t4, "t5mesh": t5mesh, "cost": cost}[args.case](args)
    record = dict(case=args.case, command=" ".join(sys.argv), date=time.strftime("%Y-%m-%d", time.gmtime()),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  wall_time_s=round(time.time() - start, 1), numbers=numbers)
    with open(args.out, "a", encoding="utf-8") as f:
        f.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
