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


def _t5_grid(a, ratio, outer):
    """The (r, theta, z) coordinates of the penny-crack 1/8 model: spacing l/4 in r on [a - l/2, a + 3 l] and in z
    on [0, 2 l], growing by 1.5 up to a outside; the angular spacing at r = a + 3 l kept to 0.35 l so the longest
    edge of a Kuhn tetrahedron there is at most l/2; a cylinder of radius and height `outer` a."""
    ell = ratio * a
    rs = _graded(a - ell / 2, a + 3 * ell, ell / 4, 0.0, outer * a, a)
    zs = _graded(0.0, 2 * ell, ell / 4, 0.0, outer * a, a)
    n_theta = int(np.ceil((a + 3 * ell) * (np.pi / 2) / (0.35 * ell)))
    return ell, rs, np.linspace(0.0, np.pi / 2, n_theta + 1), zs


def t5_mesh(a=1.0, ratio=0.1, outer=6.0):
    """Counts of the structured grid before the axis is collapsed: every (r, theta, z) cell is six Kuhn tetrahedra."""
    ell, rs, thetas, zs = _t5_grid(a, ratio, outer)
    cells = (len(rs) - 1) * (len(thetas) - 1) * (len(zs) - 1)
    return dict(ell=ell, radial_nodes=len(rs), axial_nodes=len(zs), angular_cells=len(thetas) - 1, tets=6 * cells)


def t5_build(a=1e-3, ratio=0.2, outer=2.0):
    """The penny-crack 1/8 model as a Mesh3D: the Kuhn grid mapped to (r cos theta, r sin theta, z), the nodes on
    the axis merged per z and the tetrahedra left with a repeated node or no volume dropped. Boundary node sets x0
    (theta = pi/2), y0 (theta = 0), z0, z1, outer. Returns (mesh, l, the radius of each node)."""
    from galerkin.mesh3d import Mesh3D, tag_faces_by_node_sets
    ell, rs, thetas, zs = _t5_grid(a, ratio, outer)
    nr, nt, nz = len(rs), len(thetas), len(zs)
    base = box_mesh(float(nr - 1), float(nt - 1), float(nz - 1), nr - 1, nt - 1, nz - 1)
    i, j, k = np.rint(base.nodes).astype(int).T
    keep = (i > 0) | (j == 0)                                   # one node per z on the axis
    new = np.full(len(i), -1)
    new[keep] = np.arange(int(keep.sum()))
    on_axis = {int(kk): int(new[n]) for n, kk in zip(np.flatnonzero((i == 0) & (j == 0)), k[(i == 0) & (j == 0)])}
    rep = np.where(i == 0, [on_axis.get(int(kk), -1) for kk in k], new)
    tets = rep[np.asarray(base.tets)]
    i, j, k = i[keep], j[keep], k[keep]
    r = rs[i]
    nodes = np.column_stack([r * np.cos(thetas[j]), r * np.sin(thetas[j]), zs[k]])
    s = np.sort(tets, axis=1)
    tets = tets[(np.diff(s, axis=1) > 0).all(axis=1)]
    q = nodes[tets]
    vol = np.abs(np.einsum("ti,ti->t", np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), q[:, 3] - q[:, 0])) / 6
    tets = tets[vol > 1e-9 * vol.max()]
    sets = {"x0": np.flatnonzero((j == nt - 1) | (i == 0)), "y0": np.flatnonzero((j == 0) | (i == 0)),
            "z0": np.flatnonzero(k == 0), "z1": np.flatnonzero(k == nz - 1), "outer": np.flatnonzero(i == nr - 1)}
    mesh = Mesh3D(nodes, tets, sets)
    mesh.tagged_faces = tag_faces_by_node_sets(mesh, sets)
    return mesh, ell, r


def _t5_mapped(mesh, r, a, a_new, outer):
    """The same mesh with its radii mapped [0, a] -> [0, a_new] and [a, outer a] -> [a_new, outer a] (nodes only)."""
    from galerkin.mesh3d import Mesh3D
    big = outer * a
    r_new = np.where(r <= a, r * a_new / a, a_new + (r - a) * (big - a_new) / (big - a))
    scale = np.divide(r_new, r, out=np.ones_like(r), where=r > 0)
    nodes = mesh.nodes.copy()
    nodes[:, :2] *= scale[:, None]
    out = Mesh3D(nodes, mesh.tets, mesh.boundary)
    out.tagged_faces = mesh.tagged_faces
    return out


def _t5_supports(mesh, r, a, top):
    """Symmetry on x = 0 and y = 0; uz = 0 on z = 0 outside the disc r <= a, the disc free; top uz = top."""
    held = {}
    for n in mesh.boundary["x0"]:
        held[(int(n), 0)] = 0.0
    for n in mesh.boundary["y0"]:
        held[(int(n), 1)] = 0.0
    disc = np.intersect1d(mesh.boundary["z0"], np.flatnonzero(r <= a * (1 + 1e-9)))
    for n in np.setdiff1d(mesh.boundary["z0"], disc):
        held[(int(n), 2)] = 0.0
    for n in mesh.boundary["z1"]:
        held[(int(n), 2)] = top
    return held, disc


#: amendments 5 and 6 (post hoc): AT1, l/a = 0.2, a cylinder of radius and height 2 a (4 a with --outer 4); Gc_eff
#: from T4 amendment 4 (AT1)
T5 = dict(a=1e-3, ratio=0.2, outer=2.0, gc_eff=1.116)


def t5ref(args):
    """Amendment 5 reference: G from the compliance difference of the sharp crack (disc free, no damage) on the
    same mesh mapped to a (1 +- 0.02) at a top displacement U0; sigma_c where G = Gc_eff; against Sneddon."""
    from galerkin.elasticity3d import solve_elasticity_3d
    a, outer = T5["a"], T5["outer"]
    mesh, ell, r = t5_build(a, T5["ratio"], outer)
    u0 = 1e-7
    out = {}
    for tag, a_new in (("minus", 0.98 * a), ("zero", a), ("plus", 1.02 * a)):
        m = mesh if tag == "zero" else _t5_mapped(mesh, r, a, a_new, outer)
        held, _ = _t5_supports(m, np.hypot(m.nodes[:, 0], m.nodes[:, 1]), a_new, u0)
        res = solve_elasticity_3d(m, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held)
        top = float(np.asarray(res.reaction_force)[m.boundary["z1"], 2].sum())
        out[tag] = dict(a=a_new, top_reaction=top, energy=0.5 * top * u0)
    quarter = lambda x: np.pi * x ** 2 / 4
    # the model is 1/8 of the body and holds a quarter of the crack: the body's energy is 8 U and its crack area
    # pi a^2 = 4 quarter(a), so G = -8 dU / (4 d quarter) = -2 dU / d quarter
    g = -2 * (out["plus"]["energy"] - out["minus"]["energy"]) / (quarter(1.02 * a) - quarter(0.98 * a))
    gc_eff = T5["gc_eff"] * GC
    u_c = u0 * np.sqrt(gc_eff / g)
    per_m = out["zero"]["top_reaction"] / quarter(outer * a) / u0          # nominal stress per top displacement
    sigma_c = per_m * u_c
    sneddon = float(np.sqrt(np.pi * E * gc_eff / (4 * a * (1 - NU ** 2))))
    return dict(tets=mesh.num_tets, nodes=len(mesh.nodes), ell=ell, gc_eff_over_gc=T5["gc_eff"], u0=u0,
                energy_release_rate_at_u0=g, u_c=u_c, sigma_c=sigma_c, sneddon=sneddon,
                ratio_to_sneddon=sigma_c / sneddon, within_3_percent=bool(abs(sigma_c / sneddon - 1) <= 0.03),
                nominal_stress_per_m=per_m, solves=out)


class _ProbeTimeout(Exception):
    """A probe past its wall-clock limit (amendment 6: 12 hours)."""


#: amendment 6: the wall-clock limit of one probe, counted from its first start (kept beside its checkpoint)
PROBE_LIMIT_S = 12 * 3600


class _Checkpoint:
    """The engine's private staggered hook: saves the iterate every `every` iterations to an .npz (atomically) and
    resumes a restarted probe from it; stops the probe (_ProbeTimeout) past `limit_s` seconds since its first start,
    which is kept in `path`.start, with the last damage change and damage."""

    def __init__(self, path, every, limit_s=PROBE_LIMIT_S):
        import os
        self.path, self.every, self.limit_s = path, every, limit_s
        if not os.path.exists(path + ".start"):
            with open(path + ".start", "w") as fh:
                fh.write(repr(time.time()))
        self.started = float(open(path + ".start").read())
        self.last_d, self.change, self.iteration_count = None, None, None

    def start(self, step):
        import os
        if os.path.exists(self.path):
            z = np.load(self.path)
            print(f"resuming from {self.path} at iteration {int(z['iteration'])}", flush=True)
            return int(z["iteration"]), z["displacement"], z["damage"]
        return None

    def iteration(self, step, it, u, d):
        if self.last_d is not None:
            self.change = float(np.abs(d - self.last_d).max())
        self.last_d, self.iteration_count = d.copy(), it
        if time.time() - self.started > self.limit_s:
            raise _ProbeTimeout(f"not decided within {self.limit_s / 3600:g} hours (iteration {it})")
        if it % self.every == 0:
            import os
            tmp = self.path + ".tmp.npz"
            np.savez(tmp, iteration=it, displacement=u, damage=d)
            os.replace(tmp, self.path)
            print(f"iteration {it}: saved, max d {float(d.max()):.4f}, {time.strftime('%H:%M:%S')}", flush=True)


def _t5_probe(factor, ref, limit, checkpoint=None, every=50):
    import galerkin.phase_field_fracture3d as pf3
    a, outer = T5["a"], T5["outer"]
    mesh, ell, r = t5_build(a, T5["ratio"], outer)
    top = factor * ref["sigma_c"] / ref["nominal_stress_per_m"]
    held, disc = _t5_supports(mesh, r, a, top)
    hook = _Checkpoint(checkpoint, every) if checkpoint else None
    pf3._staggered_hook = hook
    start = time.perf_counter()
    undecided = None
    try:
        res = _solve(mesh, length_scale=ell, model="AT1", prescribed_displacement=held, load_factors=[1.0],
                     prescribed_damage={int(n): 1.0 for n in disc}, staggered_iteration_limit=limit)
        stopped = None
    except PhaseFieldConvergenceError as exc:
        res, stopped = None, str(exc)
    except _ProbeTimeout as exc:
        res, stopped = None, str(exc)
        on = np.isclose(mesh.nodes[:, 2], 0.0)
        undecided = dict(last_damage_change=hook.change, iterations=hook.iteration_count,
                         front_radius=float(r[on & (hook.last_d >= 0.95)].max()), onset=None)
    finally:
        pf3._staggered_hook = None
    out = dict(factor=factor, top_displacement=top, wall_s=time.perf_counter() - start, stopped=stopped,
               peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, tets=mesh.num_tets,
               free_unknowns=int(3 * len(mesh.nodes) - len(held)))
    if undecided is not None:
        out.update(undecided)
    if res is not None:
        on = np.isclose(mesh.nodes[:, 2], 0.0)
        out.update(linear_solver=res.linear_solver, staggered_iterations=int(res.staggered_iterations[-1]),
                   front_radius=float(r[on & (res.damage >= 0.95)].max()),
                   sigma=float(res.reaction_force_history[-1][mesh.boundary["z1"], 2].sum())
                   / (np.pi * (outer * a) ** 2 / 4),
                   max_damage_off_disc=float(np.delete(res.damage, disc).max()))
        out["onset"] = bool(out["front_radius"] > a + 2 * ell)
    return out


def t5time(args):
    """A short timing run of the 0.9 probe: --limit staggered iterations, then it stops at the limit."""
    return _t5_probe(0.9, json.loads(open(args.reference).readline())["numbers"], args.limit)


def t5probes(args):
    """The probes of amendment 5 in order (0.9, then 1.1, then 1.0 only if needed), each resumable from its
    checkpoint; a finished probe is kept in --state and not run again."""
    import os
    ref = json.loads(open(args.reference).readline())["numbers"]
    done = json.loads(open(args.state).read()) if os.path.exists(args.state) else {}

    def probe(f):
        key = f"{f:g}"
        if key not in done:
            done[key] = _t5_probe(f, ref, 20000, checkpoint=f"{args.state}.{key}.npz", every=args.every)
            with open(args.state, "w") as fh:
                json.dump(done, fh)
        return done[key]

    low, high = probe(0.9), probe(1.1)
    # an undecided probe (onset None: the 12-hour limit) is not "no onset" (amendment 6)
    if low.get("onset") is False and high.get("onset") is True:
        verdict = "met: no onset at 0.9 sigma_c, onset at 1.1 sigma_c (within 10 %); 1.0 not run"
    else:
        probe(1.0)
        verdict = "1.0 run: see the probes"
    return dict(reference=ref, probes=done, verdict=verdict)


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
    parser.add_argument("case", choices=["t4", "t5mesh", "cost", "t5ref", "t5time", "t5probes"])
    parser.add_argument("--reference", help="t5time, t5probes: the file whose first line t5ref wrote")
    parser.add_argument("--state", help="t5probes: the JSON file of finished probes (checkpoints beside it)")
    parser.add_argument("--every", type=int, default=50, help="t5probes: staggered iterations between checkpoints")
    parser.add_argument("--outer", type=float, default=2.0,
                        help="t5ref, t5time, t5probes: body radius and height in a (2 amendment 5, 4 amendment 6)")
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
    T5["outer"] = args.outer
    start = time.time()
    numbers = {"t4": t4, "t5mesh": t5mesh, "cost": cost, "t5ref": t5ref, "t5time": t5time,
               "t5probes": t5probes}[args.case](args)
    record = dict(case=args.case, command=" ".join(sys.argv), date=time.strftime("%Y-%m-%d", time.gmtime()),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  wall_time_s=round(time.time() - start, 1), numbers=numbers)
    with open(args.out, "a", encoding="utf-8") as f:
        f.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
