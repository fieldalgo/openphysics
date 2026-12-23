# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered phase-field fracture runs that are too long for CI (docs/packages/galerkin/phase_field_fracture2d.md).

Each case appends one JSON line to --out with the command, the date, the versions, the wall time and its numbers;
it asserts nothing (the gates and their verdicts are on the docs page). Run from the repository root, one thread:

    OPENBLAS_NUM_THREADS=1 python studies/phase_field_fracture2d_gates.py g2 --out runs.jsonl
    ... g2b [--cells 4 8 16] [--residual-stiffness 1e-6]   the opening crack (G2b)
    ... g3 [--ell 0.025] [--steps 80] [--model AT2] [--first-parts 1] [--last-step N]   surfing (G3, G7)
    ... g4 [--ell-over-a 0.05] [--model AT1] [--split none]   Griffith load against the J-integral (G4, G7)
    ... g6 [--steps 2000] [--stop-step N]   single-edge-notched shear (G6), in chunks of 50 load factors
    ... scale [--cells 112 158 224] [--model AT2] [--split none] [--displacement 1e-4] [--limit 2000] [--profile]
        one load step of the edge-cracked plate on a uniform mesh of 4 n^2 triangles (n = --cells), time and
        staggered iterations; --limit stops a growing crack at that many iterations (the error is caught)
"""
import argparse
import cProfile
import io
import pstats
import warnings
import json
import platform
import sys
import time

import numpy as np
import scipy

sys.path[:0] = ["tests/galerkin", "tests/_support"]

import phase_field_cases as cases  # noqa: E402
import test_phase_field_fracture2d as fast  # noqa: E402


def _toughness(model, cells=4):
    return 1 + cases.g2b_run(model, cells)["excess"]


def g2(args):
    out = {}
    for model in ("AT2", "AT1"):
        runs = {k: fast._strip_run(model, k) for k in (4, 8, 16, 32, 64)}
        h = np.array([1 / k for k in runs])
        excess = np.abs([runs[k][2] for k in runs])
        p, log_a = np.polyfit(np.log(h), np.log(excess), 1)
        out[model] = dict(max_error={k: v[0] for k, v in runs.items()}, l2={k: v[1] for k, v in runs.items()},
                          excess={k: v[2] for k, v in runs.items()}, exponent=p, coefficient=float(np.exp(log_a)))
    return out


def g2b(args):
    return {model: {k: cases.g2b_run(model, k, residual_stiffness=args.residual_stiffness) for k in args.cells}
            for model in ("AT2", "AT1")}


def g3(args):
    tough = _toughness(args.model)
    mesh, c, crack = cases.surfing_case(args.ell, args.steps, args.model)
    boundary = np.unique(np.concatenate([mesh.boundary[t] for t in ("left", "right", "bottom", "top")]))
    k_one = np.sqrt(cases.E_PRIME * cases.GC * tough)
    path = cases.Path(mesh, args.ell, {int(n): 1.0 for n in crack}, model=args.model)
    dt = 2 / args.steps

    def field(t, scale=1.0):
        u = cases.williams_mode_one(mesh.nodes[boundary], np.array([1.0 + t, c / 2]), k_one) * scale
        return {(int(n), comp): float(u[i, comp]) for i, n in enumerate(boundary) for comp in (0, 1)}

    rows = []
    last = args.last_step or args.steps
    for k in range(1, last + 1):
        parts = args.first_parts if k == 1 else 1
        for j in range(1, parts + 1):
            entry = path.step(field(k * dt, j / parts))
        damaged = entry["damage"] >= 0.95
        rows.append(dict(t=k * dt, tip=cases.crack_tip_x(mesh, entry["damage"], (0.0, c), scale=args.ell),
                         fracture=entry["fracture"], elastic=entry["elastic"], work=entry["work"],
                         balance=path.balance(entry), iterations=entry["iterations"],
                         off_line=float(np.abs(mesh.nodes[damaged, 1] - c / 2).max())))
    times = np.array([r["t"] for r in rows])
    window = times >= 0.5
    result = dict(toughness=tough, nodes=len(mesh.nodes), triangles=len(mesh.triangles), steps=rows)
    if window.sum() >= 2:
        tips, fracture = np.array([r["tip"] for r in rows]), np.array([r["fracture"] for r in rows])
        result.update(speed=float(np.polyfit(times[window], tips[window], 1)[0]),
                      release_over_toughness=float(np.polyfit(tips[window], fracture[window], 1)[0] / (cases.GC * tough)),
                      off_line_over_l=max(r["off_line"] for r in rows) / args.ell,
                      balance_max=max(r["balance"] for r in rows),
                      balance_max_window=max(r["balance"] for r, w in zip(rows, window) if w))
    return result


def g4(args):
    ell = args.ell_over_a * cases.PLATE_A
    tough = _toughness(args.model)
    u_c, j = cases.griffith_displacement(ell, tough)
    probes = []
    factor, balance = cases.initiation(ell, args.model, args.split, u_c, probes=probes)
    return dict(toughness=tough, griffith_displacement=u_c, j_at_1e_4=j, initiation_factor=factor,
                balance_max=float(balance.max()), probes=probes,
                largest_iterations=max(p[1] for p in probes))


def g6(args):
    log = []

    def every(k, entry, mesh):
        if k % 10 == 0:
            log.append(dict(step=k, ux=entry["ux"], force=entry["force"], iterations=entry["iterations"],
                            balance=entry["balance"], elastic=entry["elastic"], fracture=entry["fracture"]))
        if args.stop_step and k >= args.stop_step:
            raise StopIteration

    try:
        mesh, c, damage, loads, forces, _ = cases.run_sens(0.015 * cases.MM, steps=args.steps, every=every)
    except StopIteration:
        return dict(partial=True, stopped_at=args.stop_step, curve=log)
    angle, exit_x, xs, ys = cases.sens_path(mesh, damage)
    k = int(np.argmax(np.abs(forces)))
    return dict(partial=False, peak_force=float(forces[k]), peak_displacement=float(loads[k]), angle=angle,
                exit_x=exit_x, path_x=xs.tolist(), path_y=ys.tolist(), curve=log)


def scale(args):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError, solve_phase_field_fracture_2d
    from phase_field_meshes import E, GC, NU, nodes_on, tensor_mesh

    out = []
    for n in args.cells:
        mesh = tensor_mesh(np.linspace(0, 1, n + 1), np.linspace(-1, 1, 2 * n + 1))
        ell = 2.5 * np.hypot(1 / n, 1 / n)
        held = {int(k): 1.0 for k in nodes_on(mesh, 1, 0.0, hi=0.3, scale=ell)}
        profile = cProfile.Profile() if args.profile else None
        start, stopped = time.perf_counter(), False
        if profile:
            profile.enable()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                r = solve_phase_field_fracture_2d(
                    mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                    length_scale=ell, prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0,
                                                               ("top", 1): args.displacement},
                    load_factors=[1.0], model=args.model, split=args.split, prescribed_damage=held,
                    staggered_iteration_limit=args.limit, **cases.GATE_SCHEME)
                iterations = int(r.staggered_iterations[-1])
            except PhaseFieldConvergenceError:
                stopped, iterations = True, args.limit
        if profile:
            profile.disable()
        wall = time.perf_counter() - start
        entry = dict(triangles=len(mesh.triangles), nodes=len(mesh.nodes), ell=ell, wall_s=wall,
                     staggered_iterations=iterations, per_iteration_s=wall / iterations, stopped_at_limit=stopped)
        if profile:
            text = io.StringIO()
            pstats.Stats(profile, stream=text).sort_stats("cumulative").print_stats(30)
            entry["profile_cumulative"] = text.getvalue()
        out.append(entry)
    return out


def _dcb_mesh(h, ell, a0, coarse):
    from phase_field_meshes import graded, tensor_mesh
    xs = graded(0.0, 20 * h, 0.0, 14 * h, ell / 4, coarse)          # fine along the held crack and the growth
    ys = graded(-h, h, -2 * ell, 2 * ell, ell / 4, coarse)
    return tensor_mesh(xs, ys)


def dcb(args):
    """Amendment 2 (G13): a double cantilever beam opened at x = 0, held at x = L; the monotonic path M and the cycle
    C (to delta_1, held twice, unloaded to 0, reloaded, on to delta_2). Records what G13a-d compare; asserts
    nothing."""
    from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
    from phase_field_meshes import E, GC, NU
    h = 1e-3
    ell = h / args.dcb_ell_ratio
    a0 = 5 * h
    mesh = _dcb_mesh(h, ell, a0, args.dcb_coarse * ell)
    p = mesh.nodes
    mid = np.isclose(p[:, 1], 0.0, atol=1e-9 * h)
    # a held band symmetric about the crack plane (node lines at -l/4, 0 and l/4: two broken rows), so the loading
    # and the crack stay symmetric (one row on one side let the damage turn into the upper arm)
    row = mid | np.isclose(np.abs(p[:, 1]), ell / 4, atol=1e-9 * h)
    crack = np.flatnonzero(row & (p[:, 0] <= a0 * (1 + 1e-12)))
    left = np.isclose(p[:, 0], 0.0, atol=1e-9 * h)
    upper, lower = np.flatnonzero(left & (p[:, 1] > ell / 2)), np.flatnonzero(left & (p[:, 1] < -ell / 2))
    right = np.flatnonzero(np.isclose(p[:, 0], 20 * h, atol=1e-9 * h))
    prescribed = {(int(n), 1): 0.5 for n in upper}
    prescribed.update({(int(n), 1): -0.5 for n in lower})
    prescribed.update({(int(n), c): 0.0 for n in right for c in (0, 1)})
    e_prime = E / (1 - NU ** 2)
    gc_eff = 1.14 * GC
    d0 = 4 * a0 ** 2 * np.sqrt(gc_eff / (3 * e_prime * h ** 3))
    # amendment 2b: the onset with the root rotation, a0 + 0.67 h in beam theory (the plain form is below the onset)
    d1 = 1.25 * d0 * ((a0 + 0.67 * h) / a0) ** 2
    d2 = args.dcb_end * d1
    up = list(np.arange(1, 21) * d1 / 20)
    beyond = list(d1 + np.arange(1, int(round((d2 - d1) / (d1 / 20))) + 1) * d1 / 20)
    paths = {"M": up + beyond,
             "C": up + [d1, d1] + list(d1 * (1 - np.arange(1, 11) / 10)) + up + beyond}
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              model="AT2", split="none", residual_stiffness=1e-6, damage_tolerance=1e-12, energy_tolerance=1e-12,
              prescribed_displacement=prescribed, prescribed_damage={int(n): 1.0 for n in crack},
              staggered_iteration_limit=20000)
    out = dict(triangles=len(mesh.triangles), nodes=len(p), ell=ell, delta_0=d0, delta_1=d1, delta_2=d2,
               a0=a0, held_nodes=len(crack))
    on = np.flatnonzero(mid)                                      # the tip on the crack plane
    for name, factors in paths.items():
        start = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = solve_phase_field_fracture_2d(mesh, load_factors=[float(f) for f in factors], **kw)
        tips = []
        for d in r.damage_history:
            hit = on[d[on] >= 0.9]
            tips.append(float(p[hit, 0].max()) if len(hit) else None)
        out[name] = dict(load_factors=[float(f) for f in factors], wall_s=time.perf_counter() - start,
                         reaction=[float(x[upper, 1].sum()) for x in r.reaction_force_per_depth_history],
                         tip=tips, iterations=r.staggered_iterations.tolist(),
                         warnings=[f"{type(w.message).__name__}: {w.message}" for w in caught],
                         damage_change=[float(np.abs(r.damage_history[k] - r.damage_history[k - 1]).max())
                                        if k else None for k in range(len(factors))])
        np.save(args.out.replace(".jsonl", f"_dcb_{name}_damage.npy"), r.damage_history)
    return out


def g13(args):
    """Amendment 2b (G13): surfing along a strip (G3's reduced case) on the monotonic path M and on the cycle C
    (held, unloaded to 0 and reloaded at t* = 1, then on). Records what G13a-d compare; asserts nothing.
    --g13-tolerances runs C only up to the reload at each damage tolerance (the table if G13a is not met)."""
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    ell, steps, model = args.ell, 30, args.model
    tough = _toughness(model)
    mesh, c, crack = cases.surfing_case(ell, steps, model)
    boundary = np.unique(np.concatenate([mesh.boundary[t] for t in ("left", "right", "bottom", "top")]))
    k_c = np.sqrt(cases.E_PRIME * cases.GC * tough)
    times = list(np.linspace(0, 2, steps + 1)[1:])
    k_star = int(np.argmin(np.abs(np.array(times) - 1.0)))
    plan = {"M": [(t, 1.0) for t in times],
            "C": [(t, 1.0) for t in times[:k_star + 1]] + [(times[k_star], f) for f in (1.0, 1.0, 0.5, 0.0, 0.5, 1.0)]
            + [(t, 1.0) for t in times[k_star + 1:]]}
    tolerances = args.g13_tolerances or [1e-12]
    out = dict(triangles=len(mesh.triangles), ell=ell, cell=c, toughness=tough, t_star=times[k_star],
               k_star=k_star, runs={})
    for dtol in tolerances:
        for name, path_plan in plan.items():
            if args.g13_tolerances and name == "M":
                continue
            if args.g13_tolerances:
                path_plan = path_plan[:k_star + 1 + 6]
            start = time.perf_counter()
            path = cases.Path(mesh, ell, {int(n): 1.0 for n in crack}, model=model, damage_tolerance=dtol,
                              energy_tolerance=1e-12, staggered_scheme="over-relaxed")
            rows = []
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                for t, factor in path_plan:
                    u = cases.williams_mode_one(mesh.nodes[boundary], np.array([1.0 + t, c / 2]), factor * k_c)
                    before = path.damage.copy()
                    prescribed = {(int(n), comp): float(u[i, comp]) for i, n in enumerate(boundary)
                                  for comp in (0, 1)}
                    used, rounding = dtol, False
                    while True:
                        try:
                            entry = path.step(prescribed)
                            break
                        except PhaseFieldConvergenceError as exc:
                            # the stopping rule caught at the rounding floor: retry at ten times the tolerance,
                            # and record the step as a rounding stop (amendment 2b's table)
                            if "staggered iterations" not in str(exc) or used >= 1e-8:
                                raise
                            used, rounding = used * 10, True
                            path.kw["damage_tolerance"] = used
                    path.kw["damage_tolerance"] = dtol
                    rows.append(dict(t=float(t), s=float(factor), fracture=entry["fracture"],
                                     damage_tolerance_used=used, rounding_stop=rounding,
                                     tip=float(cases.crack_tip_x(mesh, entry["damage"], (0.0, c), scale=ell)),
                                     reaction=float(np.abs(entry["force"][boundary]).sum()),
                                     damage_change=float(np.abs(entry["damage"] - before).max()),
                                     iterations=entry["iterations"]))
            np.save(args.out.replace(".jsonl", f"_g13_{name}_{dtol:g}_damage.npy"),
                    np.array([h["damage"] for h in path.history]))
            out["runs"][f"{name} {dtol:g}"] = dict(rows=rows, wall_s=time.perf_counter() - start,
                                                   warnings=[f"{type(w.message).__name__}: {w.message}"[:300]
                                                             for w in caught])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=["g2", "g2b", "g3", "g4", "g6", "scale", "dcb", "g13"])
    parser.add_argument("--g13-tolerances", type=float, nargs="+", default=None,
                        help="g13: run C up to the reload at each damage tolerance")
    parser.add_argument("--dcb-ell-ratio", type=float, default=20.0, help="dcb: h / l")
    parser.add_argument("--dcb-coarse", type=float, default=4.0, help="dcb: the coarse cell in l")
    parser.add_argument("--dcb-end", type=float, default=1.4, help="dcb: delta_2 / delta_1")
    parser.add_argument("--out", required=True)
    parser.add_argument("--cells", type=int, nargs="+", default=None)
    parser.add_argument("--residual-stiffness", type=float, default=1e-6)
    parser.add_argument("--ell", type=float, default=0.025)
    parser.add_argument("--steps", type=int, default=None)
    parser.add_argument("--model", default="AT2")
    parser.add_argument("--split", default="none")
    parser.add_argument("--first-parts", type=int, default=1)
    parser.add_argument("--last-step", type=int, default=None)
    parser.add_argument("--ell-over-a", type=float, default=0.05)
    parser.add_argument("--stop-step", type=int, default=None)
    parser.add_argument("--displacement", type=float, default=1e-4)
    parser.add_argument("--limit", type=int, default=2000)
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    if args.cells is None:
        args.cells = [112, 158, 224] if args.case == "scale" else [4, 8, 16]
    if args.steps is None:
        args.steps = 2000 if args.case == "g6" else 80
    start = time.time()
    numbers = {"g2": g2, "g2b": g2b, "g3": g3, "g4": g4, "g6": g6, "scale": scale, "dcb": dcb, "g13": g13}[args.case](args)
    record = dict(case=args.case, command=" ".join(sys.argv), date=time.strftime("%Y-%m-%d", time.gmtime()),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  wall_time_s=round(time.time() - start, 1), numbers=numbers)
    with open(args.out, "a", encoding="utf-8") as f:
        f.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
