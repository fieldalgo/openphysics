# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered T0 pre-flight and heavy tier of the 3D phase-change engine (galerkin.phase_change3d).

Diagnostic runs that required CI never runs. Run from the repository root with one BLAS thread
(OPENBLAS_NUM_THREADS=1), one case per process (peak RSS is per process), for example

    python studies/phase_change3d_heavy.py t0                 # T0: H at 68,921 and 262,144 nodes, two steps each
    python studies/phase_change3d_heavy.py h 99               # H at 1e6 nodes, 10 steps (add --amg for H4's row)
    python studies/phase_change3d_heavy.py s 64 [--to-t1]     # S at n = 64 (S1-S4); --to-t1 is the registered departure
    python studies/phase_change3d_heavy.py s 32               # S at n = 32 (S1-S4)
    python studies/phase_change3d_heavy.py b 256              # B1-B4 at n_x = 256
    python studies/phase_change3d_heavy.py g4                 # G4: S at n = 32, first 8 steps, iterative and direct
    python studies/phase_change3d_heavy.py c2 64              # C2a-C2d at n = 64 (and the four-layer slab)
    python studies/phase_change3d_heavy.py r2 400             # R2 at 400 cells per half
    python studies/phase_change3d_heavy.py h3                 # H3 from the H records already in --out

Every Newton iteration prints one line (time index, iteration, normalized residual, linear iterations of the step,
elapsed seconds of the step, peak RSS). A step still running after STEP_LIMIT_S (2 h) is stopped and recorded as
"not finished" with its residual history, instead of waiting for the iteration cap. Each case appends one JSON line
to --out (default phase_change3d_heavy.jsonl in the working directory). The gates and their thresholds are on
docs/packages/galerkin/phase_change3d.md#validation; this script prints the measured values and the gate verdicts.
"""
import argparse
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
for sub in ("tests/galerkin", "tests/_support"):
    sys.path.insert(0, str(ROOT / sub))

import numpy as np  # noqa: E402

#: a step running longer than this is stopped and recorded as not finished (approval of the registration)
STEP_LIMIT_S = 2 * 3600.0


class NotFinished(RuntimeError):
    def __init__(self, info, history):
        super().__init__(f"step to time index {info['time_index']} not finished after {info['elapsed_s']:.0f} s")
        self.info, self.history = info, history


def peak_rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def cpu_model():
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


class Monitor:
    """One line per Newton iteration; the 2 h step limit."""

    def __init__(self, label):
        self.label, self.history, self.step = label, [], None
        self.iterations = []

    def __call__(self, info):
        if info["time_index"] != self.step:
            self.step, self.history = info["time_index"], []
        self.history.append(info["residual"])
        self.iterations.append((info["time_index"], info["iteration"], info["elapsed_s"], info["linear_iterations"]))
        print(f"[{self.label}] step {info['time_index']} it {info['iteration']} r {info['residual']:.3e} "
              f"linear {info['linear_iterations']} inexact {info['inexact_directions']} {info['elapsed_s']:.1f} s "
              f"rss {peak_rss_mb():.0f} MB", flush=True)
        if info["elapsed_s"] > STEP_LIMIT_S:
            raise NotFinished(info, list(self.history))


class Timers:
    """Wall time and calls of the residual (counted by its conduction sums), the Newton directions and the linear
    iterations, by wrapping the engine's functions in this process."""

    def __init__(self, regions):
        import galerkin._phase_change_regions as core
        import galerkin.phase_change3d as pc3
        from galerkin import _spd_solve
        self.residuals = 0
        self.direction_s = 0.0
        self.directions = 0
        self.linear_s = 0.0
        regions_count = regions
        original_edge = core.edge_conduction

        def edge(*a):
            self.residuals += 1.0 / regions_count
            return original_edge(*a)
        core.edge_conduction = edge
        original_call = pc3._Directions.__call__

        def call(obj, *a):
            t = time.perf_counter()
            try:
                return original_call(obj, *a)
            finally:
                self.direction_s += time.perf_counter() - t
                self.directions += 1
        pc3._Directions.__call__ = call
        for owner, name in ((_spd_solve, "_iterate"), (pc3, "_gmres_iterate")):
            original = getattr(owner, name)

            def timed(*a, _original=original, **k):
                t = time.perf_counter()
                try:
                    return _original(*a, **k)
                finally:
                    self.linear_s += time.perf_counter() - t
            setattr(owner, name, timed)


def h_case(n):
    """The H case: box_mesh(0.1, 0.1, 0.1, n, n, n), PCM below z = 0.05, steel-like above; x0 330 K, convection on
    z1, radiation on y1, flux on x1, a source in the inert region; Fo_h = 10 in the inert region."""
    from galerkin.mesh3d import box_mesh
    import phase_change3d_cases as cases
    mesh = box_mesh(0.1, 0.1, 0.1, n, n, n)
    centroid = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    mesh = cases.with_regions(mesh, (centroid > 0.05).astype(int), ["pcm", "steel"])
    pcm = cases.material(0.24, 1.8e6, 0.15, 1.9e6, 1.9e8, 300.0, 302.0)
    steel = {"thermal_conductivity": 15.0, "volumetric_heat_capacity": 3.6e6}
    h = 0.1 / n
    dt = 10.0 * h * h / (15.0 / 3.6e6)
    T0 = np.full(mesh.num_nodes, 295.0)
    wall = mesh.boundary["x0"]
    T0[wall] = 330.0
    return mesh, dict(regions={"pcm": pcm, "steel": steel}, time=dt * np.arange(11), initial_temperature=T0,
                      prescribed_temperature={int(i): 330.0 for i in wall},
                      heat_source_density={"pcm": 0.0, "steel": 1e5}, inward_heat_flux={"x1": 2000.0},
                      convection={"z1": (10.0, 295.0)}, radiation={"y1": (0.9, 295.0)}, stored_steps=[0, -1])


def run_h(n, steps, preconditioner):
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    t = time.perf_counter()
    mesh, kwargs = h_case(n)
    kwargs["time"] = kwargs["time"][:steps + 1]
    kwargs["stored_steps"] = [0, -1]
    setup_s = time.perf_counter() - t
    timers = Timers(2)
    monitor = Monitor(f"H n={n}")
    start = time.perf_counter()
    record = dict(case="H", n=n, nodes=mesh.num_nodes, steps=steps, preconditioner=preconditioner, cpu=cpu_model(),
                  mesh_s=setup_s)
    try:
        r = solve_phase_change_heat_3d(mesh, **kwargs, preconditioner=preconditioner, monitor=monitor)
        wall = time.perf_counter() - start
        record.update(status="finished", wall_s=wall, per_step_s=wall / steps,
                      newton=r.iteration_count.tolist(), linear=r.linear_iterations.tolist(),
                      inexact=r.inexact_directions.tolist(),
                      balance=float(np.max(np.abs(r.heat_imbalance) / r.heat_rate_magnitude)))
    except NotFinished as stop:
        record.update(status="not finished", step=stop.info["time_index"], history=stop.history,
                      wall_s=time.perf_counter() - start)
    newton_total = len(monitor.iterations)
    linear_total = sum(last for (_, _, _, last) in _last_per_step(monitor.iterations))
    record.update(peak_rss_mb=peak_rss_mb(), newton_iterations=newton_total, residual_calls=timers.residuals,
                  direction_s=timers.direction_s, linear_s=timers.linear_s, linear_iterations=linear_total,
                  per_newton_s=(time.perf_counter() - start) / max(newton_total, 1),
                  per_linear_iteration_s=timers.linear_s / max(linear_total, 1),
                  per_residual_s=(time.perf_counter() - start - timers.direction_s) / max(timers.residuals, 1))
    return record


def _last_per_step(rows):
    last = {}
    for row in rows:
        last[row[0]] = row
    return list(last.values())


def t0(args):
    """T0: two steps of H at 68,921 and 262,144 nodes, each in its own process; then the projections and the
    registered departure rules."""
    rows = []
    for n in (40, 63):
        out = subprocess.run([sys.executable, __file__, "h", str(n), "--steps", "2", "--out", args.out,
                              "--label", "T0"], check=False)
        if out.returncode:
            print(f"T0 at n={n} failed with code {out.returncode}")
            return
        rows.append([json.loads(line) for line in Path(args.out).read_text().splitlines()
                     if json.loads(line).get("label") == "T0" and json.loads(line)["n"] == n][-1])
    a, b = rows
    projection = {}
    for key in ("peak_rss_mb", "per_newton_s", "per_residual_s", "per_linear_iteration_s"):
        slope = np.log(b[key] / a[key]) / np.log(b["nodes"] / a["nodes"])
        projection[key] = dict(slope=float(slope), at_1e6=float(b[key] * (1e6 / b["nodes"]) ** slope),
                               at_s64=float(b[key] * (274625 / b["nodes"]) ** slope))
    newton_per_step = (a["newton_iterations"] / a["steps"] + b["newton_iterations"] / b["steps"]) / 2
    s64 = {f"{k} iterations per step": projection["per_newton_s"]["at_s64"] * 128 * k / 3600 for k in (5, 30)}
    s64["T0 mean iterations per step"] = projection["per_newton_s"]["at_s64"] * 128 * newton_per_step / 3600
    summary = dict(case="T0 projection", rows=rows, projection=projection, s64_hours=s64,
                   s64_departure=bool(max(s64.values()) > 24.0),
                   h_at_262144=bool(projection["peak_rss_mb"]["at_1e6"] > 12 * 1024))
    print(json.dumps(summary, indent=1))
    with open(args.out, "a") as f:
        f.write(json.dumps(summary) + "\n")


def gates_s(out, n):
    limits = {32: dict(e_V=2e-2, l2=1e-2, max=5e-2, rate=5e-2), 64: dict(e_V=1e-2, l2=5e-3, max=3e-2, rate=3e-2)}
    if n not in limits:
        return {}
    return {f"S{i + 1} {label}": dict(value=out[label][key], threshold=limits[n][key],
                                      verdict="met" if out[label][key] <= limits[n][key] else "registered, not met")
            for label in ("t1", "t2") if label in out
            for i, key in enumerate(("e_V", "l2", "max", "rate"))}


def run_s(n, to_t1):
    import phase_change3d_cases as cases
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    mesh, regions, common = cases.s_inputs(n)
    if to_t1:
        common["time"] = common["time"][:n + 1]
    stored = [0, n] + ([] if to_t1 else [2 * n])
    monitor = Monitor(f"S n={n}")
    start = time.perf_counter()
    record = dict(case="S", n=n, nodes=mesh.num_nodes, to_t1=to_t1, cpu=cpu_model())
    try:
        r = solve_phase_change_heat_3d(mesh, regions=regions, **common, stored_steps=stored, monitor=monitor)
    except NotFinished as stop:
        record.update(status="not finished", step=stop.info["time_index"], history=stop.history,
                      wall_s=time.perf_counter() - start, peak_rss_mb=peak_rss_mb())
        return record
    out = cases.s_measure(mesh, r, n)
    radii = front_radii(mesh, r, n, stored)
    record.update(status="finished", wall_s=time.perf_counter() - start, peak_rss_mb=peak_rss_mb(), values=out,
                  gates=gates_s(out, n), front_radii=radii, newton=r.iteration_count.tolist(),
                  linear=r.linear_iterations.tolist(), inexact=r.inexact_directions.tolist(),
                  balance=float(np.max(np.abs(r.heat_imbalance) / r.heat_rate_magnitude)))
    return record


def front_radii(mesh, r, n, stored):
    """S5: the radius where f = 1/2 along the three axes and the diagonal (P1 interpolation on the ray)."""
    out = {}
    pts = mesh.nodes[mesh.tets]
    inverse = np.linalg.inv(np.transpose(pts[:, 1:] - pts[:, :1], (0, 2, 1)))
    for k in stored[1:]:
        row = list(r.stored_time_index).index(k)
        f = r.liquid_fraction[row]
        rays = {"x": [1, 0, 0], "y": [0, 1, 0], "z": [0, 0, 1], "diagonal": [1, 1, 1]}
        found = {}
        for name, d in rays.items():
            d = np.array(d, float) / np.linalg.norm(d)
            values = [(s, _sample(mesh, pts, inverse, f, s * d)) for s in np.linspace(0.0, 0.999, 400)]
            for (s0, f0), (s1, f1) in zip(values, values[1:]):
                if f0 is not None and f1 is not None and (f0 - 0.5) * (f1 - 0.5) <= 0 and f0 != f1:
                    found[name] = float(s0 + (0.5 - f0) * (s1 - s0) / (f1 - f0))
                    break
        if found:
            found["spread_over_R"] = float(max(found.values()) - min(found.values()))
        out[str(k)] = found
    return out


def _sample(mesh, pts, inverse, f, point):
    lam = np.einsum("tij,tj->ti", inverse, point - pts[:, 0])
    bary = np.c_[1 - lam.sum(axis=1), lam]
    inside = np.all(bary >= -1e-12, axis=1)
    if not inside.any():
        return None
    t = np.flatnonzero(inside)[0]
    return float(bary[t] @ f[mesh.tets[t]])


def run_b(nx):
    import phase_change3d_cases as cases
    monitor = Monitor(f"B nx={nx}")
    start = time.perf_counter()
    record = dict(case="B", nx=nx, cpu=cpu_model())
    try:
        out = cases.b_run(nx, stored_steps=[0, -1], monitor=monitor)
    except NotFinished as stop:
        record.update(status="not finished", step=stop.info["time_index"], history=stop.history,
                      wall_s=time.perf_counter() - start, peak_rss_mb=peak_rss_mb())
        return record
    keys = ("amplitude", "e_s", "l2", "max", "wall", "plane_spread")
    values = {k: float(out[k]) for k in keys}
    gates = {name: dict(value=values[key], threshold=1e-2, verdict="met" if values[key] <= 1e-2 else
                        "registered, not met") for name, key in (("B1", "e_s"), ("B2", "l2"), ("B3", "wall"))}
    r = out["result"]
    record.update(status="finished", wall_s=time.perf_counter() - start, peak_rss_mb=peak_rss_mb(), values=values,
                  gates=gates if nx == 256 else {}, nodes=out["mesh"].num_nodes, newton=r.iteration_count.tolist(),
                  linear=r.linear_iterations.tolist(), inexact=r.inexact_directions.tolist(),
                  balance=float(np.max(np.abs(r.heat_imbalance) / r.heat_rate_magnitude)))
    return record


def run_g4():
    import phase_change3d_cases as cases
    from galerkin import _spd_solve
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    mesh, regions, common = cases.s_inputs(32)
    common["time"] = common["time"][:9]
    out = {}
    for label, limit in (("iterative", _spd_solve.ITERATIVE_ABOVE), ("direct", 10 ** 9)):
        _spd_solve.ITERATIVE_ABOVE = limit
        start = time.perf_counter()
        out[label] = solve_phase_change_heat_3d(mesh, regions=regions, **common, monitor=Monitor(f"G4 {label}"))
        out[label + "_s"] = time.perf_counter() - start
    it, d = out["iterative"], out["direct"]
    value = cases.rel(it.temperature, d.temperature)
    within = bool(np.all(np.abs(it.iteration_count - d.iteration_count) <= 0.1 * d.iteration_count + 1))
    met = value <= 1e-9 and within and int(it.inexact_directions.sum()) == 0
    return dict(case="G4", rel_T=value, newton_iterative=it.iteration_count.tolist(),
                newton_direct=d.iteration_count.tolist(), linear=it.linear_iterations.tolist(),
                inexact=int(it.inexact_directions.sum()), verdict="met" if met else "registered, not met",
                wall_iterative_s=out["iterative_s"], wall_direct_s=out["direct_s"], peak_rss_mb=peak_rss_mb())


def run_c2(n):
    import phase_change3d_cases as cases
    out = cases.c2_runs(n)
    record = dict(case="C2", n=n, l2=out["l2"], frozen=out["frozen"], z_spread=out["z_spread"])
    if n == 64:
        coarse = cases.c2_runs(16)
        four = cases.c2_runs(n, layers=4)
        half = cases.c2_runs(32)
        record.update(l2_16=coarse["l2"], four_layer=dict(l2=four["l2"], frozen=four["frozen"],
                                                          z_spread=four["z_spread"]),
                      gates={"C2a": dict(value=out["l2"], threshold=1e-2),
                             "C2b": dict(value=out["l2"] / coarse["l2"], threshold=0.5),
                             "C2c": dict(value=out["frozen"], threshold=3e-2)})
        # C2d: the 2D self-change between 32 and 64 at the coarse nodes
        nodes = {(round(x, 12), round(y, 12)): i for i, (x, y) in enumerate(out["nodes2"])}
        j = [nodes[(round(x, 12), round(y, 12))] for x, y in half["nodes2"]]
        record["self_change_32_64"] = float(np.max(np.abs(out["T2"][j] - half["T2"])) / 25.0)
        for gate in record["gates"].values():
            gate["verdict"] = "met" if gate["value"] <= gate["threshold"] else "registered, not met"
    return record


def run_r2(cells):
    import phase_change3d_cases as cases
    out = cases.contact_run(cells, 2 * cells)
    keys = ("e_s", "Tc", "l2", "max", "interface_spread")
    values = {k: float(out[k]) for k in keys}
    limits = dict(e_s=1e-2, Tc=1e-2, l2=5e-3, max=2e-2)
    gates = {k: dict(value=values[k], threshold=v, verdict="met" if values[k] <= v else "registered, not met")
             for k, v in limits.items()} if cells == 400 else {}
    return dict(case="R2", cells=cells, values=values, gates=gates, peak_rss_mb=peak_rss_mb())


def h3(args):
    """H3: the log-log slope of peak RSS from 68,921 to 1e6 nodes, from the H records in --out."""
    rows = [json.loads(line) for line in Path(args.out).read_text().splitlines()]
    rss = {r["nodes"]: r["peak_rss_mb"] for r in rows if r.get("case") == "H" and r.get("label") != "T0"
           and r.get("status") == "finished"}
    if 68921 not in rss or max(rss) < 262144:
        print(f"H3: needs the H runs at 68,921 and the largest size; have {sorted(rss)}")
        return
    top = max(rss)
    slope = float(np.log(rss[top] / rss[68921]) / np.log(top / 68921))
    record = dict(case="H3", nodes=[68921, top], slope=slope, threshold=1.15,
                  verdict="met" if slope <= 1.15 else "registered, not met")
    print(json.dumps(record))
    with open(args.out, "a") as f:
        f.write(json.dumps(record) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=["t0", "h", "h3", "s", "b", "g4", "c2", "r2"])
    parser.add_argument("size", nargs="?", type=int)
    parser.add_argument("--steps", type=int, default=10)
    parser.add_argument("--amg", action="store_true")
    parser.add_argument("--to-t1", action="store_true")
    parser.add_argument("--label", default="")
    parser.add_argument("--out", default="phase_change3d_heavy.jsonl")
    args = parser.parse_args()
    if os.environ.get("OPENBLAS_NUM_THREADS") != "1":
        print("warning: set OPENBLAS_NUM_THREADS=1 (the registered runs use one thread)", flush=True)
    if args.case == "t0":
        return t0(args)
    if args.case == "h3":
        return h3(args)
    if args.case == "h":
        record = run_h(args.size, args.steps, "amg" if args.amg else "diagonal")
    elif args.case == "s":
        record = run_s(args.size, args.to_t1)
    elif args.case == "b":
        record = run_b(args.size)
    elif args.case == "g4":
        record = run_g4()
    elif args.case == "c2":
        record = run_c2(args.size)
    else:
        record = run_r2(args.size)
    record["label"] = args.label
    if record.get("case") == "H" and args.size == 99 and record.get("status") == "finished":
        record["gates"] = {"H1": dict(value_mb=record["peak_rss_mb"], threshold_mb=8 * 1024,
                                      verdict="met" if record["peak_rss_mb"] <= 8 * 1024 else "registered, not met"),
                           "H2": dict(value_s=record["per_step_s"], threshold_s=1800.0,
                                      verdict="met" if record["per_step_s"] <= 1800.0 else "registered, not met")}
    print(json.dumps(record), flush=True)
    with open(args.out, "a") as f:
        f.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
