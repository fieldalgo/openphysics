# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 8:1 differentially heated cavity study of the transient buoyant flow registration (T9-T12, T4 on its runs),
outside CI. It runs only with OPENPHYSICS_BUOYANT_TRANSIENT_GATES=1:

    OPENPHYSICS_BUOYANT_TRANSIENT_GATES=1 python tests/galerkin/transient_buoyant_study.py PHASE --out DIRECTORY

PHASE is one of
    spinup             graded 24 x 96 from rest: (A) at dt = 0.1 until stationary (cap t = 3000; stopped and reported
                       if after t = 1500 the theta_1 amplitude drifts by more than 1 % per 100 time units), then
                       (B) from that state at dt = tau_ref/100 for at least 10 periods, until stationary (cap 20
                       periods). The spin-up is a start value, not a judged run (deviation 1 from amendment 1,
                       which spun up at tau_ref/100 from rest: (A) takes about a third of the steps)
    level --n N        graded N x 4N (uniform with --uniform) from the previous level's state at dt = tau_ref/200,
                       until stationary (cap 20 periods), then 3 measured periods; the previous level is the spin-up
                       for N = 24, else the next coarser level run (24 -> 32 -> 48)
    dt --per-period M  graded 24 x 96 from the spin-up state at dt = tau_ref/M (T10; M = 50, 100, 200)
    timing             one time step on each mesh (graded 24 x 96 and 32 x 128, uniform 48 x 192)
    report             the measured rows of every finished run
with --max-steps K to stop after K steps (a check that the phase works). Every run writes a restart file at least
every 30 minutes of wall time (an .npz with the last two levels, the step index, the time and the series so far,
written to a temporary name and renamed) and resumes from the newest one on start.

Case (Christon, Gresho and Sutton 2002, Int. J. Numer. Meth. Fluids 40, 953-980; benchmark values of Xin and
Le Quere, their Table III No. 31): W = 1, H = 8, no slip on every wall, T = 1 at x = 0 and 0 at x = W
(theta = T - 1/2), insulated top and bottom, g = (0, -1e3), beta = 1e-3, rho = rho_c = 1, mu = (Pr/Ra)^(1/2),
k = (Ra Pr)^(-1/2), Pr = 0.71, Ra = 3.4e5. Meshes: rectangle_mesh(1, 8, n, 4n) with the nodes graded by
x = (W/2)(1 + tanh(gamma (2 xi - 1)) / tanh gamma), gamma = 1.5, and the same over H in y (amendment 1); the corner
triangles split (buoyant_flow_cases.split_fluid_corners). The data and the mesh are centro-symmetric.

Measurement (amendment 1, item 2): each extremum's time and value from the parabola through the extreme sample and
its two neighbours; each crossing of the time mean from the cubic through the four samples around it. The period is
the mean spacing of the upward crossings of theta_1 through its mean over 3 periods; time averages are trapezoid
sums over exactly those periods; amplitudes are max - min over them. Stationary: three consecutive periods whose
lengths agree within 1e-5 and amplitudes within 1e-4 (relative).
"""
import argparse
import dataclasses
import json
import os
from pathlib import Path
import sys
import time as clock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "_support")]

import buoyant_flow_cases as cases                                                    # noqa: E402
from galerkin.mesh import Mesh, rectangle_mesh                                       # noqa: E402
from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow             # noqa: E402

SWITCH = "OPENPHYSICS_BUOYANT_TRANSIENT_GATES"
PR, RA = 0.71, 3.4e5
TAU_REF = 3.41150
GAMMA = 1.5
POINTS = {"1": (0.181, 7.37), "2": (0.819, 0.63), "3": (0.181, 0.63), "4": (0.819, 7.37), "5": (0.181, 4.0)}
# Christon et al. 2002, Table III, No. 31 (Xin and Le Quere): means, peak-to-valley amplitudes, period
REFERENCE = {"u1_mean": 0.056356, "u1_amplitude": 0.054828, "theta1_mean": 0.265480, "theta1_amplitude": 0.042740,
             "nu_mean": 4.57946, "nu_amplitude": 0.007100, "dp14_mean": 0.001850, "dp14_amplitude": 0.020380,
             "period": TAU_REF}
THRESHOLDS = {"period": 1e-3, "nu_mean": 1e-3, "u1_mean": 5e-3, "theta1_mean": 2e-3, "u1_amplitude": 3e-2,
              "theta1_amplitude": 3e-2, "nu_amplitude": 3e-2}
SPIN_CAP, LEVEL_CAP_PERIODS, MEASURED = 3000.0, 20, 3
SPIN_DT, SPIN_FINE_PERIODS = 0.1, 10              # deviation 1: (A) at dt 0.1, then (B) >= 10 periods at tau_ref/100
DRIFT_FROM, DRIFT_WINDOW, DRIFT_LIMIT = 1500.0, 100.0, 1e-2
LENGTHS, AMPLITUDES = 1e-5, 1e-4
CHECKPOINT_S = 25 * 60          # a restart file at least this often (below the registered 30 minutes)


def graded(n, uniform=False):
    """rectangle_mesh(1, 8, n, 4n), graded (or uniform), region "fluid", corners split."""
    m = rectangle_mesh(1.0, 8.0, n, 4 * n)
    nodes = m.nodes.copy()
    if not uniform:
        def grade(xi):
            return 0.5 * (1 + np.tanh(GAMMA * (2 * xi - 1)) / np.tanh(GAMMA))
        nodes[:, 0] = grade(nodes[:, 0])
        nodes[:, 1] = 8.0 * grade(nodes[:, 1] / 8.0)
    mesh = Mesh(nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros(len(m.triangles), dtype=int), ["fluid"])
    return cases.split_fluid_corners(mesh, [0])


def data():
    return dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=(PR / RA) ** 0.5,
                thermal_conductivity=(RA * PR) ** -0.5, volumetric_heat_capacity=1.0,
                isobaric_expansion_coefficient=1e-3, reference_temperature=0.5, gravitational_acceleration=(0.0, -1e3),
                prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization="none")


def dof_points(mesh, edges):
    edges = np.asarray(edges)
    return np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])])


# -- measurement ----------------------------------------------------------------------------------

def extrema(t, y):
    """(times, values, kinds) of the interior extrema, each from the parabola through the extreme sample and its two
    neighbours; kind +1 a maximum, -1 a minimum."""
    out = []
    for i in range(1, len(y) - 1):
        if (y[i] > y[i - 1] and y[i] >= y[i + 1]) or (y[i] < y[i - 1] and y[i] <= y[i + 1]):
            c = np.polyfit(t[i - 1:i + 2] - t[i], y[i - 1:i + 2], 2)
            tv = -c[1] / (2 * c[0]) if c[0] != 0 else 0.0
            out.append((t[i] + tv, np.polyval(c, tv), 1 if y[i] > y[i - 1] else -1))
    return out


def upward_crossings(t, y, level):
    """Times where y crosses ``level`` upward, each from the cubic through the four samples around it."""
    out = []
    for i in range(1, len(y) - 2):
        if y[i] < level <= y[i + 1]:
            s = t[i - 1:i + 3] - t[i]
            c = np.polyfit(s, y[i - 1:i + 3] - level, 3)
            roots = [r.real for r in np.roots(c) if abs(r.imag) < 1e-12 and s[1] - 1e-12 <= r.real <= s[2] + 1e-12]
            out.append(t[i] + (roots[0] if roots else s[1] + (level - y[i]) / (y[i + 1] - y[i]) * (s[2] - s[1])))
    return np.array(out)


def periods(t, theta):
    """The periods (upward crossings of theta_1 through its mean over the last stretch) with their amplitudes."""
    t, theta = np.asarray(t), np.asarray(theta)
    if len(t) < 8:
        return np.array([]), np.array([]), np.array([])
    tail = slice(len(t) // 2, None)
    level = float(np.mean(theta[tail]))
    for _ in range(2):                              # the mean over the last three whole periods, then again
        ups = upward_crossings(t, theta, level)
        if len(ups) < 4:
            return ups, np.array([]), np.array([])
        inside = (t >= ups[-4]) & (t <= ups[-1])
        level = float(np.trapezoid(theta[inside], t[inside]) / (t[inside][-1] - t[inside][0]))
    ups = upward_crossings(t, theta, level)
    ext = extrema(t, theta)
    amps = []
    for a, b in zip(ups[:-1], ups[1:]):
        within = [v for tt, v, _k in ext if a <= tt < b]
        amps.append(max(within) - min(within) if len(within) >= 2 else np.nan)
    return ups, np.diff(ups), np.array(amps)


def stationary(t, theta):
    """Whether the last three consecutive periods agree (lengths 1e-5, amplitudes 1e-4 relative), and their numbers."""
    ups, lengths, amps = periods(t, theta)
    if len(lengths) < 3:
        return False, lengths, amps
    L, A = lengths[-3:], amps[-3:]
    ok = (np.ptp(L) <= LENGTHS * np.mean(L)) and np.all(np.isfinite(A)) and (np.ptp(A) <= AMPLITUDES * np.mean(A))
    return bool(ok), lengths, amps


def measure(series):
    """T9's rows over the last MEASURED whole periods of theta_1: period, means and peak-to-valley amplitudes."""
    t = np.asarray(series["time"])
    ups, lengths, _amps = periods(t, series["theta1"])
    if len(ups) < MEASURED + 1:
        return None
    a, b = ups[-MEASURED - 1], ups[-1]
    inside = (t >= a) & (t <= b)
    out = {"period": float(np.mean(lengths[-MEASURED:])), "window": (float(a), float(b))}
    for name in ("u1", "theta1", "nu", "nu_cold", "dp14", "v1", "epsilon12", "u_hat"):
        y = np.asarray(series[name])
        tt, yy = t[inside], y[inside]
        out[f"{name}_mean"] = float(np.trapezoid(yy, tt) / (tt[-1] - tt[0]))
        ext = [v for time_, v, _k in extrema(t, y) if a <= time_ <= b]
        out[f"{name}_amplitude"] = float(max(ext) - min(ext)) if len(ext) >= 2 else float(np.ptp(yy))
    eps = np.abs(np.asarray(series["epsilon12"])[inside])
    out["epsilon12_max"] = float(eps.max())
    nu, cold = np.asarray(series["nu"])[inside], np.asarray(series["nu_cold"])[inside]
    out["nu_hot_cold"] = float(np.max(np.abs(nu - cold) / np.abs(nu)))
    out["balance_max"] = float(np.max(np.asarray(series["balance"])))
    out["rows"] = {k: (out[k], REFERENCE[k], abs(out[k] / REFERENCE[k] - 1), THRESHOLDS.get(k))
                   for k in REFERENCE if k in out}
    return out


# -- running ---------------------------------------------------------------------------------------

SERIES = ("time", "theta1", "theta2", "u1", "v1", "nu", "nu_cold", "dp14", "epsilon12", "u_hat", "balance", "solves",
          "stored_heat")


def append(series, result, k, first):
    """The series of one chunk (without its level 0 unless it is the run's first chunk)."""
    probe_t, probe_u, probe_p = result.probe_temperature, result.probe_velocity, result.probe_pressure
    s = slice(0 if first else 1, None)
    hot = np.asarray(result.reaction_heat_rate_per_depth["left"])
    cold = -np.asarray(result.reaction_heat_rate_per_depth["right"])
    nan = np.full(1, np.nan) if first else np.zeros(0)
    series["time"] += np.asarray(result.time)[s].tolist()
    series["theta1"] += (np.asarray(probe_t["1"])[s] - 0.5).tolist()
    series["theta2"] += (np.asarray(probe_t["2"])[s] - 0.5).tolist()
    series["u1"] += np.asarray(probe_u["1"])[s, 0].tolist()
    series["v1"] += np.asarray(probe_u["1"])[s, 1].tolist()
    series["epsilon12"] += (np.asarray(probe_t["1"])[s] + np.asarray(probe_t["2"])[s] - 1.0).tolist()
    series["u_hat"] += np.sqrt(np.asarray(result.kinetic_energy_per_depth)[s] / 8.0).tolist()
    series["stored_heat"] += np.asarray(result.stored_heat_per_depth)[s].tolist()
    # per step (at time[1:]); the first instant of the run has none
    series["nu"] += nan.tolist() + (hot / (k * 8.0)).tolist()
    series["nu_cold"] += nan.tolist() + (cold / (k * 8.0)).tolist()
    series["dp14"] += nan.tolist() + (np.asarray(probe_p["1"]) - np.asarray(probe_p["4"])).tolist()
    series["balance"] += nan.tolist() + np.asarray(result.relative_energy_balance).tolist()
    series["solves"] += nan.tolist() + np.asarray(result.newton_solves, dtype=float).tolist()


def save(path, result, step, series, extra):
    """The restart file: the last two levels, the step index, the time and the series, via a temporary name."""
    tmp = path.with_suffix(".tmp.npz")
    np.savez(tmp, velocity=np.asarray(result.velocity)[-2:], pressure=np.asarray(result.pressure)[-2:],
             temperature=np.asarray(result.temperature)[-2:], time=np.asarray(result.time)[-2:],
             time_step=float(result.time_step), step=int(step),
             series=json.dumps({k: list(map(float, v)) for k, v in series.items()}), extra=json.dumps(extra))
    os.replace(tmp, path)


def resume(path, mesh, dt):
    """(a TransientBuoyantFlowResult holding the saved last two levels, step, series, extra) or None."""
    if not path.exists():
        return None
    saved = np.load(path)
    t = np.asarray(saved["time"])
    template = solve_transient_buoyant_flow(mesh, time=np.array([t[-1], t[-1] + dt]),
                                            initial_temperature=np.asarray(saved["temperature"][-1]),
                                            initial_velocity=np.asarray(saved["velocity"][-1]), **data())
    result = dataclasses.replace(template, time=t, time_step=float(saved["time_step"]), field_steps=np.array([0, 1]),
                                 velocity=saved["velocity"], pressure=saved["pressure"],
                                 temperature=saved["temperature"])
    series = {k: list(v) for k, v in json.loads(str(saved["series"])).items()}
    return result, int(saved["step"]), series, json.loads(str(saved["extra"]))


def run(name, out, mesh, dt, start, *, until, max_steps=None, chunk=50, log=print, t_start=0.0):
    """Steps a run in chunks of ``chunk`` steps (each continuing BDF2 from the last), saving a restart file after any
    chunk that ends more than CHECKPOINT_S after the last save, and at the end. ``start`` is (initial_temperature,
    initial_velocity) for a fresh run; ``until(series, step)`` says when to stop. Returns (last result, series)."""
    path = out / f"{name}.restart.npz"
    k = data()["thermal_conductivity"]
    found = resume(path, mesh, dt)
    if found is not None:
        result, step, series, _extra = found
        log(f"{name}: resumed at step {step}, t = {series['time'][-1]:.6f}")
    else:
        result, step, series = None, 0, {key: [] for key in SERIES}
    saved_at = clock.time()
    while not until(series, step):
        size = chunk if max_steps is None else min(chunk, max_steps - step)
        if size <= 0:
            break
        t0 = float(series["time"][-1]) if series["time"] else float(t_start)
        time = t0 + dt * np.arange(size + 1)
        tick = clock.time()
        if result is None:
            result = solve_transient_buoyant_flow(mesh, time=time, initial_temperature=start[0],
                                                  initial_velocity=start[1], probes=POINTS, field_interval=size,
                                                  **data())
        else:
            result = solve_transient_buoyant_flow(mesh, time=time, initial=result, probes=POINTS,
                                                  field_interval=size, **data())
        append(series, result, k, first=(step == 0))
        step += size
        log(f"{name}: step {step}, t = {time[-1]:.4f}, {clock.time() - tick:.1f} s for {size} steps, Newton solves "
            f"{int(np.sum(result.newton_solves))}, theta1 {series['theta1'][-1]:+.6f}, eps12 "
            f"{series['epsilon12'][-1]:+.2e}, balance {max(result.relative_energy_balance):.1e}")
        if clock.time() - saved_at >= CHECKPOINT_S or until(series, step) or step == max_steps:
            save(path, result, step, series, {"dt": dt})
            saved_at = clock.time()
    return result, series


def transfer(result, mesh):
    """The result's last level evaluated at the P2 dofs of another mesh (the product's point evaluation)."""
    from galerkin import _electrostatics_p2 as p2
    points = dof_points(mesh, p2.space(mesh).edges)
    fields = result.fields_at(points, -1)
    return np.asarray(fields["temperature"]), np.asarray(fields["velocity"])


def amplitude_drift(t, theta, window=DRIFT_WINDOW):
    """The relative change of the theta_1 amplitude per ``window`` time units over the last ``window``: |A_last -
    A_first| / mean(A) scaled to ``window``, from the periods that end inside it (None with fewer than two)."""
    ups, _lengths, amps = periods(t, theta)
    if len(amps) < 2:
        return None
    ends = ups[1:]
    inside = (ends >= ends[-1] - window) & np.isfinite(amps)
    if inside.sum() < 2:
        return None
    a, e = amps[inside], ends[inside]
    return float(abs(a[-1] - a[0]) / np.mean(a) * window / (e[-1] - e[0]))


class Drifting(Exception):
    """Stage A of the spin-up still drifts after DRIFT_FROM: stopped and reported."""


def stop_spinup(log=print):
    """Stage A: stationary, or the time cap; raises Drifting once t >= DRIFT_FROM and the drift exceeds the limit."""
    stationary_or_cap = stop_stationary(cap_time=SPIN_CAP)

    def until(series, step):
        done = stationary_or_cap(series, step)
        if done or not series["time"] or series["time"][-1] < DRIFT_FROM:
            return done
        drift = amplitude_drift(np.asarray(series["time"]), series["theta1"])
        if drift is not None and drift > DRIFT_LIMIT:
            raise Drifting(f"t = {series['time'][-1]:.1f}: the theta_1 amplitude drifts by {drift:.2%} per "
                           f"{DRIFT_WINDOW:g} time units (limit {DRIFT_LIMIT:.0%})")
        return False
    return until


def stop_fine_spinup():
    """Stage B: at least SPIN_FINE_PERIODS periods, then stationary or LEVEL_CAP_PERIODS periods."""
    def until(series, step):
        if len(series["time"]) < 8:
            return False
        ok, lengths, _amps = stationary(np.asarray(series["time"]), series["theta1"])
        return len(lengths) >= SPIN_FINE_PERIODS and (ok or len(lengths) >= LEVEL_CAP_PERIODS)
    return until


def stop_stationary(cap_time=None, cap_periods=None, extra_periods=0):
    def until(series, step):
        if len(series["time"]) < 8:
            return False
        t = np.asarray(series["time"])
        if cap_time is not None and t[-1] >= cap_time:
            return True
        ok, lengths, _amps = stationary(t, series["theta1"])
        if cap_periods is not None and len(lengths) >= cap_periods + extra_periods:
            return True
        if not ok:
            return False
        if extra_periods == 0:
            return True
        # stationary: then MEASURED more whole periods
        until.reached = getattr(until, "reached", None) or len(lengths)
        return len(lengths) >= until.reached + extra_periods
    return until


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("phase", choices=("spinup", "level", "dt", "timing", "report"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--n", type=int, default=24)
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--per-period", type=int, default=200)
    parser.add_argument("--max-steps", type=int, default=None)
    parser.add_argument("--chunk", type=int, default=50)
    args = parser.parse_args(argv)
    if os.environ.get(SWITCH) != "1":
        raise SystemExit(f"the 8:1 study runs only with {SWITCH}=1 (hours of computing; outside CI)")
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    logfile = (out / f"{args.phase}.log").open("a", encoding="utf-8")

    def log(text):
        print(text, flush=True)
        logfile.write(text + "\n")
        logfile.flush()

    if args.phase == "timing":
        for n, uniform in ((24, False), (32, False), (48, True)):
            mesh = graded(n, uniform)
            tick = clock.time()
            r = solve_transient_buoyant_flow(mesh, time=np.array([0.0, TAU_REF / 200]), initial_temperature=0.5,
                                             **data())
            first = clock.time() - tick
            tick = clock.time()
            r2 = solve_transient_buoyant_flow(mesh, time=np.array([TAU_REF / 200, TAU_REF / 100]), initial=r, **data())
            log(f"timing {'uniform' if uniform else 'graded'} {n} x {4 * n}: first step from rest {first:.1f} s "
                f"({int(r.newton_solves[0])} Newton solves), a BDF2 step {clock.time() - tick:.1f} s "
                f"({int(r2.newton_solves[0])} solves), set-up included")
        return
    if args.phase == "spinup":
        mesh = graded(24)
        try:
            coarse, _series = run("spinup_a", out, mesh, SPIN_DT, (0.5, None), until=stop_spinup(log),
                                  max_steps=args.max_steps, chunk=args.chunk, log=log)
        except Drifting as stop:
            log(f"spinup_a stopped: {stop}; reported, not continued (the restart file holds the last saved state)")
            raise SystemExit(3)
        if args.max_steps is not None and not stop_spinup(log)(_series, len(_series["time"])):
            return                                          # a check that the phase works
        saved = resume(out / "spinup_a.restart.npz", mesh, SPIN_DT)
        start = (np.asarray(saved[0].temperature[-1]), np.asarray(saved[0].velocity[-1]))
        run("spinup", out, mesh, TAU_REF / 100, start, until=stop_fine_spinup(),
            max_steps=args.max_steps, chunk=args.chunk, log=log, t_start=float(saved[0].time[-1]))
        return
    if args.phase == "dt":
        mesh = graded(24)
        source = resume(out / "spinup.restart.npz", mesh, TAU_REF / 100)
        if source is None:
            raise SystemExit("run the spin-up first")
        start = (np.asarray(source[0].temperature[-1]), np.asarray(source[0].velocity[-1]))
        run(f"dt{args.per_period}", out, mesh, TAU_REF / args.per_period, start,
            until=stop_stationary(cap_periods=LEVEL_CAP_PERIODS, extra_periods=MEASURED),
            max_steps=args.max_steps, chunk=args.chunk, log=log)
        return
    if args.phase == "level":
        mesh = graded(args.n, args.uniform)
        before = {24: ("spinup", 24, False), 32: ("level24", 24, False), 48: ("level32", 32, False)}[args.n]
        source_mesh = graded(before[1], before[2])
        source = resume(out / f"{before[0]}.restart.npz", source_mesh,
                        TAU_REF / (100 if before[0] == "spinup" else 200))
        if source is None:
            raise SystemExit(f"run {before[0]} first")
        start = transfer(source[0], mesh)
        name = f"level{args.n}" + ("u" if args.uniform else "")
        run(name, out, mesh, TAU_REF / 200, start,
            until=stop_stationary(cap_periods=LEVEL_CAP_PERIODS, extra_periods=MEASURED),
            max_steps=args.max_steps, chunk=args.chunk, log=log)
        return
    # report
    for path in sorted(out.glob("*.restart.npz")):
        saved = np.load(path)
        series = {k: np.array(v) for k, v in json.loads(str(saved["series"])).items()}
        row = measure(series)
        ok, lengths, amps = stationary(series["time"], series["theta1"])
        log(f"{path.stem}: steps {int(saved['step'])}, t = {series['time'][-1]:.3f}, stationary {ok}, last periods "
            f"{', '.join(f'{x:.6f}' for x in lengths[-4:])}, amplitudes {', '.join(f'{x:.6f}' for x in amps[-4:])}")
        if row:
            for key, (value, ref, rel, limit) in row["rows"].items():
                log(f"    {key}: {value:.6g} against {ref} ({rel:.2e}; threshold {limit})")
            log(f"    eps12 max {row['epsilon12_max']:.2e}, Nu hot/cold {row['nu_hot_cold']:.2e}, "
                f"balance {row['balance_max']:.1e}, v1 mean {row['v1_mean']:.6g}, u_hat {row['u_hat_mean']:.6g}")


if __name__ == "__main__":
    main()
