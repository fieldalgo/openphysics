# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The study set of the low-Mach buoyant flow validation (V7, case T3), outside CI. It runs only with
OPENPHYSICS_BUOYANT_LOW_MACH_GATES=1:

    OPENPHYSICS_BUOYANT_LOW_MACH_GATES=1 python tests/galerkin/low_mach_buoyant_study.py run --n N --out DIRECTORY
    OPENPHYSICS_BUOYANT_LOW_MACH_GATES=1 python tests/galerkin/low_mach_buoyant_study.py report --out DIRECTORY

``run`` solves the Le Quere et al. (2005) cavity T3 (Ra 1e7, eps 0.6, Sutherland, sealed at 101325 Pa and 600 K;
buoyant_low_mach_cases.benchmark_data; the gravity path of ``solve``) on the uniform N x N mesh with the corner
split (registered N = 32, 64, 128) and writes t3_N.json: the mean Nu on both walls (consistent reactions, k(T_0)), P / P_0, the local Nu at mid-height and
its extremes per wall, the velocity extrema on the mid-lines with their locations, the energy balance, the mass
misfit, the band fluxes, the continuation path, the factor fill, the wall time and the peak RSS. ``report`` judges
the finished meshes against the registered thresholds: on 1/128 Nu (hot and cold) within 1e-3 of 16.2410 and
P / P_0 within 5e-5 of 0.92263, the successive differences of Nu shrinking by at least 2; reported: the Part 2
Vierendeels column and the Richardson-extrapolated values.
"""
import argparse
import json
import os
from pathlib import Path
import resource
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "_support")]

import buoyant_flow_cases as cases                                                    # noqa: E402
import buoyant_low_mach_cases as lcases                                               # noqa: E402

SWITCH = "OPENPHYSICS_BUOYANT_LOW_MACH_GATES"
CASE, RA = "T3", 1e7
STEPS = 12                     # gravity steps of the continuation: the default 8 stalls at g/128 from the start state
NU_TOLERANCE, P_TOLERANCE, RATIO = 1e-3, 5e-5, 2.0


def solve(n):
    """T3 on N x N: the solver's own continuation (STEPS gravity steps) up to a quarter of g, then g raised by at
    most a factor sqrt(2) per solve, each started from the last (initial=, one gravity step), the factor halved in
    the exponent when a solve does not converge. Chosen after the solver's continuation alone stalled between g/4 and
    g/2 on 1/64 (a trial temperature leaving the law's range): a path, not a threshold."""
    from galerkin.buoyant_flow import BuoyantFlowConvergenceError
    from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
    mesh, data, scales = lcases.benchmark_data(n, RA, case=CASE)
    g = np.asarray(data["gravitational_acceleration"], dtype=float)
    path, fraction = [], 0.25
    result = solve_low_mach_buoyant_flow(mesh, **dict(data, gravitational_acceleration=fraction * g,
                                                      continuation_steps=STEPS))
    path.append((fraction, [tuple(map(float, row[:3])) for row in result.continuation]))
    step = 2 ** 0.5
    while fraction < 1.0:
        target = min(1.0, fraction * step)
        try:
            trial = solve_low_mach_buoyant_flow(mesh, **dict(data, gravitational_acceleration=target * g,
                                                             initial=result, continuation_steps=1))
        except BuoyantFlowConvergenceError:
            step = step ** 0.5
            if step < 1.01:
                raise
            continue
        result, fraction = trial, target
        path.append((fraction, [tuple(map(float, row[:3])) for row in result.continuation]))
    return result, scales, path


def run(n, out):
    start = time.time()
    result, scales, path = solve(n)
    wall = time.time() - start
    hot, cold = lcases.mean_nusselt(result, scales)
    y_h, nu_h = lcases.local_nusselt(result, scales, "left")
    y_c, nu_c = lcases.local_nusselt(result, scales, "right")
    u = np.asarray(result.velocity) / (scales["alpha0"] / scales["length"])
    x = cases.velocity_points(result) / scales["length"]
    mid_x, mid_y = np.isclose(x[:, 0], 0.5), np.isclose(x[:, 1], 0.5)
    iu = int(np.flatnonzero(mid_x)[np.argmax(np.abs(u[mid_x, 0]))])
    iv = int(np.flatnonzero(mid_y)[np.argmax(np.abs(u[mid_y, 1]))])
    record = {
        "n": n, "hot": hot, "cold": cold, "pressure_ratio": lcases.pressure_ratio(result, scales),
        "mid_hot": float(np.interp(0.5, y_h, nu_h)), "mid_cold": float(np.interp(0.5, y_c, nu_c)),
        "max_hot": float(nu_h.max()), "min_hot": float(nu_h.min()), "max_cold": float(nu_c.max()),
        "min_cold": float(nu_c.min()), "u_mid": [float(abs(u[iu, 0])), float(x[iu, 1])],
        "v_mid": [float(abs(u[iv, 1])), float(x[iv, 0])], "balance": result.relative_energy_balance,
        "mass": abs(result.mass[0] / result.fill_mass[0] - 1),
        "bands": [abs(a) / b for a, b in lcases.band_fluxes(result, lcases.R_GAS)],
        "continuation": [list(map(float, row[:3])) + [bool(row[3])] for row in result.continuation],
        "gravity_path": path,
        "factor_fill": result.factor_fill, "warnings": list(result.warnings), "wall_s": wall,
        "peak_rss_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6}
    path = Path(out) / f"t3_{n}.json"
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(record))


def report(out):
    rows = {}
    for path in sorted(Path(out).glob("t3_*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))
        rows[record["n"]] = record
    nu_ref, p_ref = lcases.REFERENCE[CASE]
    for n, r in sorted(rows.items()):
        print(f"V7 T3 1/{n}: Nu hot {r['hot']:.5f} ({r['hot'] / nu_ref - 1:+.2e}), cold {r['cold']:.5f} "
              f"({r['cold'] / nu_ref - 1:+.2e}), P/P0 {r['pressure_ratio']:.7f} ({r['pressure_ratio'] / p_ref - 1:+.2e}),"
              f" balance {r['balance']:.2e}, mass {r['mass']:.1e}, {r['wall_s']:.0f} s, {r['peak_rss_gb']:.2f} GB")
        print("   reported against Vierendeels: " + ", ".join(
            f"{k} {r[k]:.3f} ({r[k] / v - 1:+.1e})" for k, v in lcases.VIERENDEELS[CASE].items()))
    if not {32, 64, 128} <= set(rows):
        print(f"V7: meshes {sorted(rows)} finished; the judgment needs 1/32, 1/64 and 1/128")
        return 2
    met = True
    for wall in ("hot", "cold"):
        d1, d2 = abs(rows[64][wall] - rows[32][wall]), abs(rows[128][wall] - rows[64][wall])
        ratio = d1 / d2
        error = abs(rows[128][wall] / nu_ref - 1)
        print(f"V7 {wall}: Nu error {error:.2e} (<= {NU_TOLERANCE:g}), ratio {ratio:.2f} (>= {RATIO:g}), Richardson "
              f"{rows[128][wall] + (rows[128][wall] - rows[64][wall]) / (ratio - 1):.5f} (reported)")
        met = met and error <= NU_TOLERANCE and ratio >= RATIO
    p_error = abs(rows[128]["pressure_ratio"] / p_ref - 1)
    print(f"V7 P/P0: error {p_error:.2e} (<= {P_TOLERANCE:g})")
    met = met and p_error <= P_TOLERANCE
    print("V7: met" if met else "V7: registered, not met")
    return 0 if met else 1


def main(argv=None):
    if os.environ.get(SWITCH) != "1":
        print(f"the study set runs only with {SWITCH}=1")
        return 0
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=("run", "report"))
    parser.add_argument("--n", type=int)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    if args.phase == "run":
        run(args.n, args.out)
        return 0
    return report(args.out)


if __name__ == "__main__":
    sys.exit(main())
