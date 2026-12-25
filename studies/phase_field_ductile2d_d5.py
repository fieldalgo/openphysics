# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runs of D5 as amended (amendment 3 and 3a, docs/packages/galerkin/phase_field_ductile2d.md): the double-edge-
notched plate at W/b = 12 in plane strain, a quarter by symmetry, b = 40 l, the crossed mesh of l/4 at the notch tips,
perfectly plastic.

One run per call, one solve per load step, chained through the damage, the plastic state and the displacement. After
every step the state is written to RUN_DIR/state.npz (and the curve to RUN_DIR/curve.json), so a run continues from
its last step when it is started again. It asserts nothing; the verdicts are on the docs page. One thread:

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python studies/phase_field_ductile2d_d5.py RUN --dir RUN_DIR [options]

RUN is one of:
    plateau            P_h: no damage (Gc = 1e12 N/m, nothing held), sigma_y0 = 100 MPa, steps of 0.25 sigma_y0 b/E'
    held-AT1, held-AT2 P_f: Gc = 1e12 N/m, the notch held, sigma_y0, the ductile path (--up, from plateau)
    scout-AT1/AT2      the brittle engine, steps of --step (m), until the reaction falls below half its peak
    brittle-AT1/AT2    the brittle reference on its own path (--peak-u, from scout)
    ductile-AT1/AT2    the coupled run, sigma_y = --sigma-y, the ductile path (--up for sigma_y0)
    r10-AT1/AT2, r2-AT1/AT2   the coupled run, sigma_y = --sigma-y, the brittle path (--peak-u)
The perfectly plastic problem without damage growth is homogeneous of degree one in sigma_y (stresses scale with
sigma_y, displacements with sigma_y / E'), so P_h, u_p and P_f are run once at sigma_y0 and scaled.
"""
import argparse
import json
import os
import platform
import sys
import time
import warnings

import numpy as np
import scipy

sys.path[:0] = ["studies", "tests/galerkin"]

import phase_field_ductile2d_gates as gates  # noqa: E402
from phase_field_meshes import E, GC, NU  # noqa: E402

ELL = 1e-3
W_OVER_B = 12
SIGMA_Y0 = 1e8
E_PRIME = E / (1 - NU ** 2)


def case():
    mesh, b, w, ligament, notch = gates.dent_case(ELL, b_over_l=40, w_over_b=W_OVER_B)
    supports = {(int(n), 0): 0.0 for n in mesh.boundary["left"]}
    supports.update({(int(n), 1): 0.0 for n in ligament})
    return mesh, b, w, supports, {int(n): 1.0 for n in notch}


def ductile_path(u_p, sigma_y, b):
    """Steps of 0.02 u_p to u_end = max(60 sigma_y b / E', 2.5 u_p) (amendment 3a, item 6)."""
    u_end = max(60 * sigma_y * b / E_PRIME, 2.5 * u_p)
    n = int(np.ceil(u_end / (0.02 * u_p) - 1e-9))
    return list(0.02 * u_p * np.arange(1, n + 1)[:-1]) + [u_end]


def brittle_path(u_b):
    """Steps of at most 1 % of u_b within [0.8, 1.2] u_b, 5 % elsewhere, to 1.5 u_b (amendment 3a, item 4)."""
    pts = list(np.arange(0.05, 0.8 + 1e-9, 0.05)) + list(np.arange(0.81, 1.2 + 1e-9, 0.01)) \
        + list(np.arange(1.25, 1.5 + 1e-9, 0.05))
    return [float(round(x, 10)) * u_b for x in pts]


def run(args):
    mesh, b, w, supports, notch = case()
    model = args.run.split("-")[-1] if "-" in args.run else "AT1"
    kind = args.run.split("-")[0]
    os.makedirs(args.dir, exist_ok=True)
    kw = dict(model=model, staggered_iteration_limit=20000)
    held, ductile = notch, True
    if kind == "plateau":
        kw.update(critical_energy_release_rate=1e12, yield_stress=SIGMA_Y0)
        held = None
        path = list(0.25 * SIGMA_Y0 * b / E_PRIME * np.arange(1, args.steps + 1))
    elif kind == "held":
        kw.update(critical_energy_release_rate=1e12, yield_stress=SIGMA_Y0)
        path = ductile_path(args.up, SIGMA_Y0, b)
    elif kind in ("scout", "brittle"):
        kw.update(critical_energy_release_rate=GC)
        ductile = False
        path = list(args.step * np.arange(1, 10000)) if kind == "scout" else brittle_path(args.peak_u)
    elif kind == "ductile":
        kw.update(critical_energy_release_rate=GC, yield_stress=args.sigma_y)
        path = ductile_path(args.up * args.sigma_y / SIGMA_Y0, args.sigma_y, b)
    else:   # r10, r2
        kw.update(critical_energy_release_rate=GC, yield_stress=args.sigma_y)
        path = brittle_path(args.peak_u)
    if ductile:
        kw["isotropic_hardening_modulus"] = 0.0
    state_file, curve_file = os.path.join(args.dir, "state.npz"), os.path.join(args.dir, "curve.json")
    top = mesh.boundary["top"]
    if os.path.exists(state_file):
        st = np.load(state_file)
        k0, d, u, eps_p, p = int(st["step"]), st["damage"], st["displacement"], st["eps_p"], st["p"]
        curve = json.load(open(curve_file))["curve"]
    else:
        k0, d, u = 0, None, None
        eps_p, p = np.zeros((len(mesh.triangles), 3, 3)), np.zeros(len(mesh.triangles))
        curve = []
    stop = getattr(args, "stop", None)
    for k in range(k0, len(path)):
        target = path[k]
        extra = {}
        if ductile:
            extra = dict(initial_plastic_strain=eps_p, initial_equivalent_plastic_strain=p)
            if u is not None:
                extra["initial_displacement"] = u
        start = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = gates._solve(mesh, ELL, prescribed_displacement={**supports, ("top", 1): float(target)},
                             load_factors=[1.0], prescribed_damage=held, initial_damage=d, **kw, **extra)
        wall = time.perf_counter() - start
        d, u = r.damage.copy(), r.displacement.copy()
        if ductile:
            eps_p, p = r.plastic_strain.copy(), r.accumulated_plastic_strain.copy()
        force = 2 * float(r.reaction_force_per_depth_history[-1][top, 1].sum())     # the half plate's load
        curve.append(dict(step=k, u=float(target), force=force, iterations=int(r.staggered_iterations[-1]),
                          wall=wall, damage_max=float(d.max()),
                          p_max=float(p.max()) if ductile else 0.0,
                          warnings=sorted({w.category.__name__ for w in caught})))
        np.savez(state_file + ".tmp.npz", step=k + 1, damage=d, displacement=u, eps_p=eps_p, p=p)
        os.replace(state_file + ".tmp.npz", state_file)
        with open(curve_file + ".tmp", "w") as f:
            json.dump(dict(run=args.run, path=path, curve=curve), f)
        os.replace(curve_file + ".tmp", curve_file)
        print(k, f"{target:.6g}", f"{force:.6g}", curve[-1]["iterations"], f"{wall:.1f}", flush=True)
        if stop is not None:
            reason = stop(curve)
            if reason:
                return dict(stopped=reason, path_steps=len(path), curve=curve, triangles=len(mesh.triangles))
        if kind == "scout":
            peak = max(c["force"] for c in curve)
            if force < 0.5 * peak:
                break
    return dict(stopped=None, path_steps=len(path), curve=curve, triangles=len(mesh.triangles))


def stop_rule(args):
    """The early stop of a gated run (fixed before the first gated run): only when its gate can no longer be met."""
    if args.run.startswith("ductile"):
        p_f = args.p_f
        def rule(curve):
            forces = [c["force"] for c in curve]
            if forces[-1] > p_f * (1 + 1e-3):
                return f"the reaction {forces[-1]:.6g} passed P_f (1 + 1e-3) = {p_f * (1 + 1e-3):.6g}"
            peak = max(forces)
            # fallen below 0.5 P_f after the peak: the reaction had passed 0.5 P_f before
            if forces[-1] < 0.5 * p_f < peak and abs(peak / p_f - 1) > 0.05:
                return f"past the peak (the reaction below 0.5 P_f) the peak {peak:.6g} is {peak / p_f - 1:+.4f} of P_f"
            return None
        return rule
    if args.run.startswith("r10"):
        ref = args.brittle_peak
        def rule(curve):
            forces = [c["force"] for c in curve]
            peak = max(forces)
            if peak > ref * 1.05:
                return f"the reaction {peak:.6g} passed 1.05 of the brittle peak {ref:.6g}"
            if forces[-1] < 0.5 * peak and peak < ref * 0.95:
                return f"past the peak (the reaction below half of it) the peak {peak:.6g} is {peak / ref - 1:+.4f} of the brittle peak"
            return None
        return rule
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run")
    parser.add_argument("--dir", required=True)
    parser.add_argument("--steps", type=int, default=600)
    parser.add_argument("--up", type=float, help="u_p at sigma_y0 (m), from the plateau run")
    parser.add_argument("--step", type=float, help="scout step (m)")
    parser.add_argument("--peak-u", type=float, help="the brittle reference's peak displacement (m)")
    parser.add_argument("--sigma-y", type=float)
    parser.add_argument("--p-f", type=float, help="P_f at this sigma_y (N/m), for the stop rule")
    parser.add_argument("--brittle-peak", type=float, help="the brittle reference's peak (N/m), for the stop rule")
    args = parser.parse_args()
    args.stop = stop_rule(args)
    start = time.time()
    numbers = run(args)
    record = dict(run=args.run, command=" ".join(sys.argv), date=time.strftime("%Y-%m-%d", time.gmtime()),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  wall_time_s=round(time.time() - start, 1), numbers=numbers)
    with open(os.path.join(args.dir, "record.json"), "w") as f:
        json.dump(record, f)


if __name__ == "__main__":
    main()
