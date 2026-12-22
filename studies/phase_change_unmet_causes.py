# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Groups E and F : phase-change staircase (E1-E4) and mushy width (F).

Diagnostic only: it asserts nothing and required CI never runs it. Run from the repository root with one BLAS
thread (OPENBLAS_NUM_THREADS=1); it writes its JSON next to the working directory. The plan and the
measurements are summarized in the pages named below.
Page: docs/packages/galerkin/phase_change.md.
"""
import json, os, sys, time
from pathlib import Path
ROOT = Path(os.environ.get("OPENPHYSICS", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(ROOT / "tests" / "galerkin")); sys.path.insert(0, str(ROOT / "tests" / "_support"))
import numpy as np
import test_phase_change as tp
from galerkin.phase_change import solve_phase_change_heat

CASES = {"P1": (tp.ONE, lambda n: tp.strip(1.0, n), 1.0), "P2": (tp.TWO, lambda n: tp.strip(4.0, n), 4.0),
         "P7": (tp.TWO, lambda n: (tp.distorted_strip(n), 0.25), 4.0)}


def run(ref, mesh, height, steps, t0=tp.T0, solidus=tp.TM, liquidus=tp.TM):
    x = mesh.nodes[:, 0]
    times = np.linspace(t0, tp.T1, steps + 1)
    two = ref.nu is not None
    r = solve_phase_change_heat(
        mesh, thermal_conductivity={"solid": ref.ks, "liquid": ref.kl} if two else ref.kl,
        volumetric_heat_capacity={"solid": ref.cs, "liquid": ref.cl} if two else ref.cl,
        volumetric_latent_heat=ref.L, solidus_temperature=solidus, liquidus_temperature=liquidus, time=times,
        initial_temperature=ref.temperature(x, t0), prescribed_temperature={int(i): tp.TW for i in mesh.boundary["left"]})
    w = tp.weights(mesh)
    ell = (r.liquid_fraction @ w) / height
    s = ref.front(times)
    es = (ell - s) / s                                                       # signed
    eT = np.array([np.sqrt((w * (r.temperature[k] - ref.temperature(x, t)) ** 2).sum() / w.sum()) / ref.scale()
                   for k, t in enumerate(times)])
    return times, es, eT, ell


def periodicity(t, e, a, b, h, ref):
    m = (t >= a) & (t <= b)
    tt, ee = t[m], e[m]
    A_ = np.vstack([np.ones_like(tt), tt]).T
    d = ee - A_ @ np.linalg.lstsq(A_, ee, rcond=None)[0]
    amp = float(np.sqrt(2) * np.sqrt(np.mean(d ** 2)))
    sgn = np.sign(d)
    idx = np.flatnonzero(sgn[1:] * sgn[:-1] < 0)
    zc = tt[idx] - d[idx] * (tt[idx + 1] - tt[idx]) / (d[idx + 1] - d[idx])
    period = float(2 * np.mean(np.diff(zc))) if len(zc) >= 3 else float("nan")
    crossings = (ref.front(b) - ref.front(a)) / h
    tau = (b - a) / crossings
    return dict(amplitude=amp, period=period, tau_c=tau, ratio=period / tau - 1, zero_crossings=len(zc), crossings=crossings)


out = {}
t_start = time.perf_counter()
# E1
WINDOW = {"P1": (0.20, 0.25), "P2": (0.05, 0.25), "P7": (0.05, 0.25)}
NE1 = {"P1": 200, "P2": 200, "P7": 256}
for name, (ref, mk, L) in CASES.items():
    n = NE1[name]
    mesh, height = mk(n)
    h = L / n
    t, es, eT, ell = run(ref, mesh, height, 2 * n)
    a, b = WINDOW[name]
    out[f"E1_{name}"] = dict(n=n, e_s=periodicity(t, es, a, b, h, ref), e_T=periodicity(t, eT, a, b, h, ref),
                             e_s_T1=float(es[-1]), e_T_T1=float(eT[-1]))
    print("E1", name, out[f"E1_{name}"], flush=True)


def binning(ns, vals, L, ref):
    xi = np.array([(ref.front(tp.T1) / (L / n)) % 1.0 for n in ns])
    v = np.asarray(vals) * np.asarray(ns)
    bins = np.minimum((xi * 8).astype(int), 7)
    means = [v[bins == k].mean() for k in range(8) if np.any(bins == k)]
    stds = [v[bins == k].std() for k in range(8) if np.sum(bins == k) >= 2]
    within = float(np.mean(stds)) if stds else float("nan")
    rng = float(max(means) - min(means))
    return dict(within_std=within, range_of_means=rng, ratio=within / rng if rng > 0 else float("nan"),
                filled_bins=len(means), xi=xi.tolist())


# E2: P1 as registered; P2 and P7 post hoc (reported only)
E2N = {"P1": (25, 400, 60), "P2": (50, 800, 60), "P7": (64, 256, 30)}
for name, (ref, mk, L) in CASES.items():
    lo, hi, k = E2N[name]
    ns = sorted(set(int(round(v)) for v in np.geomspace(lo, hi, k)))
    if name == "P7":
        ns = sorted(set(16 * max(1, round(v / 16)) for v in ns))            # distorted_strip needs nx // 16 rows
    es_list, eT_list = [], []
    for n in ns:
        mesh, height = mk(n)
        t, es, eT, ell = run(ref, mesh, height, 2 * n)
        es_list.append(float(es[-1])); eT_list.append(float(eT[-1]))
    out[f"E2_{name}"] = dict(ns=ns, e_s=es_list, e_T=eT_list, post_hoc=name != "P1",
                             bin_e_s=binning(ns, es_list, L, ref), bin_e_T=binning(ns, eT_list, L, ref))
    print("E2", name, {k: v for k, v in out[f"E2_{name}"].items() if k.startswith("bin")}, flush=True)

# E3 (R1): n = 200, 2n and 8n steps; n = 100 reported
for name in ("P1", "P2", "P7"):
    ref, mk, L = CASES[name]
    rows = {}
    for n in ((100, NE1[name]) if name != "P7" else (NE1[name],)):
        mesh, height = mk(n)
        r2 = run(ref, mesh, height, 2 * n); r8 = run(ref, mesh, height, 8 * n)
        rows[n] = dict(d_e_s=float(r8[1][-1] - r2[1][-1]), d_e_T=float(r8[2][-1] - r2[2][-1]))
    out[f"E3_{name}"] = rows
    print("E3", name, rows, flush=True)

# E4 (R2): n = NE1, t0 = 0.005, 0.01, 0.02
for name in ("P1", "P2", "P7"):
    ref, mk, L = CASES[name]
    n = NE1[name]
    mesh, height = mk(n)
    vals = {t0: run(ref, mesh, height, 2 * n, t0=t0) for t0 in (0.005, 0.01, 0.02)}
    out[f"E4_{name}"] = {str(t0): dict(e_s=float(v[1][-1]), e_T=float(v[2][-1])) for t0, v in vals.items()}
    print("E4", name, out[f"E4_{name}"], flush=True)

# F: D(delta) at n = 200, 400, 800; slope at n = 400 over the six registered widths
F = {}
for n in (200, 400, 800):
    mesh, height = tp.strip(4.0, n)
    base = run(tp.TWO, mesh, height, 2 * n)[3][-1]
    F[n] = {d: float(abs(run(tp.TWO, mesh, height, 2 * n, solidus=tp.TM - d / 2, liquidus=tp.TM + d / 2)[3][-1] - base)
                     / tp.TWO.front(tp.T1)) for d in ((0.1, 0.2, 0.4) if n != 400 else (0.05, 0.1, 0.2, 0.4, 0.8, 1.6))}
    print("F", n, F[n], flush=True)
d6 = np.array([0.05, 0.1, 0.2, 0.4, 0.8, 1.6])
slope = float(np.polyfit(np.log(d6), np.log([F[400][d] for d in d6]), 1)[0])
out["F"] = dict(D={str(n): {str(k): v for k, v in row.items()} for n, row in F.items()}, slope_n400=slope,
                change_400_800={str(d): F[800][d] / F[400][d] - 1 for d in (0.1, 0.2, 0.4)})
out["seconds"] = time.perf_counter() - t_start
Path("group_ef.json").write_text(json.dumps(out, indent=1, default=float))
print("F summary", out["F"]["slope_n400"], out["F"]["change_400_800"], "seconds", out["seconds"])
