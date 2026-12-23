# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A dense 1D profile of the van Genuchten infiltration case of Celia, Bouloutas and Zarba (1990).

    python tests/galerkin/reference_values/richards/generate_celia1990_vg_1d.py OUTPUT_DIR

writes OUTPUT_DIR/celia1990_vg_1d.json (openphysics.reference-values/1) and, when the stored record beside this
script exists, compares every array and the inputs with it bit for bit: it prints each difference and exits with
status 1 on any. It never writes into the repository unless OUTPUT_DIR is this folder. NumPy and SciPy only; no
openphysics package is imported. Run on one thread (OPENBLAS_NUM_THREADS=1).

The case is as later sources restate it (the paper itself was not read): a 1.00 m column, z up, the soil
theta_s 0.368, theta_r 0.102, alpha 3.35 1/m, n 2, Mualem l 0.5, Ks 9.22e-5 m/s; h = -10 m initially and at the
bottom, -0.75 m at the top; one day. The column length and the end time are not confirmed against the paper.

The scheme is the one the 2D engine is to use, in 1D: P1 elements, lumped (row-sum) storage, the element
conductivity the mean of its two nodal K, backward Euler in the mixed form theta(h^{n+1}) - theta(h^n), and the
modified Picard iteration of Celia et al. (K lagged, the storage linearized with C = d theta/dh, the full mixed
residual). The reference is nz = 800, dt = 10 s; coarser runs of the same scheme are stored as its
self-convergence ladder. This is code-to-code evidence by the same scheme on a finer grid, not a published value.
"""
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
NAME = "celia1990_vg_1d.json"
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/" + Path(__file__).name
CONSUMER = "tests/galerkin/test_reference_richards_celia1990.py"

THETA_R, THETA_S, ALPHA, N_VG, KS, ELL = 0.102, 0.368, 3.35, 2.0, 9.22e-5, 0.5
M_VG = 1.0 - 1.0 / N_VG
LENGTH, H_INITIAL, H_TOP, H_BOTTOM, END = 1.0, -10.0, -0.75, -10.0, 86400.0
HEAD_UPDATE_LIMIT, RESIDUAL_LIMIT, ITERATION_LIMIT = 1e-11, 1e-10, 300
REFERENCE = (800, 10.0)
LADDER = ((200, 600.0), (200, 60.0), (200, 10.0), (400, 10.0), (800, 10.0))


def saturation(h):
    a = ALPHA * np.abs(np.minimum(h, 0.0))
    return np.where(h < 0, (1.0 + a ** N_VG) ** (-M_VG), 1.0)


def theta(h):
    return THETA_R + (THETA_S - THETA_R) * saturation(h)


def capacity(h):
    a = ALPHA * np.abs(np.minimum(h, 0.0))
    c = (THETA_S - THETA_R) * M_VG * N_VG * ALPHA * a ** (N_VG - 1) * (1.0 + a ** N_VG) ** (-M_VG - 1)
    return np.where(h < 0, c, 0.0)


def conductivity(h):
    se = saturation(h)
    x = np.where(se < 1.0, se, 0.0) ** (1.0 / M_VG)
    bracket = np.where(se < 1.0, -np.expm1(M_VG * np.log1p(-x)), 1.0)
    return KS * se ** ELL * bracket ** 2


def run(nz, dt):
    """The column at END: profile, boundary inflows (m, per unit area), stored water and per-step diagnostics."""
    z = np.linspace(0.0, LENGTH, nz + 1)
    dz = LENGTH / nz
    mass = np.full(nz + 1, dz)
    mass[0] = mass[-1] = dz / 2
    h = np.full(nz + 1, H_INITIAL)
    h[0], h[-1] = H_BOTTOM, H_TOP
    stored0 = float(np.sum(mass * theta(h)))
    steps = int(round(END / dt))
    assert abs(steps * dt - END) < 1e-9 * END

    def residual(h, theta_old):
        k = conductivity(h)
        ke = 0.5 * (k[:-1] + k[1:])
        g = (h[1:] - h[:-1]) / dz + 1.0                     # dh/dz + 1, per element
        flux = np.zeros(nz + 1)
        flux[:-1] -= ke * g
        flux[1:] += ke * g
        store = mass * (theta(h) - theta_old) / dt
        return store + flux, store, ke

    inflow_top = inflow_bottom = 0.0
    h_min, h_max, worst_balance, iterations = h.min(), h.max(), 0.0, []
    floor = 64 * np.finfo(float).eps
    for _ in range(steps):
        theta_old = theta(h)
        for it in range(1, ITERATION_LIMIT + 1):
            r, store, ke = residual(h, theta_old)
            ab = np.zeros((3, nz + 1))
            ab[1] += mass * capacity(h) / dt
            kd = ke / dz
            ab[1, :-1] += kd
            ab[1, 1:] += kd
            ab[0, 1:] -= kd
            ab[2, :-1] -= kd
            ab[1, 0] = ab[1, -1] = 1.0                       # prescribed heads: no update at the end rows
            ab[0, 1] = ab[2, 0] = ab[0, -1] = ab[2, -2] = 0.0
            rhs = -r
            rhs[0] = rhs[-1] = 0.0
            delta = solve_banded((1, 1), ab, rhs)
            h = h + delta
            r, store, _ = residual(h, theta_old)
            # The scale of the mass balance: the step's storage rate and boundary rates, floored at rounding.
            scale = max(abs(float(np.sum(store))) + abs(r[0]) + abs(r[-1]),
                        floor * float(np.sum(mass * theta(h))) / dt)
            if np.max(np.abs(delta)) <= HEAD_UPDATE_LIMIT and np.sum(np.abs(r[1:-1])) <= RESIDUAL_LIMIT * scale:
                break
        else:
            raise RuntimeError(f"Picard did not converge in {ITERATION_LIMIT} iterations (nz={nz}, dt={dt})")
        iterations.append(it)
        # The residual of a prescribed-head row is the inflow there (positive into the column).
        inflow_top += dt * r[-1]
        inflow_bottom += dt * r[0]
        balance = abs(float(np.sum(store)) - r[0] - r[-1]) / scale
        worst_balance = max(worst_balance, balance)
        h_min, h_max = min(h_min, h.min()), max(h_max, h.max())
    th = theta(h)
    stored = float(np.sum(mass * th)) - stored0
    return dict(z=z, h=h, theta=th, inflow_top=inflow_top, inflow_bottom=inflow_bottom, stored=stored,
                front=front_depth(z, th), h_min=float(h_min), h_max=float(h_max), worst_balance=worst_balance,
                iterations=(min(iterations), max(iterations), float(np.mean(iterations))))


def front_depth(z, th):
    """Depth below the top of the highest point where theta rises through the mean of theta(-10 m), theta(-0.75 m)."""
    crossing = 0.5 * float(theta(np.array(H_INITIAL)) + theta(np.array(H_TOP)))
    i = np.nonzero((th[:-1] < crossing) & (th[1:] >= crossing))[0][-1]
    zf = z[i] + (crossing - th[i]) / (th[i + 1] - th[i]) * (z[i + 1] - z[i])
    return float(LENGTH - zf)


# --- records (the v1 rules of ../plasmapy/generate_particle_boris.py) ------------------------------------------------

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def build():
    began, cpu0 = time.time(), time.process_time()
    runs = {key: run(*key) for key in LADDER}
    ref = runs[REFERENCE]
    arrays = {
        "elevation": ref["z"], "pressure_head": ref["h"], "water_content": ref["theta"],
        "front_depth": np.array(ref["front"]), "cumulative_inflow_top": np.array(ref["inflow_top"]),
        "cumulative_inflow_bottom": np.array(ref["inflow_bottom"]), "stored_water_change": np.array(ref["stored"]),
        "ladder_cells": np.array([k[0] for k in LADDER], dtype="<i8"),
        "ladder_time_step": np.array([k[1] for k in LADDER]),
        "ladder_front_depth": np.array([runs[k]["front"] for k in LADDER]),
        "ladder_cumulative_inflow": np.array([runs[k]["inflow_top"] + runs[k]["inflow_bottom"] for k in LADDER]),
    }
    arrays = {k: np.ascontiguousarray(v, dtype=v.dtype.newbyteorder("<")) for k, v in arrays.items()}
    units = {"elevation": "m", "pressure_head": "m", "water_content": "1", "front_depth": "m",
             "cumulative_inflow_top": "m", "cumulative_inflow_bottom": "m", "stored_water_change": "m",
             "ladder_cells": "1", "ladder_time_step": "s", "ladder_front_depth": "m", "ladder_cumulative_inflow": "m"}
    inputs = {
        "soil": {"model": "van Genuchten-Mualem, m = 1 - 1/n", "residual_water_content": THETA_R,
                 "saturated_water_content": THETA_S, "alpha_per_m": ALPHA, "n": N_VG, "pore_connectivity": ELL,
                 "saturated_conductivity_m_per_s": KS},
        "column": {"length_m": LENGTH, "z": "up from the bottom; gravity along -z",
                   "initial_pressure_head_m": H_INITIAL, "top_pressure_head_m": H_TOP,
                   "bottom_pressure_head_m": H_BOTTOM, "end_time_s": END,
                   "top_node_at_t0": "the top node takes its prescribed head at t = 0, and the stored water at t = 0 "
                                     "includes it"},
        "unconfirmed": "the column length (100 cm or 30 cm in later sources) and the end time (1 day, 24 h, 60 min "
                       "or 0.25 d) are not confirmed against Celia et al. (1990), which was not read",
        "scheme": {"elements": "1D P1, uniform", "storage": "lumped (row sums: dz at interior nodes, dz/2 at the ends)",
                   "element_conductivity": "arithmetic mean of the two nodal K",
                   "time": "backward Euler, mixed form theta(h_new) - theta(h_old)",
                   "nonlinear": "modified Picard (Celia et al. 1990): K lagged, storage linearized with C = dtheta/dh, "
                                "full mixed residual; banded direct solve",
                   "stop": {"largest_head_update_m": HEAD_UPDATE_LIMIT, "free_row_residual_sum_relative":
                            RESIDUAL_LIMIT, "scale": "max(|step storage rate| + |top rate| + |bottom rate|, "
                            "64 eps sum(m_i theta_i)/dt)", "iteration_limit": ITERATION_LIMIT}},
        "reference_grid": {"cells": REFERENCE[0], "time_step_s": REFERENCE[1], "steps": int(round(END / REFERENCE[1]))},
        "ladder": [{"cells": c, "time_step_s": d} for c, d in LADDER],
        "front": "depth below the top of the highest point where theta rises, going up, through "
                 "(theta(-10 m) + theta(-0.75 m))/2, linear between nodes",
        "inflows": "per unit cross-section (m): the time integral of the residual of each prescribed-head row, "
                   "positive into the column",
        "values": "the profile (elevation, pressure_head, water_content) and the scalars at the end time on the "
                  "reference grid; ladder_* hold the same scheme on the coarser grids, in the order of inputs.ladder",
    }
    ladder_text = "; ".join(f"nz = {c}, dt = {d:g} s: front {runs[(c, d)]['front'] * 100:.3f} cm, inflow "
                            f"{(runs[(c, d)]['inflow_top'] + runs[(c, d)]['inflow_bottom']) * 100:.4f} cm"
                            for c, d in LADDER)
    checks = [
        f"self-convergence ladder (same scheme): {ladder_text}",
        "mass balance on every grid: cumulative boundary inflow over the change of stored water - 1 = "
        + ", ".join(f"{(runs[k]['inflow_top'] + runs[k]['inflow_bottom']) / runs[k]['stored'] - 1:.1e}" for k in LADDER)
        + "; the largest per-step balance defect over the step's scale: "
        + ", ".join(f"{runs[k]['worst_balance']:.1e}" for k in LADDER),
        "range of h over every node and step: " + ", ".join(
            f"[{runs[k]['h_min']:.9f}, {runs[k]['h_max']:.9f}] m" for k in LADDER),
        "Picard iterations per step (min, max, mean): " + ", ".join(
            f"{runs[k]['iterations'][0]}-{runs[k]['iterations'][1]} ({runs[k]['iterations'][2]:.1f})" for k in LADDER),
        f"inflow at the bottom of the reference run {ref['inflow_bottom']:.3e} m "
        "(the dry bottom passes almost nothing)",
    ]
    digest = values_digest(arrays)
    version = metadata.version("scipy")
    threads = os.environ.get("OPENBLAS_NUM_THREADS")
    record = {
        "schema": "openphysics.reference-values/1", "case": "celia1990_vg_1d",
        "physics": "1D infiltration into a dry van Genuchten-Mualem column (Richards equation, mixed form), "
                   "prescribed heads at both ends",
        "comparison": "different-discretization",
        "role": "code-to-code reference by the same author: the engine's scheme in 1D on a finer grid and time step "
                "than the registered 2D strip (nz = 200, dt = 600 s); not a published value and not Celia's figure",
        "references": [{
            "tool": "scipy", "version": version, "build": f"PyPI wheel scipy-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/scipy/scipy",
            "install": {"kind": "pip", "command": "python -m pip install numpy scipy",
                        "lock": "tools/requirements-py312-linux.txt"},
            "settings": {"banded_solver": "scipy.linalg.solve_banded (LAPACK gbsv)", "numpy": np.__version__,
                         "threads": "OPENBLAS_NUM_THREADS=" + str(threads)},
            "discretization": {"kind": "1D P1, lumped storage, element-mean K, backward Euler, modified Picard",
                               "cells": REFERENCE[0], "time_step_s": REFERENCE[1]},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics package imported; soil laws and assembly written in this script"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIR",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": "cpu, NumPy and SciPy"},
        "cost": {"compile_s": None, "compute_s": round(time.process_time() - cpu0, 2),
                 "wall_time_s": round(time.time() - began, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": int(threads) if threads and threads.isdigit() else None,
                 "not_measured": ["compile time"]},
        "inputs": inputs,
        "matched": ["the engine's registered scheme in 1D: P1, lumped storage, element-mean K, backward Euler in the "
                    "mixed form, modified Picard; the soil, the column and the boundary heads of the registered case"],
        "not_matched": ["1D, not a 2D strip; nz = 800 and dt = 10 s, not nz = 200 and dt = 600 s",
                        "the stopping rule is this script's (inputs.scheme.stop), not the engine's"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["Celia et al. (1990)'s own figure and grid (the paper was not read)", "macOS and Windows"],
        "values": [{"name": n, "unit": units[n], "dtype": a.dtype.str, "shape": list(a.shape),
                    "data": a.ravel().tolist()} for n, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator"},
        "regeneration": [],
    }
    if record["cost"]["threads"] is None:
        record["not_recorded"]["cost.threads"] = "OPENBLAS_NUM_THREADS was not set; source: generator"
    return record, arrays, runs


def compare(new, stored_path):
    """Per-array bitwise comparison with the stored record; returns the list of differences."""
    old = json.loads(stored_path.read_text(encoding="utf-8"))
    out = []
    if old["inputs"] != new["inputs"]:
        out.append("inputs differ")
    olds = {v["name"]: v for v in old["values"]}
    for v in new["values"]:
        o = olds.pop(v["name"], None)
        if o is None:
            out.append(f"{v['name']}: not in the stored record")
            continue
        a, b = np.asarray(v["data"], v["dtype"]), np.asarray(o["data"], o["dtype"])
        if v["dtype"] != o["dtype"] or v["shape"] != o["shape"] or a.tobytes() != b.tobytes():
            gap = float(np.max(np.abs(a - b))) if a.shape == b.shape else float("nan")
            out.append(f"{v['name']}: differs, largest difference {gap:.3e}")
        else:
            print(f"  {v['name']}: identical")
    out.extend(f"{name}: only in the stored record" for name in olds)
    return out


def main(out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    record, arrays, runs = build()
    for c, d in LADDER:
        r = runs[(c, d)]
        print(f"nz={c:4d} dt={d:5g} s: front {r['front'] * 100:.4f} cm, inflow top {r['inflow_top'] * 100:.5f} cm, "
              f"bottom {r['inflow_bottom'] * 100:.2e} cm, stored {r['stored'] * 100:.5f} cm, worst step balance "
              f"{r['worst_balance']:.1e}, h in [{r['h_min']:.6f}, {r['h_max']:.6f}] m, Picard {r['iterations']}")
    path = out_dir / NAME
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes;", record["cost"]["wall_time_s"], "s")
    stored = HERE / NAME
    if stored.exists() and stored.resolve() != path.resolve():
        differences = compare(record, stored)
        for line in differences:
            print("DIFFERENCE", line)
        if differences:
            sys.exit(1)
        print("identical to the stored record")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
