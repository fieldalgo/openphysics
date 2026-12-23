# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Clawpack values of the four-quadrant Riemann problem (Lax and Liu 1998, configuration 3) for
tests/galerkin/test_crosscheck_compressible_flow_clawpack.py (gate X1).

Run in its own environment (requirements.txt here; Clawpack builds from its sdist and needs gfortran), never by
the tests, from the repository root:

    python tests/galerkin/reference_values/clawpack/generate_lax_liu3.py OUTPUT_DIRECTORY [--cells 1200]

writes lax_liu3.json (openphysics.reference-values/1) and its payload lax_liu3_density.npz into OUTPUT_DIRECTORY,
then compares every array with the stored record beside this file, if there is one, and exits nonzero on any
difference. It never writes into tests/.

PyClaw ClawSolver2D with the HLLE Riemann solver of clawpack.riemann (euler_hlle_2D), no transverse corrections
(as PyClaw's own HLLE quadrants example), the default minmod limiter, desired CFL 0.4, extrapolation boundaries,
gamma = 1.4, on [0, 1]^2 to t = 0.3. The quadrant states, (rho, u, v, p), with the interfaces at x = y = 0.5:
upper right (1.5, 0, 0, 1.5), upper left (0.5323, 1.206, 0, 0.3), lower left (0.138, 1.206, 1.206, 0.029),
lower right (0.5323, 0, 1.206, 0.3), at the precision of PyClaw's quadrants example. The density is stored as the
averages of blocks of cells on a 400 x 400 grid (3 x 3 blocks for 1200 cells per side), float32. Nothing from
openphysics is imported; the record digests are computed here with the published v1 rules.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = "tests/galerkin/reference_values/clawpack/generate_lax_liu3.py"
CONSUMER = "tests/galerkin/test_crosscheck_compressible_flow_clawpack.py"
RECORD, PAYLOAD = "lax_liu3.json", "lax_liu3_density.npz"
RHO_MID, SPEED = 0.532258064516129, 1.206045378311055
STATES = {"upper_right": (1.5, 0.0, 0.0, 1.5), "upper_left": (RHO_MID, SPEED, 0.0, 0.3),
          "lower_left": (0.137992831541219, SPEED, SPEED, 0.029032258064516), "lower_right": (RHO_MID, 0.0, SPEED, 0.3)}
END_TIME, GAMMA, STORED = 0.3, 1.4, 400


def run(cells):
    block = cells // STORED
    if block * STORED != cells:
        raise ValueError(f"cells per side must be a multiple of {STORED}")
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
    coarse = final.reshape(STORED, block, STORED, block).mean(axis=(1, 3)).astype(np.float32)
    return coarse, {"steps": int(solver.status["numsteps"]), "seconds": seconds,
                    "min_density": float(final.min()), "max_density": float(final.max())}


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.ascontiguousarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def write_payload(path, arrays):
    # fixed zip timestamps, so equal arrays give equal file bytes
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, array in sorted(arrays.items()):
            info = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            with archive.open(info, "w") as handle:
                np.lib.format.write_array(handle, np.ascontiguousarray(array), allow_pickle=False)


def record(arrays, cells, stats, payload_sha, self_check):
    import clawpack
    import scipy
    vsha = values_digest(arrays)
    inputs = {
        "case": "Lax and Liu (1998) four-quadrant Riemann problem, configuration 3, on [0, 1]^2 to t = 0.3",
        "gamma": GAMMA, "end_time": END_TIME, "interfaces": "x = 0.5 and y = 0.5",
        "states_rho_u_v_p": {k: list(s) for k, s in STATES.items()},
        "boundaries": "zero-order extrapolation on all four sides",
        "cells_per_side": cells, "block_average": cells // STORED, "stored_grid": [STORED, STORED],
        "layout": "density[i, j] is the mean over a block of cells, at x = (i + 1/2)/400, y = (j + 1/2)/400",
    }
    generated = os.environ.get("SOURCE_DATE_EPOCH")
    stamp = (datetime.fromtimestamp(int(generated), timezone.utc) if generated else datetime.now(timezone.utc))
    return {
        "schema": "openphysics.reference-values/1",
        "case": "lax_liu3",
        "physics": "2D Euler equations of an ideal gas, four-quadrant Riemann problem (Lax and Liu 1998, "
                   "configuration 3), density at t = 0.3",
        "comparison": "different-discretization",
        "role": "report-only code-to-code value: a fine Clawpack (PyClaw, HLLE, unsplit, minmod) solution on "
                "squares, compared in the consumer with the product's finite-volume solution on triangles",
        "references": [{
            "tool": "clawpack", "version": clawpack.__version__,
            "build": f"sdist clawpack-{clawpack.__version__}.tar.gz built locally with gfortran "
                     f"(meson-python, pip build isolation)",
            "modified": {"value": False, "description": "unmodified PyPI sdist"},
            "license": "BSD-3-Clause", "source": "https://github.com/clawpack/clawpack",
            "install": {"kind": "pip",
                        "command": "python -m pip install --require-hashes -r "
                                   "tests/galerkin/reference_values/clawpack/requirements.txt",
                        "lock": "tests/galerkin/reference_values/clawpack/requirements.txt"},
            "settings": {"solver": "pyclaw.ClawSolver2D(riemann.euler_hlle_2D)", "transverse_waves": 0,
                         "limiter": "minmod (PyClaw default)", "cfl_desired": 0.4, "cfl_max": 0.5,
                         "boundaries": "pyclaw.BC.extrap"},
            "discretization": {"kind": "uniform squares, cell-centred finite volume, wave propagation",
                               "cells_per_side": cells},
            "arrays": ["density"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "initial states and grid are the generator's own; no openphysics package "
                                     "imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")
                                               .replace(b"\r", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIR --cells {cells}",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": stamp.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64 computation, float32 stored",
                        "backend/device": f"cpu, Clawpack {clawpack.__version__} Fortran kernels (gfortran), "
                                          f"SciPy {scipy.__version__}"},
        "cost": {"compile_s": None, "compute_s": round(stats["seconds"], 1), "wall_time_s": round(stats["wall"], 1),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": 1, "not_measured": ["compile time of the sdist build"]},
        "inputs": inputs,
        "matched": ["registered initial states, interfaces, gamma, end time and extrapolation boundaries"],
        "not_matched": ["Clawpack uses squares with an unsplit HLLE wave-propagation scheme and the minmod "
                        "limiter; the product uses triangles, HLLC, a Venkatakrishnan limiter and SSP-RK3",
                        "extrapolation where gas enters is exact on Clawpack's squares, not on split triangles"],
        "reference_self_check": self_check,
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "other resolutions than the stored one (a 400 x 400 run was used only "
                    "to try the generator)", "other limiters or transverse corrections"],
        "payload": {"file": PAYLOAD, "format": "npz", "file_sha256": payload_sha, "arrays": sorted(arrays)},
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "the sdist build was not timed; source: generator"},
        "regeneration": [],
    }


def compare(arrays, stored_dir):
    stored = stored_dir / RECORD
    if not stored.exists():
        print(f"no stored record at {stored.relative_to(ROOT).as_posix()}; nothing compared")
        return 0
    old = json.loads(stored.read_text(encoding="utf-8"))
    with np.load(stored_dir / old["payload"]["file"], allow_pickle=False) as data:
        previous = {name: data[name] for name in data.files}
    status = 0
    for name in sorted(set(arrays) | set(previous)):
        a, b = arrays.get(name), previous.get(name)
        if a is None or b is None or a.dtype != b.dtype or a.shape != b.shape:
            print(f"{name}: missing or different dtype/shape")
            status = 1
            continue
        diff = np.abs(a.astype(np.float64) - b.astype(np.float64))
        print(f"{name}: max |difference| {diff.max():.3e}, {int(np.count_nonzero(diff))} entries differ")
        status |= int(diff.max() > 0)
    return status


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output_dir")
    parser.add_argument("--cells", type=int, default=1200)
    parser.add_argument("--self-check", action="append", default=[],
                        help="a self-check line to record (for example a bitwise comparison with an earlier run)")
    args = parser.parse_args()
    out = Path(args.output_dir).resolve()
    if out == HERE or HERE in out.parents:
        raise SystemExit("write to a temporary directory, not into tests/")
    out.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    coarse, stats = run(args.cells)
    stats["wall"] = time.perf_counter() - start
    arrays = {"density": coarse}
    write_payload(out / PAYLOAD, arrays)
    payload_sha = hashlib.sha256((out / PAYLOAD).read_bytes()).hexdigest()
    checks = [f"{stats['steps']} time steps; full-resolution density between {stats['min_density']:.15g} and "
              f"{stats['max_density']:.15g} (positive)", *args.self_check]
    rec = record(arrays, args.cells, stats, payload_sha, checks)
    (out / RECORD).write_text(json.dumps(rec, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: rec[k] for k in ("generated_utc", "environment", "cost", "values_sha256")}, indent=1))
    return compare(arrays, HERE)


if __name__ == "__main__":
    sys.exit(main())
