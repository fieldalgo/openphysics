# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""PlasmaPy Boris steps of protons in uniform fields (registered check P13).

    python tests/galerkin/reference_values/plasmapy/generate_particle_boris.py OUTPUT_DIRECTORY

writes particle_boris.json (openphysics.reference-values/1). Run it in a separate environment with PlasmaPy
2026.2.0; nothing from openphysics is imported.

``BorisIntegrator.push`` holds the position at whole and the velocity at half steps. galerkin's step is half a
drift, the velocity update and half a drift, so its middles are PlasmaPy's positions: PlasmaPy starts at
x0 + v0 dt/2 with v0, and after n pushes its velocity is galerkin's and its position is half a drift further.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np
from plasmapy.simulation.particle_integrators import BorisIntegrator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_particle_boris.py"
CONSUMER = "tests/galerkin/test_reference_particle_tracing.py"

CHARGE, MASS = 1.602176634e-19, 1.67262192595e-27
ELECTRIC, MAGNETIC = (2.0e3, -1.0e3, 5.0e2), (0.02, 0.05, 0.1)
STEP, STEPS = 2.0e-8, 400


def particles():
    k = np.arange(8)
    return (0.01 * np.column_stack([k - 3.5, 0.5 * k, -0.3 * k]),
            1.0e5 * np.column_stack([np.cos(k), np.sin(k), 0.5 * np.cos(2 * k)]))


def push():
    x, v = particles()
    x = x + 0.5 * STEP * v
    e, b = np.tile(ELECTRIC, (len(x), 1)), np.tile(MAGNETIC, (len(x), 1))
    for _ in range(STEPS):
        x, v = BorisIntegrator.push(x=x, v=v, B=b, E=e, q=CHARGE, m=MASS, dt=STEP)
    return x - 0.5 * STEP * v, v


# --- records (the v1 rules of ../scikit-fem/generate_acoustics3d.py) -------------------------------------------------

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


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    began = time.time()
    x, v = push()
    arrays = {"position": np.ascontiguousarray(x), "velocity": np.ascontiguousarray(v)}
    units = {"position": "m", "velocity": "m/s"}
    inputs = {
        "particle_charge_c": CHARGE, "particle_mass_kg": MASS, "electric_field_v_per_m": list(ELECTRIC),
        "magnetic_flux_density_t": list(MAGNETIC), "time_step_s": STEP, "steps": STEPS,
        "particles": "k = 0..7: position 0.01 (k - 3.5, k/2, -0.3 k) m, velocity 1e5 (cos k, sin k, cos(2k)/2) m/s",
        "values": "position and velocity at the end, the position brought back half a drift",
    }
    digest = values_digest(arrays)
    version = metadata.version("plasmapy")
    record = {
        "schema": "openphysics.reference-values/1", "case": "particle_boris",
        "physics": "non-relativistic protons in uniform electric and magnetic fields",
        "comparison": "same-discretization",
        "role": "code-to-code check of the implementation: both take Boris steps; the scheme itself is checked against "
                "closed forms",
        "references": [{
            "tool": "plasmapy", "version": version, "build": f"PyPI wheel plasmapy-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/PlasmaPy/PlasmaPy",
            "install": {"kind": "pip", "command": f"python -m pip install plasmapy=={version}",
                        "lock": "none; a separate environment"},
            "settings": {"integrator": "plasmapy.simulation.particle_integrators.BorisIntegrator.push"},
            "discretization": {"kind": "Boris steps, position at whole and velocity at half steps"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(time.time() - began, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["fields, charge, mass, step, start and the Boris update"],
        "not_matched": ["galerkin finds each particle in a mesh; PlasmaPy has none here"],
        "reference_self_check": [], "failed_or_discarded": [], "not_run": ["macOS and Windows"],
        "values": [{"name": n, "unit": units[n], "dtype": a.dtype.str, "shape": list(a.shape), "data": a.ravel().tolist()}
                   for n, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "not logged; source: generator"},
        "regeneration": [],
    }
    path = out / "particle_boris.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main(sys.argv[1])
