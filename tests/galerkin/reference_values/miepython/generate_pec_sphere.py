# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored miepython reference of the perfectly conducting sphere (ka = 1).

miepython's Mie series evaluated at fixed angles, held here as plain numbers: this script imports only
miepython and NumPy (no openphysics package), so the reference stays independent. Sphere of size parameter
x = ka = 1, perfect conductor (m = 0), exp(-i omega t) (``miepython.set_time_convention("-")``), amplitudes
S1 and S2 unnormalized (``norm="wiscombe"``: Bohren & Huffman's S1, S2 under exp(-i omega t)), at cos(theta)
= the 16 Gauss-Legendre nodes, +1 and -1; and the scattering efficiency Q_sca (``efficiencies_mx``).

Install the pinned environment beside this file into its own virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_pec_sphere.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record. Nothing is written into the repository unless
OUTPUT.json is the record's path there.
"""
import argparse
import datetime
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import miepython
import numpy as np

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_reference_mie_pec.py"
SIZE_PARAMETER = 1.0


def digest(arrays):
    hsh = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        a = np.asarray(a)
        for part in (name, a.dtype.str, repr(a.shape)):
            hsh.update(part.encode() + b"\0")
        hsh.update(a.tobytes(order="C"))
    return hsh.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def generator_clean(path):
    """True when the generator is tracked and unmodified in its checkout (False if git cannot tell)."""
    try:
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch", path.name], cwd=path.parent,
                                 capture_output=True).returncode == 0
        changed = subprocess.run(["git", "status", "--porcelain", "--", path.name], cwd=path.parent,
                                 capture_output=True, text=True).stdout.strip()
    except OSError:
        return False
    return tracked and not changed


def build(product_commit):
    previous = miepython.set_time_convention("-")
    try:
        mu = np.concatenate([np.polynomial.legendre.leggauss(16)[0], [1.0, -1.0]])
        s1, s2 = miepython.S1_S2(0j, SIZE_PARAMETER, mu, norm="wiscombe")
        qext, qsca, qback, g = miepython.efficiencies_mx(0j, SIZE_PARAMETER)
    finally:
        miepython.set_time_convention(previous)
    arrays, specs = {}, []

    def add(name, unit, a, dtype):
        a = np.ascontiguousarray(np.asarray(a, dtype=dtype))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        spec = {"name": name, "unit": unit, "dtype": dtype, "shape": list(a.shape)}
        if np.iscomplexobj(a):
            spec.update(real=a.real.tolist(), imag=a.imag.tolist())
        else:
            spec["data"] = a.tolist()
        specs.append(spec)

    add("mu", "1", mu, "<f8")
    add("s1", "1", s1, "<c16")
    add("s2", "1", s2, "<c16")
    add("qsca", "1", [qsca], "<f8")
    add("qext", "1", [qext], "<f8")
    inputs = {"case": "Perfectly conducting sphere in a plane wave, Mie amplitudes and scattering efficiency",
              "size_parameter": SIZE_PARAMETER, "refractive_index": "0 (perfect conductor, m.real == 0)",
              "time_convention": "exp(-i omega t)", "normalization": "unnormalized (Bohren & Huffman)",
              "angles": "cos(theta) = the 16 Gauss-Legendre nodes (numpy.polynomial.legendre.leggauss), then 1 and -1"}
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    return {
        "schema": SCHEMA, "case": "miepython_pec_sphere_ka1",
        "physics": "plane-wave scattering by a perfectly conducting sphere: Mie amplitudes S1, S2 and Q_sca",
        "comparison": "same-discretization",
        "role": "code-to-code check of the tests' own PEC Mie series (the same truncated series); the analytical "
                "gates of the radiated-field tests use that series, not these values",
        "references": [{
            "tool": "miepython", "version": miepython.__version__,
            "build": f"PyPI wheel miepython-{miepython.__version__} (pure Python, numba)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT", "source": "https://github.com/scottprahl/miepython",
            "install": {"kind": "pip", "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/miepython/requirements.txt"},
            "settings": {"amplitudes": "miepython.S1_S2(0j, 1.0, mu, norm='wiscombe') under set_time_convention('-')",
                         "efficiencies": "miepython.efficiencies_mx(0j, 1.0)"},
            "discretization": {"kind": "Mie series truncated by miepython's own rule (no mesh)"},
            "arrays": ["mu", "s1", "s2", "qsca", "qext"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/miepython/generate_pec_sphere.py", "sha256": gen_sha,
                      "command": "python generate_pec_sphere.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64/complex128", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": None, "peak_rss_mb": None, "threads": None,
                 "not_measured": ["compile time", "compute time", "wall time", "peak memory", "thread count"]},
        "inputs": inputs,
        "matched": ["size parameter, perfect conductor, exp(-i omega t), unnormalized amplitudes"],
        "not_matched": ["series truncation rule (miepython's against the tests' n = 20)"],
        "reference_self_check": [f"Q_ext - Q_sca = {qext - qsca:.3e} (zero for a lossless sphere)"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows"],
        "values": specs, "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "numba compile not timed; source: generator output",
                         "cost.compute_s": "not timed; source: generator output",
                         "cost.wall_time_s": "not timed; source: generator output",
                         "cost.peak_rss_mb": "not measured; source: generator output",
                         "cost.threads": "not logged; source: generator output"},
        "regeneration": [],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output")
    ap.add_argument("--product-commit", default="unknown")
    args = ap.parse_args(argv)
    record = build(args.product_commit)
    Path(args.output).write_text(json.dumps(record, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
