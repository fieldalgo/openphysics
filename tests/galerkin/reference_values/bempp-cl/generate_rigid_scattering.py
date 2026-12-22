# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored Bempp-cl reference of plane-wave scattering by rigid bodies (same mesh, same P1 space).

Two unit spheres (centres 2.5 m apart, k = 2.5 rad/m) and a unit cube (k = 5 rad/m), rigid, in exp(i k d . x) with
d = (1, 2, 2)/3, exp(-i omega t). Bempp's dense Galerkin operators give the Burton-Miller system
(I/2 - K + alpha W) p = p_inc + alpha dp_inc/dn in continuous P1, alpha = i / max(k, 1/a), a = sqrt(area / 4 pi).
The meshes come from ../../acoustics3d_boundary_cases.py, a test helper of NumPy and SciPy only: no openphysics
package is imported. Quadrature orders 6 and 8 are both solved; order 8 is stored and their difference recorded.

Install the pinned environment beside this file into its own virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_rigid_scattering.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record with its payload OUTPUT.npz: the pressures in single
precision (6e-8 relative) and, for the meshes, node counts and the hash of the triangles. Nothing is written into the
repository unless OUTPUT.json is the record's path there.
"""
import argparse
import datetime
import hashlib
import json
import platform
import subprocess
import sys
import time
from importlib.metadata import version
from pathlib import Path

import bempp_cl.api as bempp
import numpy as np
from bempp_cl.api.operators.boundary import helmholtz, sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import acoustics3d_boundary_cases as cases                                                       # noqa: E402

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_reference_bempp_rigid_scattering.py"
DIRECTION = np.array([1.0, 2.0, 2.0]) / 3.0
CASES = {"two_spheres": (lambda: cases.two_spheres_mesh(4), 2.5), "cube": (lambda: cases.cube_mesh(6), 5.0)}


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


def solve(nodes, triangles, k, order):
    bempp.GLOBAL_PARAMETERS.quadrature.regular = order
    bempp.GLOBAL_PARAMETERS.quadrature.singular = order
    grid = bempp.Grid(nodes.T, triangles.T.astype("uint32"))
    space = bempp.function_space(grid, "P", 1)
    alpha = 1j / max(k, 1.0 / np.sqrt(np.sum(grid.volumes) / (4.0 * np.pi)))

    def dense(operator):
        return np.asarray(operator.weak_form().to_dense())
    options = {"assembler": "dense", "device_interface": "numba"}
    matrix = 0.5 * dense(sparse.identity(space, space, space)) \
        - dense(helmholtz.double_layer(space, space, space, k, **options)) \
        + alpha * dense(helmholtz.hypersingular(space, space, space, k, **options))

    @bempp.complex_callable
    def incident(x, n, domain_index, result):
        d0, d1, d2 = 1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0
        result[0] = np.exp(1j * k * (d0 * x[0] + d1 * x[1] + d2 * x[2])) \
            * (1.0 + 1j * k * alpha * (d0 * n[0] + d1 * n[1] + d2 * n[2]))
    load = bempp.GridFunction(space, dual_space=space, fun=incident).projections(space)
    solution = np.linalg.solve(matrix, load)
    # Bempp numbers P1 degrees of freedom by grid vertex on a closed surface; check instead of assuming
    assert np.array_equal(space.local2global, grid.elements.T)
    return solution


def build(product_commit, payload):
    started = time.perf_counter()
    arrays, checks, meshes = {}, [], {}
    for name, (mesh, k) in CASES.items():
        nodes, triangles = mesh()
        coarse, fine = (solve(nodes, triangles, k, order) for order in (6, 8))
        checks.append(f"{name}: relative change of p between quadrature orders 6 and 8 = "
                      f"{np.linalg.norm(fine - coarse) / np.linalg.norm(fine):.3e}")
        meshes[name] = {"nodes": len(nodes), "triangles_sha256":
                        hashlib.sha256(np.ascontiguousarray(triangles, dtype="<i8").tobytes()).hexdigest()}
        arrays[f"{name}_pressure"] = fine.astype("<c8")
        assert np.all(np.isfinite(fine)), name
    inputs = {"case": "Rigid bodies in a plane wave of 1 Pa, total surface pressure at the nodes (P1 Galerkin)",
              "wavenumber": {name: k for name, (_, k) in CASES.items()}, "direction": DIRECTION.tolist(), "mesh": meshes,
              "time_convention": "exp(-i omega t)", "coupling": "i divided by the larger of k and the inverse equivalent radius sqrt(4 pi over surface area)"}
    vsha = digest(arrays)
    np.savez_compressed(payload, **arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    return {
        "schema": SCHEMA, "case": "bempp_rigid_scattering",
        "physics": "plane-wave scattering by rigid bodies: total surface pressure of the exterior Helmholtz problem",
        "comparison": "same-discretization",
        "role": "code-to-code check of the matrices, singular quadrature and solve on the same mesh and P1 space; the "
                "analytical gates are sphere series and exterior point sources, not these values",
        "references": [{
            "tool": "bempp-cl", "version": version("bempp-cl"),
            "build": f"PyPI wheel bempp-cl-{version('bempp-cl')} (pure Python, numba {version('numba')})",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT", "source": "https://github.com/bempp/bempp-cl",
            "install": {"kind": "pip", "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/bempp-cl/requirements.txt"},
            "settings": {"operators": "helmholtz.double_layer and hypersingular, assembler='dense', device_interface='numba'",
                         "quadrature": "regular = singular = 8"},
            "discretization": {"kind": "continuous P1 Galerkin on the test helper's triangles"},
            "arrays": list(arrays),
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics package imported; meshes from a NumPy test helper"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/bempp-cl/generate_rigid_scattering.py", "sha256": gen_sha,
                      "command": "python generate_rigid_scattering.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64/complex128", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(time.perf_counter() - started, 1),
                 "peak_rss_mb": None, "threads": None,
                 "not_measured": ["compile time", "compute time", "peak memory", "thread count"]},
        "inputs": inputs,
        "matched": ["mesh, P1 space, Burton-Miller equation, coupling, wavenumber, incident wave, exp(-i omega t)"],
        "not_matched": ["quadrature rules of the matrix and of the load"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows"],
        "payload": {"file": payload.name, "format": "npz", "file_sha256": hashlib.sha256(payload.read_bytes()).hexdigest(),
                    "arrays": sorted(arrays)},
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "numba compile not timed; source: generator output",
                         "cost.compute_s": "not timed apart from the wall time; source: generator output",
                         "cost.peak_rss_mb": "not measured; source: generator output",
                         "cost.threads": "not logged; source: generator output"},
        "regeneration": [],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output")
    ap.add_argument("--product-commit", default="unknown")
    args = ap.parse_args(argv)
    record = build(args.product_commit, Path(args.output).with_suffix(".npz"))
    Path(args.output).write_text(json.dumps(record, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
