# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem natural frequencies of a cantilever plate and of a thick cylinder solved as a 3D solid.

    python tests/galerkin/reference_values/scikit-fem/generate_plate_shell_modes.py OUTPUT_DIRECTORY

writes plate_shell_modes.json (openphysics.reference-values/1).

Plate: the unit square clamped at x = 0, the other edges free, h = 0.05, E = 1, nu = 0.3, rho = 1, shear correction
factor 5/6; Reissner-Mindlin energy 1/2 int D [(1 - nu) eps(b):eps(b) + nu (div b)^2] + k G h |grad w - b|^2 and
kinetic energy 1/2 int rho h w'^2 + rho h^3/12 |b'|^2, every unknown P2 and every term fully integrated, on n x n
cells of two triangles, n = 8, 16, 32. Five lowest angular frequencies.

Solid: the cylinder of middle radius 1, wall 0.1 and length 2 with shear diaphragms (the displacement across the
axis is zero on the end faces). One eighth is modelled: 0 <= x <= 1 with u_x = 0 at x = 1, a quarter turn with
symmetry planes. 3D elasticity on ten-node tetrahedra with quadratic geometry (MeshTet2 mapped to the cylinder), n x n cells along
and around, n/8 through the wall, n = 8, 16, 24. Three lowest angular frequencies: one half wave or an odd number of
them along the axis, an even number around.

The extrapolated values take the last two meshes with order 4 (quadratic elements, eigenvalues), an assumption;
every mesh's values are stored so that the change it makes can be judged. Nothing from openphysics is imported.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy
from scipy.sparse.linalg import eigsh
import skfem
from skfem import (Basis, BilinearForm, ElementTetP2, ElementTriP2, ElementVector, MeshTet, MeshTet2, MeshTri)
from skfem.helpers import ddot, div, dot, grad, sym_grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_plate_shell_modes.py"
CONSUMER = "tests/galerkin/test_reference_plate_shell_modes.py"
NU, H_PLATE, H_WALL = 0.3, 0.05, 0.1
SHEAR = 1.0 / (2 * (1 + NU))
PLATE_MESHES, SOLID_MESHES = (8, 16, 32), (8, 16, 24)
TOL = 1e-9


def lowest(k, m, fixed, count):
    free = np.setdiff1d(np.arange(k.shape[0]), fixed)
    kf, mf = k[free][:, free].tocsc(), m[free][:, free].tocsc()
    value, x = eigsh(kf, k=count, M=mf, sigma=0.0, v0=np.random.default_rng(0).standard_normal(len(free)))
    order = np.argsort(value)
    value, x = value[order], x[:, order]
    a, b = kf @ x, (mf @ x) * value
    return np.sqrt(value), float(np.max(np.linalg.norm(a - b, axis=0) / np.linalg.norm(a, axis=0))), len(free)


def plate(n):
    line = np.linspace(0, 1, n + 1)
    basis = Basis(MeshTri.init_tensor(line, line), ElementTriP2() * ElementVector(ElementTriP2()), intorder=4)
    bend = H_PLATE ** 3 / (12 * (1 - NU ** 2))

    @BilinearForm
    def stiffness(w, b, v, c, _):
        gamma, delta = grad(w) - b, grad(v) - c
        return (bend * ((1 - NU) * ddot(sym_grad(b), sym_grad(c)) + NU * div(b) * div(c))
                + 5 / 6 * SHEAR * H_PLATE * dot(gamma, delta))

    @BilinearForm
    def mass(w, b, v, c, _):
        return H_PLATE * w * v + H_PLATE ** 3 / 12 * dot(b, c)

    fixed = basis.get_dofs(lambda x: x[0] < TOL).all()
    return lowest(stiffness.assemble(basis), mass.assemble(basis), fixed, 5)


def solid(n):
    box = MeshTet.init_tensor(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), np.linspace(0, 1, n // 8 + 1))
    flat = MeshTet2.from_mesh(box)
    x, s, t = flat.doflocs
    r, angle = 1.0 + H_WALL * (t - 0.5), s * np.pi / 2
    mesh = MeshTet2(np.stack([x, r * np.cos(angle), r * np.sin(angle)]), flat.t)
    basis = Basis(mesh, ElementVector(ElementTetP2()), intorder=5)
    lame = NU / ((1 + NU) * (1 - 2 * NU))

    @BilinearForm
    def stiffness(u, v, _):
        return lame * div(u) * div(v) + 2 * SHEAR * ddot(sym_grad(u), sym_grad(v))

    @BilinearForm
    def mass(u, v, _):
        return dot(u, v)

    fixed = np.concatenate([
        basis.get_dofs(lambda p: p[0] < TOL).all(["u^2", "u^3"]), basis.get_dofs(lambda p: p[0] > 1 - TOL).all("u^1"),
        basis.get_dofs(lambda p: abs(p[2]) < TOL).all("u^3"), basis.get_dofs(lambda p: abs(p[1]) < TOL).all("u^2")])
    return lowest(stiffness.assemble(basis), mass.assemble(basis), np.unique(fixed), 3)


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def spec(name, unit, array):
    array = np.ascontiguousarray(array)
    return {"name": name, "unit": unit, "dtype": array.dtype.str, "shape": list(array.shape),
            "data": array.ravel().tolist()}


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    arrays, notes = {}, []
    for name, solve, meshes in (("plate", plate, PLATE_MESHES), ("solid", solid, SOLID_MESHES)):
        runs = [solve(n) for n in meshes]
        w = np.array([r[0] for r in runs])
        arrays[f"{name}_angular_frequency"] = w
        arrays[f"{name}_angular_frequency_extrapolated"] = w[-1] + (w[-1] - w[-2]) / ((meshes[-1] / meshes[-2]) ** 4 - 1)
        notes.append(f"{name}: relative residual at most {max(r[1] for r in runs):.1e}; largest relative change from "
                     f"the last mesh to the extrapolated value {np.max(np.abs(w[-1] / arrays[f'{name}_angular_frequency_extrapolated'] - 1)):.1e}; "
                     f"{runs[-1][2]} free unknowns on the last mesh")
    wall = time.time() - t0
    inputs = {
        "case": "cantilever Mindlin plate and one eighth of a thick cylinder with shear diaphragms as a 3D solid",
        "material": {"youngs_modulus": 1.0, "poisson_ratio": NU, "mass_density": 1.0},
        "plate": {"side": 1.0, "thickness": H_PLATE, "shear_correction_factor": "5/6", "clamped": "x = 0",
                  "cells_per_side": list(PLATE_MESHES)},
        "solid": {"middle_radius": 1.0, "wall": H_WALL, "length": 2.0, "cells": list(SOLID_MESHES),
                  "supports": "u_y = u_z = 0 at x = 0; u_x = 0 at x = 1; symmetry planes y = 0 and z = 0"},
        "values": "angular frequency in rad/s, (mesh, mode), and (mode,) extrapolated with order 4",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "plate_shell_modes",
        "physics": "natural frequencies of a cantilever Reissner-Mindlin plate and of a thick cylinder (3D elasticity)",
        "comparison": "different-discretization",
        "role": "independent code-to-code reference stored before the product's values of these cases existed",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "see the module docstring", "quadrature": "intorder 4 (plate), 5 (solid)",
                         "solvers": "SciPy eigsh, shift-invert at 0, fixed start vector"},
            "discretization": {"kind": "P2 deflection and rotation on MeshTri; ElementVector(ElementTetP2) on MeshTet2"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "own meshes, forms and assembly; no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (SuperLU)"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["geometry, material and supports"],
        "not_matched": ["elements and meshes; the solid is 3D elasticity, not a shell theory"],
        "reference_self_check": notes,
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "finer meshes; the order 4 of the extrapolation is assumed"],
        "values": [spec(name, "rad/s", a) for name, a in sorted(arrays.items())],
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }
    path = out / "plate_shell_modes.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", *notes)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
