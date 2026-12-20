# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for 3D minimum compliance at a fixed density (P1 tetrahedra).

    python tests/galerkin/reference_values/scikit-fem/generate_topology_optimization3d.py OUTPUT_DIRECTORY

writes topology_optimization3d_fixed_density.json (openphysics.reference-values/1) and its NPZ payload
topology_optimization3d_fixed_density.npz (written with fixed zip timestamps, uncompressed): the compliance
C = F . u and the element sensitivities dC/drho_e = -E'(rho_e) u_e^T k_e u_e (k_e at unit Young's modulus)
of a cantilever 3 m x 1 m x 0.5 m with a fixed nonuniform density, SIMP p = 3, E_0 = 200e9 Pa,
E_min = 1e-9 E_0, nu = 0.3, clamped on x = 0 and loaded by the traction (0, -1e6, 0) Pa on x = 3.

Mesh: the Kuhn subdivision of 24 x 8 x 4 cubes into 6 tetrahedra each (the published rule of
galerkin.mesh3d.box_mesh, written again here in NumPy: nodes in (i, j, k) order, k fastest; the
tetrahedra of each cube follow the 3! axis orders of itertools.permutations, all cubes for one order
before the next). Density: rho_e = 0.5 + 0.3 sin(2 pi x/3) cos(pi y) cos(2 pi z) at each centroid.
Elements: scikit-fem ElementVector(ElementTetP1) with the moduli per element from an ElementTetP0 field;
the traction is a facet linear form on the x = 3 facets; supports by skfem.condense; SuperLU solve.
Nothing from openphysics is imported.
"""
import hashlib
import json
import platform
import resource
import subprocess
import io
import sys
import time
import zipfile
from datetime import datetime, timezone
from itertools import permutations
from pathlib import Path

import numpy as np
import scipy
import skfem
from skfem.helpers import ddot, sym_grad, trace, eye

L, H, W = 3.0, 1.0, 0.5
NX, NY, NZ = 24, 8, 4
E0, NU, P, RATIO = 200e9, 0.3, 3.0, 1e-9
TRACTION = np.array([0.0, -1e6, 0.0])
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_topology_optimization3d.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_topology_optimization3d.py"


def kuhn_box():
    x, y, z = np.linspace(0.0, L, NX + 1), np.linspace(0.0, H, NY + 1), np.linspace(0.0, W, NZ + 1)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i*(NY + 1) + j)*(NZ + 1) + k

    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(NX), np.arange(NY), np.arange(NZ), indexing="ij"))
    cubes = NX*NY*NZ
    tets = np.empty((6*cubes, 4), dtype=int)
    for p, order in enumerate(permutations(range(3))):
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        for v, d in enumerate(step):
            tets[p*cubes:(p + 1)*cubes, v] = nid(I + d[0], J + d[1], K + d[2])
    return nodes, tets


def density(centroids):
    x, y, z = centroids.T
    return 0.5 + 0.3*np.sin(2*np.pi*x/L)*np.cos(np.pi*y)*np.cos(2*np.pi*z)


def unit_stress(strain):
    lam, mu = NU/((1 + NU)*(1 - 2*NU)), 1/(2*(1 + NU))
    return 2*mu*strain + lam*eye(trace(strain), 3)


@skfem.BilinearForm
def stiffness(u, v, w):
    return w["E"]*ddot(unit_stress(sym_grad(u)), sym_grad(v))


@skfem.LinearForm
def traction_load(v, w):
    return TRACTION[0]*v[0] + TRACTION[1]*v[1] + TRACTION[2]*v[2]


@skfem.Functional
def unit_energy(w):
    strain = sym_grad(w["u"])
    return ddot(unit_stress(strain), strain)


def canonical_hash(nodes, tets):
    """Per tetrahedron its 4 vertices sorted lexicographically (12 values), rows sorted lexicographically,
    SHA-256 of the (T, 12) float64 C-order bytes."""
    rows = sorted(tuple(np.array(sorted(map(tuple, nodes[t]))).ravel()) for t in tets)
    return hashlib.sha256(np.ascontiguousarray(rows, dtype=np.float64).tobytes()).hexdigest()


def compute():
    nodes, tets = kuhn_box()
    mesh = skfem.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T))
    element = skfem.ElementVector(skfem.ElementTetP1())
    basis = skfem.Basis(mesh, element, intorder=2)
    zero = basis.with_element(skfem.ElementTetP0())
    centroids = nodes[tets].mean(axis=1)
    rho = density(centroids)
    modulus = RATIO*E0 + rho**P*(E0 - RATIO*E0)
    K = skfem.asm(stiffness, basis, E=zero.interpolate(modulus))
    right = mesh.facets_satisfying(lambda x: np.isclose(x[0], L), boundaries_only=True)
    facet = skfem.FacetBasis(mesh, element, facets=right, intorder=2)
    F = skfem.asm(traction_load, facet)
    clamped = basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
    u = skfem.solve(*skfem.condense(K, F, D=clamped))
    residual = np.linalg.norm((K @ u - F)[np.setdiff1d(np.arange(len(F)), clamped)])/np.linalg.norm(F)
    compliance = float(F @ u)
    energy = unit_energy.elemental(basis, u=basis.interpolate(u))
    sensitivity = -P*rho**(P - 1)*(E0 - RATIO*E0)*energy
    return {"nodes": nodes, "tets": tets, "rho": rho, "compliance": compliance, "sensitivity": sensitivity,
            "residual": residual, "facets": int(len(right)), "clamped_dofs": int(len(clamped)),
            "energy_check": abs(float(modulus @ energy) - compliance)/compliance}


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


def write_npz(path, arrays):
    """An uncompressed NPZ archive whose bytes depend on the arrays only (fixed member timestamps)."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED) as archive:
        for name, array in sorted(arrays.items()):
            buffer = io.BytesIO()
            np.lib.format.write_array(buffer, np.ascontiguousarray(array), allow_pickle=False)
            archive.writestr(zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0)), buffer.getvalue())
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    r = compute()
    wall = time.time() - t0
    arrays = {"compliance": np.array([r["compliance"]]), "compliance_sensitivity": r["sensitivity"]}
    vsha = values_digest(arrays)
    payload = out/"topology_optimization3d_fixed_density.npz"
    payload_sha = write_npz(payload, arrays)
    inputs = {"case": "3D cantilever 3 m x 1 m x 0.5 m at a fixed density, P1 tetrahedra",
              "mesh": {"rule": "Kuhn subdivision of 24 x 8 x 4 cubes, 6 tetrahedra per cube (box_mesh order)",
                       "nodes": int(len(r["nodes"])), "tetrahedra": int(len(r["tets"])),
                       "canonical_hash": canonical_hash(r["nodes"], r["tets"])},
              "density": "rho_e = 0.5 + 0.3 sin(2 pi x/3) cos(pi y) cos(2 pi z) at the centroid; no filter",
              "material": {"youngs_modulus_Pa": E0, "poisson_ratio": NU, "penalization_exponent": P,
                           "minimum_stiffness_ratio": RATIO, "law": "E = E_min + rho^p (E_0 - E_min)"},
              "supports": "every displacement component zero on x = 0",
              "load": "traction (0, -1e6, 0) Pa on the x = 3 face",
              "values": "compliance F . u (J); element sensitivities -E'(rho_e) u_e^T k_e u_e (J), element order "
                        "of the mesh rule"}
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "topology_optimization3d_fixed_density",
        "physics": "3D small-strain elasticity with SIMP-interpolated element moduli at a fixed density: compliance "
                   "and its element sensitivities",
        "comparison": "same-discretization",
        "role": "independent code-to-code reference: scikit-fem's own P1-tetrahedron assembly, facet load, "
                "condensation and element energies on the registered mesh rule; written after the product engine's "
                "code but without importing or reading it",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"elements": "ElementVector(ElementTetP1); moduli from an ElementTetP0 field",
                         "quadrature": "intorder 2 in the volume and on the facets (exact for these integrands)",
                         "solver": "skfem.condense and skfem.solve (SciPy SuperLU)"},
            "discretization": {"kind": "P1 tetrahedra, 24 x 8 x 4 Kuhn cubes"}, "arrays": ["*"],
            "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh from the NumPy rule above; own assembly, loads and solve; no openphysics "
                                     "package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__} SuperLU"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["mesh rule (nodes, tetrahedra and their order)", "loads, supports and material data",
                    "SIMP interpolation and its derivative"],
        "not_matched": ["assembly, quadrature points, load integration and the linear solve are scikit-fem's and "
                        "SciPy's"],
        "reference_self_check": [f"relative residual of the free equations {r['residual']:.1e}",
                                 f"sum of E_e times unit element energies against F . u: {r['energy_check']:.1e} "
                                 "relative",
                                 f"{r['facets']} loaded facets, {r['clamped_dofs']} clamped DOFs"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for bitwise determinism"],
        "payload": {"file": payload.name, "format": "npz", "file_sha256": payload_sha, "arrays": sorted(arrays)},
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }
    path = out/"topology_optimization3d_fixed_density.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes;", *record["reference_self_check"], sep="\n  ")


if __name__ == "__main__":
    main(sys.argv[1])
