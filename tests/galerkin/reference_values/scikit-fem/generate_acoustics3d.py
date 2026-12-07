# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the registered 3D acoustics cases (Helmholtz, exp(-i w t)).

    python tests/galerkin/reference_values/scikit-fem/generate_acoustics3d.py OUTPUT_DIRECTORY

writes acoustics3d_box_modes.json, acoustics3d_tube_p1.json, acoustics3d_tube_p2.json,
acoustics3d_shell_p1.json and acoustics3d_shell_p2.json (openphysics.reference-values/1).

Equation: -div((1/rho) grad p) - w^2/(rho c^2) p = 0. Weak form with the outward normal n:
K p - w^2 M p = sum over boundaries of int (1/rho) dp/dn q, K = int (1/rho) grad p . grad q,
M = int p q/(rho c^2). Normal velocity: dp/dn = i w rho v_n gives the load i w int v_n q. Impedance:
dp/dn = i w rho p / Z gives the term -(i w / Z) int p q on the left. Hard walls: nothing.

Elements: scikit-fem ElementTetP1 and ElementTetP2 (straight 10-node tetrahedra: edge nodes at the
midpoints of the linear mesh's edges) on the meshes of acoustics3d_meshes.py. Quadrature: intorder
2p in the volume and on the faces, exact for every polynomial integrand (stiffness degree 2p - 2, mass
2p, face mass 2p, face load p). Solvers: dense scipy.linalg.eigh (generalized, symmetric) for the
eigenvalues; scipy.sparse.linalg.splu (SuperLU) for the complex systems. Nothing from openphysics is
imported: the meshes come from the NumPy rules of the registration, and the record digests below are
recomputed here with the published v1 rules (name/NUL/dtype/NUL/shape/NUL/bytes; canonical JSON).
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
import scipy.linalg
import scipy.sparse.linalg
import skfem
from skfem.helpers import dot, grad

sys.path.insert(0, str(Path(__file__).resolve().parent))
import acoustics3d_meshes as meshes  # noqa: E402

RHO, C, V0 = 1.2, 343.0, 1e-3
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_acoustics3d.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_acoustics3d.py"


# --- forms -----------------------------------------------------------------------------------------

@skfem.BilinearForm
def stiffness(u, v, w):
    return dot(grad(u), grad(v)) / RHO


@skfem.BilinearForm
def mass(u, v, w):
    return u * v / (RHO * C ** 2)


@skfem.BilinearForm
def face_mass(u, v, w):
    return u * v


@skfem.LinearForm
def face_load(v, w):
    return v


def element(order):
    return skfem.ElementTetP1() if order == 1 else skfem.ElementTetP2()


def skfem_mesh(nodes, tets):
    return skfem.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(meshes.oriented(nodes, tets).T))


def canonical_dofs(basis):
    """DOF coordinates (n, 3) and the permutation that sorts them lexicographically by (x, y, z)."""
    x = basis.doflocs.T
    order = np.lexsort((x[:, 2], x[:, 1], x[:, 0]))
    return x[order], order


# --- (a) hard-wall box ---------------------------------------------------------------------------------

def box_modes(order, s):
    divisions = tuple(d * s for d in ((10, 8, 6) if order == 1 else (5, 4, 3)))
    nodes, tets = meshes.box((1.0, 0.8, 0.6), divisions)
    basis = skfem.Basis(skfem_mesh(nodes, tets), element(order), intorder=2 * order)
    K, M = stiffness.assemble(basis).toarray(), mass.assemble(basis).toarray()
    values, vectors = scipy.linalg.eigh(K, M, subset_by_index=[0, 10])
    # a second solver: sparse shift-invert Lanczos (ARPACK) about (2 pi 150 Hz)^2, to machine tolerance
    Ks, Ms = stiffness.assemble(basis).tocsc(), mass.assemble(basis).tocsc()
    other = np.sort(scipy.sparse.linalg.eigsh(Ks, k=11, M=Ms, sigma=(2 * np.pi * 150.0) ** 2, tol=0,
                                              return_eigenvectors=False))
    other = other[other > 1.0][:10]
    second = np.max(np.abs(np.sqrt(other) - np.sqrt(values[1:])) / np.sqrt(values[1:]))
    residual = max(np.linalg.norm(K @ vectors[:, k] - values[k] * (M @ vectors[:, k]))
                   / (np.linalg.norm(K, 1) * np.linalg.norm(vectors[:, k])) for k in range(11))
    return dict(hash=meshes.canonical_hash(nodes, tets), divisions=divisions, dofs=basis.N,
                zero=values[0], frequencies=np.sqrt(values[1:]) / (2 * np.pi), residual=residual, second=second,
                asymmetry=max(np.max(np.abs(K - K.T)) / np.max(np.abs(K)), np.max(np.abs(M - M.T)) / np.max(np.abs(M))))


# --- (b) tube and (c) octant shell: complex solves -----------------------------------------------------

def solve(basis, omega, velocity_facets, impedance_facets, Z, order):
    """p of K - w^2 M - (i w / Z) B = i w int v_n q over velocity_facets with v_n = -V0 (into the domain)."""
    K, M = stiffness.assemble(basis), mass.assemble(basis)
    fb_z = skfem.FacetBasis(basis.mesh, basis.elem, facets=impedance_facets, intorder=2 * order)
    fb_v = skfem.FacetBasis(basis.mesh, basis.elem, facets=velocity_facets, intorder=2 * order)
    A = (K - omega ** 2 * M).astype(complex) - (1j * omega / Z) * face_mass.assemble(fb_z)
    b = 1j * omega * (-V0) * face_load.assemble(fb_v)
    lu = scipy.sparse.linalg.splu(A.tocsc())
    p = lu.solve(b.astype(complex))
    return p, np.linalg.norm(A @ p - b) / np.linalg.norm(b)


IMPEDANCES = {"Z=rho c": RHO * C, "Z=2 rho c": 2 * RHO * C, "Z=rho c (0.5+0.5i)": RHO * C * (0.5 + 0.5j)}


def tube(order, n):
    nodes, tets = meshes.box((1.0, 0.1, 0.1), (n, 1, 1))
    mesh = skfem_mesh(nodes, tets)
    basis = skfem.Basis(mesh, element(order), intorder=2 * order)
    inlet = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0.0))
    outlet = mesh.facets_satisfying(lambda x: np.isclose(x[0], 1.0))
    omega = 2 * np.pi * 343.0
    coords, perm = canonical_dofs(basis)
    out = dict(hash=meshes.canonical_hash(nodes, tets), dofs=basis.N, coords=coords, p={}, residual={})
    for name, Z in IMPEDANCES.items():
        p, res = solve(basis, omega, inlet, outlet, Z, order)
        out["p"][name], out["residual"][name] = p[perm], res
    return out


def shell(order, s, a=0.1, R=0.5, kR=5.0):
    nodes, tets = meshes.octant_shell(a, R, 2 * s, 4 * s)
    mesh = skfem_mesh(nodes, tets)
    basis = skfem.Basis(mesh, element(order), intorder=2 * order)
    # boundary faces whose three vertices lie on the sphere (a flat face's midpoint does not)
    vertex_r = np.linalg.norm(mesh.p, axis=0)[mesh.facets]                     # (3, n_facets)
    boundary = np.zeros(mesh.facets.shape[1], dtype=bool)
    boundary[mesh.boundary_facets()] = True
    inner = np.flatnonzero(boundary & np.all(np.abs(vertex_r - a) <= 1e-12, axis=0))
    outer = np.flatnonzero(boundary & np.all(np.abs(vertex_r - R) <= 1e-12, axis=0))
    k = kR / R
    p, res = solve(basis, k * C, inner, outer, RHO * C, order)
    coords, perm = canonical_dofs(basis)
    return dict(hash=meshes.canonical_hash(nodes, tets), dofs=basis.N, coords=coords, p=p[perm], residual=res,
                inner_facets=len(inner), outer_facets=len(outer))


# --- records -------------------------------------------------------------------------------------------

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
    entry = {"name": name, "unit": unit, "dtype": array.dtype.str, "shape": list(array.shape)}
    if array.dtype.kind == "c":
        entry["real"], entry["imag"] = array.real.ravel().tolist(), array.imag.ravel().tolist()
    else:
        entry["data"] = array.ravel().tolist()
    return entry


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def record(case, physics, inputs, arrays, units, settings, discretization, self_check, wall, extra_not_run=()):
    arrays = {name: np.ascontiguousarray(a) for name, a in arrays.items()}
    vsha = values_digest(arrays)
    generator_sha = hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return {
        "schema": "openphysics.reference-values/1",
        "case": case,
        "physics": physics,
        "comparison": "same-discretization",
        "role": "independent code-to-code reference, blind to the product: scikit-fem on the registered meshes "
                "(canonical hashes in inputs) with the registered elements, boundary conventions and exact "
                "quadrature; the product's values are compared with these in the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": settings, "discretization": discretization, "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "meshes from the registered NumPy rules (acoustics3d_meshes.py), own assembly "
                                     "and solves; no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR, "sha256": generator_sha,
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64 and complex128",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (LAPACK eigh, SuperLU)"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["registered geometry, medium (c = 343 m/s, rho = 1.2 kg/m^3) and boundary conventions",
                    "registered meshes, identified by the canonical hash",
                    "registered elements: P1 and straight-sided P2 (edge midpoints of the linear mesh)"],
        "not_matched": ["assembly, quadrature points and linear or eigen solvers are scikit-fem's and SciPy's"],
        "reference_self_check": self_check,
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for bitwise determinism", *extra_not_run],
        "values": [spec(name, units[name], a) for name, a in sorted(arrays.items())],
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }


COMMON = {"medium": {"speed_of_sound_m_per_s": C, "density_kg_per_m3": RHO},
          "convention": "exp(-i omega t); dp/dn = i omega rho v_n; dp/dn = i omega rho p/Z (outward normal n)",
          "hash": "per tetrahedron the 4 vertices sorted lexicographically by (x, y, z) (12 values), rows sorted "
                  "lexicographically, SHA-256 of the (T, 12) float64 C-order bytes; P2 by its linear mesh"}
SETTINGS = {"forms": "K = int (1/rho) grad p . grad q, M = int p q/(rho c^2), B = int_face p q, F = int_face q",
            "quadrature": "intorder 2p in the volume and on faces (P1: 2, P2: 4), exact for every integrand",
            "elements": "ElementTetP1, ElementTetP2 (straight edges) on MeshTet"}


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    written = []

    t0 = time.time()
    arrays, units, levels, checks = {}, {}, [], []
    for order in (1, 2):
        for s in (1, 2):
            r = box_modes(order, s)
            name = f"frequency_P{order}_s{s}"
            arrays[name], units[name] = r["frequencies"], "Hz"
            levels.append({"element": f"P{order}", "s": s, "divisions": list(r["divisions"]),
                           "canonical_hash": r["hash"], "dofs": int(r["dofs"])})
            checks.append(f"P{order} s={s}: zero eigenvalue {r['zero']:.1e} (1/s^2); eigen residual "
                          f"max ||K x - lambda M x||/(||K||_1 ||x||) = {r['residual']:.1e}; matrix asymmetry "
                          f"{r['asymmetry']:.1e}; frequencies from sparse shift-invert eigsh within "
                          f"{r['second']:.1e} relative")
    inputs = {**COMMON, "case": "(a) hard-wall box 1.0 x 0.8 x 0.6 m, first 10 non-zero eigenfrequencies (sorted)",
              "mesh_rule": "M-box", "levels": levels,
              "eigen": "dense generalized symmetric eigh of (K, M), the 11 smallest; the zero mode dropped; "
                       "frequency = sqrt(eigenvalue)/(2 pi)"}
    rec = record("acoustics3d_box_modes", "acoustics3d hard-wall cavity eigenfrequencies", inputs, arrays, units,
                 SETTINGS, {"kind": "P1 (10,8,6) s and P2 (5,4,3) s, s = 1, 2; M-box"}, checks, time.time() - t0,
                 ["s = 4 (not among the registered independent levels)"])
    written.append(("acoustics3d_box_modes.json", rec))

    for order, ns in ((1, (20, 40)), (2, (10, 20))):
        t0 = time.time()
        arrays, units, levels, checks = {}, {}, [], []
        for n in ns:
            r = tube(order, n)
            levels.append({"N": n, "divisions": [n, 1, 1], "canonical_hash": r["hash"], "dofs": int(r["dofs"])})
            arrays[f"coordinates_N{n}"], units[f"coordinates_N{n}"] = r["coords"], "m"
            for k, (zname, Z) in enumerate(IMPEDANCES.items()):
                key = f"pressure_N{n}_Z{k}"
                arrays[key], units[key] = r["p"][zname], "Pa"
                checks.append(f"N={n} {zname}: relative residual ||A p - b||/||b|| = {r['residual'][zname]:.1e}")
        inputs = {**COMMON, "case": f"(b) tube 1.0 x 0.1 x 0.1 m, P{order}, f = 343 Hz",
                  "mesh_rule": "M-box (N, 1, 1)", "levels": levels,
                  "boundaries": {"x = 0": "normal velocity v0 = 1e-3 m/s into the tube (+x): dp/dx = i omega rho v0, "
                                          "v_n = -v0 on the outward normal",
                                 "x = 1": "impedance Z", "other faces": "rigid (dp/dn = 0)"},
                  "impedances": {f"Z{k}": {"label": zname, "real_Pa_s_per_m": float(np.real(Z)),
                                           "imag_Pa_s_per_m": float(np.imag(Z))}
                                 for k, (zname, Z) in enumerate(IMPEDANCES.items())},
                  "values": "nodal (DOF) pressure at the coordinates of the same suffix, both sorted "
                            "lexicographically by (x, y, z); P2 DOFs are the vertices and edge midpoints"}
        rec = record(f"acoustics3d_tube_p{order}", "acoustics3d tube with an impedance end", inputs, arrays, units,
                     SETTINGS, {"kind": f"P{order}, N = {', '.join(map(str, ns))}; M-box (N, 1, 1)"}, checks,
                     time.time() - t0)
        written.append((f"acoustics3d_tube_p{order}.json", rec))

    for order in (1, 2):
        t0 = time.time()
        arrays, units, levels, checks = {}, {}, [], []
        for s in (1, 2):
            r = shell(order, s)
            levels.append({"s": s, "N": 2 * s, "M": 4 * s, "canonical_hash": r["hash"], "dofs": int(r["dofs"])})
            arrays[f"coordinates_s{s}"], units[f"coordinates_s{s}"] = r["coords"], "m"
            arrays[f"pressure_s{s}"], units[f"pressure_s{s}"] = r["p"], "Pa"
            checks.append(f"s={s}: relative residual {r['residual']:.1e}; faces found on r = a: {r['inner_facets']}, "
                          f"on r = R: {r['outer_facets']}")
        inputs = {**COMMON, "case": f"(c) pulsating sphere, 1/8 shell a = 0.1 m to R = 0.5 m, kR = 5, P{order}",
                  "mesh_rule": "M-oct(0.1, 0.5; 2s, 4s)", "levels": levels,
                  "boundaries": {"r = a": "radial velocity v0 = 1e-3 m/s outward from the sphere: dp/dr = i k rho c v0",
                                 "r = R": "impedance Z = rho c", "x, y, z = 0": "symmetry (dp/dn = 0)"},
                  "omega_rad_per_s": float(10.0 * C),
                  "values": "nodal (DOF) pressure at the coordinates of the same suffix, both sorted "
                            "lexicographically by (x, y, z); boundary faces are the mesh's flat faces"}
        rec = record(f"acoustics3d_shell_p{order}", "acoustics3d pulsating sphere in a truncated domain", inputs,
                     arrays, units, SETTINGS, {"kind": f"P{order}, s = 1, 2; M-oct"}, checks, time.time() - t0)
        written.append((f"acoustics3d_shell_p{order}.json", rec))

    for name, rec in written:
        (out / name).write_text(json.dumps(rec, separators=(",", ":")) + "\n", encoding="utf-8")
        print(name, (out / name).stat().st_size, "bytes")


if __name__ == "__main__":
    main(sys.argv[1])
