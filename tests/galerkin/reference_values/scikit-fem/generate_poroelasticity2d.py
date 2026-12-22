# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the 2D poroelasticity registration, gate SK.

    python tests/galerkin/reference_values/scikit-fem/generate_poroelasticity2d.py OUTPUT_DIRECTORY

writes poroelasticity2d.json (openphysics.reference-values/1).

Problem (SI, plane strain, tension positive, p positive in compression). The unit square, the structured rule of
two triangles per cell, (n00, n10, n11) and (n00, n11, n01), on a 6 x 6 grid; region "b" is y > 1/2 and region "a"
the rest. Quasi-static Biot:
    -div(C eps(u) - alpha p I) = f,   d/dt(alpha div u + S p) + div q = Q,   q = -(kappa/mu)(grad p - rho_f g),
with Taylor-Hood P2 u / P1 p; kappa = 1e-12 m^2 in "a" and R(30 deg) diag(1e-12, 1e-13) R^T m^2 in "b". Supports:
u = 0 on the bottom, u_x = 0 on the left; traction (0, -1e4) Pa and p = 0 on the top; inward flux 1e-9 m/s on the
right; body force (0, -2e4) N/m^3; source 1e-8 1/s; gravity rho_f = 1000 kg/m^3, g = (0, -9.81) m/s^2; u = 0 and
p = 0 at t = 0. Two runs on t_k = 0.5 k s: backward Euler for 3 steps, and BDF2 for 4 steps (one backward-Euler
start, then 3 BDF2 steps). And a transient Darcy P2 run on the same mesh and permeability with S = 1e-8 1/Pa: p =
1e4 (1 - y) Pa on the left, 0 on the top, inward flux 1e-9 m/s on the right, gravity, BDF2 for 4 steps from p = 0.

Values are stored with their dof coordinates (the consumer matches by coordinates). Nothing from openphysics is
imported.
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
import scipy.sparse as sp
import scipy.sparse.linalg
import skfem
from skfem import Basis, BilinearForm, ElementTriP1, ElementTriP2, ElementVector, FacetBasis, LinearForm, MeshTri
from skfem.helpers import div, dot, grad, sym_grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_poroelasticity2d.py"
CONSUMER = "tests/galerkin/test_reference_poroelasticity2d.py"

N = 6
E, NU, ALPHA, S, MU = 1e7, 0.25, 0.9, 1e-9, 1e-3
S_DARCY = 1e-8
RHO_F, G = 1000.0, np.array([0.0, -9.81])
TRACTION, BODY, SOURCE, INFLUX = np.array([0.0, -1e4]), np.array([0.0, -2e4]), 1e-8, 1e-9
P_LEFT = 1e4
DT = 0.5
LAM, SHEAR = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
ANGLE = np.pi / 6
ROT = np.array([[np.cos(ANGLE), -np.sin(ANGLE)], [np.sin(ANGLE), np.cos(ANGLE)]])
KAPPA_A = 1e-12 * np.eye(2)
KAPPA_B = ROT @ np.diag([1e-12, 1e-13]) @ ROT.T
TOL = 1e-12


def square_mesh():
    x = np.linspace(0.0, 1.0, N + 1)
    X, Y = np.meshgrid(x, x, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nid = lambda i, j: j * (N + 1) + i                                          # noqa: E731
    tris = []
    for j in range(N):
        for i in range(N):
            tris += [[nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)], [nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)]]
    return nodes, np.array(tris)


def mobility(x):
    """(2, 2, ...) kappa/mu at the points x (2, ...): quadrature points are inside a triangle, never on y = 1/2."""
    upper = x[1] > 0.5
    k = np.where(upper[None, None], KAPPA_B[:, :, None, None], KAPPA_A[:, :, None, None])
    return k / MU


@BilinearForm
def stiffness(u, v, w):
    eu, ev = sym_grad(u), sym_grad(v)
    return LAM * div(u) * div(v) + 2 * SHEAR * (eu[0, 0] * ev[0, 0] + eu[1, 1] * ev[1, 1] + 2 * eu[0, 1] * ev[0, 1])


@BilinearForm
def coupling(p, v, w):                                                          # int alpha p div v
    return ALPHA * p * div(v)


@BilinearForm
def permeation(p, q, w):
    k = mobility(w.x)
    gp, gq = grad(p), grad(q)
    return sum(k[i, j] * gp[j] * gq[i] for i in range(2) for j in range(2))


def storage_form(s):
    @BilinearForm
    def form(p, q, w):
        return s * p * q
    return form


@LinearForm
def gravity_load(q, w):                                                         # int grad q . (kappa/mu) rho_f g
    k = mobility(w.x)
    gq = grad(q)
    return sum(k[i, j] * RHO_F * G[j] * gq[i] for i in range(2) for j in range(2))


@LinearForm
def body_load(v, w):
    return BODY[0] * v[0] + BODY[1] * v[1]


@LinearForm
def traction_load(v, w):
    return TRACTION[0] * v[0] + TRACTION[1] * v[1]


@LinearForm
def source_load(q, w):
    return SOURCE * q


@LinearForm
def influx_load(q, w):
    return INFLUX * q


def facets(mesh, test):
    return mesh.facets_satisfying(test)


def scaled_solve(A, b):
    """A x = b with A scaled symmetrically by 1/sqrt(|diag A|) (mechanics and flow rows differ by ~16 orders of
    magnitude) and three steps of iterative refinement on the unscaled residual."""
    d = 1.0 / np.sqrt(np.abs(A.diagonal()))
    D = sp.diags(d)
    lu = scipy.sparse.linalg.splu((D @ A @ D).tocsc())
    x = d * lu.solve(d * b)
    for _ in range(3):
        x = x + d * lu.solve(d * (b - A @ x))
    return x


def coefficients(scheme, step):
    return (1.0, -1.0, 0.0) if scheme == "backward_euler" or step == 1 else (1.5, -2.0, 0.5)


def biot(mesh, scheme, steps):
    vb = Basis(mesh, ElementVector(ElementTriP2()), intorder=4)
    pb = Basis(mesh, ElementTriP1(), intorder=4)
    top = facets(mesh, lambda x: x[1] > 1 - TOL)
    right = facets(mesh, lambda x: x[0] > 1 - TOL)
    K = stiffness.assemble(vb)
    C = coupling.assemble(pb, vb)                                               # (nu, np): v rows, p columns
    H = permeation.assemble(pb)
    M = storage_form(S).assemble(pb)
    f = body_load.assemble(vb) + traction_load.assemble(FacetBasis(mesh, vb.elem, facets=top, intorder=4))
    g = (gravity_load.assemble(pb) + source_load.assemble(pb)
         + influx_load.assemble(FacetBasis(mesh, pb.elem, facets=right, intorder=4)))
    nu_, np_ = vb.N, pb.N
    fixed_u = np.concatenate([vb.get_dofs(lambda x: x[1] < TOL).all("u^1"),
                              vb.get_dofs(lambda x: x[1] < TOL).all("u^2"),
                              vb.get_dofs(lambda x: x[0] < TOL).all("u^1")])
    fixed_p = pb.get_dofs(lambda x: x[1] > 1 - TOL).all()
    fixed = np.unique(np.concatenate([fixed_u, nu_ + fixed_p]))
    free = np.setdiff1d(np.arange(nu_ + np_), fixed)
    states = [np.zeros(nu_ + np_)]
    residuals = []
    for step in range(1, steps + 1):
        a0, a1, a2 = coefficients(scheme, step)
        prev, older = states[-1], states[-2] if len(states) > 1 else states[-1]
        star = a1 * prev + a2 * older
        A = sp.bmat([[K, -C], [C.T * (a0 / DT), M * (a0 / DT) + H]], format="csr")
        rhs = np.concatenate([f, g - (C.T @ star[:nu_] + M @ star[nu_:]) / DT])
        x = np.zeros(nu_ + np_)
        Aff = A[free][:, free]
        k = int(np.sum(free < nu_))                                              # free mechanics rows come first
        x[free] = scaled_solve(Aff, rhs[free])
        r = Aff @ x[free] - rhs[free]
        residuals.append(float(max(np.linalg.norm(r[:k]) / np.linalg.norm(rhs[free][:k]),
                                   np.linalg.norm(r[k:]) / np.linalg.norm(rhs[free][k:]))))
        states.append(x)
    states = np.array(states)
    return {"states": states, "vb": vb, "pb": pb, "residual": max(residuals)}


def displacement_table(vb, state):
    """(n, 2) coordinates and (n, 2) displacement at the scalar P2 dofs (component 1 dofs and their partners)."""
    d1 = vb.get_dofs().all("u^1")
    d2 = vb.get_dofs().all("u^2")
    return vb.doflocs[:, d1].T, np.column_stack([state[d1], state[d2]])


def darcy(mesh, steps):
    pb = Basis(mesh, ElementTriP2(), intorder=4)
    right = facets(mesh, lambda x: x[0] > 1 - TOL)
    H = permeation.assemble(pb)
    M = storage_form(S_DARCY).assemble(pb)
    g = gravity_load.assemble(pb) + influx_load.assemble(FacetBasis(mesh, pb.elem, facets=right, intorder=4))
    left = pb.get_dofs(lambda x: x[0] < TOL).all()
    top = pb.get_dofs(lambda x: x[1] > 1 - TOL).all()
    values = np.zeros(pb.N)
    values[left] = P_LEFT * (1.0 - pb.doflocs[1, left])                         # 0 at the corner (0, 1), as the top
    fixed = np.unique(np.concatenate([left, top]))
    free = np.setdiff1d(np.arange(pb.N), fixed)
    states = [np.zeros(pb.N)]
    residuals = []
    for step in range(1, steps + 1):
        a0, a1, a2 = coefficients("bdf2", step)
        prev, older = states[-1], states[-2] if len(states) > 1 else states[-1]
        A = (M * (a0 / DT) + H).tocsr()
        rhs = g - M @ (a1 * prev + a2 * older) / DT
        x = values.copy()
        b = rhs[free] - A[free][:, fixed] @ x[fixed]
        Aff = A[free][:, free]
        x[free] = scaled_solve(Aff, b)
        residuals.append(float(np.linalg.norm(Aff @ x[free] - b) / np.linalg.norm(b)))
        states.append(x)
    return pb.doflocs.T, np.array(states), max(residuals)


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
    nodes, tris = square_mesh()
    mesh = MeshTri(nodes.T, tris.T)
    arrays, units = {}, {}
    residuals = {}
    for scheme, steps in (("backward_euler", 3), ("bdf2", 4)):
        r = biot(mesh, scheme, steps)
        vb, pb = r["vb"], r["pb"]
        nu_ = vb.N
        where, _ = displacement_table(vb, r["states"][0])
        u = np.array([displacement_table(vb, s)[1] for s in r["states"]])
        key = "be" if scheme == "backward_euler" else "bdf2"
        arrays[f"biot_{key}_displacement_points"], units[f"biot_{key}_displacement_points"] = where, "m"
        arrays[f"biot_{key}_displacement"], units[f"biot_{key}_displacement"] = u, "m"
        arrays[f"biot_{key}_pressure_points"], units[f"biot_{key}_pressure_points"] = pb.doflocs.T, "m"
        arrays[f"biot_{key}_pore_pressure"], units[f"biot_{key}_pore_pressure"] = r["states"][:, nu_:], "Pa"
        residuals[key] = r["residual"]
    where, p, res = darcy(mesh, 4)
    arrays["darcy_p2_points"], units["darcy_p2_points"] = where, "m"
    arrays["darcy_p2_pore_pressure"], units["darcy_p2_pore_pressure"] = p, "Pa"
    residuals["darcy"] = res
    wall = time.time() - t0
    arrays = {name: np.ascontiguousarray(a, dtype=float) for name, a in arrays.items()}
    inputs = {
        "case": "2D poroelasticity SK: unit square, 6 x 6 cells of two triangles (n00, n10, n11), (n00, n11, n01); "
                "region b is y > 1/2",
        "material": {"youngs_modulus": E, "poisson_ratio": NU, "biot_coefficient": ALPHA,
                     "storage_coefficient": S, "dynamic_viscosity": MU,
                     "permeability_a": KAPPA_A.tolist(), "permeability_b": KAPPA_B.tolist(),
                     "darcy_storage_coefficient": S_DARCY},
        "loads": {"traction_top": TRACTION.tolist(), "body_force_density": BODY.tolist(),
                  "fluid_source_density": SOURCE, "inward_volumetric_flux_right": INFLUX,
                  "fluid_mass_density": RHO_F, "gravitational_acceleration": G.tolist(),
                  "darcy_prescribed_left": "1e4 (1 - y) Pa"},
        "supports": "Biot: u = 0 bottom, u_x = 0 left, p = 0 top; Darcy P2: p = 1e4 (1 - y) left, p = 0 top",
        "time": {"dt": DT, "biot_be_steps": 3, "biot_bdf2_steps": 4, "darcy_bdf2_steps": 4,
                 "bdf2_start": "one backward-Euler step"},
        "values": "index 0 is the initial state (zero); displacement (steps+1, n, 2) at the P2 dofs listed in "
                  "*_displacement_points; pressure (steps+1, n) at *_pressure_points (the P1 nodes) and the Darcy P2 "
                  "dofs at darcy_p2_points",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "poroelasticity2d",
        "physics": "2D quasi-static Biot consolidation (plane strain, Taylor-Hood) and P2 transient Darcy flow, "
                   "two regions with anisotropic permeability and gravity",
        "comparison": "same-discretization",
        "role": "independent code-to-code reference, blind to the product: scikit-fem on the registered mesh rule "
                "with its own P2/P1 assembly, quadrature and monolithic solves; the product's values are compared in "
                "the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "lambda div u div v + 2 G eps(u):eps(v); alpha p div v; (kappa/mu) grad p . grad q; "
                                  "S p q; grad q . (kappa/mu) rho_f g; f . v; t . v on the top; Q q; q_in q on the right",
                         "quadrature": "intorder 4", "time": "BE; BDF2 after one BE step",
                         "solvers": "SciPy splu (SuperLU) on the free rows of the monolithic step matrix, scaled "
                                    "symmetrically by 1/sqrt(|diagonal|), three refinement steps"},
            "discretization": {"kind": "ElementVector(ElementTriP2) and ElementTriP1 (Biot), ElementTriP2 (Darcy) "
                                       "on MeshTri"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh from the registered NumPy rule; own assembly and solves; no openphysics "
                                     "package imported"},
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
        "matched": ["registered geometry, materials, loads, supports and time steps",
                    "registered mesh rule and regions", "Taylor-Hood P2/P1 and P2 elements", "BE and BDF2 coefficients"],
        "not_matched": ["assembly, quadrature and solvers are scikit-fem's and SciPy's (the product equilibrates and "
                        "refines in long double)"],
        "reference_self_check": [f"relative residual of the free rows (mechanics and flow rows apart for Biot), largest over the steps: "
                                 f"BE {residuals['be']:.1e}, BDF2 {residuals['bdf2']:.1e}, Darcy {residuals['darcy']:.1e}"],
        "failed_or_discarded": ["a first version solved the unscaled monolithic step with spsolve; it differed from "
                                "the product by 1.4e-7 of the pressure span and 5.7e-9 of the displacement span, "
                                "the rounding of a matrix whose mechanics and flow rows differ by ~16 orders of "
                                "magnitude (its pressure rows carried a relative residual far above 1e-14). It was "
                                "replaced, after that comparison, by the scaled and refined solve recorded here; "
                                "the forms, mesh and data were not changed"],
        "not_run": ["macOS and Windows", "a repeated run for bitwise determinism", "finer meshes"],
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
    path = out / "poroelasticity2d.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", record["reference_self_check"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
