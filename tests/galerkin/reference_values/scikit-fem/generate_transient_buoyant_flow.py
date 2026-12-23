# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the transient buoyant flow 2D registration, check T8.

    python tests/galerkin/reference_values/scikit-fem/generate_transient_buoyant_flow.py OUTPUT_DIRECTORY

writes transient_buoyant_flow.json (openphysics.reference-values/1). Written from the case text and run before the
product computed this case.

Problem (nondimensional, planar, transient): in the fluid
    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0,
and rho_c dT/dt + rho_c u . grad T - div(k grad T) = 0, u = 0 on every wall. Taylor-Hood P2/P1 for (u, p), P2 for
T, plain Galerkin (no stabilization). rho = 1, mu = 0.71, k = rho_c = 1, beta = 1e-3, T_ref = 0.5,
g = (0, -Ra Pr / beta) with Ra = 1e4, Pr = 0.71; T = 1 on x = 0 and T = 0 on x = 1 (every edge); top and bottom
insulated.

Time: dt = 0.01, 20 steps from t = 0. The first step is backward Euler, (x^1 - x^0) / dt; every later step BDF2,
(3 x^{n+1} - 4 x^n + x^{n-1}) / (2 dt), applied to the velocity (with the mass rho) and the temperature (with the
mass rho_c). Each step is solved by full Newton (the time terms add c M to the diagonal blocks, c = 1/dt in the
first step and 3/(2 dt) after) to a free-row residual of 1e-13 of the residual's scale. Initial state: u = 0, T = 1/2
at every P2 dof except those on x = 0 (T = 1) and on x = 1 (T = 0).

Mesh: the unit square, 16 x 16 cells of two triangles (n00, n10, n11) and (n00, n11, n01), node j * 17 + i; then
every triangle whose three vertices lie on the boundary is split at its centroid into (a, b, m), (b, c, m), (c, a, m).

Values at steps 10 and 20 (t = 0.1 and 0.2): velocity at the P2 points, pressure at the P1 nodes (minus its mean
int p / int 1), temperature at every P2 dof, each with its coordinates (the consumer matches by coordinates).
Nothing from openphysics is imported.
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
from scipy.sparse.linalg import splu
import skfem
from skfem import Basis, BilinearForm, ElementTriP1, ElementTriP2, ElementVector, LinearForm, MeshTri
from skfem.helpers import dot, grad, div, ddot, mul, sym_grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_transient_buoyant_flow.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_transient_buoyant_flow.py"

N = 16
RA, PR = 1e4, 0.71
RHO, MU, K, RC, BETA, T_REF = 1.0, PR, 1.0, 1.0, 1e-3, 0.5
G = np.array([0.0, -RA * PR / BETA])
DT, STEPS, STORED = 0.01, 20, (10, 20)
INTORDER = 6
TOLERANCE = 1e-13


def grid():
    x = np.linspace(0.0, 1.0, N + 1)
    X, Y = np.meshgrid(x, x, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    tris = []
    for j in range(N):
        for i in range(N):
            n00, n10, n11, n01 = j * (N + 1) + i, j * (N + 1) + i + 1, (j + 1) * (N + 1) + i + 1, (j + 1) * (N + 1) + i
            tris += [[n00, n10, n11], [n00, n11, n01]]
    return nodes, np.array(tris)


def build():
    nodes, tris = grid()
    on_boundary = (np.isclose(nodes[:, 0], 0) | np.isclose(nodes[:, 0], 1) | np.isclose(nodes[:, 1], 0)
                   | np.isclose(nodes[:, 1], 1))
    out, extra = [], []
    for tri in tris.tolist():
        if all(on_boundary[v] for v in tri):
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out += [[a, b, m], [b, c, m], [c, a, m]]
        else:
            out.append(tri)
    return np.vstack([nodes] + ([np.array(extra)] if extra else [])), np.array(out)


def solve():
    nodes, tris = build()
    mesh = MeshTri(nodes.T, tris.T)
    ub = Basis(mesh, ElementVector(ElementTriP2()), intorder=INTORDER)
    pb = Basis(mesh, ElementTriP1(), intorder=INTORDER)
    tb = Basis(mesh, ElementTriP2(), intorder=INTORDER)
    nu, npr, nt = ub.N, pb.N, tb.N
    wall_u = ub.get_dofs().all()                                   # every boundary facet
    left = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0.0), boundaries_only=True)
    right = mesh.facets_satisfying(lambda x: np.isclose(x[0], 1.0), boundaries_only=True)
    t_left, t_right = tb.get_dofs(facets=left).all(), tb.get_dofs(facets=right).all()
    pin = np.array([0])                                            # enclosed: the pressure is fixed up to a constant

    @BilinearForm
    def viscous(u, v, w):
        return 2 * MU * ddot(sym_grad(u), sym_grad(v))

    @BilinearForm
    def divergence(u, q, w):
        return -q * div(u)

    @BilinearForm
    def mass_u(u, v, w):
        return RHO * dot(u, v)

    @BilinearForm
    def mass_t(T, phi, w):
        return RC * T * phi

    @BilinearForm
    def conv_newton(u, v, w):
        return RHO * dot(mul(grad(u), w.w) + mul(grad(w.w), u), v)

    @BilinearForm
    def buoy_t(T, v, w):                                          # d/dT of rho beta (T - T_ref) g . v
        return RHO * BETA * T * (G[0] * v[0] + G[1] * v[1])

    @BilinearForm
    def heat_tt(T, phi, w):
        return RC * dot(w.w, grad(T)) * phi + K * dot(grad(T), grad(phi))

    @BilinearForm
    def heat_tu(u, phi, w):
        return RC * dot(u, grad(w.T)) * phi

    @LinearForm
    def r_u(v, w):
        return (2 * MU * ddot(sym_grad(w.u), sym_grad(v)) + RHO * dot(mul(grad(w.u), w.u), v)
                - w.p * div(v) + RHO * BETA * (w.T - T_REF) * (G[0] * v[0] + G[1] * v[1]))

    @LinearForm
    def r_p(q, w):
        return -q * div(w.u)

    @LinearForm
    def r_t(phi, w):
        return RC * dot(w.u, grad(w.T)) * phi + K * dot(grad(w.T), grad(phi))

    A_v = viscous.assemble(ub)
    B = divergence.assemble(ub, pb)
    Mu = mass_u.assemble(ub)
    Mt = mass_t.assemble(tb)
    Mb = buoy_t.assemble(tb, ub)
    fixed = np.concatenate([wall_u, nu + pin, nu + npr + np.union1d(t_left, t_right)])

    u0 = np.zeros(nu)
    T0 = np.full(nt, 0.5)
    T0[t_left], T0[t_right] = 1.0, 0.0
    levels_u, levels_T = [u0], [T0]
    p = np.zeros(npr)
    mean = LinearForm(lambda q, w: q).assemble(pb)
    stored, newton = {}, []
    for step in range(1, STEPS + 1):
        if step == 1:
            c, hu, hT = 1.0 / DT, levels_u[-1] / DT, levels_T[-1] / DT
        else:
            c = 1.5 / DT
            hu = (2.0 * levels_u[-1] - 0.5 * levels_u[-2]) / DT
            hT = (2.0 * levels_T[-1] - 0.5 * levels_T[-2]) / DT
        u, T = levels_u[-1].copy(), levels_T[-1].copy()
        T[t_left], T[t_right] = 1.0, 0.0
        norms = []
        for it in range(30):
            uw, Tw, pw = ub.interpolate(u), tb.interpolate(T), pb.interpolate(p)
            R = np.concatenate([r_u.assemble(ub, u=uw, p=pw, T=Tw) + Mu @ (c * u - hu),
                                r_p.assemble(pb, u=uw),
                                r_t.assemble(tb, u=uw, T=Tw) + Mt @ (c * T - hT)])
            free = np.setdiff1d(np.arange(len(R)), fixed)
            scale = max(float(np.max(np.abs(np.concatenate([A_v @ u, B.T @ p, c * (Mu @ u), Mu @ hu])))),
                        float(np.max(np.abs(c * (Mt @ T)))), 1.0)
            norms.append(float(np.max(np.abs(R[free]))) / scale)
            if norms[-1] <= TOLERANCE and it > 0:
                break
            J_uu = c * Mu + A_v + conv_newton.assemble(ub, w=uw)
            J_tt = c * Mt + heat_tt.assemble(tb, w=uw)
            J_tu = heat_tu.assemble(ub, tb, T=Tw)
            J = sp.bmat([[J_uu, B.T, Mb], [B, None, None], [J_tu, None, J_tt]], format="csr")
            Jff = J[free][:, free].tocsc()
            lu = splu(Jff)
            dx = lu.solve(-R[free])
            for _ in range(3):
                dx += lu.solve(-R[free] - Jff @ dx)
            x = np.zeros(len(R))
            x[free] = dx
            u, p, T = u + x[:nu], p + x[nu:nu + npr], T + x[nu + npr:]
        else:
            raise RuntimeError(f"step {step}: Newton stopped at {norms[-1]:.2e}")
        newton.append(norms)
        levels_u, levels_T = (levels_u + [u])[-2:], (levels_T + [T])[-2:]
        if step in STORED:
            stored[step] = (u.copy(), p - (mean @ p) / mean.sum(), T.copy())
    x_dofs = np.concatenate([ub.nodal_dofs[0], ub.facet_dofs[0]])
    y_dofs = np.concatenate([ub.nodal_dofs[1], ub.facet_dofs[1]])
    out = {"velocity_points": ub.doflocs[:, x_dofs].T, "pressure_points": pb.doflocs.T,
           "temperature_points": tb.doflocs.T}
    for step, (u, p, T) in stored.items():
        out[f"step{step}_velocity"] = np.stack([u[x_dofs], u[y_dofs]], axis=1)
        out[f"step{step}_pressure"] = p
        out[f"step{step}_temperature"] = T
    return out, newton, len(nodes), len(tris)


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
    values, newton, n_nodes, n_tris = solve()
    arrays = {name: np.ascontiguousarray(a, dtype=float) for name, a in values.items()}
    units = {name: "1" for name in arrays}
    wall = time.time() - t0
    checks = [f"{n_nodes} nodes, {n_tris} triangles; Newton iterations per step "
              f"{', '.join(str(len(h) - 1) for h in newton)}; final normalized residual per step "
              f"{', '.join(f'{h[-1]:.1e}' for h in newton)}"]
    inputs = {
        "case": "transient buoyant flow 2D T8: unit square, 16 x 16 cells of two triangles (n00, n10, n11), "
                "(n00, n11, n01), node j * 17 + i; triangles with three vertices on the boundary split at the "
                "centroid into (a, b, m), (b, c, m), (c, a, m)",
        "parameters": {"rayleigh": RA, "prandtl": PR, "mass_density": RHO, "dynamic_viscosity": MU,
                       "thermal_conductivity": K, "volumetric_heat_capacity": RC,
                       "isobaric_expansion_coefficient": BETA, "reference_temperature": T_REF,
                       "gravity": G.tolist(), "time_step": DT, "steps": STEPS},
        "time": "backward Euler for the first step, BDF2 after; full Newton per step",
        "initial": "u = 0; T = 1/2 at every P2 dof except T = 1 on x = 0 and T = 0 on x = 1",
        "boundary": "u = 0 on every wall; T = 1 at x = 0, T = 0 at x = 1; top and bottom insulated",
        "values": "at steps 10 and 20: velocity (n, 2) at velocity_points, pressure at the P1 nodes minus int p "
                  "over int 1, temperature at every P2 dof",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "transient_buoyant_flow_t8",
        "physics": "2D transient Boussinesq natural convection in a side-heated square cavity, Taylor-Hood flow and "
                   "P2 heat, backward Euler then BDF2",
        "comparison": "same-discretization",
        "role": "blind code-to-code reference: an independent scikit-fem assembly and full Newton solve per time "
                "step, written from the case text and run before the product computed this case; the product's "
                "values are compared in the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "rho (c u - h_u) . v + 2 mu eps(u):eps(v) + rho (grad u u) . v - p div v "
                                  "+ rho beta (T - T_ref) g . v; -q div u; rho_c (c T - h_T) phi "
                                  "+ rho_c u . grad T phi + k grad T . grad phi",
                         "quadrature": f"intorder {INTORDER}",
                         "solvers": "full Newton per step; SciPy splu on the free rows with three refinement steps; "
                                    "one pressure node pinned, then the pressure's mean removed"},
            "discretization": {"kind": "ElementVector(ElementTriP2), ElementTriP1 and ElementTriP2 on MeshTri"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh and corner split from the registered rule; own assembly, time stepping "
                                     "and solves; no openphysics package imported"},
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
        "matched": ["registered geometry, materials, boundary and initial data", "registered mesh rule and corner "
                    "split", "Taylor-Hood P2/P1 flow and P2 temperature", "plain Galerkin (no stabilization)",
                    "backward Euler start, then BDF2, with a uniform step"],
        "not_matched": ["assembly, quadrature, Newton starts and solves are scikit-fem's and SciPy's"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["SUPG", "macOS and Windows", "a repeated run for bitwise determinism", "finer meshes or steps"],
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
    path = out / "transient_buoyant_flow.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", checks)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
