# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the buoyant flow 2D engine with temperature-dependent properties, check
V12 (the Boussinesq case with Sutherland laws).

    python tests/galerkin/reference_values/scikit-fem/generate_buoyant_flow_variable_properties.py OUTPUT_DIRECTORY

writes buoyant_flow_variable_properties.json (openphysics.reference-values/1). Written from the case text and run
before the product computed this case.

Problem (SI, planar, steady), Boussinesq with mu(T) and k(T):
    rho (u . grad) u - div(2 mu(T) eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0,
    rho_c u . grad T - div(k(T) grad T) = 0,
on the square [0, L]^2, u = 0 on every wall, T = T_h on x = 0, T = T_c on x = L, the top and bottom insulated.
Data of the differentially heated cavity at epsilon = 0.6 (Le Quere et al. 2005, Part 1): P_0 = 101325 Pa, T_0 = 600 K,
R = 287 J/(kg K), gamma = 1.4 (c_p = gamma R / (gamma - 1) = 1004.5 J/(kg K)), Pr = 0.71, |g| = 9.81 m/s^2 downward,
T_h = T_0 (1 + 0.6) = 960 K, T_c = T_0 (1 - 0.6) = 240 K. Sutherland's law mu(T) = mu* (T/T*)^(3/2) (T* + S)/(T + S),
mu* = 1.68e-5 Pa s, T* = 273 K, S = 110.5 K, and k(T) = mu(T) c_p / Pr. Boussinesq: rho = rho_0 = P_0 / (R T_0),
beta = 1 / T_0, T_ref = T_0, rho_c = rho_0 c_p. L from Ra = Pr g rho_0^2 (T_h - T_c) L^3 / (T_0 mu_0^2) = 1e4 with
mu_0 = mu(T_0).

Discretization: Taylor-Hood P2/P1 (u, p), P2 T, plain Galerkin (no stabilization), mu and k evaluated at every
quadrature point from the P2 temperature, full Newton (the Jacobian with dmu/dT and dk/dT) to a free residual of
1e-13 of the residual scale. The element integrals use the 6 x 6 Gauss-Duffy product rule (barycentrics
((1 - a)(1 - b), a, (1 - a) b) with a, b the 6 Gauss-Legendre points on [0, 1], weights 2 w_a w_b (1 - a), summing
to 1 per unit area), applied to each triangle in its stored vertex order (scikit-fem's MeshTri with sort_t=False).

Mesh: 16 x 16 cells of two triangles (n00, n10, n11) and (n00, n11, n01), node j * 17 + i, scaled by L. Every
triangle whose three vertices lie on the boundary is split at its centroid into (a, b, m), (b, c, m), (c, a, m).

Values: velocity at the velocity dofs, pressure at the P1 nodes minus its mean int p / int 1, temperature at every
P2 dof, each with coordinates (the consumer matches by coordinates). Nothing from openphysics is imported.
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
from skfem.helpers import ddot, div, dot, grad, mul, sym_grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_buoyant_flow_variable_properties.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_buoyant_flow_variable_properties.py"

N = 16
P0, T0, R_GAS, GAMMA, PR, G_ABS, EPS = 101325.0, 600.0, 287.0, 1.4, 0.71, 9.81, 0.6
MU_STAR, T_STAR, S_SUTH = 1.68e-5, 273.0, 110.5
RA = 1e4
CP = GAMMA * R_GAS / (GAMMA - 1)
T_HOT, T_COLD = T0 * (1 + EPS), T0 * (1 - EPS)
RHO = P0 / (R_GAS * T0)
BETA, T_REF = 1.0 / T0, T0
RHO_C = RHO * CP


def mu_of(T):
    return MU_STAR * (T / T_STAR) ** 1.5 * (T_STAR + S_SUTH) / (T + S_SUTH)


def dmu_of(T):
    return mu_of(T) * (1.5 / T - 1.0 / (T + S_SUTH))


MU0 = mu_of(T0)
L = (RA * T0 * MU0 ** 2 / (PR * G_ABS * RHO ** 2 * (T_HOT - T_COLD))) ** (1 / 3)
G = np.array([0.0, -G_ABS])


def duffy_rule():
    x, w = np.polynomial.legendre.leggauss(6)
    x, w = (x + 1) / 2, w / 2
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a) * (1 - b), a, (1 - a) * b], axis=-1).reshape(-1, 3)
    weights = (2 * w[:, None] * w[None, :] * (1 - a)).ravel()
    # scikit-fem's reference triangle (0, 0), (1, 0), (0, 1): xhat = lambda_1, yhat = lambda_2; area 1/2
    return np.stack([bary[:, 1], bary[:, 2]]), weights / 2


def build():
    x = np.linspace(0.0, L, N + 1)
    X, Y = np.meshgrid(x, x, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    tris = []
    for j in range(N):
        for i in range(N):
            n00, n10, n11, n01 = j * (N + 1) + i, j * (N + 1) + i + 1, (j + 1) * (N + 1) + i + 1, (j + 1) * (N + 1) + i
            tris += [[n00, n10, n11], [n00, n11, n01]]
    owner = {}
    for k, tri in enumerate(tris):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault(tuple(sorted((a, b))), []).append(k)
    wall = set()
    for key, ks in owner.items():
        if len(ks) == 1:
            wall.update(key)
    out, extra = [], []
    for tri in tris:
        if all(v in wall for v in tri):
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out += [[a, b, m], [b, c, m], [c, a, m]]
        else:
            out.append(tri)
    return np.vstack([nodes] + ([np.array(extra)] if extra else [])), np.array(out)


def solve():
    nodes, tris = build()
    mesh = MeshTri(nodes.T, tris.T, sort_t=False)
    assert np.array_equal(mesh.t, tris.T)
    quadrature = duffy_rule()
    ub = Basis(mesh, ElementVector(ElementTriP2()), quadrature=quadrature)
    pb = Basis(mesh, ElementTriP1(), quadrature=quadrature)
    tb = Basis(mesh, ElementTriP2(), quadrature=quadrature)
    nu, npr, nt = ub.N, pb.N, tb.N
    wall_u = ub.get_dofs().all()
    left = mesh.facets_satisfying(lambda p: np.isclose(p[0], 0.0), boundaries_only=True)
    right = mesh.facets_satisfying(lambda p: np.isclose(p[0], L), boundaries_only=True)
    t_left, t_right = tb.get_dofs(facets=left).all(), tb.get_dofs(facets=right).all()
    pin = np.array([0])

    @LinearForm
    def r_u(v, w):
        return (2 * mu_of(w.T) * ddot(sym_grad(w.u), sym_grad(v)) + RHO * dot(mul(grad(w.u), w.u), v)
                - w.p * div(v) + RHO * BETA * (w.T - T_REF) * (G[0] * v[0] + G[1] * v[1]))

    @LinearForm
    def r_p(q, w):
        return -q * div(w.u)

    @LinearForm
    def r_t(phi, w):
        return RHO_C * dot(w.u, grad(w.T)) * phi + mu_of(w.T) * CP / PR * dot(grad(w.T), grad(phi))

    @BilinearForm
    def j_uu(du, v, w):
        return (2 * mu_of(w.T) * ddot(sym_grad(du), sym_grad(v))
                + RHO * dot(mul(grad(du), w.u) + mul(grad(w.u), du), v))

    @BilinearForm
    def j_up(dp, v, w):
        return -dp * div(v)

    @BilinearForm
    def j_ut(dT, v, w):
        return (2 * dmu_of(w.T) * dT * ddot(sym_grad(w.u), sym_grad(v))
                + RHO * BETA * dT * (G[0] * v[0] + G[1] * v[1]))

    @BilinearForm
    def j_tu(du, phi, w):
        return RHO_C * dot(du, grad(w.T)) * phi

    @BilinearForm
    def j_tt(dT, phi, w):
        return (RHO_C * dot(w.u, grad(dT)) * phi + mu_of(w.T) * CP / PR * dot(grad(dT), grad(phi))
                + dmu_of(w.T) * CP / PR * dT * dot(grad(w.T), grad(phi)))

    u, p, T = np.zeros(nu), np.zeros(npr), np.full(nt, 0.5 * (T_HOT + T_COLD))
    T[t_left], T[t_right] = T_HOT, T_COLD
    fixed = np.concatenate([wall_u, nu + pin, nu + npr + np.union1d(t_left, t_right)])
    norms = []
    for it in range(40):
        fields = dict(u=ub.interpolate(u), p=pb.interpolate(p), T=tb.interpolate(T))
        R = np.concatenate([r_u.assemble(ub, **fields), r_p.assemble(pb, **fields), r_t.assemble(tb, **fields)])
        free = np.setdiff1d(np.arange(len(R)), fixed)
        J = sp.bmat([[j_uu.assemble(ub, **fields), j_up.assemble(pb, ub, **fields), j_ut.assemble(tb, ub, **fields)],
                     [j_up.assemble(pb, ub, **fields).T, None, None],
                     [j_tu.assemble(ub, tb, **fields), None, j_tt.assemble(tb, **fields)]], format="csr")
        scale = float(np.max(abs(J) @ np.abs(np.concatenate([u, p, T]))))
        norms.append(float(np.max(np.abs(R[free]))) / scale)
        if norms[-1] <= 1e-13 or (it > 3 and norms[-1] >= norms[-2] and norms[-1] <= 1e-11):
            break
        Jff = J[free][:, free].tocsc()
        lu = splu(Jff)
        dx = lu.solve(-R[free])
        for _ in range(3):
            dx += lu.solve(-R[free] - Jff @ dx)
        x = np.zeros(len(R))
        x[free] = dx
        u, p, T = u + x[:nu], p + x[nu:nu + npr], T + x[nu + npr:]
    mean = LinearForm(lambda q, w: q).assemble(pb)
    p = p - (mean @ p) / mean.sum()
    x_dofs = np.concatenate([ub.nodal_dofs[0], ub.facet_dofs[0]])
    y_dofs = np.concatenate([ub.nodal_dofs[1], ub.facet_dofs[1]])
    return {"velocity_points": ub.doflocs[:, x_dofs].T, "velocity": np.stack([u[x_dofs], u[y_dofs]], axis=1),
            "pressure_points": pb.doflocs.T, "pressure": p, "temperature_points": tb.doflocs.T, "temperature": T,
            "newton": norms, "triangles": len(tris), "nodes": len(nodes)}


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
    r = solve()
    wall = time.time() - t0
    arrays, units = {}, {}
    for name, unit in (("velocity_points", "m"), ("velocity", "m/s"), ("pressure_points", "m"), ("pressure", "Pa"),
                       ("temperature_points", "m"), ("temperature", "K")):
        arrays[f"sutherland_{name}"] = np.ascontiguousarray(r[name], dtype=float)
        units[f"sutherland_{name}"] = unit
    checks = [f"sutherland: {r['nodes']} nodes, {r['triangles']} triangles; L = {L!r} m; Newton free residual over "
              f"|J| |x| per step {', '.join(f'{x:.1e}' for x in r['newton'])}"]
    inputs = {
        "case": "buoyant flow 2D V12, L1 Sutherland: the square [0, L]^2, 16 x 16 cells of two triangles (n00, n10, "
                "n11), (n00, n11, n01), node j * 17 + i, scaled by L; triangles with three boundary vertices split at "
                "the centroid into (a, b, m), (b, c, m), (c, a, m)",
        "parameters": {"rayleigh": RA, "prandtl": PR, "epsilon": EPS, "P_0": P0, "T_0": T0,
                       "specific_gas_constant": R_GAS, "heat_capacity_ratio": GAMMA, "specific_heat_capacity": CP,
                       "gravity": G.tolist(), "hot_temperature": T_HOT, "cold_temperature": T_COLD,
                       "mass_density": RHO, "isobaric_expansion_coefficient": BETA, "reference_temperature": T_REF,
                       "volumetric_heat_capacity": RHO_C, "sutherland": {"mu_star": MU_STAR, "T_star": T_STAR,
                                                                          "S": S_SUTH},
                       "conductivity": "mu(T) c_p over Pr", "side": L},
        "boundary": "u = 0 on every wall; T = T_h at x = 0, T = T_c at x = L; top and bottom insulated",
        "values": "velocity (n, 2) at velocity_points, pressure at the P1 nodes minus int p over int 1, temperature at "
                  "every P2 dof",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "buoyant_flow_variable_properties_v12",
        "physics": "2D steady Boussinesq natural convection with temperature-dependent viscosity and conductivity "
                   "(Sutherland's law, constant Prandtl number), Taylor-Hood flow and P2 heat",
        "comparison": "same-discretization",
        "role": "blind code-to-code reference: an independent scikit-fem assembly and full Newton solve, written from "
                "the case text and run before the product computed this case; the product's values are compared in "
                "the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "2 mu(T) eps(u):eps(v) + rho (grad u u) . v - p div v + rho beta (T - T_ref) g . v; "
                                  "-q div u; rho_c u . grad T phi + k(T) grad T . grad phi; the Jacobian with "
                                  "2 mu'(T) dT eps(u):eps(v) and k'(T) dT grad T . grad phi",
                         "quadrature": "the 6 x 6 Gauss-Duffy product rule in each triangle's stored vertex order",
                         "solvers": "full Newton; SciPy splu on the free rows with three refinement steps; one "
                                    "pressure node pinned, then the pressure's mean removed"},
            "discretization": {"kind": "ElementVector(ElementTriP2), ElementTriP1 and ElementTriP2 on MeshTri "
                                       "(sort_t=False)"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh and corner split from the case rule; own assembly and solves; no "
                                     "openphysics package imported"},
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
        "matched": ["case geometry, data and boundary conditions", "mesh rule and corner split",
                    "Taylor-Hood P2/P1 flow and P2 temperature", "properties at the quadrature points",
                    "the element quadrature rule", "plain Galerkin (no stabilization)"],
        "not_matched": ["assembly and solves are scikit-fem's and SciPy's"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["SUPG", "the low-Mach cases", "macOS and Windows", "a repeated run for bitwise determinism",
                    "finer meshes"],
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
    path = out / "buoyant_flow_variable_properties.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", checks)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
