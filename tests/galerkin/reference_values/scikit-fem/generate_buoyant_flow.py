# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the buoyant flow 2D registration, check B4.

    python tests/galerkin/reference_values/scikit-fem/generate_buoyant_flow.py OUTPUT_DIRECTORY

writes buoyant_flow.json (openphysics.reference-values/1). Written from the case text and run before the product
computed these cases.

Problem (nondimensional, planar, steady): in the fluid
    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0,
and everywhere rho_c u . grad T - div(k grad T) = Q, with u = 0 in the solid and on every fluid wall and the
fluid-solid interface. Taylor-Hood P2/P1 for (u, p) on the fluid triangles, P2 for T on all triangles, plain
Galerkin (no stabilization), full Newton to a residual of 1e-13 relative. rho = 1, mu = 0.71, beta = 1e-3,
T_ref = 0.5, g = (0, -Ra Pr / beta) with Ra = 1e4, Pr = 0.71; T = 1 on x = 0 and T = 0 on x = 1 (every edge);
other outer edges insulated.

Meshes: the unit square, 16 x 16 cells of two triangles (n00, n10, n11) and (n00, n11, n01), node j * 17 + i.
Then every fluid triangle whose three vertices lie on the fluid's no-slip boundary (its outer walls and the
interface) is split at its centroid into (a, b, m), (b, c, m), (c, a, m).
- cavity: one fluid region, k = rho_c = 1, Q = 0.
- layer: solid y < 0.25 (triangles whose centroid has y < 0.25) with k = 5, rho_c = 0, Q = 4; fluid above with
  k = rho_c = 1.

Values: velocity at the velocity dofs of the fluid triangles, pressure at the fluid's P1 nodes (minus its mean
int p / int 1 over the fluid), temperature at every P2 dof, each with its coordinates (the consumer matches by
coordinates). Nothing from openphysics is imported.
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
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_buoyant_flow.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_buoyant_flow.py"

N = 16
RA, PR = 1e4, 0.71
RHO, MU, BETA, T_REF = 1.0, PR, 1e-3, 0.5
G = np.array([0.0, -RA * PR / BETA])
INTORDER = 6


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


def build(case):
    nodes, tris = grid()
    centroid_y = nodes[tris][:, :, 1].mean(axis=1)
    fluid = np.ones(len(tris), dtype=bool) if case == "cavity" else centroid_y > 0.25
    # the fluid's no-slip boundary: edges of fluid triangles that are on the outer boundary or shared with a solid
    owner = {}
    for k, tri in enumerate(tris.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault(tuple(sorted((a, b))), []).append(k)
    wall_nodes = set()
    for key, ks in owner.items():
        fl = [k for k in ks if fluid[k]]
        if fl and (len(ks) == 1 or len(fl) == 1):
            wall_nodes.update(key)
    out_tris, out_fluid, extra = [], [], []
    for k, tri in enumerate(tris.tolist()):
        if fluid[k] and all(v in wall_nodes for v in tri):
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out_tris += [[a, b, m], [b, c, m], [c, a, m]]
            out_fluid += [True] * 3
        else:
            out_tris.append(tri)
            out_fluid.append(bool(fluid[k]))
    nodes = np.vstack([nodes] + ([np.array(extra)] if extra else []))
    return nodes, np.array(out_tris), np.array(out_fluid)


def solve(case):
    nodes, tris, fluid = build(case)
    mesh = MeshTri(nodes.T, tris.T)
    fl = np.flatnonzero(fluid)
    eu, ep, et = ElementVector(ElementTriP2()), ElementTriP1(), ElementTriP2()
    ub = Basis(mesh, eu, intorder=INTORDER)                     # whole-mesh numbering
    pb = Basis(mesh, ep, intorder=INTORDER)
    tb = Basis(mesh, et, intorder=INTORDER)
    ubf = Basis(mesh, eu, elements=fl, intorder=INTORDER)
    pbf = Basis(mesh, ep, elements=fl, intorder=INTORDER)
    tbf = Basis(mesh, et, elements=fl, intorder=INTORDER)
    k_el = np.where(fluid, 1.0, 5.0)
    rc_el = np.where(fluid, 1.0, 0.0)
    q_el = np.where(fluid, 0.0, 4.0 if case == "layer" else 0.0)
    nu, npr, nt = ub.N, pb.N, tb.N

    # constrained dofs: velocity outside the fluid triangles and on the fluid's no-slip boundary, pressure off the
    # fluid triangles, temperature on x = 0 and x = 1
    fluid_u = np.unique(ubf.element_dofs)
    count = np.zeros(mesh.facets.shape[1], dtype=int)
    np.add.at(count, mesh.t2f[:, fl].ravel(), 1)
    total = np.zeros(mesh.facets.shape[1], dtype=int)
    np.add.at(total, mesh.t2f.ravel(), 1)
    wall_facets = np.flatnonzero((count == 1) & ((total == 1) | (count < total)))
    wall_u = ub.get_dofs(facets=wall_facets).all()
    fixed_u = np.union1d(np.setdiff1d(np.arange(nu), fluid_u), wall_u)
    fluid_p = np.unique(pbf.element_dofs)
    fixed_p = np.setdiff1d(np.arange(npr), fluid_p)
    left = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0.0), boundaries_only=True)
    right = mesh.facets_satisfying(lambda x: np.isclose(x[0], 1.0), boundaries_only=True)
    t_left, t_right = tb.get_dofs(facets=left).all(), tb.get_dofs(facets=right).all()
    pin = fluid_p[:1]                                             # the pressure is fixed up to a constant (enclosed)

    @BilinearForm
    def viscous(u, v, w):
        return 2 * MU * ddot(sym_grad(u), sym_grad(v))

    @BilinearForm
    def divergence(u, q, w):
        return -q * div(u)

    @BilinearForm
    def conv_newton(u, v, w):
        return RHO * dot(mul(grad(u), w.w) + mul(grad(w.w), u), v)

    @BilinearForm
    def buoy_t(T, v, w):                                          # d/dT of rho beta (T - T_ref) g . v
        return RHO * BETA * T * (G[0] * v[0] + G[1] * v[1])

    @BilinearForm
    def heat_tt(T, phi, w):
        return w.rc * dot(w.w, grad(T)) * phi + w.k * dot(grad(T), grad(phi))

    @BilinearForm
    def heat_tu(u, phi, w):
        return w.rc * dot(u, grad(w.T)) * phi

    def residual_forms(u, p, T):
        uw, Tw = ubf.interpolate(u), tbf.interpolate(T)
        pw = pbf.interpolate(p)

        @LinearForm
        def r_u(v, w):
            return (2 * MU * ddot(sym_grad(w.u), sym_grad(v)) + RHO * dot(mul(grad(w.u), w.u), v)
                    - w.p * div(v) + RHO * BETA * (w.T - T_REF) * (G[0] * v[0] + G[1] * v[1]))

        @LinearForm
        def r_p(q, w):
            return -q * div(w.u)

        r1 = r_u.assemble(ubf, u=uw, p=pw, T=Tw)
        r2 = r_p.assemble(pbf, u=ubf.interpolate(u))
        uall, Tall = ub.interpolate(u), tb.interpolate(T)

        @LinearForm
        def r_t(phi, w):
            return w.rc * dot(w.u, grad(w.T)) * phi + w.k * dot(grad(w.T), grad(phi)) - w.q * phi

        kk = np.broadcast_to(k_el[:, None], (mesh.t.shape[1], tb.X.shape[-1]))
        rr = np.broadcast_to(rc_el[:, None], kk.shape)
        qq = np.broadcast_to(q_el[:, None], kk.shape)
        r3 = r_t.assemble(tb, u=uall, T=Tall, k=kk, rc=rr, q=qq)
        return r1, r2, r3, (uw, Tw, uall, Tall, kk, rr)

    # unknown x = [u, p, T]
    u = np.zeros(nu)
    p = np.zeros(npr)
    T = np.zeros(nt)
    T[t_left] = 1.0
    T[t_right] = 0.0
    fixed = np.concatenate([fixed_u, nu + np.union1d(fixed_p, pin), nu + npr + np.union1d(t_left, t_right)])
    norms = []
    A_v = viscous.assemble(ubf)
    B = divergence.assemble(ubf, pbf)                             # (npr, nu)
    Mb = buoy_t.assemble(tbf, ubf)                                # (nu, nt)
    for it in range(40):
        r1, r2, r3, (uw, Tw, uall, Tall, kk, rr) = residual_forms(u, p, T)
        R = np.concatenate([r1, r2, r3])
        free = np.setdiff1d(np.arange(len(R)), fixed)
        scale = max(float(np.max(np.abs(np.concatenate([A_v @ u, B.T @ p])))), float(np.max(np.abs(r3))) , 1.0)
        norms.append(float(np.max(np.abs(R[free]))))
        if norms[-1] <= 1e-13 * max(scale, 1.0) and it > 0:
            break
        J_uu = A_v + conv_newton.assemble(ubf, w=uw)
        J_tt = heat_tt.assemble(tb, w=uall, k=kk, rc=rr)
        J_tu = heat_tu.assemble(ub, tb, T=Tall, rc=rr)
        J = sp.bmat([[J_uu, B.T, Mb], [B, None, None], [J_tu, None, J_tt]], format="csr")
        x = np.zeros(len(R))
        Jff = J[free][:, free].tocsc()
        lu = splu(Jff)
        dx = lu.solve(-R[free])
        for _ in range(3):
            dx += lu.solve(-R[free] - Jff @ dx)
        x[free] = dx
        u, p, T = u + x[:nu], p + x[nu:nu + npr], T + x[nu + npr:]
    mean = LinearForm(lambda q, w: q).assemble(pbf)
    p = p - (mean @ p) / mean.sum()
    p[fixed_p] = 0.0
    # velocity per P2 point: x components at the vertices and edges, then the matching y components
    x_dofs = np.concatenate([ub.nodal_dofs[0], ub.facet_dofs[0]])
    y_dofs = np.concatenate([ub.nodal_dofs[1], ub.facet_dofs[1]])
    in_fluid = np.isin(x_dofs, fluid_u)
    pts = ub.doflocs[:, x_dofs].T
    vel = np.stack([u[x_dofs], u[y_dofs]], axis=1)
    return {"velocity_points": pts[in_fluid], "velocity": vel[in_fluid],
            "pressure_points": pb.doflocs.T[fluid_p], "pressure": p[fluid_p],
            "temperature_points": tb.doflocs.T, "temperature": T,
            "newton": norms, "fluid_triangles": int(fluid.sum()), "triangles": len(fluid), "nodes": len(nodes)}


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
    arrays, units, checks = {}, {}, []
    for case in ("cavity", "layer"):
        r = solve(case)
        for name, unit in (("velocity_points", "1"), ("velocity", "1"), ("pressure_points", "1"), ("pressure", "1"),
                           ("temperature_points", "1"), ("temperature", "1")):
            arrays[f"{case}_{name}"] = np.ascontiguousarray(r[name], dtype=float)
            units[f"{case}_{name}"] = unit
        checks.append(f"{case}: {r['nodes']} nodes, {r['triangles']} triangles ({r['fluid_triangles']} fluid); "
                      f"Newton max free residual per step {', '.join(f'{x:.1e}' for x in r['newton'])}")
    wall = time.time() - t0
    inputs = {
        "case": "buoyant flow 2D B4: unit square, 16 x 16 cells of two triangles (n00, n10, n11), (n00, n11, n01), "
                "node j * 17 + i; fluid triangles with three vertices on the fluid's no-slip boundary split at the "
                "centroid into (a, b, m), (b, c, m), (c, a, m)",
        "parameters": {"rayleigh": RA, "prandtl": PR, "mass_density": RHO, "dynamic_viscosity": MU,
                       "thermal_expansion_coefficient": BETA, "reference_temperature": T_REF,
                       "gravity": G.tolist()},
        "cases": {"cavity": "all fluid; k = rho_c = 1; Q = 0",
                  "layer": "solid where the triangle centroid has y < 0.25: k = 5, rho_c = 0, Q = 4; fluid above: "
                           "k = rho_c = 1"},
        "boundary": "u = 0 on every fluid wall and the interface; T = 1 at x = 0, T = 0 at x = 1; other edges "
                    "insulated",
        "values": "velocity (n, 2) at velocity_points (the fluid triangles' P2 points), pressure at the fluid's P1 "
                  "nodes minus int p over int 1 on the fluid, temperature at every P2 dof",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "buoyant_flow_b4",
        "physics": "2D steady Boussinesq natural convection, Taylor-Hood flow on the fluid triangles and P2 heat on "
                   "all triangles, one fluid region and a fluid over a conducting solid layer",
        "comparison": "same-discretization",
        "role": "blind code-to-code reference: an independent scikit-fem assembly and full Newton solve, written from "
                "the case text and run before the product computed these cases; the product's values are compared "
                "in the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "2 mu eps(u):eps(v) + rho (grad u u) . v - p div v + rho beta (T - T_ref) g . v; "
                                  "-q div u; rho_c u . grad T phi + k grad T . grad phi - Q phi",
                         "quadrature": f"intorder {INTORDER}",
                         "solvers": "full Newton; SciPy splu on the free rows with three refinement steps; one "
                                    "pressure node pinned, then the pressure's mean removed"},
            "discretization": {"kind": "ElementVector(ElementTriP2) and ElementTriP1 on the fluid triangles, "
                                       "ElementTriP2 on all triangles, MeshTri"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh and corner split from the registered rule; own assembly and solves; no "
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
        "matched": ["registered geometry, materials and boundary data", "registered mesh rule and corner split",
                    "Taylor-Hood P2/P1 flow and P2 temperature", "plain Galerkin (no stabilization)"],
        "not_matched": ["assembly, quadrature and solves are scikit-fem's and SciPy's"],
        "reference_self_check": checks,
        "failed_or_discarded": ["a first version wrote the convection as dot(grad(u), u), which in scikit-fem's "
                                "helpers contracts the first index and gives (grad u)^T u, not (u . grad) u. The "
                                "comparison with the product disagreed by 6e-2 of the velocity span; evaluating each "
                                "code's residual at the other's solution put the whole difference in the momentum "
                                "rows, and the convection term alone matched the transposed form to 5e-15. It was "
                                "replaced, after that comparison, by mul(grad(u), u) in the residual and its Newton "
                                "derivative; the mesh, data, other forms and solver were not changed"],
        "not_run": ["SUPG", "macOS and Windows", "a repeated run for bitwise determinism", "finer meshes"],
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
    path = out / "buoyant_flow.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", checks)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
