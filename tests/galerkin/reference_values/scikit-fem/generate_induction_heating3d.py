# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the registered 3D induction-heating case X (X-E1 3D, mu_r = 1,
delta/a = 0.3, level 0).

    python tests/galerkin/reference_values/scikit-fem/generate_induction_heating3d.py OUTPUT_DIRECTORY

writes induction_heating3d_xe1.json (openphysics.reference-values/1).

Problem (exp(+j omega t), SI): curl(nu curl A) + j omega sigma A = J_s on lowest-order Nedelec tetrahedra
(ElementTetN0), natural n x H = 0 on every face, the air kernel removed by eps M on the non-conducting
tetrahedra (eps = 1e-10 nu / R_o^2) instead of a tree gauge. J_s = I curl(Pi T) with T = z tau(r) (tau = n inside
b, n (c - r)/(c - b) across the winding, 0 beyond; n = 2000 /m, I = 10 A) and Pi the N0 interpolant (edge line
integrals by 8-point Gauss-Legendre). E = -j omega A; the element loss density q_t = 1/2 sigma int_t |E|^2 / V_t by
scikit-fem's quadrature (intorder 4, exact for the quadratic integrand); then ElementTetP1 heat
-div(k grad T) = q with T = 300 K on the outer-cylinder nodes, other faces insulated.

Mesh: the registered ring-slab rule, rebuilt here with NumPy from the level-0 radial grid recorded in ``inputs``
(48 nodes per ring, one layer as high as the smallest radial spacing, prisms split by the vertex-order rule).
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
import scipy.sparse.linalg
import skfem
from scipy.constants import mu_0
from skfem.helpers import curl, dot, grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_induction_heating3d.py"
CONSUMER = "tests/galerkin/test_reference_induction_heating3d.py"

# The level-0 radial grid of X-E1 at delta = 0.3 mm (eddy_current_axisymmetric_cases._graded_line), exact floats.
RADII = [float.fromhex(h) for h in (
    "0x0.0p+0", "0x1.3a92a30553261p-13", "0x1.6f0068db8bac7p-12", "0x1.0624dd2f1a9fcp-11", "0x1.54c985f06f694p-11",
    "0x1.bda5119ce0760p-11", "0x1.0624dd2f1a9fcp-10", "0x1.2d77318fc5048p-10", "0x1.61e4f765fd8aep-10",
    "0x1.89374bc6a7efap-10", "0x1.b089a02752546p-10", "0x1.e4f765fd8adacp-10", "0x1.0624dd2f1a9fcp-9",
    "0x1.0cb295e9e1b09p-9", "0x1.13404ea4a8c16p-9", "0x1.19ce075f6fd22p-9", "0x1.205bc01a36e2fp-9",
    "0x1.3404ea4a8c155p-9", "0x1.47ae147ae147bp-9", "0x1.54c985f06f694p-9", "0x1.61e4f765fd8aep-9",
    "0x1.758e219652bd4p-9", "0x1.89374bc6a7efap-9")]
A, B, C, OUTER = 1e-3, 2e-3, 2.2e-3, 3e-3
SIGMA, N_TURN, CURRENT = 5.8e7, 2000.0, 10.0
K_CORE, K_OUT, T_WALL = 50.0, 0.5, 300.0
DELTA = 0.3e-3
OMEGA = 2 * np.pi / (np.pi * mu_0 * SIGMA * DELTA ** 2)
N_THETA = 48


def ring_slab(radii, n_theta):
    rs = np.asarray(radii)
    height = float(np.diff(rs).min())
    theta = 2 * np.pi * np.arange(n_theta) / n_theta
    xy = np.concatenate([np.zeros((1, 2))] + [np.column_stack([r * np.cos(theta), r * np.sin(theta)]) for r in rs[1:]])
    n2 = len(xy)
    it = np.arange(n_theta)
    itp = (it + 1) % n_theta
    nid = lambda ring, i: 1 + (ring - 1) * n_theta + i                     # noqa: E731
    tris = [np.stack([np.zeros(n_theta, dtype=int), nid(1, it), nid(1, itp)], axis=1)]
    for k in range(1, len(rs) - 1):
        p, q, s, t = nid(k, it), nid(k, itp), nid(k + 1, itp), nid(k + 1, it)
        tris += [np.stack([p, q, s], axis=1), np.stack([p, s, t], axis=1)]
    tri = np.sort(np.concatenate(tris), axis=1)
    nodes = np.concatenate([np.column_stack([xy, np.zeros(n2)]), np.column_stack([xy, np.full(n2, height)])])
    i, j, k = tri.T
    tets = np.concatenate([np.stack([i, j, k, k + n2], axis=1), np.stack([i, j, j + n2, k + n2], axis=1),
                           np.stack([i, i + n2, j + n2, k + n2], axis=1)])
    return nodes, tets


def canonical_hash(nodes, tets):
    """Per tetrahedron its 4 vertices sorted lexicographically (12 values), rows sorted; SHA-256 of float64 bytes."""
    v = nodes[tets]
    v = np.take_along_axis(v, np.lexsort((v[..., 2], v[..., 1], v[..., 0]), axis=1)[..., None], axis=1).reshape(-1, 12)
    v = v[np.lexsort(v.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(v, dtype="<f8").tobytes()).hexdigest()


def tau(r):
    return N_TURN * np.clip((C - r) / (C - B), 0.0, 1.0)


def solve():
    nodes, tets = ring_slab(RADII, N_THETA)
    v = nodes[tets]
    det = np.einsum("ti,ti->t", v[:, 1] - v[:, 0], np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 0]))
    tets = np.where(det[:, None] < 0, tets[:, [0, 2, 1, 3]], tets)            # positive orientation for skfem
    mesh = skfem.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T))
    centre = mesh.p[:, mesh.t].mean(axis=1)
    core = np.hypot(centre[0], centre[1]) < A
    sigma = np.where(core, SIGMA, 0.0)
    nu = 1.0 / mu_0
    eps = 1e-10 * nu / OUTER ** 2
    basis = skfem.Basis(mesh, skfem.ElementTetN0(), intorder=4)

    @skfem.BilinearForm
    def curlcurl(u, v, w):
        return nu * dot(curl(u), curl(v))

    @skfem.BilinearForm
    def mass(u, v, w):
        return w.c * dot(u, v)

    @skfem.LinearForm
    def source(v, w):
        return dot(curl(w.t), v)

    K = curlcurl.assemble(basis)
    Ms = mass.assemble(basis, c=np.broadcast_to(sigma[:, None], basis.dx.shape))
    Mair = mass.assemble(basis, c=np.broadcast_to((~core).astype(float)[:, None], basis.dx.shape))
    # N0 interpolant of T = z tau(r): line integrals along each edge (8-point Gauss-Legendre), signed by skfem's dofs
    x, wq = np.polynomial.legendre.leggauss(8)
    edges = mesh.edges
    lo, hi = mesh.p[:, edges[0]], mesh.p[:, edges[1]]
    t = np.zeros(edges.shape[1])
    for xi, wi in zip(0.5 * (x + 1), wq):
        p = lo + xi * (hi - lo)
        t += 0.5 * wi * tau(np.hypot(p[0], p[1])) * (hi[2] - lo[2])
    # skfem's N0 dof on an edge is the tangential integral along the global edge direction (low to high index)
    T_field = basis.interpolate(t)
    load = CURRENT * source.assemble(basis, t=T_field)
    S = (K + 1j * OMEGA * Ms + eps * Mair).tocsc()
    lu = scipy.sparse.linalg.splu(S)
    a = lu.solve(load.astype(complex))
    residual = np.linalg.norm(S @ a - load) / np.linalg.norm(load)
    e = -1j * OMEGA * a
    # element loss density with scikit-fem's quadrature: 1/2 sigma |E|^2 averaged over each tetrahedron
    Er, Ei = basis.interpolate(e.real), basis.interpolate(e.imag)

    @skfem.Functional
    def energy(w):
        return dot(w.er, w.er) + dot(w.ei, w.ei)

    @skfem.Functional
    def volume(w):
        return 1.0 + 0.0 * w.x[0]

    q = 0.5 * sigma * energy.elemental(basis, er=Er, ei=Ei) / volume.elemental(basis)
    vol = volume.elemental(basis)
    # P1 heat
    p1 = skfem.Basis(mesh, skfem.ElementTetP1(), intorder=2)
    k = np.where(core, K_CORE, K_OUT)

    @skfem.BilinearForm
    def conduction(u, v, w):
        return w.k * dot(grad(u), grad(v))

    @skfem.LinearForm
    def heating(v, w):
        return w.q * v

    Kt = conduction.assemble(p1, k=np.broadcast_to(k[:, None], p1.dx.shape))
    f = heating.assemble(p1, q=np.broadcast_to(q[:, None], p1.dx.shape))
    rn = np.hypot(mesh.p[0], mesh.p[1])
    wall = np.flatnonzero(np.abs(rn - OUTER) <= 1e-12 * OUTER)
    T = np.full(mesh.p.shape[1], T_WALL)
    T = skfem.solve(*skfem.condense(Kt, f, x=T, D=wall))
    heat_residual = np.linalg.norm((Kt @ T - f)[np.setdiff1d(np.arange(len(T)), wall)]) / np.linalg.norm(f)
    total = float(np.sum(q * vol))
    global_route = 0.5 * float(e.real @ (Ms @ e.real) + e.imag @ (Ms @ e.imag))
    # stored subset, in the rule's integer construction order (the same on every platform): q on the conducting
    # tetrahedra (q = 0 elsewhere by construction) and T on the bottom-layer nodes (the first n2 nodes)
    n2 = len(nodes) // 2
    return dict(hash=canonical_hash(nodes, tets), tets=int(mesh.t.shape[1]), nodes=int(mesh.p.shape[1]),
                edges=int(edges.shape[1]), q=q[core], temperature=T[:n2], total=total, residual=residual,
                heat_residual=heat_residual, global_route=global_route, wall=len(wall))


# --- records (the v1 rules of generate_acoustics3d.py) -------------------------------------------------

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
    arrays = {"loss_density": r["q"], "temperature": r["temperature"], "induced_power": np.array([r["total"]])}
    units = {"loss_density": "W/m^3", "temperature": "K", "induced_power": "W"}
    arrays = {name: np.ascontiguousarray(a, dtype=float) for name, a in arrays.items()}
    inputs = {
        "case": "X-E1 3D: cylinder a = 1 mm (sigma = 5.8e7 S/m, mu_r = 1) in a stranded winding b..c = 2..2.2 mm "
                "(n = 2000 per metre, I = 10 A), outer radius 3 mm, delta = 0.3 mm; heat k = 50 (cylinder) and 0.5 W/(m K), "
                "300 K on the outer cylinder; level 0",
        "radii_hex": [x.hex() for x in RADII], "n_theta": N_THETA,
        "mesh_rule": "ring slab: centre node and rings at radii_hex with n_theta nodes, one layer of height "
                     "min(diff(radii)), prisms split by the vertex-order rule",
        "canonical_hash": r["hash"], "tetrahedra": r["tets"], "nodes": r["nodes"], "edges": r["edges"],
        "angular_frequency_rad_per_s": OMEGA, "convention": "exp(+j omega t); the loss does not depend on it",
        "values": "loss_density on the conducting tetrahedra (centroid radius below a) and temperature on the "
                  "bottom-layer nodes (z = 0), both in the rule's construction order (tetrahedra and nodes are built "
                  "from integers, so the order is the same on every platform); q is 0 on the other tetrahedra by "
                  "construction",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "induction_heating3d_xe1",
        "physics": "3D eddy-current loss density (A formulation, stranded winding) heating a steady 3D P1 heat solve",
        "comparison": "same-discretization",
        "role": "independent code-to-code reference, blind to the product: scikit-fem on the registered mesh with "
                "its own N0 assembly, gauge, quadrature and P1 heat solve; the product's values are compared in the "
                "consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "nu curl u . curl v, sigma u . v, eps u . v on air, curl(Pi T) . v; heat k grad u . grad v, q v",
                         "quadrature": "intorder 4 (N0) and 2 (P1)", "gauge": "eps M on air, eps = 1e-10 nu/R_o^2",
                         "solvers": "SuperLU (complex), skfem.solve (heat)"},
            "discretization": {"kind": "ElementTetN0 and ElementTetP1 on MeshTet"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh from the registered NumPy rule and the recorded radial grid; own assembly "
                                     "and solves; no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64 and complex128",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (SuperLU)"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["registered geometry, materials, drive and boundary conditions",
                    "registered mesh, identified by the canonical hash", "lowest-order Nedelec and P1 elements"],
        "not_matched": ["gauge: eps M on air (an O(eps) bias) instead of the product's tree-cotree gauge",
                        "winding load: the N0 interpolant of T by 8-point Gauss line integrals (the product uses its own)",
                        "assembly, quadrature and solvers are scikit-fem's and SciPy's"],
        "reference_self_check": [
            f"relative residual of the eddy-current solve {r['residual']:.1e}",
            f"relative residual of the heat solve on free nodes {r['heat_residual']:.1e}",
            f"sum q V vs 1/2 Re(e^H M_sigma e) with the assembled matrix: {abs(r['total'] / r['global_route'] - 1):.1e}",
            f"outer-cylinder nodes held: {r['wall']}"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for bitwise determinism", "levels above 0"],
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
    path = out / "induction_heating3d_xe1.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", record["reference_self_check"])


if __name__ == "__main__":
    main(sys.argv[1])
