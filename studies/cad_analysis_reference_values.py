# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored reference of CAD stage 4 case X1: a plate with an off-centre hole and a convective top.

X1 of tests/simcase/cad_analysis_cases.json has no closed form. This file solves it with tools
independent of the product's path (the CAD worker, meshloom and galerkin):

- the mesh comes from Gmsh, run as a separate process (``gmshio.gmsh_command()``) on a ``.geo``
  script written here (an OpenCASCADE box minus a cylinder). Gmsh is never imported; its ``.msh``
  output is read by gmshio's own parser;
- the solve is scikit-fem 12.0.2: quadratic Lagrange tetrahedra (``ElementTetP2``) for the
  reference levels and linear ones (``ElementTetP1``) at h = 1 mm for the design tolerance.

Case: 40 x 20 x 6 mm plate, a through hole of diameter 8 mm centred at (12, 8) mm, k = 15 W/(m K);
300 K on the face x = 0, 350 K on the hole wall, convection h = 200 W/(m^2 K) to 290 K on the face
z = 6 mm, every other face insulated. Quantities, outward rates positive leaving the body:
Q_wall (the hole wall), Q_left (x = 0), Q_end (convection, the integral of h (T - 290 K) over
z = 6 mm), and T_mean_right, the area mean of T over the face x = 40 mm. The Dirichlet rates are
the consistent reactions A u - b of the full system, convection included, so the three rates sum
to zero up to the linear solve.

Three levels h = 2, 1, 0.5 mm at ratio 2 give each quantity an observed order and, in the
registered range [1.0, 4.5], a Richardson extrapolation q* with its error estimate e_R (the rule of
studies/geometry3d_slice6_reference_values.py). tau_design for our P1 path at h = 1 mm is three times
the P1 reference's own error there against q*, rounded up to one significant figure; the threshold
is tau = max(3 e_R, tau_design). The record is ``openphysics.reference-values/1``. Run from the
repository root.

- Compare (the default): regenerate into a temporary directory and print the per-array difference
  against the stored record; exit nonzero on any difference. It writes nothing.
- ``--write DIR [--product-commit SHA]`` writes the record into DIR; it refuses to overwrite the
  stored record in tests/.
"""
import argparse
import datetime
import hashlib
import json
import math
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
import scipy.sparse.linalg as sla

import gmshio
import skfem
from skfem import Basis, BilinearForm, ElementTetP1, ElementTetP2, FacetBasis, Functional, LinearForm, MeshTet, asm
from skfem.helpers import dot, grad

SCHEMA = "openphysics.reference-values/1"
GENERATOR = "studies/cad_analysis_reference_values.py"
CONSUMER = "tests/simcase/test_reference_cad_analysis.py"
RECORD_DIR = "tests/simcase/reference_values/skfem"
RECORD_FILE = "cad_plate_offset_hole.json"
CASE = "cad_x1_plate_offset_hole"
LEVELS_MM = [2.0, 1.0, 0.5]
P1_LEVEL_MM = 1.0
TRUSTED_ORDER = (1.0, 4.5)
NAMES = ["Q_wall", "Q_left", "Q_end", "T_mean_right"]
UNITS = {"Q_wall": "W", "Q_left": "W", "Q_end": "W", "T_mean_right": "K"}

K, T_LEFT, T_WALL, H_CONV, T_AMB = 15.0, 300.0, 350.0, 200.0, 290.0
LX, LY, LZ, CX, CY, R = 0.040, 0.020, 0.006, 0.012, 0.008, 0.004
GEO = f"""SetFactory("OpenCASCADE");
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Box(1) = {{0, 0, 0, {LX}, {LY}, {LZ}}};
Cylinder(2) = {{{CX}, {CY}, -0.001, 0, 0, {LZ + 0.002}, {R}}};
BooleanDifference{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }}
Physical Volume("body3") = Volume{{:}};
"""
INPUTS = {
    "case": "X1 of tests/simcase/cad_analysis_cases.json (fixture plate_offset_hole)",
    "geometry_m": {"plate": [LX, LY, LZ], "hole_centre": [CX, CY], "hole_diameter": 2 * R, "hole": "through, along z"},
    "thermal_conductivity_W_per_m_K": K,
    "faces": {"left": "x = 0: 300 K", "wall": "the hole wall: 350 K",
              "end": "z = 6 mm: convection h = 200 W/(m^2 K), ambient 290 K", "other faces": "insulated"},
    "quantities": {"Q_wall": "outward heat rate through the hole wall (W; negative: heat enters)",
                   "Q_left": "outward heat rate through x = 0 (W)",
                   "Q_end": "outward convective rate through z = 6 mm, the integral of h (T - 290 K) (W)",
                   "T_mean_right": "area mean of T over x = 40 mm (K)"},
}


@BilinearForm
def conduction(u, v, w):
    return K * dot(grad(u), grad(v))


@BilinearForm
def robin(u, v, w):
    return H_CONV * u * v


@LinearForm
def robin_load(v, w):
    return H_CONV * (T_AMB - T_LEFT) * v  # theta = T - 300 K


@Functional
def facet_integral(w):
    return w.u


@Functional
def facet_area(w):
    return 1.0 + 0.0 * w.x[0]


def gmsh_mesh(h_mm, workdir):
    geo, msh = Path(workdir) / f"x1_{h_mm}.geo", Path(workdir) / f"x1_{h_mm}.msh"
    geo.write_text(GEO, encoding="utf-8")
    start = time.perf_counter()
    cmd = [*gmshio.gmsh_command(), "-3", str(geo), "-format", "msh41", "-clmax", repr(h_mm * 1e-3), "-v", "1",
           "-o", str(msh)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not msh.exists():
        raise SystemExit("gmsh failed:\n" + proc.stdout + proc.stderr)
    fem = gmshio.to_fem3d(gmshio.read_msh(msh))
    return MeshTet(np.ascontiguousarray(fem.nodes.T), np.ascontiguousarray(fem.tetrahedra.T)), time.perf_counter() - start


def facets(mesh):
    """Boundary facet sets by face, chosen from facet midpoints (the hole wall by its distance from the axis)."""
    mid = mesh.p[:, mesh.facets].mean(axis=1)
    b = mesh.boundary_facets()
    x, y, z = mid[:, b]
    tol = 1e-9
    radius = np.hypot(x - CX, y - CY)
    sets = {"left": b[np.abs(x) < tol], "right": b[np.abs(x - LX) < tol], "end": b[np.abs(z - LZ) < tol],
            "wall": b[(radius < R * 1.01) & (z > tol) & (z < LZ - tol)]}
    if sum(len(s) for s in sets.values()) == 0 or any(len(s) == 0 for s in sets.values()):
        raise SystemExit("a face has no facets")
    return sets


CG_TARGET, CG_RESTARTS, ROUNDING_GUARD = 1e-12, 20, 10.0


def solve_measures(A, b, x):
    r = np.linalg.norm(b - A @ x)
    scale = np.linalg.norm(abs(A) @ np.abs(x))
    nb = np.linalg.norm(b)
    return {"true_relative_residual": float(r / nb), "rounding_level": float(np.finfo(float).eps * scale / nb),
            "backward_error": float(r / (scale + nb))}


def cg(A, b):
    """Jacobi CG until the normwise backward error is at most 1e-12 and the true relative residual is within
    10 times its rounding level (the stop of the stage 5 stored references)."""
    jacobi = sp.diags(1.0 / A.diagonal())
    x, rtol, iterations, count = np.zeros_like(b), CG_TARGET / 2, 0, [0]
    for _ in range(CG_RESTARTS):
        count[0] = 0
        x, info = sla.cg(A, b, x0=x, rtol=rtol, atol=0.0, M=jacobi, maxiter=50 * A.shape[0],
                         callback=lambda xk: count.__setitem__(0, count[0] + 1))
        iterations += count[0]
        m = solve_measures(A, b, x)
        if m["backward_error"] <= CG_TARGET and m["true_relative_residual"] <= ROUNDING_GUARD * m["rounding_level"]:
            return x, {"iterations": iterations, **m, "cg_info": int(info)}
        rtol = max(rtol / 10, 1e-16)
    raise SystemExit(f"CG did not reach its stop ({m} after {iterations} iterations); nothing written")


def solve(mesh, element, direct=False):
    basis = Basis(mesh, element)
    sets = facets(mesh)
    end = FacetBasis(mesh, element, facets=sets["end"])
    A = (asm(conduction, basis) + asm(robin, end)).tocsr()
    b = asm(robin_load, end)
    dofs = {name: basis.get_dofs(facets=sets[name]).all() for name in ("left", "wall")}
    theta = np.zeros(basis.N)
    theta[dofs["left"]] = T_LEFT - 300.0
    theta[dofs["wall"]] = T_WALL - 300.0
    D = np.unique(np.concatenate(list(dofs.values())))
    I = basis.complement_dofs(D)
    Aii = A[I][:, I].tocsr()
    rhs = b[I] - A[I][:, D] @ theta[D]
    start = time.perf_counter()
    if direct:
        theta[I] = sla.spsolve(Aii.tocsc(), rhs)
        log = {"superlu": solve_measures(Aii, rhs, theta[I])}
    else:
        theta[I], log = cg(Aii, rhs)
    seconds = time.perf_counter() - start
    reaction = A @ theta - b  # the consistent heat rate INTO the body at Dirichlet DOFs
    right = FacetBasis(mesh, element, facets=sets["right"])
    endb = FacetBasis(mesh, element, facets=sets["end"])
    T_end = endb.interpolate(theta)
    q_end = float(facet_integral.assemble(endb, u=H_CONV * (T_end.value + 300.0 - T_AMB)))
    area_right = float(facet_area.assemble(right))
    T_right = float(facet_integral.assemble(right, u=right.interpolate(theta).value)) / area_right + 300.0
    values = {"Q_wall": -float(reaction[dofs["wall"]].sum()), "Q_left": -float(reaction[dofs["left"]].sum()),
              "Q_end": q_end, "T_mean_right": T_right}
    return values, {"tetrahedra": int(mesh.t.shape[1]), "unknowns": int(basis.N), "solve_s": round(seconds, 2),
                    "solve_log": log, "balance_W": values["Q_wall"] + values["Q_left"] + values["Q_end"],
                    "area_right_m2": area_right}


def richardson(q, h):
    """The registered rule at ratio 2: same-sign differences and an order in TRUSTED_ORDER extrapolate."""
    q1, q2, q3 = (float(x) for x in q)
    d12, d23 = q1 - q2, q2 - q3
    out = {"q": [q1, q2, q3], "h": list(h), "trusted_order": list(TRUSTED_ORDER), "rule": "ratio 2 (registered)"}
    if d12 != 0 and d23 != 0 and np.sign(d12) == np.sign(d23):
        p = math.log(d12 / d23) / math.log(2)
        out["observed_order"], out["d12_over_d23"] = p, d12 / d23
        if TRUSTED_ORDER[0] <= p <= TRUSTED_ORDER[1]:
            star = q3 - d23 / (2 ** p - 1)
            out.update(q_star=star, e_R=abs(star - q3) / abs(star), extrapolated=True,
                       note="asymptotic: same-sign differences and the order in the trusted range")
            return out
        reason = f"observed order {p:.3f} outside {list(TRUSTED_ORDER)}"
    else:
        out["observed_order"] = None
        reason = "the two differences change sign (or one is zero)"
    out.update(q_star=q3, e_R=3 * abs(q3 - q2) / abs(q3), extrapolated=False,
               note=f"not in the asymptotic range: {reason}; q* = q3, e_R = 3 |q3 - q2| / |q3|")
    return out


def up_one_figure(x):
    e = math.floor(math.log10(x))
    return math.ceil(round(x / 10 ** e, 9)) * 10 ** e


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode("utf-8")


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode("utf-8") + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def text_digest(path):
    data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def spec(name, unit, array, dtype="<f8"):
    array = np.ascontiguousarray(array, dtype=dtype)
    return {"name": name, "unit": unit, "dtype": dtype, "shape": list(array.shape), "data": array.ravel().tolist()}


NULL_REASONS = {
    "compile_s": "no compile step; source: generator",
    "threads": "BLAS threads left at the default and not logged; source: generator",
    "lock": "no hash-pinned lock beside the generator; the versions are the repository's pinned environment "
            "(tools/requirements-py312-linux.txt); source: generator",
    "product_commit": "not given with --product-commit; source: generator",
    "observed_order": "no observed order: the differences change sign or one is zero; source: generator",
}


def _null_paths(value, path=""):
    if value is None:
        yield path
    elif isinstance(value, dict):
        for key, child in value.items():
            yield from _null_paths(child, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _null_paths(child, f"{path}[{index}]")


def _plain(value):
    """Record strings without a space before a slash (the loader reads " /x" as an absolute path)."""
    if isinstance(value, str):
        return value.replace(" / ", "/").replace(" /", "/")
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_plain(v) for v in value]
    return value


def references():
    return [
        {"tool": "gmsh", "version": gmshio.gmsh_version(), "build": "PyPI wheel gmsh-4.15.2, the gmsh command",
         "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "GPL-2.0-or-later",
         "source": "https://gmsh.info",
         "install": {"kind": "pip", "command": "python -m pip install gmsh==4.15.2", "lock": None},
         "settings": {"command": "gmsh -3 case.geo -format msh41 -clmax h -v 1 -o case.msh",
                      "kernel": "OpenCASCADE, a box minus a cylinder",
                      "size": "uniform -clmax h; sizes from points, curvature and boundary extension off", "geo": GEO},
         "discretization": {"kind": "unstructured linear tetrahedra (Gmsh default 3D Delaunay)"},
         "arrays": ["tetrahedra"], "execution": "separate-process",
         "independence": {"product_loaded": False, "inputs_from_product": False,
                          "note": "the .msh is read by gmshio's parser (first-party); no product mesher or solver"}},
        {"tool": "scikit-fem", "version": skfem.__version__, "build": "PyPI wheel scikit-fem-12.0.2",
         "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "BSD-3-Clause",
         "source": "https://github.com/kinnala/scikit-fem",
         "install": {"kind": "pip", "command": "python -m pip install scikit-fem==12.0.2", "lock": None},
         "settings": {"forms": "k grad u . grad v; convection h u v and h (T_amb - 300 K) v on z = 6 mm",
                      "boundary": "Dirichlet on the P2 (P1) DOFs of x = 0 and of the hole wall; other faces natural",
                      "unknown": "theta = T - 300 K",
                      "linear solver": "P2: scipy.sparse.linalg.cg, Jacobi preconditioner, until the normwise backward "
                                       "error |b - A u|/(| |A| |u| | + |b|) <= 1e-12 and the true relative residual is "
                                       "within 10 times its rounding level; P1: SuperLU",
                      "rates": "Dirichlet faces: minus the sum of A u - b over their DOFs (A with the convection term); "
                               "Q_end: the facet integral of h (T - 290 K); T_mean_right: the facet integral of T over "
                               "x = 40 mm divided by its area"},
         "discretization": {"kind": "quadratic Lagrange tetrahedra (ElementTetP2) on Gmsh tetrahedra; linear "
                                    "(ElementTetP1) at h = 1 mm for tau_design", "levels_h_mm": LEVELS_MM},
         "arrays": ["grid_h_mm", "Q_*", "T_mean_right*", "e_R", "tau"], "execution": "in-process",
         "independence": {"product_loaded": False, "inputs_from_product": False}},
    ]


def run(args, workdir):
    wall = time.perf_counter()
    results, per_level = [], {}
    for h in LEVELS_MM:
        mesh, mesh_s = gmsh_mesh(h, workdir)
        values, info = solve(mesh, ElementTetP2())
        results.append(values)
        per_level[f"h={h:g} mm"] = {**info, "mesh_s": round(mesh_s, 2),
                                   "peak_rss_mb_so_far": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)}
        print(f"X1 P2 h={h:g} mm: {values} {info}", flush=True)
    p1_mesh, _ = gmsh_mesh(P1_LEVEL_MM, workdir)
    p1, p1_info = solve(p1_mesh, ElementTetP1(), direct=True)
    print(f"X1 P1 h={P1_LEVEL_MM:g} mm: {p1} {p1_info}", flush=True)
    rich = {name: richardson([r[name] for r in results], LEVELS_MM) for name in NAMES}
    design, tau = {}, {}
    for name in NAMES:
        star = rich[name]["q_star"]
        scale = abs(star) if UNITS[name] == "W" else abs(star - 300.0)  # a temperature: relative to its rise
        err = abs(p1[name] - star) / scale
        design[name] = {"p1_error": err, "scale": "|q*|" if UNITS[name] == "W" else "|q* - 300 K|",
                        "tau_design": up_one_figure(3 * err)}
        tau[name] = max(3 * rich[name]["e_R"], design[name]["tau_design"])
    self_check = [
        "balance Q_wall + Q_left + Q_end per P2 level (W): " + ", ".join(
            f"{per_level[k]['balance_W']:.2e}" for k in per_level) + f"; P1 at 1 mm: {p1_info['balance_W']:.2e}",
        "area of x = 40 mm per level (m^2): " + ", ".join(f"{per_level[k]['area_right_m2']!r}" for k in per_level)
        + f" (exact {LY * LZ!r})",
    ]
    for name in NAMES:
        r = rich[name]
        self_check.append(f"{name}: P2 {r['q']}, observed order {r['observed_order']}, q* {r['q_star']!r}, "
                          f"e_R {r['e_R']:.2e}; P1 at 1 mm {p1[name]!r}, error {design[name]['p1_error']:.2e}, "
                          f"tau_design {design[name]['tau_design']:g}, tau {tau[name]:g}")
    for line in self_check:
        print(line, flush=True)
    values = [spec("grid_h_mm", "mm", np.array(LEVELS_MM))]
    for name in NAMES:
        values.append(spec(name, UNITS[name], np.array([r[name] for r in results])))
        values.append(spec(f"{name}_reference", UNITS[name], np.array([rich[name]["q_star"]])))
        values.append(spec(f"{name}_p1_h1mm", UNITS[name], np.array([p1[name]])))
    values.append(spec("e_R", "1", np.array([rich[n]["e_R"] for n in NAMES])))
    values.append(spec("tau", "1", np.array([tau[n] for n in NAMES])))
    values.append(spec("tetrahedra", "1", np.array([per_level[k]["tetrahedra"] for k in per_level]), dtype="<i8"))
    cost = {"compile_s": None, "compute_s": round(sum(v["solve_s"] + v["mesh_s"] for v in per_level.values()), 1),
            "wall_time_s": round(time.perf_counter() - wall, 1),
            "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1), "threads": None,
            "not_measured": ["BLAS thread count"], "per_level": per_level, "p1_h1mm": p1_info}
    stored = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in values}
    values_sha256 = values_digest(stored)
    full_inputs = _plain({**INPUTS, "levels_h_mm": LEVELS_MM, "richardson": rich, "tau_design": design,
                          "tau_rule": "tau = max(3 e_R, tau_design); tau_design = 3 times the P1 error at h = 1 mm "
                                      "against q*, rounded up to one significant figure; relative to |q*| for a "
                                      "rate and to |q* - 300 K| for a temperature; e_R order and tau order: "
                                      + ", ".join(NAMES)})
    content_sha256 = hashlib.sha256(canonical_json({"inputs": full_inputs, "values_sha256": values_sha256})).hexdigest()
    out = _plain({
        "schema": SCHEMA, "case": CASE,
        "physics": "steady conduction, CAD stage 4 X1: plate with an off-centre through hole, fixed temperatures on "
                   "one side and the hole wall, convection on top",
        "comparison": "different-discretization",
        "role": "converged code-to-code reference with an independent mesh and solve, extrapolated by the "
                "registered Richardson rule with its error estimate e_R",
        "references": references(),
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": f"python {GENERATOR} --write OUTPUT_DIR", "product_commit": args.product_commit,
                      "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.processor() or platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__}"},
        "cost": cost,
        "matched": ["geometry: the CAD plate_offset_hole fixture's measures (40 x 20 x 6 mm, diameter 8 at (12, 8))",
                    "conductivity, both fixed temperatures and the convection", "the quantities' definitions"],
        "not_matched": ["mesher: Gmsh Delaunay against the CAD worker and meshloom",
                        "element: quadratic Lagrange here, linear on our path",
                        "the hole: Gmsh's own sampling of the cylinder against the CAD worker's"],
        "reference_self_check": self_check, "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for determinism"],
        "consumers": [CONSUMER], "provenance_status": "complete", "regeneration": [],
    })
    out.update(inputs=full_inputs, values=values, values_sha256=values_sha256, content_sha256=content_sha256)
    nulls = sorted(set(_null_paths(out)))
    unexplained = [n for n in nulls if n.rsplit(".", 1)[-1].split("[")[0] not in NULL_REASONS]
    if unexplained:
        raise SystemExit(f"null fields without a reason: {unexplained}; nothing written")
    out["not_recorded"] = {n: NULL_REASONS[n.rsplit(".", 1)[-1].split("[")[0]] for n in nulls}
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", type=Path, default=None, metavar="DIR", help="write the record into DIR")
    parser.add_argument("--product-commit", default=None, help="the repository commit this generator was read from")
    args = parser.parse_args(argv)
    if gmshio.gmsh_command() is None:
        raise SystemExit("Gmsh is not available: install the gmsh wheel of tools/requirements-py312-linux.txt")
    stored_path = Path(__file__).resolve().parents[1] / RECORD_DIR / RECORD_FILE
    with tempfile.TemporaryDirectory() as workdir:
        fresh = run(args, workdir)
    if args.write:
        target = args.write / RECORD_FILE
        if target.resolve() == stored_path.resolve():
            raise SystemExit("refusing to overwrite the stored record in tests/; write elsewhere and review the change")
        args.write.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(fresh, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {target}")
        return
    stored = json.loads(stored_path.read_text(encoding="utf-8"))
    new = {v["name"]: v["data"] for v in fresh["values"]}
    old = {v["name"]: v["data"] for v in stored["values"]}
    same = new == old
    for name in sorted(set(new) | set(old)):
        a, b = np.asarray(new.get(name, [np.nan])), np.asarray(old.get(name, [np.nan]))
        print(f"{name}: {'identical' if np.array_equal(a, b) else 'DIFFERS'}"
              + ("" if a.shape != b.shape else f"; max |diff| {np.max(np.abs(a - b)):.3e}"))
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
