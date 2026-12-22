# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored NLopt MMA references of galerkin's moving-asymptotes update.

NLopt's LD_MMA (Svanberg's globally convergent MMA, the CCSA variant of NLopt 2.11.0) on three problems,
held here as plain numbers. This script imports NLopt, scikit-fem, NumPy and SciPy and no openphysics
package, so the reference stays independent:

- Svanberg (1987)'s 5-variable cantilever: minimize 0.0624 sum x subject to
  61/x1^3 + 37/x2^3 + 19/x3^3 + 7/x4^3 + 1/x5^3 <= 1, 1e-3 <= x <= 10, from x = 5;
- the convex bar of the 3D topology tests: 2 m x 0.5 m x 0.5 m, Kuhn box 20 x 5 x 5, clamped on x = 0,
  axial body force 1e6 N/m^3, E_0 = 200e9 Pa, nu = 0, SIMP p = 1, E_min = 1e-9 E_0, filter radius 0.2 m,
  volume fraction 0.5;
- the 3D cantilever: 3 m x 1 m x 0.5 m, Kuhn box 24 x 8 x 4, clamped on x = 0, traction (0, -1e6, 0) Pa on
  x = 3, nu = 0.3, p = 3, filter radius 0.15 m, volume fraction 0.3, 600 evaluations.

The topology problems are assembled with scikit-fem's P1-tetrahedron vector elasticity (moduli per element
from an ElementTetP0 field), the cone density filter weighted by element volume is built here with SciPy's
cKDTree, and the volume is an inequality (filtered volume fraction <= f) for NLopt.

NLopt's Python wheel is MIT; its compiled library is LGPL-2.1-or-later as a whole. It is run only here, in
its own environment, never in the test suite. Install the pinned environment beside this file into its own
virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_mma_references.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import json
import platform
import subprocess
import time
from itertools import permutations
from pathlib import Path

import nlopt
import numpy as np
import scipy
import skfem
from scipy.spatial import cKDTree
from skfem.helpers import ddot, eye, sym_grad, trace

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_crosscheck_nlopt_topology_mma.py"
E0, RATIO = 200e9, 1e-9


def kuhn_box(lx, ly, lz, nx, ny, nz):
    """Nodes in (i, j, k) order, k fastest; the 6 tetrahedra of each cube in itertools.permutations order."""
    x, y, z = np.linspace(0, lx, nx + 1), np.linspace(0, ly, ny + 1), np.linspace(0, lz, nz + 1)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    cubes = nx*ny*nz
    tets = np.empty((6*cubes, 4), dtype=int)
    for p, order in enumerate(permutations(range(3))):
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        for v, d in enumerate(step):
            tets[p*cubes:(p + 1)*cubes, v] = ((I + d[0])*(ny + 1) + J + d[1])*(nz + 1) + K + d[2]
    return nodes, tets


class Topology:
    """Minimum compliance with SIMP and a cone density filter, assembled by scikit-fem."""

    def __init__(self, size, cells, nu, exponent, radius, body=None, traction=None):
        nodes, tets = kuhn_box(*size, *cells)
        self.mesh = skfem.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T))
        element = skfem.ElementVector(skfem.ElementTetP1())
        self.basis = skfem.Basis(self.mesh, element, intorder=2)
        self.zero = self.basis.with_element(skfem.ElementTetP0())
        lam, mu = nu/((1 + nu)*(1 - 2*nu)), 1/(2*(1 + nu))

        def stress(strain):
            return 2*mu*strain + lam*eye(trace(strain), 3)

        self.form = skfem.BilinearForm(lambda u, v, w: w["E"]*ddot(stress(sym_grad(u)), sym_grad(v)))
        self.energy = skfem.Functional(lambda w: ddot(stress(sym_grad(w["u"])), sym_grad(w["u"])))
        load = np.zeros(self.basis.N)
        if body is not None:
            load += skfem.asm(skfem.LinearForm(lambda v, w: body[0]*v[0] + body[1]*v[1] + body[2]*v[2]), self.basis)
        if traction is not None:
            facets = self.mesh.facets_satisfying(lambda x: np.isclose(x[0], size[0]), boundaries_only=True)
            facet = skfem.FacetBasis(self.mesh, element, facets=facets, intorder=2)
            load += skfem.asm(skfem.LinearForm(lambda v, w: traction[0]*v[0] + traction[1]*v[1] + traction[2]*v[2]),
                              facet)
        self.load = load
        self.clamped = self.basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
        self.exponent = exponent
        p = nodes[tets]
        self.volumes = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])))/6
        self.centroids = p.mean(axis=1)
        tree = cKDTree(self.centroids)
        rows, cols = [], []
        for i, js in enumerate(tree.query_ball_point(self.centroids, radius, return_sorted=True)):
            rows += [i]*len(js)
            cols += list(js)
        rows, cols = np.array(rows), np.array(cols)
        w = radius - np.linalg.norm(self.centroids[rows] - self.centroids[cols], axis=1)
        keep = w > 0
        rows, cols, w = rows[keep], cols[keep], w[keep]*self.volumes[cols[keep]]
        sums = np.bincount(rows, weights=w, minlength=len(self.volumes))
        self.filter = scipy.sparse.csr_array((w/sums[rows], (rows, cols)), shape=(len(self.volumes),)*2)
        self.volume_weights = self.filter.T @ (self.volumes/self.volumes.sum())

    def evaluate(self, x):
        rho = self.filter @ x
        modulus = RATIO*E0 + rho**self.exponent*(E0 - RATIO*E0)
        K = skfem.asm(self.form, self.basis, E=self.zero.interpolate(modulus))
        u = skfem.solve(*skfem.condense(K, self.load, D=self.clamped))
        energy = self.energy.elemental(self.basis, u=self.basis.interpolate(u))
        sensitivity = -self.exponent*rho**(self.exponent - 1)*(E0 - RATIO*E0)*energy
        return float(self.load @ u), self.filter.T @ sensitivity, rho


def mma_topology(problem, fraction, maxeval, ftol):
    n = len(problem.volumes)
    scale = {}
    state = {}

    def objective(x, grad):
        c, g, rho = problem.evaluate(x)
        s = scale.setdefault("c", c)
        if grad.size:
            grad[:] = g/s
        state.update(c=c, rho=rho)
        return c/s

    def volume(x, grad):
        if grad.size:
            grad[:] = problem.volume_weights
        return float(problem.volume_weights @ x) - fraction

    opt = nlopt.opt(nlopt.LD_MMA, n)
    opt.set_min_objective(objective)
    opt.add_inequality_constraint(volume, 1e-10)
    opt.set_lower_bounds(0.0)
    opt.set_upper_bounds(1.0)
    opt.set_maxeval(maxeval)
    if ftol:
        opt.set_ftol_rel(ftol)
    x = opt.optimize(np.full(n, fraction))
    c, g, rho = problem.evaluate(x)
    return x, c, rho, opt.get_numevals(), opt.last_optimize_result()


def svanberg_cantilever():
    c = np.array([61.0, 37.0, 19.0, 7.0, 1.0])

    def f(x, grad):
        if grad.size:
            grad[:] = 0.0624
        return 0.0624*float(x.sum())

    def g(x, grad):
        if grad.size:
            grad[:] = -3*c/x**4
        return float(np.sum(c/x**3)) - 1.0

    opt = nlopt.opt(nlopt.LD_MMA, 5)
    opt.set_min_objective(f)
    opt.add_inequality_constraint(g, 1e-14)
    opt.set_lower_bounds(1e-3)
    opt.set_upper_bounds(10.0)
    opt.set_xtol_rel(1e-12)
    opt.set_ftol_rel(1e-15)
    opt.set_maxeval(20000)
    x = opt.optimize(np.full(5, 5.0))
    return x, opt.last_optimum_value(), g(x, np.empty(0)), opt.get_numevals()


def digest(arrays):
    h = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        a = np.asarray(a)
        for part in (name, a.dtype.str, repr(a.shape)):
            h.update(part.encode() + b"\0")
        h.update(a.tobytes(order="C"))
    return h.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def generator_clean(path):
    try:
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch", path.name], cwd=path.parent,
                                 capture_output=True).returncode == 0
        changed = subprocess.run(["git", "status", "--porcelain", "--", path.name], cwd=path.parent,
                                 capture_output=True, text=True).stdout.strip()
    except OSError:
        return False
    return tracked and not changed


def build(product_commit):
    start = time.time()
    sx, sf, sg, sevals = svanberg_cantilever()
    bar = Topology((2.0, 0.5, 0.5), (20, 5, 5), 0.0, 1.0, 0.2, body=(1e6, 0.0, 0.0))
    bx, bc, brho, bevals, bresult = mma_topology(bar, 0.5, 2000, 1e-12)
    stations = np.clip((bar.centroids[:, 0]/0.1).astype(int), 0, 19)
    profile = np.bincount(stations, weights=bar.volumes*brho, minlength=20)/np.bincount(
        stations, weights=bar.volumes, minlength=20)
    bar_volume = float(bar.volumes @ brho/bar.volumes.sum())
    cant = Topology((3.0, 1.0, 0.5), (24, 8, 4), 0.3, 3.0, 0.15, traction=(0.0, -1e6, 0.0))
    cx, cc, crho, cevals, cresult = mma_topology(cant, 0.3, 600, 0.0)
    cant_volume = float(cant.volumes @ crho/cant.volumes.sum())
    wall = time.time() - start
    arrays, specs = {}, []

    def add(name, unit, a, dtype="<f8"):
        a = np.ascontiguousarray(np.asarray(a, dtype=dtype))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        specs.append({"name": name, "unit": unit, "dtype": dtype, "shape": list(a.shape), "data": a.ravel().tolist()})

    add("svanberg_x", "1", sx)
    add("svanberg_objective", "1", [sf])
    add("bar_compliance", "J", [bc])
    add("bar_density_profile", "1", profile)
    add("cantilever_compliance", "J", [cc])
    inputs = {
        "svanberg": "minimize 0.0624 sum x s.t. 61/x1^3 + 37/x2^3 + 19/x3^3 + 7/x4^3 + 1/x5^3 <= 1, "
                    "1e-3 <= x <= 10, start x = 5 (Svanberg 1987); NLopt xtol_rel 1e-12, ftol_rel 1e-15",
        "bar": {"box": [2.0, 0.5, 0.5], "cubes": [20, 5, 5], "supports": "every displacement component zero on x = 0",
                "body_force_N_per_m3": [1e6, 0.0, 0.0], "youngs_modulus_Pa": E0, "poisson_ratio": 0.0,
                "penalization_exponent": 1.0, "minimum_stiffness_ratio": RATIO, "filter_radius_m": 0.2,
                "volume_fraction": 0.5, "nlopt": "maxeval 2000, ftol_rel 1e-12, volume <= f",
                "profile": "volume-weighted mean filtered density of the tetrahedra whose centroid lies in each of "
                           "the 20 stations 0.1 m long along x"},
        "cantilever": {"box": [3.0, 1.0, 0.5], "cubes": [24, 8, 4], "supports": "every displacement component zero on x = 0",
                       "traction_Pa_on_x3": [0.0, -1e6, 0.0], "youngs_modulus_Pa": E0, "poisson_ratio": 0.3,
                       "penalization_exponent": 3.0, "minimum_stiffness_ratio": RATIO, "filter_radius_m": 0.15,
                       "volume_fraction": 0.3, "nlopt": "maxeval 600, volume <= f"},
        "mesh": "Kuhn subdivision, 6 tetrahedra per cube (galerkin box_mesh rule, written again here)",
    }
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    version = f"{nlopt.version_major()}.{nlopt.version_minor()}.{nlopt.version_bugfix()}"
    return {
        "schema": SCHEMA, "case": "nlopt_mma_references",
        "physics": "minimum-compliance topology optimization (SIMP, density filter) and Svanberg's cantilever, "
                   "solved by NLopt's moving-asymptotes method",
        "comparison": "same-discretization",
        "role": "independent optimizer reference for galerkin's MMA update: the published cantilever, the convex "
                "bar (one optimum) and the nonconvex 3D cantilever (informative, local optima may differ)",
        "references": [{
            "tool": "nlopt", "version": version, "build": f"PyPI wheel nlopt-{version} (nlopt-python)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "LGPL-2.1-or-later", "source": "https://github.com/stevengj/nlopt",
            "install": {"kind": "pip",
                        "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/nlopt/requirements.txt"},
            "settings": {"algorithm": "nlopt.LD_MMA", "assembly": f"scikit-fem {skfem.__version__} "
                         "ElementVector(ElementTetP1), intorder 2, skfem.condense and skfem.solve (SciPy SuperLU)",
                         "objective scaling": "compliance over its value at the start"},
            "discretization": {"kind": "P1 tetrahedra on Kuhn boxes 20 x 5 x 5 and 24 x 8 x 4"},
            "arrays": ["*"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported; mesh, filter and loads built here"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/nlopt/generate_mma_references.py", "sha256": gen_sha,
                      "command": "python generate_mma_references.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__}, scikit-fem {skfem.__version__}"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 1), "peak_rss_mb": None,
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time",
                                                   "peak memory", "threads"]},
        "inputs": inputs,
        "matched": ["mesh rule, loads, supports, material, SIMP law, filter rule and volume fraction of the tests"],
        "not_matched": ["NLopt's MMA (CCSA with inner conservative iterations) against galerkin's 1987 MMA; "
                        "volume as an inequality (<= f) against galerkin's equality; scikit-fem assembly"],
        "reference_self_check": [
            f"cantilever (Svanberg): constraint {sg:.2e} after {sevals} evaluations",
            f"bar: {bevals} evaluations (NLopt result {bresult}), filtered volume fraction {bar_volume:.12f}",
            f"3D cantilever: {cevals} evaluations (NLopt result {cresult}), filtered volume fraction {cant_volume:.12f}",
        ],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows"],
        "values": specs, "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.peak_rss_mb": "not measured; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--product-commit", default=None)
    args = parser.parse_args()
    record = build(args.product_commit)
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(args.output, *record["reference_self_check"], sep="\n  ")


if __name__ == "__main__":
    main()
