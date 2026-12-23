# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored reference of a vibrating solid in water: scikit-fem's solid and Bempp-cl's fluid, joined here.

An L-shaped polymer body (1 x 0.8 x 0.6 m, one quarter cut out) in water, free, under the traction (1, 2 i, 0.5) Pa on its
whole surface, at 400 Hz, exp(-i omega t). scikit-fem gives the mesh, the P1 elastic stiffness and mass, the traction load
and the mean normal displacement of every wet triangle; Bempp-cl the dense Burton-Miller operators and the far-field
operators, P1 pressure and piecewise constant dp/dn. NumPy joins them: normal force area times mean pressure, the reactive
part of the impedance from the boundary elements and the dissipative part from the far field, and a dense direct solve in
place of the product's iteration. No openphysics package is imported.

Install the pinned environment beside this file into its own virtual environment, then run from this directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements-vibrating-solid.txt
    python generate_vibrating_solid.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record with its payload OUTPUT.npz. Nothing is written into the
repository unless OUTPUT.json is the record's path there.
"""
import argparse
import datetime
import hashlib
import json
import platform
import subprocess
import sys
import time
from importlib.metadata import version
from pathlib import Path

import bempp_cl.api as bempp
import numpy as np
import skfem
from bempp_cl.api.operators.boundary import helmholtz, sparse
from bempp_cl.api.operators.far_field import helmholtz as far_field
from skfem.helpers import ddot, dot, sym_grad, trace

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_reference_bempp_vibrating_solid.py"
FREQUENCY = 400.0
YOUNGS, POISSON, DENSITY = 3e9, 0.35, 1200.0
FLUID_DENSITY, SOUND_SPEED = 1000.0, 1500.0
TRACTION = np.array([1.0, 2.0j, 0.5])


def digest(arrays):
    hsh = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        a = np.asarray(a)
        for part in (name, a.dtype.str, repr(a.shape)):
            hsh.update(part.encode() + b"\0")
        hsh.update(a.tobytes(order="C"))
    return hsh.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def generator_clean(path):
    """True when the generator is tracked and unmodified in its checkout (False if git cannot tell)."""
    try:
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch", path.name], cwd=path.parent,
                                 capture_output=True).returncode == 0
        changed = subprocess.run(["git", "status", "--porcelain", "--", path.name], cwd=path.parent,
                                 capture_output=True, text=True).stdout.strip()
    except OSError:
        return False
    return tracked and not changed


def body_mesh():
    mesh = skfem.MeshTet.init_tensor(np.linspace(0, 1.0, 5), np.linspace(0, 0.8, 5), np.linspace(0, 0.6, 4))
    centre = mesh.p[:, mesh.t].mean(axis=1)
    return mesh.remove_elements(np.flatnonzero((centre[0] > 0.5) & (centre[1] > 0.4)))


def solid_parts(mesh, omega):
    """(dynamic stiffness, load, (T, dofs) mean normal displacement, wet triangles wound outward, dofs by node)."""
    basis = skfem.Basis(mesh, skfem.ElementVector(skfem.ElementTetP1()), intorder=2)
    lame, shear = YOUNGS * POISSON / ((1 + POISSON) * (1 - 2 * POISSON)), YOUNGS / (2 * (1 + POISSON))

    @skfem.BilinearForm
    def stiffness(u, v, w):
        return lame * trace(sym_grad(u)) * trace(sym_grad(v)) + 2 * shear * ddot(sym_grad(u), sym_grad(v))

    @skfem.BilinearForm
    def mass(u, v, w):
        return DENSITY * dot(u, v)
    dynamic = (stiffness.assemble(basis) - omega ** 2 * mass.assemble(basis)).toarray()
    facets = mesh.boundary_facets()
    wet = basis.boundary(facets)
    load = sum(TRACTION[d] * skfem.LinearForm(lambda v, w, d=d: v[d]).assemble(wet) for d in range(3))
    # one facet at a time: the mean of u . n
    rows, winding = np.zeros((len(facets), basis.N)), []
    for n, facet in enumerate(facets):
        one = basis.boundary(np.array([facet]))
        area = skfem.Functional(lambda w: 1.0 + 0.0 * w.x[0]).assemble(one)
        rows[n] = skfem.LinearForm(lambda v, w: dot(w.n, v)).assemble(one) / area
        a, b, c = mesh.facets[:, facet]
        across = np.cross(mesh.p[:, b] - mesh.p[:, a], mesh.p[:, c] - mesh.p[:, a])
        winding.append((a, b, c) if across @ one.normals[:, 0, 0] > 0 else (a, c, b))
    return dynamic, load, rows, np.array(winding), basis.nodal_dofs


def solve(mesh, order):
    bempp.GLOBAL_PARAMETERS.quadrature.regular = order
    bempp.GLOBAL_PARAMETERS.quadrature.singular = order
    omega = 2 * np.pi * FREQUENCY
    k = omega / SOUND_SPEED
    dynamic, load, mean, winding, dofs = solid_parts(mesh, omega)
    nodes, triangles = np.unique(winding, return_inverse=True)
    triangles = triangles.reshape(-1, 3)
    grid = bempp.Grid(mesh.p[:, nodes], triangles.T.astype("uint32"))
    linear, constant = bempp.function_space(grid, "P", 1), bempp.function_space(grid, "DP", 0)
    assert np.array_equal(linear.local2global, triangles)
    area = grid.volumes
    alpha = 1j / max(k, 1.0 / np.sqrt(np.sum(area) / (4.0 * np.pi)))
    options = {"assembler": "dense", "device_interface": "numba"}

    def dense(operator):
        return np.asarray(operator.weak_form().to_dense())
    matrix = 0.5 * dense(sparse.identity(linear, linear, linear)) \
        - dense(helmholtz.double_layer(linear, linear, linear, k, **options)) \
        + alpha * dense(helmholtz.hypersingular(linear, linear, linear, k, **options))
    right = -dense(helmholtz.single_layer(constant, linear, linear, k, **options)) \
        - alpha * (0.5 * dense(sparse.identity(constant, linear, linear))
                   + dense(helmholtz.adjoint_double_layer(constant, linear, linear, k, **options)))
    pressure_of = np.linalg.solve(matrix, right)                                     # P1 pressure per unit dp/dn
    average = np.zeros((len(triangles), len(nodes)))
    np.add.at(average, (np.arange(len(triangles))[:, None], triangles), area[:, None] / 3.0)
    raw = average @ pressure_of
    # the far field over a rule exact far beyond the body's harmonics
    z, w = np.polynomial.legendre.leggauss(24)
    phi = 2 * np.pi * np.arange(48) / 48
    s = np.sqrt(1 - z * z)
    points = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.repeat(z[:, None], 48, 1)]).reshape(3, -1)
    weights = np.repeat(w, 48) * 2 * np.pi / 48
    double, single = far_field.double_layer(linear, points, k), far_field.single_layer(constant, points, k)

    def columns(operator, space):
        out = []
        for n in range(space.global_dof_count):
            unit = np.zeros(space.global_dof_count, dtype=complex)
            unit[n] = 1.0
            out.append(operator.evaluate(bempp.GridFunction(space, coefficients=unit))[0])
        return np.array(out).T
    amplitude = columns(double, linear) @ pressure_of - columns(single, constant)
    impedance = 0.5 * (raw + raw.conj().T) - 1j * k * (amplitude.conj().T * weights) @ amplitude
    coupled = dynamic + FLUID_DENSITY * omega ** 2 * mean.T @ impedance @ mean
    displacement = np.linalg.solve(coupled, load)
    derivative = FLUID_DENSITY * omega ** 2 * mean @ displacement
    power = np.sum(weights * np.abs(amplitude @ derivative) ** 2) / (2 * FLUID_DENSITY * SOUND_SPEED)
    fed = 0.5 * np.vdot(-1j * omega * displacement, load).real
    return displacement[dofs].T, pressure_of @ derivative, nodes, power, fed


def build(product_commit, payload):
    started = time.perf_counter()
    mesh = body_mesh()
    coarse, fine = (solve(mesh, order) for order in (6, 8))
    gap = [np.linalg.norm(fine[i] - coarse[i]) / np.linalg.norm(fine[i]) for i in (0, 1)]
    checks = [f"relative change of the displacement and the pressure between quadrature orders 6 and 8 = {gap[0]:.3e}, {gap[1]:.3e}",
              f"fed power over radiated power - 1 = {fine[4] / fine[3] - 1:.3e}"]
    arrays = {"nodes": mesh.p.T.astype("<f8"), "tetrahedra": mesh.t.T.astype("<i4"), "wet_nodes": fine[2].astype("<i4"),
              "displacement": fine[0].astype("<c16"), "pressure": fine[1].astype("<c16"),
              "radiated_power": np.array([fine[3]], dtype="<f8")}
    assert all(np.all(np.isfinite(a)) for a in arrays.values())
    np.savez_compressed(payload, **arrays)
    inputs = {"case": "Free L-shaped polymer body in water under a uniform traction on its whole surface (P1 solid, P1 "
                      "pressure, piecewise constant normal derivative)",
              "frequency": FREQUENCY, "youngs_modulus": YOUNGS, "poisson_ratio": POISSON, "mass_density": DENSITY,
              "fluid_mass_density": FLUID_DENSITY, "speed_of_sound": SOUND_SPEED,
              "traction_real": TRACTION.real.tolist(), "traction_imag": TRACTION.imag.tolist(),
              "time_convention": "exp(-i omega t)"}
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    lock = "tests/galerkin/reference_values/bempp-cl/requirements-vibrating-solid.txt"

    def reference(tool, url, license_name, settings, kind, names):
        return {"tool": tool, "version": version(tool), "build": f"PyPI wheel {tool}-{version(tool)}",
                "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": license_name, "source": url,
                "install": {"kind": "pip", "lock": lock,
                            "command": f"python -m pip install --require-hashes --only-binary :all: -r {Path(lock).name}"},
                "settings": settings, "discretization": {"kind": kind}, "arrays": names, "execution": "separate-process",
                "independence": {"product_loaded": False, "inputs_from_product": False,
                                 "note": "no openphysics package imported; the two tools are joined with NumPy"}}
    return {
        "schema": SCHEMA, "case": "bempp_skfem_vibrating_solid",
        "physics": "forced vibration of an elastic solid in an unbounded fluid, both ways coupled",
        "comparison": "same-discretization",
        "role": "code-to-code check of the solid, the fluid, their coupling and the solve on one mesh; the analytical gates "
                "are series of elastic spheres, not these values",
        "references": [
            reference("scikit-fem", "https://github.com/kinnala/scikit-fem", "BSD-3-Clause",
                      {"elements": "ElementVector(ElementTetP1), intorder 2"}, "P1 tetrahedra on the stored mesh",
                      ["nodes", "tetrahedra", "wet_nodes", "displacement"]),
            reference("bempp-cl", "https://github.com/bempp/bempp-cl", "MIT",
                      {"operators": "helmholtz boundary and far-field operators, dense, numba", "quadrature": "8 and 8"},
                      "continuous P1 pressure and piecewise constant dp/dn on the wet triangles",
                      ["pressure", "radiated_power"])],
        "generator": {"path": "tests/galerkin/reference_values/bempp-cl/generate_vibrating_solid.py", "sha256": gen_sha,
                      "command": "python generate_vibrating_solid.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64/complex128", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(time.perf_counter() - started, 1),
                 "peak_rss_mb": None, "threads": None,
                 "not_measured": ["compile time", "compute time", "peak memory", "thread count"]},
        "inputs": inputs,
        "matched": ["mesh, elements, coupling, far-field dissipation, material, load, frequency, exp(-i omega t)"],
        "not_matched": ["quadrature rules", "dense direct solve against the product's iteration"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows"],
        "payload": {"file": payload.name, "format": "npz", "file_sha256": hashlib.sha256(payload.read_bytes()).hexdigest(),
                    "arrays": sorted(arrays)},
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "numba compile not timed; source: generator output",
                         "cost.compute_s": "not timed apart from the wall time; source: generator output",
                         "cost.peak_rss_mb": "not measured; source: generator output",
                         "cost.threads": "not logged; source: generator output"},
        "regeneration": [],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output")
    ap.add_argument("--product-commit", default="unknown")
    args = ap.parse_args(argv)
    record = build(args.product_commit, Path(args.output).with_suffix(".npz"))
    Path(args.output).write_text(json.dumps(record, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
