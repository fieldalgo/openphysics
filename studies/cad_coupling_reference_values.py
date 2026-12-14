# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored 3D references of CAD stage 7b cases CA1 and C3F: the coupled Picard loop in scikit-fem.

Contract version 14 section 15 proposes, for a 3D check of the coupled solve, values stored from a scikit-fem
(BSD-3-Clause) assembly of the same Picard loop. This file writes that loop independently of the product's
path (the CAD worker, meshloom, galerkin and simcase are not imported): scikit-fem 12.0.2 linear tetrahedra on
its own structured box mesh (``MeshTet.init_tensor``), assembled and solved with SciPy's SuperLU.

The loop, per backward Euler interval, from the previous interval's state (contract version 14 section 9):

1. sigma on each tetrahedron from the table at the mean of its four nodal temperatures (linear table);
2. the electric problem div(sigma grad V) = 0 with V fixed on the two electrode faces, giving the Joule heat
   sigma |grad V|^2 per tetrahedron (constant on P1);
3. the heat problem rho_c M (T - T_prev) / dt + K T = F(q_J + q_te), every face insulated, q_te the
   thermoelastic heat -T0 beta (tr eps - tr eps_prev) / dt per tetrahedron (C3F only; rho_c_eps there);
4. (C3F) the elastic problem of the held body with the thermal strain alpha (T - T_ref), every face fixed;
5. stop when max |T* - T_k| <= 1e-9 K, the largest relative change of sigma is at most 1e-8 and (C3F) the
   largest change of a displacement component is at most 1e-8 of the largest displacement or 1e-18 m,
   whichever is larger.

Cases (tests/simcase/cad_coupling_cases.json):

- CA1: two 20 x 10 x 5 mm plates bonded end to end, here one 40 x 10 x 5 mm box (a bonded contact is
  continuity), sigma table 250 K: 5e4, 600 K: 4e5 S/m, k 10 W/(m K), rho c 1e6 J/(m^3 K), 0.04 V across x,
  from 300 K to 1000 s in 100 steps.
- C3F: one 20 x 10 x 5 mm plate, the same sigma table, 0.02 V across x, every face held, E 1e9 Pa, nu 0.25,
  alpha 1e-3 /K, T_ref = T0 = 300 K, rho c 3.8e6 J/(m^3 K) so rho c_eps = rho c - 3 T0 alpha beta = 2e6, from
  300 K to 1000 s in 100 steps.

Both are uniform in temperature, so the reference also checks itself against backward Euler's recursion of
contract R1 (reference_self_check). Run from the repository root.

- Compare (the default): regenerate into a temporary directory and print the per-array difference against
  the stored record; exit nonzero on any difference. It writes nothing.
- ``--case {CA1,C3F} --write DIR [--product-commit SHA]`` writes that case's record into DIR; it refuses to
  overwrite the stored record in tests/.
"""
import argparse
import datetime
import hashlib
import json
import platform
import resource
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse.linalg as sla
import skfem
from skfem import (
    Basis,
    BilinearForm,
    ElementTetP1,
    ElementVector,
    LinearForm,
    MeshTet,
    asm,
    condense,
    solve,
)
from skfem.helpers import ddot, div, dot, grad, sym_grad

SCHEMA = "openphysics.reference-values/1"
GENERATOR = "studies/cad_coupling_reference_values.py"
CONSUMER = "tests/simcase/test_reference_cad_coupling.py"
RECORD_DIR = "tests/simcase/reference_values/skfem"
H = 2e-3
SIGMA_TABLE = {"kelvin": [250.0, 600.0], "values": [5e4, 4e5]}
T0 = 300.0
TOL_K, TOL_SIGMA, TOL_U = 1e-9, 1e-8, 1e-8
ITERATIONS = 50

CASES = {
    "CA1": {"record": "cad_coupling_series_assembly.json", "length": 0.04, "volts": 0.04, "rho_c": 1e6,
            "elastic": None, "end_s": 1000.0, "steps": 100,
            "case": "CA1 of tests/simcase/cad_coupling_cases.json (two plates bonded in series)",
            "physics": "transient coupled Joule heating (electric <-> heat, sigma(T) table), CAD stage 7b CA1"},
    "C3F": {"record": "cad_coupling_three_fields.json", "length": 0.02, "volts": 0.02, "rho_c": 3.8e6,
            "elastic": {"E": 1e9, "nu": 0.25, "alpha": 1e-3, "T_ref": 300.0}, "end_s": 1000.0, "steps": 100,
            "case": "C3F of tests/simcase/cad_coupling_cases.json (electric, heat and structure in one loop)",
            "physics": "transient coupled Joule heating with coupled thermo-elasticity of a held body, CAD stage 7b "
                       "C3F"},
}
WIDTH, THICK, K = 0.01, 0.005, 10.0


def sigma_of(t):
    ks, vs = SIGMA_TABLE["kelvin"], SIGMA_TABLE["values"]
    if np.any(t < ks[0]) or np.any(t > ks[1]):
        raise SystemExit(f"a temperature left the sigma table: {t.min()} to {t.max()} K")
    return vs[0] + (vs[1] - vs[0]) * (t - ks[0]) / (ks[1] - ks[0])


@BilinearForm
def laplace(u, v, w):
    return w["c"] * dot(grad(u), grad(v))


@BilinearForm
def mass(u, v, _):
    return u * v


@LinearForm
def source(v, w):
    return w["q"] * v


def lame(el):
    lam = el["E"] * el["nu"] / ((1 + el["nu"]) * (1 - 2 * el["nu"]))
    mu = el["E"] / (2 * (1 + el["nu"]))
    return lam, mu


def per_element(basis, values):
    return np.repeat(np.asarray(values, float)[:, None], basis.X.shape[1], axis=1)


def solve_case(name):
    cfg = CASES[name]
    length = cfg["length"]
    mesh = MeshTet.init_tensor(*(np.linspace(0, d, round(d / H) + 1) for d in (length, WIDTH, THICK)))
    basis = Basis(mesh, ElementTetP1())
    tets = mesh.t
    left = basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
    right = basis.get_dofs(lambda x: np.isclose(x[0], length)).all()
    electrodes = np.concatenate([left, right])
    volume = asm(LinearForm(lambda v, _: v), basis).sum()
    m = asm(mass, basis)
    k_heat = asm(laplace, basis, c=per_element(basis, np.full(mesh.nelements, K)))
    el = cfg["elastic"]
    rho_c = cfg["rho_c"]
    if el is not None:
        lam, mu = lame(el)
        beta = (3 * lam + 2 * mu) * el["alpha"]
        rho_c = rho_c - 3 * T0 * el["alpha"] * beta                 # the capacity at constant strain
        vbasis = Basis(mesh, ElementVector(ElementTetP1()))
        k_el = asm(BilinearForm(lambda u, v, _: lam * div(u) * div(v) + 2 * mu * ddot(sym_grad(u), sym_grad(v))),
                   vbasis)
        held = vbasis.get_dofs().all()                                # every boundary displacement DOF
    dt = cfg["end_s"] / cfg["steps"]
    t_now = np.full(mesh.nvertices, T0)
    u_now = np.zeros(3 * mesh.nvertices) if el is not None else None
    tr_now = np.zeros(mesh.nelements)
    rows = {"time_s": [], "T_mean": [], "T_min": [], "T_max": [], "current_A": [], "power_W": [], "iterations": [],
            "temperature_change_K": [], "conductivity_change_rel": [], "thermoelastic_W": [], "stored_J": []}
    if el is not None:
        rows.update({"stress_trace_mean_Pa": [], "u_max_m": [], "displacement_change_m": []})
    lhs = (rho_c / dt) * m + k_heat
    for n in range(cfg["steps"]):
        t_k, u_k, tr_k = t_now.copy(), u_now, tr_now.copy()
        sig_k = sigma_of(t_k[tets].mean(axis=0))
        for it in range(1, ITERATIONS + 1):
            k_el_sigma = asm(laplace, basis, c=per_element(basis, sig_k))
            v = np.zeros(mesh.nvertices)
            v[left] = cfg["volts"]
            v = solve(*condense(k_el_sigma, np.zeros(mesh.nvertices), x=v, D=electrodes))
            gv = basis.interpolate(v).grad                                # (3, nelem, nqp), constant per element
            q_j = sig_k * np.sum(gv[:, :, 0] ** 2, axis=0)
            q_te = np.zeros(mesh.nelements)
            if el is not None:
                q_te = -T0 * beta * (tr_k - tr_now) / dt
            rhs = (rho_c / dt) * (m @ t_now) + asm(source, basis, q=per_element(basis, q_j + q_te))
            t_star = sla.splu(lhs.tocsc()).solve(rhs)
            if el is not None:
                theta_e = t_star[tets].mean(axis=0) - el["T_ref"]
                f = asm(LinearForm(lambda w_, p: p["b"] * div(w_)), vbasis, b=per_element(vbasis, beta * theta_e))
                u_star = solve(*condense(k_el, f, D=held))
                g = vbasis.interpolate(u_star).grad                      # (3, 3, nelem, nqp), constant per element
                tr_star = g[0, 0, :, 0] + g[1, 1, :, 0] + g[2, 2, :, 0]
                du = float(np.max(np.abs(u_star - u_k)))                  # the largest component change (m)
                du_bound = max(TOL_U * float(np.max(np.abs(u_star))), 1e-18)
            sig_star = sigma_of(t_star[tets].mean(axis=0))
            dt_k = float(np.max(np.abs(t_star - t_k)))
            ds = float(np.max(np.abs(sig_star - sig_k) / np.maximum(sig_star, sig_k)))
            t_k, sig_k = t_star, sig_star
            if el is not None:
                u_k, tr_k = u_star, tr_star
            if dt_k <= TOL_K and ds <= TOL_SIGMA and (el is None or du <= du_bound):
                break
        else:
            raise SystemExit(f"{name}: interval {n + 1} did not converge in {ITERATIONS} iterations")
        # the converged state: V and the Joule heat from sigma(T_{k+1}) (contract section 9, step 4)
        k_el_sigma = asm(laplace, basis, c=per_element(basis, sig_k))
        v = np.zeros(mesh.nvertices)
        v[left] = cfg["volts"]
        v = solve(*condense(k_el_sigma, np.zeros(mesh.nvertices), x=v, D=electrodes))
        q_j = sig_k * np.sum(basis.interpolate(v).grad[:, :, 0] ** 2, axis=0)
        current = -np.sum((k_el_sigma @ v)[right])
        stored = rho_c * float(np.sum(m @ (t_k - T0)))
        thermo = float(np.sum(q_te * mesh_volumes(mesh)))
        t_now = t_k
        if el is not None:
            u_now, tr_now = u_k, tr_k
        rows["time_s"].append((n + 1) * dt)
        rows["T_mean"].append(float(np.sum(m @ t_now) / volume))
        rows["T_min"].append(float(t_now.min()))
        rows["T_max"].append(float(t_now.max()))
        rows["current_A"].append(float(current))
        rows["power_W"].append(float(np.sum(q_j * mesh_volumes(mesh))))
        rows["iterations"].append(it)
        rows["temperature_change_K"].append(dt_k)
        rows["conductivity_change_rel"].append(ds)
        rows["thermoelastic_W"].append(thermo)
        rows["stored_J"].append(stored)
        if el is not None:
            theta_e = t_now[tets].mean(axis=0) - el["T_ref"]
            stress_trace = (3 * lam + 2 * mu) * tr_now - 3 * beta * theta_e
            rows["stress_trace_mean_Pa"].append(float(np.sum(stress_trace * mesh_volumes(mesh)) / volume))
            rows["u_max_m"].append(float(np.max(np.abs(u_now))))
            rows["displacement_change_m"].append(du)
    info = {"nodes": int(mesh.nvertices), "tetrahedra": int(mesh.nelements), "volume_m3": float(volume),
            "rho_c_equation": rho_c}
    return rows, info


def mesh_volumes(mesh):
    p = mesh.p[:, mesh.t]
    a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    return np.abs(np.einsum("ij,ij->j", a, np.cross(b, c, axis=0))) / 6


def be_recursion(cfg, rho_c):
    """Contract R1 under backward Euler: C (theta_{n+1} - theta_n) / dt = P0 (1 + gamma theta_{n+1})."""
    sigma0, gamma = 1e5, 0.01
    area = WIDTH * THICK
    p0 = sigma0 * area * cfg["volts"] ** 2 / cfg["length"]
    c = rho_c * cfg["length"] * area
    r = p0 * (cfg["end_s"] / cfg["steps"]) / c
    theta, out = 0.0, []
    for _ in range(cfg["steps"]):
        theta = (theta + r) / (1 - gamma * r)
        out.append(T0 + theta)
    return np.array(out)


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
}

UNITS = {"time_s": "s", "T_mean": "K", "T_min": "K", "T_max": "K", "current_A": "A", "power_W": "W",
         "iterations": "1", "temperature_change_K": "K", "conductivity_change_rel": "1", "thermoelastic_W": "W",
         "stored_J": "J", "stress_trace_mean_Pa": "Pa", "u_max_m": "m", "displacement_change_m": "m"}


def _null_paths(value, path=""):
    if value is None:
        yield path
    elif isinstance(value, dict):
        for key, child in value.items():
            yield from _null_paths(child, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _null_paths(child, f"{path}[{index}]")


def references(name):
    el = CASES[name]["elastic"]
    return [{
        "tool": "scikit-fem", "version": skfem.__version__, "build": "PyPI wheel scikit-fem-12.0.2",
        "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "BSD-3-Clause",
        "source": "https://github.com/kinnala/scikit-fem",
        "install": {"kind": "pip", "command": "python -m pip install scikit-fem==12.0.2", "lock": None},
        "settings": {
            "mesh": "MeshTet.init_tensor on a uniform 2 mm grid of the box (scikit-fem's own structured tetrahedra)",
            "forms": "sigma grad V . grad W (sigma per tetrahedron at its mean nodal temperature); rho_c u v and "
                     "k grad u . grad v; q v" + ("; lambda div u div w + 2 mu eps(u) : eps(w) and the thermal load "
                                                  "beta theta div w" if el else ""),
            "loop": "Picard per backward Euler interval, relaxation 1: electric, Joule heat, heat"
                    + (" (with the thermoelastic heat -T0 beta d(tr eps)/dt per tetrahedron), elastic" if el else "")
                    + "; stop at max |T* - T_k| <= 1e-9 K, sigma change <= 1e-8 relative"
                    + (", displacement change <= 1e-8 of the largest or 1e-18 m" if el else ""),
            "linear solver": "SuperLU (scipy.sparse.linalg.splu and skfem.solve), direct",
            "current": "minus the sum of the electric system's residual (K_sigma V) over the grounded face's DOFs"},
        "discretization": {"kind": "linear Lagrange tetrahedra (ElementTetP1)"
                           + (" and their vector form for the displacement" if el else ""), "h_mm": H * 1e3},
        "arrays": ["*"], "execution": "in-process",
        "independence": {"product_loaded": False, "inputs_from_product": False,
                         "note": "the case's inputs are written here from the corpus text; no product module is "
                                 "imported"}}]


def run(name, args):
    cfg = CASES[name]
    wall = time.perf_counter()
    rows, info = solve_case(name)
    compute = time.perf_counter() - wall
    again, _ = solve_case(name)
    deterministic = all(np.array_equal(np.asarray(rows[k]), np.asarray(again[k])) for k in rows)
    recursion = be_recursion(cfg, info["rho_c_equation"])
    dev = float(np.max(np.abs(np.asarray(rows["T_mean"]) - recursion)))
    spread = float(np.max(np.asarray(rows["T_max"]) - np.asarray(rows["T_min"])))
    self_check = [
        f"two runs in one process: {'bit for bit identical' if deterministic else 'DIFFERENT'}",
        f"largest |T_mean - backward Euler recursion of R1| over the 100 times: {dev:.3e} K",
        f"largest T_max - T_min over the times (uniform temperature): {spread:.3e} K",
        f"mesh: {info['nodes']} nodes, {info['tetrahedra']} tetrahedra, volume {info['volume_m3']!r} m^3",
        f"capacity of the heat equation: {info['rho_c_equation']!r} J/(m^3 K)",
    ]
    if not deterministic:
        raise SystemExit("two runs differ; nothing written")
    for line in self_check:
        print(line, flush=True)
    values = [spec(k, UNITS[k], np.asarray(rows[k]), dtype="<i8" if k == "iterations" else "<f8") for k in rows]
    stored = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in values}
    values_sha256 = values_digest(stored)
    inputs = {
        "case": cfg["case"],
        "geometry_m": {"box": [cfg["length"], WIDTH, THICK], "electrodes": "x = 0 (the higher potential) and x = "
                                                                          f"{cfg['length']!r}"},
        "volts": cfg["volts"], "sigma_table": SIGMA_TABLE, "thermal_conductivity_W_per_m_K": K,
        "rho_c_J_per_m3_K": cfg["rho_c"], "elastic": cfg["elastic"], "initial_kelvin": T0,
        "time": {"end_s": cfg["end_s"], "steps": cfg["steps"]},
        "coupling": {"tolerance_k": TOL_K, "conductivity_change_rel": TOL_SIGMA, "displacement_change_rel": TOL_U,
                     "iterations": ITERATIONS, "relaxation": 1},
        "thermal": "every face insulated", "structural": "every face held" if cfg["elastic"] else None,
        "contract": "claude/cad7b-contract 800e06018 sections 9 and 15 (Q10: rho_c_eps = rho_c - 3 T0 alpha beta)",
    }
    if inputs["structural"] is None:
        inputs.pop("structural")
        inputs.pop("elastic")
    content_sha256 = hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": values_sha256})).hexdigest()
    out = {
        "schema": SCHEMA, "case": cfg["case"], "physics": cfg["physics"], "comparison": "same-discretization",
        "role": "independent 3D implementation of contract version 14's Picard loop on P1, to compare a product "
                "run's fields and history with",
        "references": references(name),
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": f"python {GENERATOR} --case {name} --write OUTPUT_DIR",
                      "product_commit": args.product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.processor() or platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__}"},
        "cost": {"compile_s": None, "compute_s": round(compute, 2), "wall_time_s": round(time.perf_counter() - wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1), "threads": None,
                 "not_measured": ["BLAS thread count"]},
        "matched": ["the box's measures, the sigma table, k, rho c" + (", E, nu, alpha" if cfg["elastic"] else ""),
                    "the electrodes and the potential difference, every face insulated"
                    + (", every face held" if cfg["elastic"] else ""),
                    "the time grid (backward Euler) and the coupling tolerances of the case",
                    "sigma, E and alpha per tetrahedron at its mean nodal temperature (contract section 4)"],
        "not_matched": ["mesh: scikit-fem's structured tetrahedra against the CAD worker's and meshloom's",
                        "assembly and linear solver (SuperLU here)"]
        + (["the bonded contact: one continuous box here, two bodies with a bonded interface in the product"]
           if name == "CA1" else []),
        "reference_self_check": self_check, "failed_or_discarded": [], "not_run": ["macOS and Windows"],
        "consumers": [CONSUMER], "provenance_status": "complete", "regeneration": [],
        "inputs": inputs, "values": values, "values_sha256": values_sha256, "content_sha256": content_sha256,
    }
    nulls = sorted(set(_null_paths(out)))
    unexplained = [n for n in nulls if n.rsplit(".", 1)[-1].split("[")[0] not in NULL_REASONS]
    if unexplained:
        raise SystemExit(f"null fields without a reason: {unexplained}; nothing written")
    out["not_recorded"] = {n: NULL_REASONS[n.rsplit(".", 1)[-1].split("[")[0]] for n in nulls}
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--case", choices=sorted(CASES), default=None, help="the case to write (both to compare)")
    parser.add_argument("--write", type=Path, default=None, metavar="DIR", help="write the record into DIR")
    parser.add_argument("--product-commit", default=None, help="the repository commit this generator was read from")
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parents[1]
    if args.write:
        if args.case is None:
            raise SystemExit("--write needs --case")
        target = args.write / CASES[args.case]["record"]
        if target.resolve() == (root / RECORD_DIR / CASES[args.case]["record"]).resolve():
            raise SystemExit("refusing to overwrite the stored record in tests/; write elsewhere and review the change")
        args.write.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(run(args.case, args), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {target}")
        return
    same = True
    for name in ([args.case] if args.case else sorted(CASES)):
        with tempfile.TemporaryDirectory():
            fresh = run(name, args)
        stored = json.loads((root / RECORD_DIR / CASES[name]["record"]).read_text(encoding="utf-8"))
        new = {v["name"]: v["data"] for v in fresh["values"]}
        old = {v["name"]: v["data"] for v in stored["values"]}
        same = same and new == old
        for key in sorted(set(new) | set(old)):
            a, b = np.asarray(new.get(key, [np.nan])), np.asarray(old.get(key, [np.nan]))
            print(f"{name} {key}: {'identical' if np.array_equal(a, b) else 'DIFFERS'}")
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
