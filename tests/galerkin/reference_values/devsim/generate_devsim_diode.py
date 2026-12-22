# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored DEVSIM reference of galerkin.semiconductor: a 1D erf-graded pn diode with SRH.

DEVSIM (Apache-2.0) solves the same equations with the same box method and Scharfetter–Gummel fluxes on the
same node coordinates: Poisson with Boltzmann carriers, electron and hole continuity with constant mobilities,
SRH with the trap at the intrinsic level, and ohmic contacts holding charge neutrality and equilibrium.
The physical constants are set here, explicitly, to the scipy.constants values; the contact values use the
formulas of the product's contact condition, written again here. The net doping
``N(x) = N_max erf((x - x_j)/a)`` is evaluated with scipy.special.erf and given to DEVSIM node by node.

This script imports DEVSIM, NumPy and SciPy and no openphysics package. DEVSIM's wheel bundles AMD 2.2 and
UMFPACK 5.1 (LGPL-2.1) and Eigen (MPL-2.0) besides permissive parts (its NOTICE file); it is run only here, in
its own environment, never in the test suite. Its BLAS/LAPACK is scipy-openblas32, which the script records.
Install the pinned environment beside this file into its own virtual environment, then run from this
directory:

    python -m pip install --require-hashes --only-binary :all: -r requirements.txt
    python generate_devsim_diode.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import subprocess
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.constants import e as Q, epsilon_0 as EPS0, k as KB
from scipy.special import erf

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/galerkin/test_crosscheck_devsim_diode.py"

# the case (the long diode of the product's 1D reference comparison)
T = 300.0
NI = 1e16                  # m^-3
N_MAX = 1e22               # m^-3
GRADING = 200e-9           # m
LENGTH = 100e-6            # m
JUNCTION = LENGTH / 2
MU_N, MU_P = 0.14, 0.045   # m^2/(V s)
TAU = 1e-9                 # s, both carriers
EPS_R = 11.7
LAYERS = (JUNCTION - 1e-6, JUNCTION + 1e-6, LENGTH)
DIVISIONS = (200, 200, 200)
BIASES = (-2.0, 0.0, 0.3, 0.6)   # anode (x = 0) against the cathode (x = LENGTH) at 0 V
STEP = 0.05
RELATIVE_ERROR = float(os.environ.get("DEVSIM_CASE_RELATIVE_ERROR", "1e-7"))
ABSOLUTE_ERROR = 1e10       # m^-3 (concentrations); the relative test decides


def node_coordinates():
    """Equal spacing inside each layer, as galerkin.mesh.layered_rectangle_mesh lays out its columns."""
    parts, start = [], 0.0
    for end, count in zip(LAYERS, DIVISIONS):
        parts.append(np.linspace(start, end, count + 1)[(1 if parts else 0):])
        start = end
    return np.concatenate(parts)


def net_doping(x):
    return N_MAX * erf((x - JUNCTION) / GRADING)


def contact_values(n_net):
    """psi / V_T, n and p of an ohmic contact (charge neutral, n p = ni^2), as the product computes them."""
    half = n_net / 2.0
    root = np.hypot(half, NI)
    n = half + root if half >= 0 else NI * NI / (root - half)
    return float(np.arcsinh(n_net / (2.0 * NI))), float(n), float(NI * NI / n)


def solve(devsim, x):
    vt = KB * T / Q
    device, region = "diode", "silicon"
    devsim.create_1d_mesh(mesh="line")
    for i, xi in enumerate(x):
        tag = "anode" if i == 0 else ("cathode" if i == len(x) - 1 else "")
        devsim.add_1d_mesh_line(mesh="line", pos=float(xi), ps=float(LENGTH), tag=tag) if tag else \
            devsim.add_1d_mesh_line(mesh="line", pos=float(xi), ps=float(LENGTH))
    devsim.add_1d_contact(mesh="line", name="anode", tag="anode", material="metal")
    devsim.add_1d_contact(mesh="line", name="cathode", tag="cathode", material="metal")
    devsim.add_1d_region(mesh="line", material="silicon", region=region, tag1="anode", tag2="cathode")
    devsim.finalize_mesh(mesh="line")
    devsim.create_device(mesh="line", device=device)
    xs = np.array(devsim.get_node_model_values(device=device, region=region, name="x"))
    if xs.shape != x.shape or np.max(np.abs(xs - x)) > 0.0:
        raise RuntimeError(f"DEVSIM's nodes differ from the requested coordinates by {np.max(np.abs(xs - x))} m")
    for name, value in (("ElectronCharge", Q), ("V_t", vt), ("n_i", NI), ("Permittivity", EPS_R * EPS0),
                        ("mu_n", MU_N), ("mu_p", MU_P), ("taun", TAU), ("taup", TAU), ("n1", NI), ("p1", NI)):
        devsim.set_parameter(device=device, region=region, name=name, value=value)
    n_net = net_doping(x)
    for name in ("NetDoping", "Potential", "Electrons", "Holes"):
        devsim.node_solution(device=device, region=region, name=name)
        devsim.edge_from_node_model(device=device, region=region, node_model=name)
    psi0 = np.arcsinh(n_net / (2 * NI))
    n0 = n_net / 2 + np.hypot(n_net / 2, NI)
    n0 = np.where(n_net >= 0, n0, NI * NI / (np.hypot(n_net / 2, NI) - n_net / 2))
    devsim.set_node_values(device=device, region=region, name="NetDoping", values=n_net.tolist())
    devsim.set_node_values(device=device, region=region, name="Potential", values=(vt * psi0).tolist())
    devsim.set_node_values(device=device, region=region, name="Electrons", values=n0.tolist())
    devsim.set_node_values(device=device, region=region, name="Holes", values=(NI * NI / n0).tolist())

    def edge(name, equation, variables):
        devsim.edge_model(device=device, region=region, name=name, equation=equation)
        for v in variables:
            for end in ("n0", "n1"):
                devsim.edge_model(device=device, region=region, name=f"{name}:{v}@{end}",
                                  equation=f"diff({equation}, {v}@{end})")

    def node(name, equation, variables):
        devsim.node_model(device=device, region=region, name=name, equation=equation)
        for v in variables:
            devsim.node_model(device=device, region=region, name=f"{name}:{v}", equation=f"diff({equation}, {v})")

    edge("ElectricField", "(Potential@n0 - Potential@n1) * EdgeInverseLength", ["Potential"])
    edge("DField", "Permittivity * ElectricField", ["Potential"])
    edge("vdiff", "(Potential@n0 - Potential@n1) / V_t", ["Potential"])
    edge("ElectronCurrent",
         "ElectronCharge * mu_n * EdgeInverseLength * V_t * (Electrons@n1 * B(-vdiff) - Electrons@n0 * B(vdiff))",
         ["Potential", "Electrons"])
    edge("HoleCurrent",
         "-ElectronCharge * mu_p * EdgeInverseLength * V_t * (Holes@n1 * B(vdiff) - Holes@n0 * B(-vdiff))",
         ["Potential", "Holes"])
    srh = "(Electrons * Holes - n_i^2) / (taup * (Electrons + n1) + taun * (Holes + p1))"
    node("PotentialNodeCharge", "-ElectronCharge * (Holes - Electrons + NetDoping)", ["Electrons", "Holes"])
    node("ElectronGeneration", f"-ElectronCharge * {srh}", ["Electrons", "Holes"])
    node("HoleGeneration", f"ElectronCharge * {srh}", ["Electrons", "Holes"])
    devsim.equation(device=device, region=region, name="PotentialEquation", variable_name="Potential",
                    node_model="PotentialNodeCharge", edge_model="DField", variable_update="log_damp")
    devsim.equation(device=device, region=region, name="ElectronContinuityEquation", variable_name="Electrons",
                    node_model="ElectronGeneration", edge_model="ElectronCurrent", variable_update="positive")
    devsim.equation(device=device, region=region, name="HoleContinuityEquation", variable_name="Holes",
                    node_model="HoleGeneration", edge_model="HoleCurrent", variable_update="positive")
    contacts = {}
    for contact, xi in (("anode", x[0]), ("cathode", x[-1])):
        psi_c, n_c, p_c = contact_values(float(net_doping(xi)))
        contacts[contact] = (psi_c, n_c, p_c)
        bias = f"{contact}_bias"
        devsim.set_parameter(device=device, name=bias, value=0.0)
        for name, eq, var in ((f"{contact}_psi", f"Potential - {bias} - {psi_c!r} * V_t", "Potential"),
                              (f"{contact}_n", f"Electrons - {n_c!r}", "Electrons"),
                              (f"{contact}_p", f"Holes - {p_c!r}", "Holes")):
            devsim.contact_node_model(device=device, contact=contact, name=name, equation=eq)
            devsim.contact_node_model(device=device, contact=contact, name=f"{name}:{var}", equation="1")
        devsim.contact_equation(device=device, contact=contact, name="PotentialEquation",
                                node_model=f"{contact}_psi")
        devsim.contact_equation(device=device, contact=contact, name="ElectronContinuityEquation",
                                node_model=f"{contact}_n", edge_current_model="ElectronCurrent")
        devsim.contact_equation(device=device, contact=contact, name="HoleContinuityEquation",
                                node_model=f"{contact}_p", edge_current_model="HoleCurrent")

    def converge():
        devsim.solve(type="dc", absolute_error=ABSOLUTE_ERROR, relative_error=RELATIVE_ERROR, maximum_iterations=60)

    converge()
    results, current, done = {}, 0.0, set()
    for target in sorted(BIASES, key=lambda v: (v < 0, abs(v))):
        start = 0.0 if (target < 0) != (current < 0) else current
        if start != current:
            devsim.set_parameter(device=device, name="anode_bias", value=0.0)
            converge()
        steps = max(1, int(np.ceil(abs(target - start) / STEP - 1e-12)))
        for k in range(1, steps + 1):
            devsim.set_parameter(device=device, name="anode_bias", value=start + (target - start) * k / steps)
            converge()
        current = target
        get = lambda name: np.array(devsim.get_node_model_values(device=device, region=region, name=name))
        results[target] = dict(
            psi=get("Potential"), n=get("Electrons"), p=get("Holes"),
            jn=devsim.get_contact_current(device=device, contact="anode", equation="ElectronContinuityEquation"),
            jp=devsim.get_contact_current(device=device, contact="anode", equation="HoleContinuityEquation"),
            jn_c=devsim.get_contact_current(device=device, contact="cathode", equation="ElectronContinuityEquation"),
            jp_c=devsim.get_contact_current(device=device, contact="cathode", equation="HoleContinuityEquation"))
        done.add(target)
    return results, contacts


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
    import devsim
    import scipy_openblas32
    from importlib.metadata import version as dist_version
    start = time.time()
    x = node_coordinates()
    results, contacts = solve(devsim, x)
    wall = time.time() - start
    arrays, specs = {}, []

    def add(name, unit, a, dtype="<f8"):
        a = np.ascontiguousarray(np.asarray(a, dtype=dtype))
        assert np.all(np.isfinite(a)), name
        arrays[name] = a
        specs.append({"name": name, "unit": unit, "dtype": dtype, "shape": list(a.shape), "data": a.ravel().tolist()})

    biases = np.array(BIASES)
    add("x", "m", x)
    add("anode_voltage", "V", biases)
    add("potential", "V", np.stack([results[v]["psi"] for v in BIASES]))
    add("anode_electron_current_density", "A/m^2", [results[v]["jn"] for v in BIASES])
    add("anode_hole_current_density", "A/m^2", [results[v]["jp"] for v in BIASES])
    add("cathode_electron_current_density", "A/m^2", [results[v]["jn_c"] for v in BIASES])
    add("cathode_hole_current_density", "A/m^2", [results[v]["jp_c"] for v in BIASES])
    vt = KB * T / Q
    inputs = {
        "constants": {"elementary_charge_C": Q, "boltzmann_J_per_K": KB, "vacuum_permittivity_F_per_m": EPS0,
                      "temperature_K": T, "thermal_voltage_V": vt, "source": f"scipy.constants (SciPy {scipy.__version__})"},
        "device": {"length_m": LENGTH, "junction_m": JUNCTION, "layers_m": list(LAYERS), "divisions": list(DIVISIONS),
                   "nodes": "equal spacing inside each layer; node i at x[i]"},
        "doping": {"net": "N_max erf((x - x_j)/a), donors where positive, acceptors where negative",
                   "N_max_per_m3": N_MAX, "grading_m": GRADING, "evaluation": "scipy.special.erf at the nodes"},
        "material": {"relative_permittivity": EPS_R, "intrinsic_carrier_concentration_per_m3": NI,
                     "electron_mobility_m2_per_Vs": MU_N, "hole_mobility_m2_per_Vs": MU_P,
                     "electron_lifetime_s": TAU, "hole_lifetime_s": TAU, "auger": "none"},
        "contacts": {"anode": "x = 0, bias as listed", "cathode": "x = length, 0 V",
                     "condition": "psi = V + V_T asinh(N/(2 ni)), n p = ni^2, n - p = N",
                     "values": {k: {"psi_over_V_T": v[0], "n_per_m3": v[1], "p_per_m3": v[2]} for k, v in contacts.items()}},
        "biases_V": list(BIASES), "ramp_step_V": STEP,
        "current_sign": "DEVSIM's contact current of each continuity equation, as get_contact_current returns it",
    }
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    gen_sha = hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")).hexdigest()
    blas = scipy_openblas32.get_library(fullname=True)
    version = dist_version("devsim")
    record = {
        "schema": SCHEMA, "case": "devsim_erf_diode_1d",
        "physics": "steady drift-diffusion of a 1D erf-graded silicon-like pn diode: Poisson, electron and hole "
                   "continuity, Boltzmann statistics, constant mobility, SRH; ohmic contacts",
        "comparison": "same-discretization",
        "role": "independent box-method Scharfetter-Gummel implementation on the same nodes; the product's strip of "
                "one row of right triangles is the same scheme",
        "references": [{
            "tool": "devsim", "version": version, "build": f"PyPI wheel devsim-{version} (cp39-abi3, manylinux x86_64)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "Apache-2.0", "source": "https://github.com/devsim/devsim",
            "install": {"kind": "pip",
                        "command": "python -m pip install --require-hashes --only-binary :all: -r requirements.txt",
                        "lock": "tests/galerkin/reference_values/devsim/requirements.txt"},
            "settings": {"solve": f"dc, relative_error {RELATIVE_ERROR}, absolute_error {ABSOLUTE_ERROR}, maximum_iterations 60",
                         "updates": "log_damp on Potential, positive on Electrons and Holes",
                         "blas_lapack": f"scipy-openblas32 {dist_version('scipy-openblas32')} ({Path(blas).name}), "
                                        "selected by DEVSIM's own fallback (DEVSIM_MATH_LIBS not set)",
                         "DEVSIM_MATH_LIBS": os.environ.get("DEVSIM_MATH_LIBS", "not set"),
                         "bundled": "AMD 2.2 and UMFPACK 5.1 (LGPL-2.1), Eigen (MPL-2.0), SuperLU, COLAMD, Boost, "
                                    "LAPACK, Symdiff (permissive), per the wheel's NOTICE"},
            "discretization": {"kind": "1D box method, Scharfetter-Gummel edge currents with B(x) = x/(exp(x) - 1)",
                               "nodes": len(x)},
            "arrays": ["*"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported; nodes, doping and contact values computed here"},
        }],
        "generator": {"path": "tests/galerkin/reference_values/devsim/generate_devsim_diode.py", "sha256": gen_sha,
                      "command": "python generate_devsim_diode.py OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, DEVSIM {version}, SciPy {scipy.__version__}"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 1), "peak_rss_mb": None,
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time",
                                                   "peak memory", "threads"]},
        "inputs": inputs,
        "matched": ["node coordinates, doping values, constants, mobilities, SRH form and lifetimes, contact values, "
                    "box volumes and edge couplings of a 1D box method"],
        "not_matched": ["DEVSIM's Newton update rules (log_damp, positive) and its convergence test; the bias ramp "
                        "order (from 0 V towards each bias in 0.05 V steps)"],
        "reference_self_check": [
            f"{v:+.2f} V: anode electron + hole current {results[v]['jn'] + results[v]['jp']:.12e} A/m^2, cathode "
            f"{results[v]['jn_c'] + results[v]['jp_c']:.12e} A/m^2" for v in BIASES],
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
    if product_commit is None:
        record["not_recorded"]["generator.product_commit"] = "run without --product-commit; source: generator"
    return record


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
