# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""PyBaMM DFN discharges of the made-up lithium-ion cell (validation check V12 of galerkin.lithium_ion).

    python tests/galerkin/reference_values/pybamm/generate_lithium_ion_p2d.py OUTPUT_DIR [--compare EARLIER.json]

(the generator sets PYBAMM_DISABLE_TELEMETRY itself) writes lithium_ion_p2d.json (openphysics.reference-values/1). Run it in a separate environment with PyBaMM
26.12.1.0 (which installs CasADi, LGPL-3.0-or-later, so it is never installed beside openphysics); nothing from
openphysics is imported and the tests read only the stored record.

The cell is the parameter set of docs/packages/galerkin/lithium_ion.md, made up for these tests (none
taken from a published set). PyBaMM's ``Chen2020`` dictionary is loaded for its structure only: every quantity the isothermal DFN
reads is overridden below (``OVERRIDDEN``). Electrode height and width are 1 m, so the current in A is the current
density in A/m^2.
"""
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")

import numpy as np
import pybamm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_lithium_ion_p2d.py"
CONSUMER = "tests/galerkin/test_reference_lithium_ion.py"

T = 298.15
C_REF = 1000.0       # the reference concentration of the made-up electrolyte laws
CE0 = 1200.0         # the initial electrolyte concentration
SET = {
    "negative": {"thickness": 80e-6, "particle_radius": 6e-6, "porosity": 0.33, "active_fraction": 0.57,
                 "bruggeman": 1.7, "solid_conductivity": 150.0, "maximum_concentration": 30000.0,
                 "solid_diffusivity": 2e-14, "rate_constant": 2e-6, "initial_stoichiometry": 0.8,
                 "ocp": "0.2 - 0.1 x + 0.05 ln((1 - x)/x)"},
    "separator": {"thickness": 20e-6, "porosity": 0.45, "bruggeman": 1.6},
    "positive": {"thickness": 70e-6, "particle_radius": 4e-6, "porosity": 0.35, "active_fraction": 0.55,
                 "bruggeman": 1.6, "solid_conductivity": 4.0, "maximum_concentration": 50000.0,
                 "solid_diffusivity": 1e-14, "rate_constant": 1e-6, "initial_stoichiometry": 0.4,
                 "ocp": "4.0 - 0.6 x + 0.05 ln((1 - x)/x)"},
    "electrolyte": {"initial_concentration": CE0, "transference_number": 0.3,
                    "diffusivity": "2.5e-10 exp(-0.6 (c/c_ref - 1))", "conductivity": "1.2 (c/c_ref) exp(1 - c/c_ref)",
                    "thermodynamic_factor": "1 + 0.6 c/c_ref", "c_ref": C_REF},
    "temperature": T, "lower_voltage_cut_off": 3.0,
}
N, S, P = SET["negative"], SET["separator"], SET["positive"]
MESH_LEVELS = (8, 16, 32)
#: the lambda = 10 case on m = 32 stopped in IDA (error-test failures at rtol = atol = 1e-8, on the earlier parameter
#: set), so that case uses the next coarser ladder
LAMBDA_LEVELS = (4, 8, 16)
PARTICLE_POINTS = 14
TOLERANCE = 1e-8
CASES = {"c05": (12.5, 1.0, 1800.0), "c1": (25.0, 1.0, 1800.0), "c2": (50.0, 1.0, 900.0),
         "c1_lambda10": (25.0, 10.0, 1800.0)}
GRID_STEP = 5.0
H1 = 10e-6
PROFILE_NODES = np.arange(1, 17) * H1        # level-1 nodes without the two collector nodes
NEGATIVE_NODES = PROFILE_NODES[PROFILE_NODES <= 80e-6 + 1e-12]
POSITIVE_NODES = PROFILE_NODES[PROFILE_NODES >= 100e-6 - 1e-12]
PARTICLE_X = np.array([0.0, 80e-6, 100e-6, 170e-6])
PARTICLE_FRACTIONS = np.array([0.0, 0.25, 0.5, 0.75, 1.0])


def u_negative(x):
    return 0.2 - 0.1 * x + 0.05 * pybamm.log((1 - x) / x)


def u_positive(x):
    return 4.0 - 0.6 * x + 0.05 * pybamm.log((1 - x) / x)


def diffusivity(c, t):
    return 2.5e-10 * pybamm.exp(-0.6 * (c / C_REF - 1.0))


def conductivity(c, t):
    return 1.2 * (c / C_REF) * pybamm.exp(1.0 - c / C_REF)


def thermodynamic_factor(c, t):
    return 1.0 + 0.6 * (c / C_REF)


def j0_negative(ce, cs, cmax, t):
    return N["rate_constant"] * ce ** 0.5 * cs ** 0.5 * (cmax - cs) ** 0.5


def j0_positive(ce, cs, cmax, t):
    return P["rate_constant"] * ce ** 0.5 * cs ** 0.5 * (cmax - cs) ** 0.5


def overrides(scale, current):
    return {
        "Electrode height [m]": 1.0, "Electrode width [m]": 1.0,
        "Number of electrodes connected in parallel to make a cell": 1.0,
        "Number of cells connected in series to make a battery": 1.0,
        "Contact resistance [Ohm]": 0.0,
        "Negative current collector thickness [m]": 0.0, "Positive current collector thickness [m]": 0.0,
        "Negative electrode thickness [m]": N["thickness"], "Separator thickness [m]": S["thickness"],
        "Positive electrode thickness [m]": P["thickness"],
        "Negative particle radius [m]": N["particle_radius"], "Positive particle radius [m]": P["particle_radius"],
        "Negative electrode porosity": N["porosity"], "Separator porosity": S["porosity"],
        "Positive electrode porosity": P["porosity"],
        "Negative electrode active material volume fraction": N["active_fraction"],
        "Positive electrode active material volume fraction": P["active_fraction"],
        "Negative electrode Bruggeman coefficient (electrolyte)": N["bruggeman"],
        "Separator Bruggeman coefficient (electrolyte)": S["bruggeman"],
        "Positive electrode Bruggeman coefficient (electrolyte)": P["bruggeman"],
        "Negative electrode Bruggeman coefficient (electrode)": 0.0,
        "Positive electrode Bruggeman coefficient (electrode)": 0.0,
        "Negative electrode conductivity [S.m-1]": N["solid_conductivity"] * scale,
        "Positive electrode conductivity [S.m-1]": P["solid_conductivity"] * scale,
        "Maximum concentration in negative electrode [mol.m-3]": N["maximum_concentration"],
        "Maximum concentration in positive electrode [mol.m-3]": P["maximum_concentration"],
        "Negative particle diffusivity [m2.s-1]": N["solid_diffusivity"],
        "Positive particle diffusivity [m2.s-1]": P["solid_diffusivity"],
        "Negative electrode OCP [V]": u_negative, "Positive electrode OCP [V]": u_positive,
        "Negative electrode exchange-current density [A.m-2]": j0_negative,
        "Positive electrode exchange-current density [A.m-2]": j0_positive,
        "Negative electrode OCP entropic change [V.K-1]": 0.0,
        "Positive electrode OCP entropic change [V.K-1]": 0.0,
        "Initial concentration in electrolyte [mol.m-3]": CE0,
        "Cation transference number": SET["electrolyte"]["transference_number"],
        "Thermodynamic factor": thermodynamic_factor,
        "Electrolyte diffusivity [m2.s-1]": lambda c, t: scale * diffusivity(c, t),
        "Electrolyte conductivity [S.m-1]": lambda c, t: scale * conductivity(c, t),
        "Reference temperature [K]": T, "Ambient temperature [K]": T, "Initial temperature [K]": T,
        "Lower voltage cut-off [V]": SET["lower_voltage_cut_off"], "Upper voltage cut-off [V]": 4.3,
        "Open-circuit voltage at 0% SOC [V]": 3.0, "Open-circuit voltage at 100% SOC [V]": 4.3,
        "Nominal cell capacity [A.h]": 25.0,
        "Current function [A]": current,
        "Initial concentration in negative electrode [mol.m-3]":
            N["initial_stoichiometry"] * N["maximum_concentration"],
        "Initial concentration in positive electrode [mol.m-3]":
            P["initial_stoichiometry"] * P["maximum_concentration"],
    }


OVERRIDDEN = sorted(overrides(1.0, 25.0))


def solve(level, current, scale):
    values = pybamm.ParameterValues("Chen2020")
    values.update(overrides(scale, current))
    model = pybamm.lithium_ion.DFN()
    var = pybamm.standard_spatial_vars
    points = {var.x_n: 8 * level, var.x_s: 2 * level, var.x_p: 7 * level,
              var.r_n: PARTICLE_POINTS, var.r_p: PARTICLE_POINTS}
    sim = pybamm.Simulation(model, parameter_values=values, var_pts=points,
                            solver=pybamm.IDAKLUSolver(rtol=TOLERANCE, atol=TOLERANCE))
    grid = np.arange(0.0, 8000.0 + GRID_STEP, GRID_STEP)
    began = time.process_time()
    sol = sim.solve([0.0, grid[-1]], t_interp=grid)
    return sol, time.process_time() - began


def compare(earlier, arrays):
    """Words on whether an earlier output of this computation holds the same arrays, bit for bit."""
    raw = Path(earlier).read_bytes()
    record = json.loads(raw.decode("utf-8"))
    old = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in record["values"]}
    same = set(old) == set(arrays) and all(old[k].dtype == arrays[k].dtype and old[k].shape == arrays[k].shape
                                           and old[k].tobytes() == arrays[k].tobytes() for k in old)
    return (f"this record is a regeneration made after galerkin.lithium_ion existed, only to rename the consumer "
            f"file; the first output of the same computation (file sha256 {hashlib.sha256(raw).hexdigest()}, "
            f"generated {record['generated_utc']} at product commit {record['generator']['product_commit'][:10]}, "
            f"before galerkin.lithium_ion existed, consumer named {record['consumers'][0]}) was discarded for it: "
            "its arrays are " + ("identical to this record's bit for bit" if same else "NOT identical to this record's"))


def main(out, earlier=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    began = time.time()
    arrays = {"profile_nodes": PROFILE_NODES.copy(), "particle_positions": PARTICLE_X.copy(),
              "particle_radius_fractions": PARTICLE_FRACTIONS.copy()}
    units = {"profile_nodes": "m", "particle_positions": "m", "particle_radius_fractions": "1"}
    cpu, terminations = {}, {}
    for case, (current, scale, t_profile) in CASES.items():
        sols = []
        levels = LAMBDA_LEVELS if scale != 1.0 else MESH_LEVELS
        arrays[f"{case}_mesh_levels"] = np.array(levels, float)
        units[f"{case}_mesh_levels"] = "1"
        for level in levels:
            sol, seconds = solve(level, current, scale)
            cpu[f"{case}_m{level}"] = round(seconds, 3)
            terminations[f"{case}_m{level}"] = str(sol.termination)
            sols.append(sol)
        ends = np.array([s.t[-1] for s in sols])
        times = np.arange(0.0, ends.min() - 1e-9, GRID_STEP)
        arrays[f"{case}_time"] = times
        arrays[f"{case}_end_time"] = ends
        arrays[f"{case}_profile_time"] = np.array([t_profile])
        units.update({f"{case}_time": "s", f"{case}_end_time": "s", f"{case}_profile_time": "s"})
        for level, sol in zip(levels, sols):
            key = f"{case}_m{level}"
            arrays[f"{key}_voltage"] = np.asarray(sol["Voltage [V]"](t=times), float)
            ce = sol["Electrolyte concentration [mol.m-3]"](t=t_profile, x=PROFILE_NODES)
            pe = sol["Electrolyte potential [V]"](t=t_profile, x=np.r_[0.0, PROFILE_NODES])
            arrays[f"{key}_electrolyte_concentration"] = np.asarray(ce, float).ravel()
            arrays[f"{key}_electrolyte_potential_difference"] = np.asarray(pe[1:] - pe[0], float).ravel()
            arrays[f"{key}_negative_surface_concentration"] = np.asarray(
                sol["Negative particle surface concentration [mol.m-3]"](t=t_profile, x=NEGATIVE_NODES), float).ravel()
            arrays[f"{key}_positive_surface_concentration"] = np.asarray(
                sol["Positive particle surface concentration [mol.m-3]"](t=t_profile, x=POSITIVE_NODES), float).ravel()
            cn = sol["Negative particle concentration [mol.m-3]"](
                t=t_profile, x=PARTICLE_X[:2], r=PARTICLE_FRACTIONS * N["particle_radius"])
            cp = sol["Positive particle concentration [mol.m-3]"](
                t=t_profile, x=PARTICLE_X[2:], r=PARTICLE_FRACTIONS * P["particle_radius"])
            arrays[f"{key}_particle_concentration"] = np.ascontiguousarray(
                np.vstack([np.asarray(cn, float).T, np.asarray(cp, float).T]))
            units.update({f"{key}_voltage": "V", f"{key}_electrolyte_concentration": "mol/m^3",
                          f"{key}_electrolyte_potential_difference": "V",
                          f"{key}_negative_surface_concentration": "mol/m^3",
                          f"{key}_positive_surface_concentration": "mol/m^3",
                          f"{key}_particle_concentration": "mol/m^3"})
    arrays = {k: np.ascontiguousarray(np.asarray(v, dtype=np.float64)) for k, v in arrays.items()}
    inputs = {
        "parameter_set": SET,
        "cases": {k: {"current_density_a_per_m2": v[0], "transport_scale_lambda": v[1], "profile_time_s": v[2]}
                  for k, v in CASES.items()},
        "lambda": "electrolyte conductivity, electrolyte diffusivity and both solid conductivities multiplied by it",
        "mesh": "finite volumes on uniform cells of (10 um)/m across the cell, n = (8m, 2m, 7m), m in case_mesh_levels",
        "particle": f"PyBaMM's default particle discretisation with {PARTICLE_POINTS} points per particle",
        "solver": f"IDAKLU rtol = atol = {TOLERANCE}, the voltage interpolated by the solver at {GRID_STEP} s",
        "overridden_keys": OVERRIDDEN,
        "values": "per case: voltage on case_time (0 to below the earliest end) and the end time at the lower "
                  "cut-off per mesh level; at case_profile_time: electrolyte concentration and electrolyte potential "
                  "minus its value at x = 0 at profile_nodes, surface concentrations at the electrode's profile nodes "
                  "(negative x <= 80 um, positive x >= 100 um), particle concentration (rows: particle_positions, "
                  "columns: radius fractions) linearly interpolated by PyBaMM's ProcessedVariable",
        "order": "generated after galerkin.lithium_ion existed and had computed an earlier parameter set; this record "
                 "holds the set of the second revision, whose cases galerkin.lithium_ion had not computed when it was written",
    }
    digest = values_digest(arrays)
    discarded = ["c1_lambda10 uses m = 4, 8, 16: at m = 32 IDA stopped with error-test failures at rtol = atol = "
                 "1e-8 on the earlier parameter set; m = 32 was not tried on this one"]
    if earlier is not None:
        discarded.append(compare(earlier, arrays))
    version = metadata.version("pybamm")
    versions = {name: metadata.version(name) for name in ("pybamm", "pybammsolvers", "casadi", "numpy", "scipy")}
    record = {
        "schema": "openphysics.reference-values/1", "case": "lithium_ion_p2d",
        "physics": "isothermal porous-electrode (Doyle-Fuller-Newman) lithium-ion cell, constant-current discharge",
        "comparison": "different-discretization",
        "role": "independent converged reference: PyBaMM's cell-centred finite volumes in x and its polynomial "
                "particle scheme against galerkin's P1 elements in x and r; the tests compare order-1 Richardson "
                "values of both",
        "references": [{
            "tool": "pybamm", "version": version, "build": f"PyPI wheel pybamm-{version}",
            "modified": {"value": False, "description": "unmodified PyPI wheels"},
            "license": "BSD-3-Clause", "source": "https://github.com/pybamm-team/PyBaMM",
            "install": {"kind": "pip", "command": f"python -m pip install pybamm=={version}",
                        "lock": "none; a separate environment, never the product's"},
            "settings": {"model": "pybamm.lithium_ion.DFN() with default options", "solver": "IDAKLUSolver",
                         "rtol_atol": TOLERANCE, "telemetry": "disabled (PYBAMM_DISABLE_TELEMETRY)",
                         "versions": versions},
            "discretization": {"kind": "finite volumes in x (Uniform1DSubMesh), default particle submesh and method",
                               "levels": list(MESH_LEVELS), "lambda_levels": list(LAMBDA_LEVELS),
                               "particle_points": PARTICLE_POINTS},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics package imported; the parameter set is typed in the generator"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIR",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": round(sum(cpu.values()), 2),
                 "wall_time_s": round(time.time() - began, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": 1, "not_measured": ["compile time (CasADi model setup is inside the wall time)"]},
        "inputs": inputs,
        "matched": ["every model quantity of the isothermal DFN (inputs.overridden_keys)",
                    "symmetric Butler-Volmer j = 2 j0 sinh(F eta/(2RT)), j0 = k ce^1/2 cs^1/2 (cmax - cs)^1/2",
                    "Bruggeman exponents on the electrolyte (inputs.parameter_set), none on the solid (effective conductivities given)",
                    "lower cut-off 3.0 V located by the solver's event"],
        "not_matched": ["x scheme: cell-centred finite volumes against nodal P1; profiles are interpolated",
                        "particle scheme: PyBaMM's polynomial scheme against P1 in r",
                        "time: adaptive BDF (IDA) against backward Euler with step halving"],
        "reference_self_check": [{"cpu_seconds": cpu}, {"terminations": terminations}],
        "failed_or_discarded": discarded, "not_run": ["macOS and Windows", "charge", "temperatures other than 298.15 K"],
        "values": [{"name": n, "unit": units[n], "dtype": a.dtype.str, "shape": list(a.shape),
                    "data": a.ravel().tolist()} for n, a in sorted(arrays.items())],
        "values_sha256": digest,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": digest})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "CasADi setup is not timed apart; source: generator"},
        "regeneration": [],
    }
    path = out / "lithium_ion_p2d.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", json.dumps(cpu), json.dumps(terminations))


# --- records (the v1 rules of ../plasmapy/generate_particle_boris.py) -------------------------------------------------

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == "--compare" else None)
