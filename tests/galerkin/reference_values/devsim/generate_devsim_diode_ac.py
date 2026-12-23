# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored DEVSIM small-signal reference of galerkin.semiconductor (gate S10): the erf-graded diode of
gate G9 at -2, 0, 0.3 and 0.6 V and 1e3, 1e6, 1e8 and 1e10 Hz.

Same case, nodes, constants, doping and contact values as generate_devsim_diode.py (imported from this
directory). Added for the small-signal analysis:
- time_node_model on both continuity equations (NCharge = -q n, PCharge = q p), the lumped node charges;
- edge_charge_model="DField" on the PotentialEquation of both contacts (the displacement current);
- the anode driven through the circuit voltage source V1 (acreal = 1, acimag = 0), moved by circuit_alter;
- solve(type="ac", frequency=f) at every bias, read from V1.I in ssac_real and ssac_imag.

DEVSIM's convention is exp(+j omega t) and V1.I is the current into the source's positive node from the device
side, so the stored admittance is Y = -I(V1) / v in exp(+j omega t), per area (S/m^2), as DEVSIM's own example
examples/diode/ssac_diode.py reads its capacitance (cap = Im(I) / (-2 pi f)). The consumer takes the complex
conjugate and multiplies by the strip height. This script imports DEVSIM, NumPy and SciPy and no openphysics
package; run it in the pinned environment of generate_devsim_diode.py, from this directory:

    python generate_devsim_diode_ac.py OUTPUT.json --dc-record devsim_erf_diode_1d.json [--product-commit SHA]

Before writing, it checks (and refuses to write otherwise):
- its DC potential at every bias within 1e-12 V of the stored DC record (the circuit-driven solve is the same
  solution);
- Re Y at 1e3 Hz against DEVSIM's own DC central difference of the anode current (dV = 1e-4 V; at -2 V
  Richardson of 1e-2 and 5e-3 V) within 1e-5 relative;
- C = -Im(Y_conj) / omega > 0 at -2 V, i.e. Im Y > 0 in DEVSIM's convention.
"""
import argparse
import datetime
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np

import generate_devsim_diode as dc

FREQUENCIES = (1e3, 1e6, 1e8, 1e10)     # Hz
CASE = "devsim_erf_diode_ac_1d"
CONSUMER = "tests/galerkin/test_semiconductor_small_signal.py"


def build_device(devsim, x):
    """The DC device of generate_devsim_diode.solve, with storage, displacement and the anode on circuit node V1."""
    vt = dc.KB * dc.T / dc.Q
    device, region = "diode", "silicon"
    devsim.create_1d_mesh(mesh="line")
    for i, xi in enumerate(x):
        tag = "anode" if i == 0 else ("cathode" if i == len(x) - 1 else "")
        if tag:
            devsim.add_1d_mesh_line(mesh="line", pos=float(xi), ps=float(dc.LENGTH), tag=tag)
        else:
            devsim.add_1d_mesh_line(mesh="line", pos=float(xi), ps=float(dc.LENGTH))
    devsim.add_1d_contact(mesh="line", name="anode", tag="anode", material="metal")
    devsim.add_1d_contact(mesh="line", name="cathode", tag="cathode", material="metal")
    devsim.add_1d_region(mesh="line", material="silicon", region=region, tag1="anode", tag2="cathode")
    devsim.finalize_mesh(mesh="line")
    devsim.create_device(mesh="line", device=device)
    xs = np.array(devsim.get_node_model_values(device=device, region=region, name="x"))
    if xs.shape != x.shape or np.max(np.abs(xs - x)) > 0.0:
        raise RuntimeError("DEVSIM's nodes differ from the requested coordinates")
    for name, value in (("ElectronCharge", dc.Q), ("V_t", vt), ("n_i", dc.NI), ("Permittivity", dc.EPS_R * dc.EPS0),
                        ("mu_n", dc.MU_N), ("mu_p", dc.MU_P), ("taun", dc.TAU), ("taup", dc.TAU),
                        ("n1", dc.NI), ("p1", dc.NI)):
        devsim.set_parameter(device=device, region=region, name=name, value=value)
    n_net = dc.net_doping(x)
    for name in ("NetDoping", "Potential", "Electrons", "Holes"):
        devsim.node_solution(device=device, region=region, name=name)
        devsim.edge_from_node_model(device=device, region=region, node_model=name)
    psi0 = np.arcsinh(n_net / (2 * dc.NI))
    n0 = np.where(n_net >= 0, n_net / 2 + np.hypot(n_net / 2, dc.NI),
                  dc.NI * dc.NI / (np.hypot(n_net / 2, dc.NI) - n_net / 2))
    devsim.set_node_values(device=device, region=region, name="NetDoping", values=n_net.tolist())
    devsim.set_node_values(device=device, region=region, name="Potential", values=(vt * psi0).tolist())
    devsim.set_node_values(device=device, region=region, name="Electrons", values=n0.tolist())
    devsim.set_node_values(device=device, region=region, name="Holes", values=(dc.NI * dc.NI / n0).tolist())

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
    node("NCharge", "-ElectronCharge * Electrons", ["Electrons"])          # the lumped node storage
    node("PCharge", "ElectronCharge * Holes", ["Holes"])
    devsim.equation(device=device, region=region, name="PotentialEquation", variable_name="Potential",
                    node_model="PotentialNodeCharge", edge_model="DField", variable_update="log_damp")
    devsim.equation(device=device, region=region, name="ElectronContinuityEquation", variable_name="Electrons",
                    node_model="ElectronGeneration", edge_model="ElectronCurrent", time_node_model="NCharge",
                    variable_update="positive")
    devsim.equation(device=device, region=region, name="HoleContinuityEquation", variable_name="Holes",
                    node_model="HoleGeneration", edge_model="HoleCurrent", time_node_model="PCharge",
                    variable_update="positive")
    # the anode on circuit node "anode" (driven by V1); the cathode grounded through its own bias parameter
    devsim.circuit_element(name="V1", n1="anode", n2=0, value=0.0, acreal=1.0, acimag=0.0)
    for contact, xi in (("anode", x[0]), ("cathode", x[-1])):
        psi_c, n_c, p_c = dc.contact_values(float(dc.net_doping(xi)))
        circuit = contact == "anode"
        bias = "anode" if circuit else "cathode_bias"
        if not circuit:
            devsim.set_parameter(device=device, name=bias, value=0.0)
        name = f"{contact}_psi"
        devsim.contact_node_model(device=device, contact=contact, name=name,
                                  equation=f"Potential - {bias} - {psi_c!r} * V_t")
        devsim.contact_node_model(device=device, contact=contact, name=f"{name}:Potential", equation="1")
        if circuit:
            devsim.contact_node_model(device=device, contact=contact, name=f"{name}:anode", equation="-1")
        for name, eq, var in ((f"{contact}_n", f"Electrons - {n_c!r}", "Electrons"),
                              (f"{contact}_p", f"Holes - {p_c!r}", "Holes")):
            devsim.contact_node_model(device=device, contact=contact, name=name, equation=eq)
            devsim.contact_node_model(device=device, contact=contact, name=f"{name}:{var}", equation="1")
        extra = {"circuit_node": "anode"} if circuit else {}
        devsim.contact_equation(device=device, contact=contact, name="PotentialEquation",
                                node_model=f"{contact}_psi", edge_charge_model="DField", **extra)
        devsim.contact_equation(device=device, contact=contact, name="ElectronContinuityEquation",
                                node_model=f"{contact}_n", edge_current_model="ElectronCurrent", **extra)
        devsim.contact_equation(device=device, contact=contact, name="HoleContinuityEquation",
                                node_model=f"{contact}_p", edge_current_model="HoleCurrent", **extra)
    return device, region


def run(devsim, x):
    device, region = build_device(devsim, x)

    def converge():
        devsim.solve(type="dc", absolute_error=dc.ABSOLUTE_ERROR, relative_error=dc.RELATIVE_ERROR,
                     maximum_iterations=60)

    def ramp(start, target):
        steps = max(1, int(np.ceil(abs(target - start) / dc.STEP - 1e-12)))
        for k in range(1, steps + 1):
            devsim.circuit_alter(name="V1", value=start + (target - start) * k / steps)
            converge()

    def dc_current():
        return devsim.get_circuit_node_value(node="V1.I", solution="dcop")

    converge()
    out, current = {}, 0.0
    for target in sorted(dc.BIASES, key=lambda v: (v < 0, abs(v))):
        start = 0.0 if (target < 0) != (current < 0) else current
        if start != current:
            ramp(current, 0.0)
        ramp(start, target)
        current = target
        psi = np.array(devsim.get_node_model_values(device=device, region=region, name="Potential"))
        y = []
        for f in FREQUENCIES:
            devsim.solve(type="ac", frequency=f)
            i_ac = complex(devsim.get_circuit_node_value(node="V1.I", solution="ssac_real"),
                           devsim.get_circuit_node_value(node="V1.I", solution="ssac_imag"))
            y.append(-i_ac)                                    # v = 1 V: Y = -I(V1) / v, exp(+j omega t)
        # DEVSIM's own DC derivative of the anode current, for the self-check
        steps = (1e-2, 5e-3) if target < 0 else (1e-4,)
        slopes = []
        for d in steps:
            values = []
            for v in (target + d, target - d):
                devsim.circuit_alter(name="V1", value=v)
                converge()
                values.append(-dc_current())
            slopes.append((values[0] - values[1]) / (2 * d))
        devsim.circuit_alter(name="V1", value=target)
        converge()
        derivative = slopes[0] if len(slopes) == 1 else (4 * slopes[1] - slopes[0]) / 3
        out[target] = dict(psi=psi, y=np.array(y), dc_current=-dc_current(), derivative=derivative)
    return out


def main():
    import devsim
    from importlib.metadata import version as dist_version
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--dc-record", required=True)
    parser.add_argument("--product-commit", default=None)
    args = parser.parse_args()
    stored = json.loads(Path(args.dc_record).read_text(encoding="utf-8"))
    values = {v["name"]: np.array(v["data"]).reshape(v["shape"]) for v in stored["values"]}
    x = dc.node_coordinates()
    if not np.array_equal(x, values["x"]):
        raise SystemExit("the nodes differ from the stored DC record's")
    start = time.time()
    results = run(devsim, x)
    wall = time.time() - start
    checks = []
    for k, v in enumerate(dc.BIASES):
        gap = float(np.max(np.abs(results[v]["psi"] - values["potential"][k])))
        checks.append(f"{v:+.2f} V: DC potential against the stored record {gap:.3e} V (limit 1e-12)")
        if gap > 1e-12:
            raise SystemExit(checks[-1])
        rel = abs(results[v]["y"][0].real / results[v]["derivative"] - 1)
        checks.append(f"{v:+.2f} V: Re Y(1 kHz) against DEVSIM's DC derivative {rel:.3e} (limit 1e-5)")
        if rel > 1e-5:
            raise SystemExit(checks[-1])
    if not results[-2.0]["y"][0].imag > 0:
        raise SystemExit("C <= 0 at -2 V: the sign convention is not the one assumed")
    checks.append("-2 V: C > 0 (Im Y > 0 in exp(+j omega t))")
    arrays = {"anode_voltage": np.array(dc.BIASES), "frequency": np.array(FREQUENCIES),
              "admittance_real": np.array([results[v]["y"].real for v in dc.BIASES]),
              "admittance_imaginary": np.array([results[v]["y"].imag for v in dc.BIASES]),
              "dc_anode_current_density": np.array([results[v]["dc_current"] for v in dc.BIASES])}
    units = {"anode_voltage": "V", "frequency": "Hz", "admittance_real": "S/m^2", "admittance_imaginary": "S/m^2",
             "dc_anode_current_density": "A/m^2"}
    specs = [{"name": k, "unit": units[k], "dtype": "<f8", "shape": list(a.shape), "data": a.ravel().tolist()}
             for k, a in arrays.items()]
    gen = Path(__file__).resolve()
    record = {
        "schema": dc.SCHEMA, "case": CASE,
        "physics": "small-signal admittance of the 1D erf-graded diode of devsim_erf_diode_1d",
        "comparison": "same-discretization",
        "convention": "exp(+j omega t); Y = -I(V1)/v per area; the consumer takes the complex conjugate",
        "references": [{"tool": "devsim", "version": dist_version("devsim"), "license": "Apache-2.0",
                        "settings": {"ac": "solve(type='ac', frequency=f) after each DC bias",
                                     "source": "circuit_element V1, acreal 1, acimag 0"},
                        "execution": "separate-process",
                        "independence": {"product_loaded": False, "inputs_from_product": False}}],
        "generator": {"path": "tests/galerkin/reference_values/devsim/generate_devsim_diode_ac.py",
                      "sha256": hashlib.sha256(gen.read_bytes()).hexdigest(),
                      "product_commit": args.product_commit, "dc_record": Path(args.dc_record).name},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine()},
        "cost": {"wall_time_s": round(wall, 1)},
        "reference_self_check": checks,
        "values": specs, "consumers": [CONSUMER],
    }
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(args.output, *checks, sep="\n  ")


if __name__ == "__main__":
    main()
