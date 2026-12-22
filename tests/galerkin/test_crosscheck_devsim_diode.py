# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor against stored DEVSIM 2.13.1 values (registered gate G9, same discretization).

The record ``devsim_erf_diode_1d.json`` holds DEVSIM's solution of a 1D erf-graded pn diode with SRH on the
nodes of the strip used here (one row of right triangles is the same box scheme as DEVSIM's 1D box method):
the anode current density at -2, 0, 0.3 and 0.6 V and the potential at every node. DEVSIM is run only by the
generator beside the record, in its own environment. G9: relative current difference <= 1e-6 at each bias,
max |psi - psi_ref| <= 1e-6 V.
"""
from pathlib import Path

import numpy as np
from scipy.special import erf

import crosscheck
from reference_loader import load_reference
from galerkin.mesh import layered_rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion

HERE = Path(__file__).parent / "reference_values" / "devsim"
HEIGHT = 1e-7


def test_g9_against_stored_devsim():
    ref = load_reference(HERE / "devsim_erf_diode_1d.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_devsim_diode.py",
                                      "tests/simcase/test_crosscheck_semiconductor2d_devsim.py"]
    inputs = ref.inputs
    device, doping, material = inputs["device"], inputs["doping"], inputs["material"]
    mesh = layered_rectangle_mesh(device["layers_m"], HEIGHT, device["divisions"], 1)
    bottom = np.flatnonzero(mesh.nodes[:, 1] == 0.0)
    bottom = bottom[np.argsort(mesh.nodes[bottom, 0])]
    assert np.array_equal(mesh.nodes[bottom, 0], np.asarray(ref.arrays["x"]))

    def net(x):
        return doping["N_max_per_m3"] * erf((x - device["junction_m"]) / doping["grading_m"])

    volts = [float(v) for v in ref.arrays["anode_voltage"]]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        sweep = solve_drift_diffusion(
            mesh, relative_permittivity=material["relative_permittivity"],
            temperature=inputs["constants"]["temperature_K"],
            intrinsic_carrier_concentration=material["intrinsic_carrier_concentration_per_m3"],
            electron_mobility=material["electron_mobility_m2_per_Vs"], hole_mobility=material["hole_mobility_m2_per_Vs"],
            donor_concentration=lambda x, y: np.clip(net(x), 0.0, None),
            acceptor_concentration=lambda x, y: np.clip(-net(x), 0.0, None),
            electron_lifetime=material["electron_lifetime_s"], hole_lifetime=material["hole_lifetime_s"],
            ohmic_contacts={"left": volts, "right": 0.0})
    reference_current = (np.asarray(ref.arrays["anode_electron_current_density"])
                         + np.asarray(ref.arrays["anode_hole_current_density"]))
    current, potential = [], []
    for k, result in enumerate(sweep):
        density = result.inward_current_per_depth["left"] / HEIGHT
        if reference_current[k] == 0.0:
            current.append(abs(density) / np.max(np.abs(reference_current)))
        else:
            current.append(abs(density / reference_current[k] - 1.0))
        potential.append(float(np.max(np.abs(result.electric_potential[bottom] - np.asarray(ref.arrays["potential"])[k]))))
    print("G9 relative current", [f"{v:.2e}" for v in current], "potential (V)", [f"{v:.2e}" for v in potential])
    assert max(current) <= 1e-6
    assert max(potential) <= 1e-6
    out = crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.semiconductor.solve_drift_diffusion",
        discretization=dict(kind="P1 triangles, one row of right triangles (box method, Scharfetter-Gummel)",
                            nodes=int(mesh.num_nodes)),
        tool="devsim", tool_discretization=ref.record["references"][0]["discretization"],
        matched=ref.record["matched"], not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable("anode current density", "1", "largest relative difference",
                                           max(current), gate=1e-6),
                     crosscheck.observable("potential", "V", "largest difference", max(potential), gate=1e-6)],
        analytical_acceptance="tests/galerkin/test_semiconductor.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
