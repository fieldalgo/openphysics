# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Compare a finite-stiffness interface with perfect bonding during a 1 V heater pulse."""
import argparse

import numpy as np

from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d

if __package__:
    from . import bonded_heater_3d as heater
else:
    import bonded_heater_3d as heater


# Illustrative small-strain stiffnesses of a hypothetical thin isotropic layer.
# The normal modulus assumes zero lateral strain and the shear modulus assumes simple shear.
LAYER_THICKNESS = 25e-6  # m
LAYER_YOUNGS_MODULUS = 100e6  # Pa
LAYER_POISSON_RATIO = .25
SHEAR_MODULUS = LAYER_YOUNGS_MODULUS / (2 * (1 + LAYER_POISSON_RATIO))
CONSTRAINED_MODULUS = 2 * SHEAR_MODULUS * (1 - LAYER_POISSON_RATIO) / (1 - 2 * LAYER_POISSON_RATIO)
NORMAL_STIFFNESS = CONSTRAINED_MODULUS / LAYER_THICKNESS  # Pa/m
TANGENTIAL_STIFFNESS = SHEAR_MODULUS / LAYER_THICKNESS  # Pa/m


def solve_heater_interfaces(time, *, nx=8, ny=6, nz=4, sample_indices=None,
                            normal_stiffness=NORMAL_STIFFNESS, tangential_stiffness=TANGENTIAL_STIFFNESS,
                            quadratic=False, compare_perfect=True):
    """Return mesh, temperatures, powers, finite history and optional perfectly bonded history."""
    if nx % 2:
        raise ValueError("use an even nx to align the measured patch with the middle of the heater")
    mesh, temperature, power = heater.heater_temperature_history(time, nx=nx, ny=ny, nz=nz)
    if quadratic:
        mesh = QuadraticMesh3D.from_mesh(mesh)
    fixed = {(node, axis): 0. for node in mesh.boundary["substrate_x0"] for axis in range(3)}
    common = dict(time=time, temperature=temperature, sample_indices=sample_indices,
                  stress_free_temperature=heater.SINK_TEMPERATURE, youngs_modulus=heater.YOUNGS_MODULUS,
                  poisson_ratio=heater.POISSON_RATIO, linear_expansion_coefficient=heater.EXPANSION,
                  prescribed_displacement=fixed)
    finite = solve_thermoelasticity_history_3d(
        mesh, **common, interface_normal_stiffness={heater.CONTACT: normal_stiffness},
        interface_tangential_stiffness={heater.CONTACT: tangential_stiffness})
    perfect = (solve_thermoelasticity_history_3d(mesh, **common, bonded_interfaces=[heater.CONTACT])
               if compare_perfect else None)
    return mesh, temperature, power, finite, perfect


def mean_patch_jump(mesh, history):
    """Area-mean heater-minus-substrate displacement on the free half of their matching interface, in m."""
    heater_tag, substrate_tag = heater.CONTACT
    traces = []
    for tag in (heater_tag, substrate_tag):
        nodes = mesh.boundary[tag]
        traces.append(nodes[np.lexsort((mesh.nodes[nodes, 1], mesh.nodes[nodes, 0]))])
    top, bottom = traces
    if not np.array_equal(mesh.nodes[top], mesh.nodes[bottom]):
        raise ValueError("expected matching heater and substrate interface vertices")
    faces = mesh.tagged_faces[heater_tag]
    patch = faces[np.min(mesh.nodes[faces, 0], axis=1) >= heater.LENGTH / 2]
    weights = heater._nodal_areas(mesh, patch)[top]
    return np.array([weights @ (step.displacement[top] - step.displacement[bottom]) / weights.sum()
                     for step in history.steps])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true", help="use the finer mesh for the selected displacement order")
    parser.add_argument("--quadratic", action="store_true", help="use ten-node tetrahedra for structural response")
    parser.add_argument("--section", action="store_true", help="compare the heater midsection loads with the finite bond")
    args = parser.parse_args()
    refined, quadratic = args.refined, args.quadratic
    rate = 64 if refined or quadratic else 16
    if quadratic:
        grid = (12, 8, 4) if refined else (6, 4, 3)
    else:
        grid = (40, 24, 12) if refined else (8, 6, 4)
    time = np.arange(2 * rate + 1) / rate
    indices = [int(t * rate) for t in (0., .25, .5, .75, 1., 1.125, 1.25, 1.5, 2.)]
    mesh, _, power, finite, perfect = solve_heater_interfaces(time, nx=grid[0], ny=grid[1], nz=grid[2],
                                                              sample_indices=indices, quadratic=quadratic)
    energy = np.diff(time) @ power
    print(f"1 V for 1 s then 0 V, {energy:.6g} J supplied. Cells per layer {grid}, dt = 1/{rate} s.")
    if quadratic:
        print(f"Quadratic structural mesh: {mesh.num_nodes} displacement nodes; temperatures come from the original vertices.")
    elif not refined:
        print("This coarse mesh overestimates slip and can reverse the bending moment sign. "
              "Use --refined to examine the load and cooldown signs.")
    print(f"Hypothetical 25 µm layer, E = 100 MPa, nu = 0.25. Kn = {NORMAL_STIFFNESS:.3g} Pa/m, "
          f"Kt = {TANGENTIAL_STIFFNESS:.3g} Pa/m. Both models use the same temperature history.")
    print("Free-half area-mean jump is heater minus substrate. Positive jz opens the joint and +jx is toward the tip.")
    print("Fx and Fn act on the heater, whose outward normal is -z. My is about the cut center (5, 4, 1.5) mm.")
    print("Finite-interface resultants integrate spring traction. Perfect-bond resultants use nodal area shares at the cut.")
    print("model     t (s)    tip z (µm)      jx (nm)      jz (nm)       Fx (N)      Fn (mN)    My (N·mm)")
    for name, history in (("finite", finite), ("perfect", perfect)):
        tip, loads = heater.measure_heater_patch(mesh, history)
        jumps = mean_patch_jump(mesh, history)
        for t, z, jump, load in zip(history.time, tip, jumps, loads):
            print(f"{name:7s} {t:7.4f} {z*1e6:13.8f} {jump[0]*1e9:12.7f} {jump[2]*1e9:12.7f}"
                  f" {load.force[0]:12.7f} {load.normal_force*1e3:12.7f} {load.moment[1]*1e3:12.7f}")

    if args.section:
        print("Free half of the heater: midsection outward normal -x, "
              "moments about (5, 4, 1.5) mm, finite interface.")
        print("t (s)      cut Fx (N)   bond Fx (N)      sum (N)   cut My (N·mm)  bond My (N·mm)    sum (N·mm)")
        _, interface = heater.measure_heater_patch(mesh, finite)
        for t, step, bond in zip(finite.time, finite.steps, interface):
            cut = step.section_resultant(position=heater.BOND_CUT_CENTER, outward_normal=[-1., 0., 0.], regions="heater")
            force, moment = cut.force[0], cut.moment[1] * 1e3
            other_force, other_moment = bond.force[0], bond.moment[1] * 1e3
            print(f"{t:6.4f} {force:13.7f} {other_force:13.7f} {force+other_force:12.7f}"
                  f" {moment:15.7f} {other_moment:15.7f} {moment+other_moment:13.7f}")
