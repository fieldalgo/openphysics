# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thermal bending and bond forces during a one-second, 1 V heater pulse."""
import argparse

import numpy as np

from galerkin.electric3d import solve_steady_electric_3d
from galerkin.transient_heat3d import solve_transient_heat_3d
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d

if __package__:
    from . import transient_thermal_contact_3d as pulse
    from .thermal_contact_3d import SUBSTRATE_THICKNESS
else:
    import transient_thermal_contact_3d as pulse
    from thermal_contact_3d import SUBSTRATE_THICKNESS

CONTACT, LENGTH, SINK_TEMPERATURE = pulse.CONTACT, pulse.LENGTH, pulse.SINK_TEMPERATURE
BOND_CUT_CENTER = (LENGTH / 2, pulse.WIDTH / 2, SUBSTRATE_THICKNESS)  # m


# Assumed isotropic properties for a ceramic substrate and silicon heater.
YOUNGS_MODULUS = {"substrate": 300e9, "heater": 130e9}  # Pa
POISSON_RATIO = {"substrate": 0.22, "heater": 0.28}
EXPANSION = {"substrate": 7e-6, "heater": 2.6e-6}  # 1/K


def solve_bonded_heater(time, *, nx=8, ny=6, nz=4, sample_indices=None):
    """Return mesh, Joule/heat history and selected quasistatic elastic snapshots."""
    if nx % 2:
        raise ValueError("use an even nx to align the bond-force patch with the middle of the heater")
    mesh, coupled = pulse.solve_heater_pulse(time, nx=nx, ny=ny, nz=nz)
    history = _bonded_history(mesh, time, coupled.heat.temperature, sample_indices)
    return mesh, coupled, history


def _bonded_history(mesh, time, temperature, sample_indices):
    clamp = {(node, axis): 0.0 for node in mesh.boundary["substrate_x0"] for axis in range(3)}
    return solve_thermoelasticity_history_3d(
        mesh, time=time, temperature=temperature, sample_indices=sample_indices,
        stress_free_temperature=SINK_TEMPERATURE, youngs_modulus=YOUNGS_MODULUS,
        poisson_ratio=POISSON_RATIO, linear_expansion_coefficient=EXPANSION,
        prescribed_displacement=clamp, bonded_interfaces=[CONTACT],
    )


def heater_temperature_history(time, *, nx, ny, nz):
    """Solve the on/off DC fields and transient heat once. Include the 1 s switch in time."""
    time = np.asarray(time, dtype=float)
    mesh = pulse.heater_stack(nx, ny, nz)
    # With temperature-independent conductivity, every energized interval has
    # the same DC field. Retain just the two source arrays and terminal powers.
    def dc_state(midpoint):
        state = solve_steady_electric_3d(mesh, electrical_conductivity=pulse.ELECTRICAL_CONDUCTIVITY,
                                         prescribed_electric_potential=pulse.pulse_voltage(midpoint))
        return state.joule_power_density, state.inward_electric_power

    on, power_on = dc_state(0.5 * pulse.SWITCH_OFF)
    off, power_off = dc_state(pulse.SWITCH_OFF)
    temperature = solve_transient_heat_3d(
        mesh, time=time, initial_temperature=np.full(mesh.num_nodes, SINK_TEMPERATURE),
        heat_source_density=lambda t: on if t < pulse.SWITCH_OFF else off, **pulse.thermal_conditions(mesh),
    ).temperature
    midpoint = (time[:-1] + time[1:]) / 2
    power = np.where(midpoint < pulse.SWITCH_OFF, power_on, power_off)
    return mesh, temperature, power


def _refined_pulse(time, sample_indices):
    mesh, temperature, power = heater_temperature_history(time, nx=40, ny=24, nz=12)
    return mesh, _bonded_history(mesh, time, temperature, sample_indices), power


def _nodal_areas(mesh, triangles):
    points = mesh.nodes[triangles[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
    # Each quadratic corner function integrates to zero on a straight triangle.
    # Its three edge functions each integrate to one third of the area.
    contributing = triangles[:, 3:] if triangles.shape[1] == 6 else triangles
    return np.bincount(contributing.ravel(), weights=np.repeat(area / 3, 3), minlength=mesh.num_nodes)


def measure_heater_patch(mesh, history):
    """Return the mean substrate tip u_z (m) and tip-half heater resultants about the cut center."""
    tip_area = _nodal_areas(mesh, mesh.tagged_faces["substrate_x1"])
    faces = mesh.tagged_faces[CONTACT[0]]
    x = mesh.nodes[faces, 0]
    if np.any((x.min(axis=1) < LENGTH/2) & (x.max(axis=1) > LENGTH/2)):
        raise ValueError("bond triangles must align with the half-span cut")
    patch = np.flatnonzero(x.min(axis=1) >= LENGTH/2)
    tip = np.array([tip_area @ step.displacement[:, 2] / tip_area.sum() for step in history.steps])
    loads = tuple(step.bond_resultant(CONTACT[0], face_indices=patch, position=BOND_CUT_CENTER)
                  for step in history.steps)
    return tip, loads


def measure_bonded_heater(mesh, history):
    """Return the mean substrate tip u_z (m) and substrate force on the heater's tip-half bond patch (N)."""
    tip, loads = measure_heater_patch(mesh, history)
    return tip, np.array([load.force for load in loads])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true", help="use 40×24×12 cells per layer and 1/64 s steps")
    if parser.parse_args().refined:
        time = np.arange(129) / 64
        mesh, solid, power = _refined_pulse(time, [0, 16, 32, 48, 64, 72, 80, 96, 128])
        print("The refined P1 mesh uses 40×24×12 cells per layer and dt = 1/64 s.")
    else:
        time = np.arange(33) / 16
        mesh, coupled, solid = solve_bonded_heater(time, sample_indices=[0, 1, 8, 16, 17, 24, 32])
        power = np.array([step.inward_electric_power for step in coupled.electric])
        print("The coarse P1 estimate uses 8×6×4 cells per layer and dt = 1/16 s. Use --refined for the finer mesh.")
    tip, loads = measure_heater_patch(mesh, solid)
    energy = np.r_[0.0, np.cumsum(np.diff(time) * power)]
    print("1 V for 1 s, then 0 V. Positive x points from the substrate clamp toward the tip and +z into the heater.")
    print("Bond force acts on the heater over the free-end half of the interface (x from 5 to 10 mm).")
    print("The heater outward normal is -z. Normal force is -Fz (negative in compression). Shear is (Fx, Fy, 0).")
    print("Right-hand moments about the bond cut center (5, 4, 1.5) mm are in N·mm.")
    print("time (s)   input (J)   tip z (µm)   bond Fx (N)   bond Fz (N)   normal (N)   shear Fy (N)"
          "      Mx (N·mm)      My (N·mm)      Mz (N·mm)")
    for t, i, z, load in zip(solid.time, solid.sample_indices, tip, loads):
        mx, my, mz = 1e3 * load.moment
        print(f"{t:8.4f}   {energy[i]:9.4f}   {z*1e6:12.9f}   {load.force[0]:13.9f}   {load.force[2]:13.9f}"
              f"   {load.normal_force:12.9f}   {load.tangential_force[1]:12.9f}"
              f"   {mx:13.9f}   {my:13.9f}   {mz:13.9f}")
