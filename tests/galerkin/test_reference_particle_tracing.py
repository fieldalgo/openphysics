# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.particle_tracing against stored VTK 9.7.3 and PlasmaPy 2026.2.0 values (registered check P13).

VTK's Lagrangian tracker finds the cells, interpolates and integrates by its own means, on the same mesh and with
the same drag law: once both have converged in time, the end points must agree within 1e-4 of the path length.
PlasmaPy takes the same Boris steps in uniform fields: 1e-10 relative. Neither tool is imported here."""
import sys
from pathlib import Path

import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.particle_tracing import trace_charged_particles_3d, trace_drag_particles_3d
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values"
sys.path.insert(0, str(HERE / "vtk"))
import particle_drag_case as case  # noqa: E402


def test_spheres_in_a_flow_against_vtk(record_property):
    ref = load_reference(HERE / "vtk" / "particle_drag.json")
    nodes, tets = case.mesh()
    x, v = case.particles()
    end, length = np.asarray(ref.arrays["end_position"]), np.asarray(ref.arrays["path_length"])
    runs = [trace_drag_particles_3d(
        Mesh3D(nodes, tets), position=x, initial_velocity=v, particle_diameter=case.DIAMETER,
        particle_density=case.PARTICLE, advection_velocity=case.flow(nodes), dynamic_viscosity=case.VISCOSITY,
        mass_density=case.FLUID, gravitational_acceleration=case.GRAVITY, time=[0, case.END], steps_per_interval=n)
        for n in (400, 800)]
    ours = runs[1].position[-1]
    assert np.all(runs[1].status == "completed") and 1.0 < runs[1].maximum_reynolds_number.max() < 1000.0

    def gap(a, b):
        return float((np.linalg.norm(a - b, axis=1) / length).max())
    measured = {"vtk": gap(ours, end), "halved_step": gap(ours, runs[0].position[-1])}
    record_property("particle_drag_vtk", measured)
    assert measured["halved_step"] <= 0.3e-4 and measured["vtk"] <= 1e-4, measured


def test_boris_steps_against_plasmapy(record_property):
    ref = load_reference(HERE / "plasmapy" / "particle_boris.json")
    given = ref.inputs
    k = np.arange(8)
    x = 0.01 * np.column_stack([k - 3.5, 0.5 * k, -0.3 * k])
    v = 1.0e5 * np.column_stack([np.cos(k), np.sin(k), 0.5 * np.cos(2 * k)])
    room = box_mesh(4.0, 4.0, 4.0, 5, 5, 5)
    r = trace_charged_particles_3d(
        room, position=x + 2.0, initial_velocity=v, particle_charge=given["particle_charge_c"],
        particle_mass=given["particle_mass_kg"], electric_field=given["electric_field_v_per_m"],
        magnetic_flux_density=given["magnetic_flux_density_t"], time=[0, given["time_step_s"] * given["steps"]],
        steps_per_interval=given["steps"])
    assert np.all(r.status == "completed")
    gaps = {}
    for name, ours in (("position", r.position[-1] - 2.0), ("velocity", r.velocity[-1])):
        theirs = np.asarray(ref.arrays[name])
        gaps[name] = float(np.abs(ours - theirs).max() / np.abs(theirs).max())
    record_property("particle_boris_plasmapy", gaps)
    assert max(gaps.values()) <= 1e-10, gaps
