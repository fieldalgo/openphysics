# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``check_steps`` of the tracing solvers against closed forms, and what rays say about the mesh they cross."""
import math
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.particle_tracing import trace_charged_particles_3d, trace_drag_particles_3d
from galerkin.ray_tracing import trace_rays_3d


def quiet(function, *args, **kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = function(*args, **kwargs)
    return result, [str(w.message) for w in caught]


def trap(steps, periods=2.3, **options):
    """A charge of 1 C and 1 kg on a spring of 1 rad/s that starts at rest 0.2 m from the middle, and its error."""
    end = 2*math.pi*periods
    result, said = quiet(trace_charged_particles_3d, box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.7, 0.5, 0.5]],
                         initial_velocity=(0, 0, 0), particle_charge=1.0, particle_mass=1.0, time=[0.0, end],
                         steps_per_interval=steps, electric_field=lambda x, t: 0.5 - x, **options)
    return result, said, abs(result.position[-1, 0, 0] - 0.5 - 0.2*math.cos(end))


def test_too_few_steps_are_reported_and_enough_are_not():
    coarse, said, error = trap(20, check_steps=True)
    assert error > 0.1*0.2 and len(said) == 1 and "steps half as long" in said[0] and "raise steps_per_interval" in said[0]
    assert coarse.half_step_change.shape == (1,) and coarse.half_step_change[0] == pytest.approx(error, rel=0.5)
    fine, said, error = trap(200, check_steps=True)
    assert error < 0.01*0.2 and not said
    assert not fine.half_step_change.flags.writeable


def test_without_the_check_nothing_is_said_and_the_paths_are_the_same():
    plain, said, _ = trap(20)
    checked, _, _ = trap(20, check_steps=True)
    assert plain.half_step_change is None and not said
    assert all(np.array_equal(getattr(plain, name), getattr(checked, name)) for name in ("position", "velocity", "end_time"))


def test_two_runs_that_end_at_one_wall_at_other_times_are_reported():
    """An unstable step throws the charge at the wall with either step."""
    _, said, _ = trap(3, periods=2.5, check_steps=True)
    assert len(said) == 1 and "end time" in said[0]


def test_a_beam_that_flies_far_and_is_bent_in_a_short_field():
    """The change is judged by the bending, not by the metre that the beam flies."""
    def bent(steps):
        result, said = quiet(trace_charged_particles_3d, box_mesh(1.0, 0.2, 0.2, 5, 2, 2), position=[[0.01, 0.11, 0.1]],
                             initial_velocity=(1.0, 0, 0), particle_charge=1.0, particle_mass=1.0, time=[0.0, 0.98], check_steps=True,
                             steps_per_interval=steps, electric_field=lambda x, t: np.stack(
                                 [0*t, -30*(x[:, 1] - 0.1)*np.exp(-((x[:, 0] - 0.4)/0.015)**2), 0*t], 1))
        return result.position[-1, 0, 1] - 0.11, result.half_step_change[0], said
    right = bent(4000)[0]
    for steps in (6, 10, 15):
        moved, change, said = bent(steps)
        assert abs(moved/right - 1) > 0.05 and change < 0.02 and len(said) == 1 and "size of its path" in said[0]
    assert not bent(400)[2] and abs(bent(400)[0]/right - 1) < 0.01


def test_a_charge_that_turns_many_times_is_judged_by_its_circle():
    """After ten turns the straight flight is thirty times as far away as the circle is wide."""
    result, said = quiet(trace_charged_particles_3d, box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.5, 0.5, 0.5]],
                         initial_velocity=(0.1, 0, 0), particle_charge=1.0, particle_mass=1.0, time=[0.0, 20.5*math.pi],
                         magnetic_flux_density=(0, 0, 1.0), steps_per_interval=300, check_steps=True)
    assert 0.02 < result.half_step_change[0]/0.2 < 0.4 and len(said) == 1


def test_a_free_flight_is_not_judged_by_its_rounding():
    result, said = quiet(trace_charged_particles_3d, box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.013, 0.31, 0.27]],
                         initial_velocity=(0.31, 0.17, 0.23), particle_charge=1.0, particle_mass=1.0, time=[0.0, 0.7, 2.1],
                         steps_per_interval=7, check_steps=True)
    assert not said and result.half_step_change[0] < 1e-12


def test_a_sphere_in_a_shaken_flow():
    def run(steps):
        return quiet(trace_drag_particles_3d, box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.5, 0.5, 0.5]], initial_velocity=(0, 0, 0),
                     particle_diameter=2e-5, particle_density=2000.0, dynamic_viscosity=1.8e-5, mass_density=1.2, time=[0.0, 10.25],
                     advection_velocity=lambda x, t: np.stack([0.5*np.cos(2*math.pi*t), 0*t, 0*t], 1), steps_per_interval=steps,
                     check_steps=True)
    assert "steps half as long" in run(10)[1][0]
    fine, said = run(400)
    assert not said and fine.position[-1, 0, 0] == pytest.approx(0.5 + 0.5/(2*math.pi), rel=2e-2)


# ---- rays ----------------------------------------------------------------------------------------------------------

A, N0, G = 1.0, 1.6, 0.3
PERIOD = 2*math.pi/G


def index(x):
    r2 = (x[:, 0] - A)**2 + (x[:, 1] - A)**2
    n = N0*np.sqrt(1 - G*G*r2)
    return n, -N0*N0*G*G/n[:, None]*np.stack([x[:, 0] - A, x[:, 1] - A, 0*n], 1)


def rod(cells, value, **options):
    mesh = box_mesh(2*A, 2*A, 1.3*PERIOD, cells, cells, 40)
    return quiet(trace_rays_3d, mesh, position=[[1.5*A, 1.001*A, 1e-6]], ray_direction=(0, 0, 1.0),
                 refractive_index=value(mesh) if value is not index else index, **options)


def error(result):
    amplitude = 0.5*A
    return abs(result.position[0, 0] - A - amplitude*math.cos(G/math.sqrt(1 - (G*amplitude)**2)*result.position[0, 2]))/amplitude


def test_the_step_of_a_graded_rod():
    coarse, said = rod(4, index, step_length=PERIOD/6, check_steps=True)
    assert error(coarse) > 0.1 and len(said) == 1 and "halve step_length" in said[0]
    fine, said = rod(4, index, step_length=PERIOD/80, check_steps=True)
    assert error(fine) < 0.01 and not said and fine.half_step_change[0] > 0
    assert rod(4, index, step_length=PERIOD/6)[0].half_step_change is None
    straight, said = quiet(trace_rays_3d, box_mesh(1, 1, 1, 2, 2, 2), position=[[0.4, 0.5, 0.1]], ray_direction=(0, 0, 1),
                           refractive_index=1.5, check_steps=True)
    assert not said and np.array_equal(straight.half_step_change, [0.0])


def test_an_index_at_the_vertices_of_a_coarse_mesh_is_reported():
    def at_vertices(mesh):
        return index(mesh.nodes)[0]
    coarse, said = rod(6, at_vertices, step_length=PERIOD/100)
    assert error(coarse) > 0.1 and len(said) == 1 and "given at the vertices" in said[0]
    assert not rod(26, at_vertices, step_length=PERIOD/100)[1]
    assert not rod(2, lambda mesh: 1.5 + 0.1*mesh.nodes[:, 0], step_length=0.1)[1]                # a uniform gradient is exact


def glass(back):
    """Glass between a plane front and the surface ``back(x, y)``, air on either side."""
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    x = mesh.nodes.copy()
    layer = np.clip(3*x[:, 2], 0, 3)
    surface = back(x[:, 0] - 0.5, x[:, 1] - 0.5)
    x[:, 2] = np.where(layer <= 1, 0.2*layer, np.where(layer <= 2, 0.2 + (layer - 1)*(surface - 0.2), surface + (layer - 2)*(1 - surface)))
    middle = layer[mesh.tets].mean(axis=1)
    return Mesh3D(x, mesh.tets, regions=((middle > 1) & (middle < 2)).astype(int), region_names=["air", "glass"],
                  tagged_faces=mesh.tagged_faces)


@pytest.mark.parametrize("back, curved", [(lambda x, y: 0.7 - 0.3*(x*x + y*y), True), (lambda x, y: 0.7 - 0.3*x*x, True),
                                          (lambda x, y: 0.6 + 0.2*x, False), (lambda x, y: 0.7 + 0*x, False)],
                         ids=["dome", "cylinder", "prism", "plate"])
def test_plane_normals_on_a_curved_surface_are_reported(back, curved):
    options = dict(position=[[0.31, 0.42, 0.01], [0.55, 0.61, 0.01]], ray_direction=(0, 0, 1), refractive_index={"air": 1.0, "glass": 1.5})
    said = quiet(trace_rays_3d, glass(back), **options)[1]
    assert ["curved surface" in text and "surface_normals='smooth'" in text for text in said] == [True]*curved
    assert not quiet(trace_rays_3d, glass(back), surface_normals="smooth", **options)[1]


def test_planes_that_meet_at_a_shallow_angle_are_reported_with_the_exception():
    """A low roof looks like a coarse curve; its plane normals are exact, and the warning says so."""
    slope = 0.1
    result, said = quiet(trace_rays_3d, glass(lambda x, y: 0.7 - slope*np.abs(x)), position=[[0.44, 0.42, 0.01], [0.56, 0.61, 0.01]],
                         ray_direction=(0, 0, 1), refractive_index={"air": 1.0, "glass": 1.5})
    lean = math.atan(slope)
    turned = math.asin(1.5*math.sin(lean)) - lean
    assert np.abs(result.ray_direction[:, 0]) == pytest.approx(math.sin(turned), rel=1e-9)
    assert len(said) == 1 and "'facet' is right and 'smooth' is wrong" in said[0]
