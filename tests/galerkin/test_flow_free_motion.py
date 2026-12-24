# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady flows whose velocity conditions leave a rigid motion of the fluid free are refused.

They used to return velocities of 1e13 m/s and more (a box pushed on one side), or an arbitrary motion of the size of
the flow (a box pushed on both sides).
"""
import numpy as np
import pytest

import stokes_cases
from galerkin import non_newtonian
from galerkin._saddle_point import refuse_free_motion
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes import solve_stokes
from galerkin.stokes3d import solve_stokes_3d

PUSHED = {"x1": (1.0, 0.0, 0.0)}
SOLVERS_3D = [solve_stokes_3d, lambda mesh, **kw: solve_stokes_3d(mesh, solver="minres", **kw),
              lambda mesh, **kw: solve_navier_stokes_3d(mesh, mass_density=1.0, **kw)]


@pytest.mark.parametrize("solve", SOLVERS_3D)
@pytest.mark.parametrize("held, words", [
    (None, "uniform velocity along x, y, z and a rotation"),
    ({"z0": (None, None, 0.0)}, "uniform velocity along x, y and a rotation"),
    ({"z0": (None, None, 0.0), "y0": (None, 0.0, None)}, "uniform velocity along x: ")])
def test_a_box_without_enough_velocity_conditions_is_refused(solve, held, words):
    with pytest.raises(ValueError, match=words):
        solve(box_mesh(1.0, 1.0, 1.0, 2, 2, 2), dynamic_viscosity=1.0, prescribed_velocity=held, traction=PUSHED)


def test_three_planes_of_symmetry_hold_the_fluid():
    held = {"x0": (0.0, None, None), "y0": (None, 0.0, None), "z0": (None, None, 0.0)}
    result = solve_stokes_3d(box_mesh(1.0, 1.0, 1.0, 2, 2, 2), dynamic_viscosity=1.0, prescribed_velocity=held,
                             traction=PUSHED)
    x, y, z = result.mesh.nodes.T                                      # uniaxial extension: 3 mu du/dx = 1 Pa
    assert np.allclose(result.velocity, np.stack([x, -y / 2, -z / 2], axis=1) / 3, atol=1e-12)


def _generalized(mesh, dynamic_viscosity, **kw):
    law = non_newtonian.Carreau(zero_shear_viscosity=dynamic_viscosity, infinite_shear_viscosity=0.1, time_constant=1.0,
                                flow_behavior_index=0.5)
    return non_newtonian.solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0, **kw)


@pytest.mark.parametrize("solve", [solve_stokes, lambda mesh, **kw: solve_navier_stokes(mesh, mass_density=1.0, **kw),
                                   _generalized])
def test_a_plane_flow_without_a_velocity_condition_is_refused(solve):
    with pytest.raises(ValueError, match="uniform velocity along x, y and a rotation"):
        solve(stokes_cases.box_mesh(1.0, 1.0, 4, 4), dynamic_viscosity=1.0, traction={"right": (1.0, 0.0)})


def test_an_axisymmetric_flow_slides_along_its_axis_only():
    mesh = stokes_cases.box_mesh(1.0, 1.0, 4, 4)
    with pytest.raises(ValueError, match="uniform velocity along z: "):
        solve_stokes(mesh, dynamic_viscosity=1.0, traction={"top": (0.0, 1.0)}, coordinate_system="axisymmetric")


def test_the_places_of_the_conditions_count_not_their_number():
    line = np.arange(5.0)[:, None] * [1.0, 0.0, 0.0] + 1e3
    everywhere = np.tile(np.arange(3), 5)
    with pytest.raises(ValueError, match="fluid a rotation: "):       # a held line: the fluid turns about it
        refuse_free_motion(np.repeat(line, 3, axis=0), everywhere)
    corner = line.copy()
    corner[4] += [0.0, 1e-3, 0.0]
    refuse_free_motion(np.repeat(corner, 3, axis=0), everywhere)
    with pytest.raises(ValueError, match="fluid a rotation: "):       # one held point of a plane flow
        refuse_free_motion(np.zeros((2, 2)), np.array([0, 1]))
