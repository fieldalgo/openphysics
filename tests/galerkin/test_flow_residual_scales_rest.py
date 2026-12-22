# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S4 of the flow residual-scale registration: flows at or near rest under the per-part residual.

A flow at rest (every wall still, no load) solved from a nonzero start ends with zero velocity and no refusal, as
before the change (steady 2D and 3D Navier-Stokes, direct and gmres: one step, velocity exactly 0). A creeping
flow (rho = 0) is converged at its Stokes start. The static bubble and the enclosed (gauge) flows are covered by
test_level_set_flow.py and the S1 cavities.
"""
import numpy as np
import pytest

import stokes_cases
import test_stokes3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.navier_stokes3d import solve_navier_stokes_3d

FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def test_s4_steady2d_rest_from_a_moving_start():
    mesh = stokes_cases.box_mesh(1.0, 1.0, 8, 8)
    walls = {k: (0.0, 0.0) for k in ("top", "bottom", "left", "right")}
    still = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls)
    moving = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls,
                                 initial_velocity=np.full(still.velocity.shape, 0.3))
    assert still.iteration_count == 0 and float(np.max(np.abs(still.velocity))) == 0.0
    assert float(np.max(np.abs(moving.velocity))) == 0.0 and moving.newton_residuals[-1] <= 1e-10


@pytest.mark.parametrize("solver", ["direct", "gmres"])
def test_s4_steady3d_rest_from_a_moving_start(solver):
    if solver == "gmres":
        pytest.importorskip("pyamg")
    mesh = test_stokes3d.split_locked(box_mesh(1.0, 1.0, 1.0, 4, 4, 4), FACES)
    walls = {f: (0.0, 0.0, 0.0) for f in FACES}
    still = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls,
                                   solver=solver)
    moving = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls,
                                    solver=solver, initial_velocity=np.full(still.velocity.shape, 0.3))
    assert still.iteration_count == 0 and float(np.max(np.abs(still.velocity))) == 0.0
    assert float(np.max(np.abs(moving.velocity))) == 0.0 and moving.newton_residuals[-1] <= 1e-10


def test_s4_creeping_flow_is_converged_at_its_stokes_start():
    mesh = stokes_cases.box_mesh(1.0, 1.0, 8, 8)
    lid = lambda x, y: np.stack([16 * x ** 2 * (1 - x) ** 2, 0 * x], axis=-1)          # noqa: E731
    walls = {"top": lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0)}
    result = solve_navier_stokes(mesh, mass_density=0.0, dynamic_viscosity=1e-7, prescribed_velocity=walls)
    assert result.iteration_count == 0
