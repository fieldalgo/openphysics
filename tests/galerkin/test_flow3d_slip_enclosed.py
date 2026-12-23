# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D flow in a box with slip walls on every face: the normal velocity is held on the whole boundary, so no traction
fixes the pressure and the zero-mean gauge must. Until 2026-12-23 the gauge was added only with every component
prescribed everywhere, and the pressure had an arbitrary level (under a uniform force its mean was -0.16 in Stokes
flow and 0.26 in Navier-Stokes flow for the same force, where the answer x - 1/2 has mean 0)."""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes3d import solve_stokes_3d
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

SLIP = {"x0": (0.0, None, None), "x1": (0.0, None, None), "y0": (None, 0.0, None), "y1": (None, 0.0, None),
        "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


@pytest.fixture(scope="module")
def mesh():
    return box_mesh(1.0, 1.0, 1.0, 3, 3, 3)


def _uniform(points):
    return np.tile([1.0, 0.0, 0.0], (len(points), 1))


def _pressure_is_x_minus_half(mesh, pressure):
    x = np.asarray(mesh.nodes, dtype=float)[:, 0]
    assert np.max(np.abs(np.asarray(pressure) - (x - 0.5))) <= 1e-9          # grad p = f, mean 0; P1 is exact


def test_stokes_direct(mesh):
    r = solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=SLIP, body_force_density=_uniform)
    _pressure_is_x_minus_half(mesh, r.pressure)
    assert np.max(np.abs(np.asarray(r.velocity))) <= 1e-12


def test_navier_stokes(mesh):
    r = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=SLIP,
                               body_force_density=_uniform)
    _pressure_is_x_minus_half(mesh, r.pressure)


def test_transient_navier_stokes(mesh):
    r = solve_transient_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0, time=np.linspace(0.0, 0.2, 3),
                                         initial_velocity=lambda p: np.zeros((len(p), 3)), prescribed_velocity=SLIP,
                                         body_force_density=lambda p, t: _uniform(p))
    for pressure in np.asarray(r.pressure):
        _pressure_is_x_minus_half(mesh, pressure)


def test_one_natural_face_still_fixes_the_pressure(mesh):
    open_end = {k: v for k, v in SLIP.items() if k != "x1"}
    r = solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=open_end, body_force_density=_uniform)
    x = np.asarray(mesh.nodes, dtype=float)[:, 0]
    assert np.max(np.abs(np.asarray(r.pressure) - (x - 1.0))) <= 1e-9         # p = 0 on the traction-free x = 1
