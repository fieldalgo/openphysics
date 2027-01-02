# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buckling3d with ``static_displacement``: the prestress's static solution handed in by the caller.

The engine's own route solves the static state with solve_elasticity_3d and takes the stress of that displacement. Given
the same displacement, the new route makes the same prestress, so the factors, shapes and residuals are the same numbers
(compared exactly). A displacement from another solve of the same loads gives the same factors to that solve's precision.
The refusals: loads given with it, a wrong shape, and a zero displacement (a zero prestress).
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D


def column(quadratic):
    """A clamped-free column, L/b = 20, two cells across; its supports and a unit compressive top traction."""
    L = C.B * 20
    base = box_mesh(C.B, C.B, L, 2, 2, 40)
    m = QuadraticMesh3D.from_mesh(base) if quadratic else base
    held = {(int(i), c): 0.0 for i in C.on_plane(m.nodes, 2, 0.0, L) for c in (0, 1, 2)}
    return m, held, {"z1": (0.0, 0.0, -1.0 / (C.B * C.B))}


@pytest.mark.parametrize("quadratic", [True, False], ids=["ten-node", "four-node"])
def test_the_engine_s_own_static_displacement_gives_the_same_numbers(quadratic):
    m, held, traction = column(quadratic)
    own = solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                   traction=traction, mode_count=3)
    static = solve_elasticity_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 traction=traction)
    given = solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                     static_displacement=static.displacement, mode_count=3)
    assert np.array_equal(given.load_factor, own.load_factor)
    assert np.array_equal(given.buckling_displacement, own.buckling_displacement)
    assert np.array_equal(given.relative_residual, own.relative_residual)


def test_a_displacement_scaled_by_two_halves_the_factors():
    """The prestress is linear in the displacement, so twice the displacement buckles at half the factor."""
    m, held, traction = column(True)
    static = solve_elasticity_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 traction=traction)
    one = solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                   static_displacement=static.displacement, mode_count=2)
    two = solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                   static_displacement=2 * np.asarray(static.displacement), mode_count=2)
    assert np.allclose(two.load_factor, one.load_factor / 2, rtol=1e-10, atol=0)


def test_refusals():
    m, held, traction = column(True)
    u = np.zeros((m.num_nodes, 3))
    u[:, 2] = -1e-6 * m.nodes[:, 2]
    with pytest.raises(ValueError, match="give it or the loads"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 static_displacement=u, traction=traction)
    with pytest.raises(ValueError, match="give it or the loads"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 static_displacement=u, prestress_displacement=held)
    with pytest.raises(ValueError, match="must have shape"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 static_displacement=u[:-1])
    with pytest.raises(ValueError, match="the prestress is zero"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 static_displacement=np.zeros_like(u))
