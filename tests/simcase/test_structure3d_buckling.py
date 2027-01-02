# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.solve_structural_buckling3d: linear buckling of a static displacement that simcase solved itself.

A clamped-free steel column, L/b = 20, two cells across, pressed on its top. simcase's own second-order static solve
(solve_linear_elastic3d_p2, as a CAD structural study solves) is handed to the wrapper. Criteria, fixed before the first
run: its factors equal those of galerkin's own route (which solves the static state itself) within 1e-9 of their size,
the two solves being the same problem to their solvers' precision; a support that leaves a rigid motion is refused as
solve_structural_modes3d refuses it; the column pulled instead of pressed is refused with galerkin's words.
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from simcase import quadratic_mesh3d, solve_linear_elastic3d_p2, solve_structural_buckling3d

L = C.B * 20


def column(sign=1.0):
    base = box_mesh(C.B, C.B, L, 2, 2, 40)
    q = quadratic_mesh3d(base)
    vertex = {(int(i), c): 0.0 for i in C.on_plane(base.nodes, 2, 0.0, L) for c in (0, 1, 2)}
    held = {(int(i), c): 0.0 for i in C.on_plane(q.nodes, 2, 0.0, L) for c in (0, 1, 2)}
    traction = {"z1": (0.0, 0.0, -sign / (C.B * C.B))}
    return base, q, vertex, held, traction


def test_the_factors_of_simcase_s_static_solve_are_galerkin_s():
    base, q, vertex, held, traction = column()
    static, _ = solve_linear_elastic3d_p2(q, base, vertex, held, C.E, C.NU, traction=traction)
    solution, version, warnings = solve_structural_buckling3d(q, list(held), C.E, C.NU, static.displacement, 3)
    own = solve_linear_buckling_3d(QuadraticMesh3D.from_mesh(base), youngs_modulus=C.E, poisson_ratio=C.NU,
                                   prescribed_displacement=held, traction=traction, mode_count=3)
    assert np.allclose(solution.load_factor, own.load_factor, rtol=1e-9, atol=0), (solution.load_factor, own.load_factor)
    assert np.all(solution.relative_residual <= 1e-6)
    assert isinstance(version, str) and version
    assert warnings == [] or all(set(w) == {"code", "message"} for w in warnings)


def test_a_rigid_motion_is_refused_before_the_solve():
    base, q, vertex, held, traction = column()
    static, _ = solve_linear_elastic3d_p2(q, base, vertex, held, C.E, C.NU, traction=traction)
    with pytest.raises(ValueError) as refused:
        solve_structural_buckling3d(q, [], C.E, C.NU, static.displacement, 1)
    assert hasattr(refused.value, "free")


def test_a_pulled_column_has_no_positive_factor():
    base, q, vertex, held, traction = column(sign=-1.0)
    static, _ = solve_linear_elastic3d_p2(q, base, vertex, held, C.E, C.NU, traction=traction)
    with pytest.raises(ValueError, match="no positive load factor"):
        solve_structural_buckling3d(q, list(held), C.E, C.NU, static.displacement, 1)
