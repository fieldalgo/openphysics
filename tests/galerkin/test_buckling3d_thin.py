# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buckling3d on a thin plate: pairs above the residual limit are refined, the limit is not changed.

A steel plate 40 x 100 x 1 mm, held on its end y = 0 and pressed on y = 100 mm, on a structured ten-node mesh. The
search's first pair had a residual of 1.7e-6, above the limit of 1e-6, and was refused; its K v cancels to 1/(6.9e8) of
|K| |v|, the stiff membrane directions left in the vector at rounding level. Criteria, fixed before the run: with one
shifted inverse-iteration step per group of near factors, every residual is at most the unchanged 1e-6; the first
factor agrees with a separate refinement of the same pair (4.2703284) to 1e-7; a column that passed before gives the
same numbers bit for bit (no refinement runs there).
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin import buckling3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D


def plate(t_mm):
    m = QuadraticMesh3D.from_mesh(box_mesh(0.040, 0.100, t_mm / 1000, 8, 20, 1))
    held = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(m.nodes[:, 1]) < 1e-12) for c in range(3)}
    return m, held


def test_a_thin_plate_is_refined_under_the_same_limit():
    m, held = plate(1.0)
    r = solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=held,
                                 traction={"y1": (0.0, -1e6, 0.0)}, mode_count=2)
    assert buckling3d.RESIDUAL_LIMIT == 1e-6 and np.all(r.relative_residual <= 1e-6)
    assert r.load_factor[0] == pytest.approx(4.2703284, rel=1e-7)
    assert np.all(np.diff(r.load_factor) >= 0)


def test_a_pair_under_the_limit_is_not_touched(monkeypatch):
    """A column that passed before: refinement never runs, so the numbers are those of the search alone."""
    called = []
    monkeypatch.setattr(buckling3d, "_refined", lambda *a: called.append(a) or a[1:])
    m, r = C.column_case(20, 1, "clamped-free")
    assert not called and np.all(r.relative_residual <= 1e-6)
