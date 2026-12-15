# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.mindlin_plate in the thin limit against stored Kirchhoff values from scikit-fem 12.0.2.

The values were computed and stored before galerkin's plate existed, by a script that imports only
NumPy and scikit-fem: scikit-fem's Morley element (``ElementTriMorley``) with the weak form of its
documentation example ex02 (int d^3/12 C(dd u) : dd v = int f v), meshes
``MeshTri.init_symmetric().refined(k)``, k = 3..8, and Richardson extrapolation of the last two levels
(observed order 1.96-2.00). Values are w D / (q a^4) at the nine points x, y in {0.25, 0.5, 0.75} (rows of
y). Boundary sets on the unit square: ex02 as published (left clamped, right and top simply supported,
bottom free) and all four sides clamped (its centre 1.26532e-3 is the classical 0.00126). Self-check of
the same script: all sides simply supported gave 4.0623526e-3 at the centre, Navier 4.0623527e-3.

Criterion, fixed before galerkin's values: t/a = 1e-3 on rectangle_mesh(1, 1, 64, 64) (hard simple
support), every point within 5e-3 of the largest stored value. Measured: ex02 9.4e-4, clamped 2.7e-3.
The two sides differ in plate theory (Kirchhoff against Mindlin at t/a = 1e-3, an O((t/a)^2) = 5e-6
difference for the supported edges; the free edge carries an O(t) boundary layer) and in the element.
"""
import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate

pytestmark = pytest.mark.slow

POINTS = [(x, y) for y in (0.25, 0.5, 0.75) for x in (0.25, 0.5, 0.75)]
SKFEM = {
    "ex02": [0.0023030317161, 0.0048328783438, 0.0040478711884, 0.0019077542009, 0.0039460267631,
             0.0032953649489, 0.0012080186205, 0.0024262878131, 0.0020204415293],
    "clamped": [0.00046015657099, 0.00075832087861, 0.00046015657101, 0.00075832087861, 0.0012653190969,
                0.0007583208787, 0.00046015657099, 0.00075832087861, 0.000460156571],
}
SUPPORTS = {"ex02": {"left": "clamped", "right": "simply_supported", "top": "simply_supported"},
            "clamped": {s: "clamped" for s in ("left", "right", "bottom", "top")}}


@pytest.mark.parametrize("case", ["ex02", "clamped"])
def test_thin_plate_matches_scikit_fem_morley(case):
    t, e, nu = 1e-3, 1.0e6, 0.3
    d = e * t**3 / (12 * (1 - nu**2))
    mesh = rectangle_mesh(1, 1, 64, 64)
    idx = [int(np.argmin(np.hypot(*(mesh.nodes - p).T))) for p in POINTS]
    assert np.allclose(mesh.nodes[idx], POINTS, atol=1e-12)
    r = solve_mindlin_plate(mesh, youngs_modulus=e, poisson_ratio=nu, thickness=t, gauge_pressure=1.0,
                            supports=SUPPORTS[case])
    ours = r.deflection[idx] * d / -1.0          # q = -gauge_pressure
    stored = np.array(SKFEM[case])
    assert np.max(np.abs(ours - stored)) <= 5e-3 * np.max(np.abs(stored))
