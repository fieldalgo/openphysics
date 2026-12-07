# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The registered gate M7 of tests/galerkin/test_thermal3d_nonlinear_conductivity.py in full, which FAILS.

M7 (registered 2026-12-07 before the results): with the exact derivative, on M1, M2 and M4, the normalized
Newton residuals satisfy r_(k+1) <= 1e4 r_k^2 once r_k < 1e-3, until the floor (> 1e-14). Measured: M1 at
m = 8 gives 16084 (M1 up to m = 4, M2 and M4 pass, and are tested in that file). This file asserts the gate
as registered, M1 at every m included, and fails; it is kept as its own commit outside the landing batch
(the coordinating session's rule for failed gates). Do not loosen the constant here.
"""

import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d

K0, B, T0 = 10.0, 2e-3, 300.0
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 900.0),
                                  derivative=lambda t: np.full_like(t, K0*B))


def test_m7_quadratic_on_m1_at_every_registered_size():
    for m in (1, 2, 4, 8):
        mesh = box_mesh(1.0, 0.2, 0.2, 10*m, 2*m, 2*m)
        x = mesh.nodes[:, 0]
        fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)},
                 **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
        h = solve_steady_heat_3d(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed).newton_residuals
        constants = [c/(a*a) for a, c in zip(h, h[1:]) if a < 1e-3 and c > 1e-14]
        assert all(c <= 1e4 for c in constants), (m, constants)
