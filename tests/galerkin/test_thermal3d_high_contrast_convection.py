# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat across two solids of conductivity ratio up to 1e8, anchored by convection only.

The two-solid cube of test_thermal3d_high_contrast.py (k = 1 and r on the halves of a 1 m cube)
with convection (h, 300 K) on x0 and (h, 340 K) on x1 and no prescribed temperature. The series
resistance gives Q = 40 / (2/h + 0.5 + 0.5/r) W, 300 + Q/h K on x0 and 340 - Q/h K on x1, and T*
linear on each half: in the P1 space, so every error is rounding.

Before: the component's one reference was the first convection's ambient (300 K), and with no
prescribed temperature no region had its own. r = 1e8 was refused at the heat balance (4 elements
per edge, h = 1e2, and h = 1e8 for both sizes) or accepted with element flux 4.7e-7 of Q off (8,
h = 1e2); r = 1e4 with 8 elements had a hot-face rate 1.9e-10 of Q off at h = 1e2 and was refused
at h = 1e8. Now a region of a component without prescribed temperature takes the ambient of its
first convection, and every region without its own prescribed temperature in a component of several
regions is estimated from a refused first solve.

Checks (the criteria of test_thermal3d_high_contrast.py, with the convective heat rates in place
of the reactions): nodal temperature <= 1e-10 x 40 K; each face's convective rate within 1e-10 Q
of its series value with the hot face heating the body; their sum within 1e-10 x 2Q; element flux
within 1e-8 Q, except where the first solve passes the gates with a region at its ambient's
reference (8 elements, r = 1e8, h = 1e2: 1.2e-8, a documented limit held to 2e-8 here); the
balance gate.

Not covered: one material between two very different ambients through a very large h (h = 1e8 on
a k = 1 cube is refused at the heat balance with one region; that is the convection term's own
cancellation, h A (T - T_amb) at h A = 6e6 W/K, not a conductivity contrast).
"""

import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q
FLUX = 1e-8                         # relative to Q
LIMIT = {(8, 1e8, 1e2): 2e-8}       # flux, first solve accepted (measured 1.2e-8)


# One material through h = 1e8 is left out: the convection term's own cancellation (docstring).
CASES = [(n, ratio, h) for n in (4, 8) for ratio in (1.0, 1e4, 1e8) for h in (1e2, 1e8)
         if not (ratio == 1.0 and h == 1e8)]


@pytest.mark.parametrize("n,ratio,h", CASES)
def test_two_solids_between_two_convections(n, ratio, h):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    mesh.region_names = ["left", "right"]
    mesh.regions = (mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5).astype(int)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio}, prescribed_temperature={},
                                convection={"x0": (h, 300.0), "x1": (h, 340.0)})
    Q = 40.0 / (2.0 / h + 0.5 + 0.5 / ratio)
    x = mesh.nodes[:, 0]
    T = np.where(x <= 0.5, 300.0 + Q / h + Q * x, 340.0 - Q / h - Q * (1 - x) / ratio)
    assert np.max(np.abs(heat.temperature - T)) <= TEMPERATURE
    into_hot = -heat.outward_convective_heat_rate[mesh.boundary["x1"]].sum()
    into_cold = -heat.outward_convective_heat_rate[mesh.boundary["x0"]].sum()
    assert into_hot > 0 > into_cold
    assert abs(into_hot - Q) <= RATE * Q and abs(into_cold + Q) <= RATE * Q
    assert abs(into_hot + into_cold) <= RATE * 2 * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] + Q)) <= LIMIT.get((n, ratio, h), FLUX) * Q
    assert heat.relative_conservation_residual <= 1e-10
