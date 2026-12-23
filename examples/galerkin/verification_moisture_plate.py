# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture taken up by a plate.

A plate 4 mm thick (D = 1e-12 m^2/s) holds 0.01 kg/m^3 of moisture when both faces are brought to 0.2 kg/m^3. Published: J. Crank, The Mathematics of
Diffusion (1975), eq. 4.17 and 4.18, as evaluated by the Ansys Verification Manual 2026 R1, VM150: 0.17105 kg/m^3 half-way between a face and the middle after 2.88e6 s.
The share of the final uptake reached by then is 0.8628 by eq. 4.18. (The manual prints a mass with the same factor, but on the whole final content.)

    python examples/galerkin/verification_moisture_plate.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.moisture3d import solve_transient_moisture_3d
from verification_common import run

TITLE = "Moisture uptake of a plate"
REFERENCE = {"concentration": (0.17105, "kg/m^3"), "share of the final uptake": (0.8628, "")}
LADDER = ((8, 40), (16, 160), (32, 640))    # cells through the thickness, time steps
CI_LADDER = LADDER[:2]
HALF, INSIDE, OUTSIDE, TIME = 2e-3, 0.01, 0.2, 2.88e6


def solve(level):
    n, steps = level
    side = 2*HALF/n
    mesh = box_mesh(2*HALF, side, side, n, 1, 1)           # a column through the thickness; its sides are sealed
    x = mesh.nodes[:, 0]
    faces = {int(i): OUTSIDE for i in np.flatnonzero((x < 1e-12) | (x > 2*HALF - 1e-12))}
    # with a saturated concentration of 1 kg/m^3 the relative humidity is the concentration
    result = solve_transient_moisture_3d(mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=1.0,
                                         time=np.linspace(0.0, TIME, steps + 1), initial_relative_humidity=INSIDE, prescribed_relative_humidity=faces)
    quarter = np.flatnonzero(np.abs(x - HALF/2) < 1e-12)
    volume = 2*HALF*side**2
    return {"concentration": float(result.relative_humidity[-1, quarter].mean()),
            "share of the final uptake": float((result.moisture_mass[-1]/volume - INSIDE)/(OUTSIDE - INSIDE))}


if __name__ == '__main__':
    run(globals())
