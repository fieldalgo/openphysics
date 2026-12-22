# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Ratcheting of a steel bar under an asymmetric stress cycle, Chaboche plasticity (SI units)."""
import numpy as np

from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh

YIELD, MODULUS, RECOVERY = 200e6, 20e9, 100.  # Pa, Pa, 1
HIGH, LOW = 300e6, -200e6  # axial stress limits, Pa


def ratchet(steps, cycles=4):
    """Axial strain at the top of every cycle with ``steps`` load factors per half cycle."""
    bar = box_mesh(1., 1., 1., 1, 1, 1)
    supports = {(node, axis): 0. for axis, face in enumerate(("x0", "y0", "z0")) for node in bar.boundary[face]}
    path = [np.linspace(0, HIGH, steps + 1)[1:]]
    for _ in range(cycles):
        path += [np.linspace(HIGH, LOW, steps + 1)[1:], np.linspace(LOW, HIGH, steps + 1)[1:]]
    result = solve_chaboche_plasticity_3d(
        bar, youngs_modulus=200e9, poisson_ratio=.3, yield_stress=YIELD, back_stress_modulus=[MODULUS],
        back_stress_recovery=[RECOVERY], prescribed_displacement=supports, traction={"x1": (1., 0., 0.)},
        load_factors=np.concatenate(path))
    return result.displacement_history[steps - 1::2 * steps, bar.boundary["x1"][0], 0]


if __name__ == "__main__":
    limit = MODULUS / RECOVERY
    exact = np.log((limit**2 - (LOW + YIELD)**2) / (limit**2 - (HIGH - YIELD)**2)) / RECOVERY
    print("steps per half cycle  strain gained per cycle (%)  difference from the closed form (%)")
    for steps in (20, 40, 80):
        gain = np.diff(ratchet(steps))[-1]
        print(f"{steps:20d}  {100 * gain:27.4f}  {100 * (gain / exact - 1):35.2f}")
    print(f"closed form: {100 * exact:.4f} %")
