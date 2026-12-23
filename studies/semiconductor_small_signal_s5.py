# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate S5 of the small-signal AC analysis as registered: the depletion capacitance of G2's strip (1e23 m^-3,
4 um), reverse 0, 1, 5 and 20 V, h = 5, 2.5 and 1.25 nm, against sqrt(e eps N / (4 (V_bi + V_R - 2 V_T))):
within 1e-3 on the finest mesh, observed order at least 1.8. About 26 minutes on one core; the default tests run
the reduced S5r.

    python studies/semiconductor_small_signal_s5.py      # from the repository root
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests" / "galerkin"))
from test_semiconductor_small_signal import depletion_capacitance, pn_strip  # noqa: E402

n_doping, ni, length, height = 1e23, 1e16, 4e-6, 1e-8
reverses = (0.0, 1.0, 5.0, 20.0)
errors = []
for divisions in (800, 1600, 3200):
    _, sweep = pn_strip(n_doping, ni, length=length, divisions=divisions, height=height,
                        ohmic_contacts={"left": [-r for r in reverses], "right": 0.0}, bias_step=0.5, frequency=[1e3])
    errors.append([r_.small_signal.quasi_static_capacitance_per_depth[0, 0]
                   / depletion_capacitance(n_doping, ni, r, height) - 1 for r, r_ in zip(reverses, sweep)])
    print(f"h = {length / divisions * 1e9:g} nm:", ", ".join(f"{abs(v):.3g}" for v in errors[-1]), flush=True)
errors = np.abs(np.array(errors))
order = np.log2(errors[1] / errors[2])
print("order", ", ".join(f"{v:.3f}" for v in order))
met = bool(np.all(errors[2] <= 1e-3) and np.all(order >= 1.8))
print("S5:", "met" if met else "not met")
sys.exit(0 if met else 1)
