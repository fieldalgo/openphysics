# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.buckling3d`` with a thermal prestress: the registered rows too large for a test file (BT2).

The clamped-guided thermal column of ``tests/simcase/test_mechanics_buckling3d_thermal.py`` at L/b = 20 and
element_size 5, 3.33 and 2.5 mm, element_order 1 and 2: the first load factor (per kelvin of rise) against
lambda_ref = 170.276 (Euler pi^2 E I / L^2 with Engesser's shear correction), its error, lambda2 / lambda1 - 1 and the
seconds. The registered gate is element_order 2 at 2.5 mm (b/4): |error| <= 1 % (70,035 unknowns, about 90 s on one
thread). Run from the repository root: python studies/buckling3d_thermal.py
"""
import json
import sys
import time

sys.path[:0] = ["tests/simcase", "tests", "tests/_support", "tests/galerkin"]

import test_mechanics_buckling3d_thermal as bt  # noqa: E402
from simcase import Document, run  # noqa: E402

for size in (5.0, 10 / 3, 2.5):
    for order in (1, 2):
        t0 = time.perf_counter()
        result = run(Document.from_dict(bt.column(20, size, order)), verbose=False)
        factor = [float(f) for f in result.load_factor]
        print(json.dumps({"element_size_mm": round(size, 4), "element_order": order,
                          "unknowns": 3 * len(result.node_coordinates), "load_factor": factor,
                          "error": factor[0] / bt.REFERENCE[20] - 1, "split": factor[1] / factor[0] - 1,
                          "seconds": round(time.perf_counter() - t0, 1)}), flush=True)
