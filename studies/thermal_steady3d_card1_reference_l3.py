# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio card 1: the scikit-fem P2 reference one level finer (R0).

``tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`` measures ``thermal.steady3d`` on card 1
against a scikit-fem P2 solution on a tensor grid at level L2 (139,725 dofs on the quarter domain)
and gates the reference itself by L1 against L2 (G0). This study halves every interval of L2 once
more (L3, 1,085,177 P2 dofs) and prints (L3 - L2) / L3 for the four quantities, with the registered
bound 1e-3. It needs several GiB and a few minutes, which is why it is a study and no test repeats
it.

Run recorded here (Linux x86-64, Python 3.12.3, scikit-fem 12.0.2, 2026-11-29; no mesher enters):
    L2: q1 896.678587, q2 881.736976, q3 651.033663, q4 868.433444 K
    L3: q1 897.266116, q2 882.328377, q3 651.381256, q4 868.995491 K
    R0: 6.5e-4, 6.7e-4, 5.3e-4, 6.5e-4, all <= 1e-3
L2 is below L3, so every gap the tests measure against L2 is smaller than against L3 by that amount.

Run from the repository root: ``python studies/thermal_steady3d_card1_reference_l3.py``
(scikit-fem is a test-only tool here; nothing shipped imports it). Reported, not gated.
"""
import sys

sys.path[:0] = ["tests/simcase", "tests/galerkin"]

import test_crosscheck_skfem_thermal_steady3d as x  # noqa: E402
from crosscheck import require_tool  # noqa: E402


def main():
    sk = require_tool("scikit-fem")
    reference, dofs, cells = x.skfem_reference(sk, 2)
    print(f"skfem L2: {dofs} P2 dofs, {cells} tetrahedra (quarter): "
          + ", ".join(f"{n} {v:.6f} K" for n, v in reference.items()))
    coarse = x.LINES_XY, x.LINES_Z
    x.LINES_XY, x.LINES_Z = tuple(x._refined(x.LINES_XY)), tuple(x._refined(x.LINES_Z))
    try:
        values, dofs, cells = x.skfem_reference(sk, 2)          # level 2 of the once-refined lines is L3
    finally:
        x.LINES_XY, x.LINES_Z = coarse
    r0 = {n: (values[n] - reference[n]) / values[n] for n in x.NAMES}
    print(f"skfem L3: {dofs} P2 dofs, {cells} tetrahedra (quarter): "
          + ", ".join(f"{n} {v:.6f} K" for n, v in values.items()))
    print("R0 (L3 - L2) / L3 (registered bound 1e-3):", {n: f"{v:.3e}" for n, v in r0.items()})


if __name__ == "__main__":
    main()
