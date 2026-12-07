# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered curved P2 cross-check gates that miss, asserted as registered (kept out of the gate batch).

- The same-vertex-order premise of X-1: galerkin's effective element order (galerkin.Mesh turns triangles
  counter-clockwise) has the stored H-ord. It does not, at any level: the registered polar rule lists the
  triangles clockwise, and the stored records follow the rule.
- X-1 and X-2 on the coarsest curved spherical capacitor (C-2, n = 2): measured 1.38e-10 and 2.3e-9 V
  against 1e-10 and 1e-10 V.
Do not change the numbers here; the passing gates are in test_crosscheck_skfem_electrostatics_p2_curved.py.
"""
import numpy as np
import pytest

from test_crosscheck_skfem_electrostatics_p2_curved import LEVELS, RECORDS, geometry, h_ord, mesh_of, solve


@pytest.mark.parametrize("case", sorted(RECORDS))
def test_the_engine_order_has_the_stored_h_ord(case):
    inputs = RECORDS[case]().inputs
    for kind in ("curved", "straight"):
        for n in LEVELS:
            X = geometry(mesh_of(case, n), kind == "curved")
            assert h_ord(X) == inputs["mesh_hashes"][kind][f"n{n:02d}"]["H_ord"], (kind, n)


def test_x1_x2_on_the_coarsest_curved_spherical_capacitor():
    ref = RECORDS["c2"]()
    c, _, potential = solve("c2", mesh_of("c2", 2), True)
    stored = np.asarray(ref.arrays["capacitance_over_eps0_curved"])[0]
    assert abs(c - stored)/stored <= 1e-10
    assert np.max(np.abs(potential - np.asarray(ref.arrays["vertex_potential_curved_n02"]))) <= 1e-10
