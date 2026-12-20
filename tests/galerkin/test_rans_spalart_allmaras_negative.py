# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans, the negative branch of SA-neg (check V1b registered 2026-12-20, amendment 1).

V1b: a manufactured solution whose nt changes sign along a curve inside the unit square (nu = 0.01, P2 meshes
n = 8, 16, 32): the L2 errors fall and the observed orders over the last pair are u, v, nt >= 1.8 and p >= 1.5.
"""
import numpy as np

import rans_cases as rc
from rans_cases import orders


def test_v1b_orders_across_the_sign_change(record_property):
    exact = rc.manufactured("b")
    x, y = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 1, 41))
    assert exact["nt"](x, y).min() < 0 < exact["nt"](x, y).max()
    errors, order = orders("b")
    record_property("errors", errors)
    record_property("orders", order)
    for key in ("u", "v", "nt", "p"):
        assert errors[0][key] > errors[1][key] > errors[2][key], (key, errors)
    assert order["u"] >= 1.8 and order["v"] >= 1.8 and order["nt"] >= 1.8, order
    assert order["p"] >= 1.5, order
