# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat-balance acceptance of the heat solves, with the rounding floor of the sum it checks (package-private).

A heat solve sums its nodal rates (load, reaction, boundary and storage rates) over a body and accepts the solution
when the imbalance is small against the throughput. The rates come from residuals computed in floating point, each
carrying a rounding of order eps times its node's scale (|K||u| + |rhs|, the scale the free-residual check already
uses), so the computed imbalance of even the exact discrete solution has a floor of order eps * sum(nodal scale).
That floor grows with the ratio of the conductance terms to the throughput (as (L/h)^2 along a long rod), and a
purely relative tolerance then refuses exact solutions. The accepted imbalance is therefore

    |sum rates| <= 1e-10 * sum |rates| + 4 * eps * sum(nodal scale).

The relative tolerance is unchanged; the second term bounds the rounding of the sum itself (the thermal-contact
balances already add 32 eps * sum(nodal scale), unchanged). Measured on a 3D rod (500 to 8000 cells), the exact
discrete solution's imbalance is 0.10 to 0.20 of eps * sum(nodal scale).
"""
import numpy as np

__all__ = ["BALANCE_TOLERANCE", "ROUNDING_FACTOR", "balance_accepted"]

BALANCE_TOLERANCE = 1e-10
ROUNDING_FACTOR = 4


def balance_accepted(imbalance, throughput, nodal_scale_sum) -> bool:
    """Whether |imbalance| <= 1e-10 * throughput + 4 eps * nodal_scale_sum (False for a non-finite input).

    ``throughput`` is the sum of the absolute rates (floored at the smallest normal double, as the solves did);
    ``nodal_scale_sum`` the sum over the same nodes of each node's residual scale.
    """
    values = (float(imbalance), float(throughput), float(nodal_scale_sum))
    if not all(np.isfinite(v) for v in values):
        return False
    imbalance, throughput, nodal_scale_sum = values
    limit = (BALANCE_TOLERANCE * max(throughput, np.finfo(float).tiny)
             + ROUNDING_FACTOR * np.finfo(float).eps * nodal_scale_sum)
    return bool(abs(imbalance) <= limit)
