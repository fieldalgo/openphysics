# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: the size of a static stress that tells whether linear buckling still has a meaning."""
import numpy as np

#: the share of the integral of |stress|/E that lies above the level
SHARE = 0.1


def stress_level(ratio, volume):
    """The value of ``ratio`` = |stress|/E above which ``SHARE`` of its integral over the body lies; ``volume`` weighs the
    entries.

    The largest value of a mesh is no measure: beside a held line or point it grows without limit as the mesh is refined,
    and a real buckling load would then be refused. The share of such a spot shrinks with its size, so this level converges;
    and a large part that carries nothing does not dilute it, as it does a mean."""
    ratio, volume = np.asarray(ratio, dtype=float).ravel(), np.asarray(volume, dtype=float).ravel()
    order = np.argsort(-ratio, kind="stable")
    part = (ratio * volume)[order]
    above = np.cumsum(part)
    if not above[-1] > 0:
        return 0.0
    return float(np.interp(SHARE * above[-1], above - part / 2, ratio[order]))
