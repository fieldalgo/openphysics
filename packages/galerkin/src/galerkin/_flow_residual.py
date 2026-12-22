# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The normalized residual of a flow solver's nonlinear system, shared by galerkin.navier_stokes,
galerkin.navier_stokes3d, galerkin.transient_navier_stokes, galerkin.transient_navier_stokes3d and
galerkin.level_set.

Each part (momentum at the free velocity components, continuity, the pressure gauge) is divided by its own
scale, the largest magnitude of the terms that make it up, and the largest of these ratios is the residual.
One common bound over all parts would mix units (momentum in N/m or N, continuity in m^2/s or m^3/s): when the
viscosity is small next to the domain size, the continuity scale then hides the momentum residual and the
stop depends on the choice of units.
"""

import numpy as np


def normalized(parts, scales):
    """max over the parts of max |r| / max(max s, tiny); an empty part counts 0."""
    out = 0.0
    for residual, scale in zip(parts, scales):
        if len(residual):
            out = max(out, float(np.max(np.abs(residual))) / max(float(np.max(scale)), np.finfo(float).tiny))
    return out
