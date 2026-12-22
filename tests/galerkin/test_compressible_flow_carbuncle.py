# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Quirk's odd-even test (gate K1 registered 2026-12-22, with amendment 1;
docs/packages/galerkin/compressible_flow.md).

K1 (max |v| / shock speed <= 1e-3 with the remedy) is registered and not met (docs/validation/registered-not-met.md):
on structured (split-square) triangles the moving Mach-6 shock itself drives a transverse velocity near the walls,
0.24 of the shock speed with the hybrid flux and 0.078 with pure HLLC, whatever the centreline perturbation. The
run is kept as registered and its value recorded; nothing here asserts the unmet bound. Asserted (post hoc, a
regression guard, not a registered criterion): the 1e-6 perturbation of the centreline does not grow, with or
without the remedy (the paired difference of v stays below 1e-5 of the shock speed; 3e-7 when written).
"""
import numpy as np
import pytest

import compressible_cases as cc


@pytest.mark.slow
@pytest.mark.parametrize("remedy", [True, False], ids=["remedy", "pure_hllc"])
def test_k1_quirk_odd_even(remedy, record_property):
    perturbed, speed = cc.quirk(carbuncle_remedy=remedy)
    plain, _ = cc.quirk(carbuncle_remedy=remedy, perturbation=0.0)
    ratio = float(np.abs(perturbed.velocity[-1][:, 1]).max() / speed)
    growth = float(np.abs(perturbed.velocity[-1][:, 1] - plain.velocity[-1][:, 1]).max() / speed)
    record_property("max_abs_v_over_shock_speed", ratio)
    record_property("registered_bound", 1e-3)
    record_property("perturbation_response", growth)
    record_property("steps", perturbed.step_count)
    assert np.all(np.isfinite(perturbed.velocity[-1]))
    assert growth <= 1e-5
