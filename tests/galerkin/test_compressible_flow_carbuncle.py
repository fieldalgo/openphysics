# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow on Quirk's odd-even test (gate K1 registered 2026-12-22, with amendment 1;
docs/packages/galerkin/compressible_flow.md).

K1 (max |v| / shock speed <= 1e-3 with the remedy) is registered and not met (docs/validation/registered-not-met.md):
on structured (split-square) triangles the moving Mach-6 shock itself drives a transverse velocity near the walls,
0.24 of the shock speed with the hybrid flux and 0.078 with pure HLLC, whatever the centreline perturbation. The
run is kept as registered and its value recorded; nothing here asserts the unmet bound. Asserted (post hoc, a
regression guard, not a registered criterion): the 1e-6 perturbation of the centreline does not grow, with or
without the remedy (the paired difference of v stays below 1e-5 of the shock speed; 3e-7 when written). The
suite runs a shorter channel (nx = 100 instead of 200); the registered run is a study run, its numbers on the page.
"""
import numpy as np
import pytest

import compressible_cases as cc


@pytest.mark.slow
def test_k1_quirk_odd_even(record_property):
    # the remedy and pure HLLC in one test (each below 30 s alone; the slow list)
    for remedy, tag in ((True, "remedy"), (False, "pure_hllc")):
        perturbed, speed = cc.quirk(nx=100, carbuncle_remedy=remedy)
        plain, _ = cc.quirk(nx=100, carbuncle_remedy=remedy, perturbation=0.0)
        ratio = float(np.abs(perturbed.velocity[-1][:, 1]).max() / speed)
        growth = float(np.abs(perturbed.velocity[-1][:, 1] - plain.velocity[-1][:, 1]).max() / speed)
        record_property(f"{tag}:max_abs_v_over_shock_speed", ratio)
        record_property(f"{tag}:perturbation_response", growth)
        record_property(f"{tag}:steps", perturbed.step_count)
        assert np.all(np.isfinite(perturbed.velocity[-1]))
        assert growth <= 1e-5
    record_property("registered_bound", 1e-3)


def _paired_difference(mesh_kind, nx, travel, **options):
    perturbed, speed = cc.quirk(nx=nx, travel=travel, mesh_kind=mesh_kind, **options)
    plain, _ = cc.quirk(nx=nx, travel=travel, mesh_kind=mesh_kind, perturbation=0.0, **options)
    return float(np.abs(perturbed.velocity[-1][:, 1] - plain.velocity[-1][:, 1]).max() / speed)


@pytest.mark.slow
def test_k1_prime_alternating_mesh_growth_and_the_remedy(record_property):
    # K1' (second registration): on alternating diagonals the +-1e-6 h perturbation grows under pure HLLC and the
    # remedy stops it. Registered on nx = 400 (study run, numbers on the page); here a shorter channel, a regression
    # guard of the same two clauses.
    pure = _paired_difference("A", 120, 0.85, carbuncle_remedy=False)
    remedy = _paired_difference("A", 120, 0.85, carbuncle_remedy=True)
    record_property("pure_hllc", pure)
    record_property("remedy", remedy)
    assert pure >= 1e-3
    assert remedy <= 1e-5

