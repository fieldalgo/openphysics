# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._flow_residual.normalized on its own (S3 of the flow residual-scale registration): every part counts,
each against its own scale. The solver tests did not catch an injection that left continuity out of the stop (every
linear solve leaves continuity at rounding level there), so this unit test holds that clause."""
import numpy as np

from galerkin import _flow_residual


def test_a_state_with_exact_momentum_and_a_wrong_divergence_is_not_accepted():
    momentum, continuity = np.zeros(5), np.array([0.0, 2e-3, 0.0])
    value = _flow_residual.normalized([momentum, continuity], [np.ones(5), np.full(3, 1.0)])
    assert value == 2e-3 and value > 1e-10


def test_each_part_is_measured_against_its_own_scale():
    parts = [np.array([1e-12]), np.array([1e-3]), np.array([0.0])]
    scales = [np.array([1.0]), np.array([1e3]), np.array([5.0])]
    assert _flow_residual.normalized(parts, scales) == 1e-6        # one common bound (1e3) would give 1e-6 too ...
    parts = [np.array([1e-9]), np.array([1e-3])]
    scales = [np.array([1e-6]), np.array([1e6])]
    assert _flow_residual.normalized(parts, scales) == 1e-3        # ... but here 1e-9 (the momentum hidden)


def test_an_empty_part_counts_zero_and_a_zero_scale_does_not_divide_by_zero():
    assert _flow_residual.normalized([np.array([]), np.array([0.0])], [np.array([]), np.array([0.0])]) == 0.0
    assert _flow_residual.normalized([np.array([1e-300])], [np.array([0.0])]) > 0.0
