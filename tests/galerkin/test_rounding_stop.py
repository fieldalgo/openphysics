# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._rounding_floor.rounding_stop: the rounding floor accepts only a stalled iteration, never ends a falling
one. The phase-change solvers stop on it (their results are bit-identical to the rule they had)."""
from galerkin._rounding_floor import STOP_CONVERGED, STOP_ROUNDING, rounding_stop


def test_an_own_residual_at_the_tolerance_converges():
    assert rounding_stop([1e-3, 1e-13], 1e-12, floored=False) == STOP_CONVERGED


def test_a_falling_iteration_goes_on_even_when_the_floor_passes():
    assert rounding_stop([1e-6, 1e-8], 1e-12, floored=True) is None          # fell 100-fold


def test_a_stalled_iteration_stops_at_rounding_only_when_the_floor_passes():
    assert rounding_stop([1e-9, 0.8e-9], 1e-12, floored=True) == STOP_ROUNDING
    assert rounding_stop([1e-9, 0.8e-9], 1e-12, floored=False) is None


def test_the_last_iteration_stops_at_rounding_when_the_floor_passes():
    assert rounding_stop([1e-6, 1e-8], 1e-12, floored=True, last=True) == STOP_ROUNDING
    assert rounding_stop([1e-6, 1e-8], 1e-12, floored=False, last=True) is None
