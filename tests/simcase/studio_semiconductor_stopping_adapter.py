# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A stand-in for Studio's semiconductor adapter whose solve stops at bias point 2.

``test_r_a_sweep_that_stops_names_the_failed_and_the_last_converged_points`` puts it ahead of the real adapter in
``physics2d_runs.ADAPTERS``. Studio solves in a spawn child, which imports the adapter by name, so a monkeypatch in
the test process does not reach the engine there. This module's ``solve`` limits the engine to one Newton
iteration on the ramp to point 2 while it runs; everything else is the real adapter's.
"""
from simcase.studio.physics2d_semiconductor import (ID, MAX_TRIANGLES, TYPES, bound, digests, mesh,  # noqa: F401
                                                     read, record, triangles)
from simcase.studio import physics2d_semiconductor as _adapter


def solve(document, meshed):
    import galerkin._drift_diffusion as dd
    import galerkin.semiconductor as engine

    ramp, limit = engine._ramp, dd.NEWTON_ITERATIONS

    def one_iteration_to_point_two(problem, state, start, target, method, step, index, count, predictor):
        dd.NEWTON_ITERATIONS = 1 if index == 1 else limit
        return ramp(problem, state, start, target, method, step, index, count, predictor)

    engine._ramp = one_iteration_to_point_two
    try:
        return _adapter.solve(document, meshed)
    finally:
        engine._ramp, dd.NEWTON_ITERATIONS = ramp, limit
