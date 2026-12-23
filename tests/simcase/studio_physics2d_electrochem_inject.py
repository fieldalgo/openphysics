# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The electrochemistry adapter with an engine stop injected at the solve, for the page's refusal tests: a stop that
no document reaches is injected where the kind's own tests inject it, in the run's child process only (``solve``
patches the engine there; the parent imports this module without changing anything).

``OPENPHYSICS_TEST_EC_STOP`` names the stop:
- ``rounding``: the engine's rounding stop (``reason = "rounding"``), as test_electrochemistry_start_review injects it;
- ``both-starts``: Newton limited to one iteration, so the first step stops from both starts, as
  test_electrochemistry_transient_start's T3 limits it."""
from __future__ import annotations

import os

from simcase.studio.physics2d_electrochem import *  # noqa: F401,F403 - the adapter as it is, but for the solve
from simcase.studio import physics2d_electrochem as _A
from simcase.studio.physics2d_electrochem import ID, TITLE, TYPES, MAX_TRIANGLES  # noqa: F401

STOP = "OPENPHYSICS_TEST_EC_STOP"


def solve(document, meshed):
    import galerkin.electrochemistry as ec
    stop = os.environ.get(STOP)
    if stop == "rounding":
        def stopped(*args, **kwargs):
            exc = ec.ElectrochemistryConvergenceError("the rounding floor of 'electrode''s current rows is 1.5e+10 "
                                                      "times their own scale (above 1e10)", ())
            exc.reason = "rounding"
            raise exc
        ec.solve_tertiary_current_distribution = stopped
    elif stop == "both-starts":
        ec.NEWTON_MAX_ITERATIONS = 1
    return _A.solve(document, meshed)
