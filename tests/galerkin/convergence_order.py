# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The observed order of convergence, read by the validation tests of this directory.

Not in ``conftest.py``: ``import conftest`` gives whichever test directory's ``conftest.py`` was loaded first,
and tests/meshine has one too."""
import numpy as np


def rate(errors, refinement=2.0):
    """Observed convergence order between successive refinements.

    refinement may be a scalar (uniform halving) or one ratio per step.
    """
    e = np.asarray(errors, dtype=float)
    r = np.broadcast_to(np.asarray(refinement, dtype=float), (len(e) - 1,))
    return np.log(e[:-1] / e[1:]) / np.log(r)


def assert_second_order(errors, refinement=2.0, floor=1.8, name="quantity"):
    r = rate(errors, refinement)
    assert r[-1] > floor, (
        f"{name}: convergence order {r[-1]:.2f} below {floor} "
        f"(errors {np.array2string(np.asarray(errors), precision=3)})")
    return r
