# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A traced path against the one of half the step, shared by particle_tracing and ray_tracing; it changes no path."""
from __future__ import annotations

import warnings

import numpy as np

#: change with half the step, as a fraction of the size of the path, that is reported. The methods are of
#: second order, so the error of the longer step is then about 4/3 of it
STEP_CHANGE = 0.02
#: a change below this fraction of the way the path covers is rounding, or too small to matter
LEAST_CHANGE = 1e-6


def again(function, given, **finer):
    """``function(**given)`` with ``finer`` in place of the step and without its warnings: the first run gave them."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(**{**given, "check_steps": False, **finer})


def report(change, covered, reach, other, what, scale, end, remedy):
    """Warn when a path moved by more than ``STEP_CHANGE``. change: (P,) m; covered: (P,) m, the largest
    distance from the start, against which a change can be nothing; reach: (P,) m, the length it is judged by, ``scale`` in
    words; other: (P,) a second change that counts by itself, as a fraction: that of ``end``."""
    part = np.divide(change, reach, out=np.zeros(len(change)), where=change > LEAST_CHANGE * covered)
    bad = np.flatnonzero(np.maximum(part, other) > STEP_CHANGE)
    if len(bad):
        worst = bad[int(np.argmax(np.maximum(part, other)[bad]))]
        warnings.warn(f"with steps half as long, {len(bad)} {what}(s) take another path: {what} {worst} moves by "
                      f"{change[worst]:.3g} m, {100*part[worst]:.2g} % {scale}, and its {end} changes by "
                      f"{100*other[worst]:.2g} % (limit {100*STEP_CHANGE:g} %). The steps are too long: {remedy}",
                      RuntimeWarning, stacklevel=4)
