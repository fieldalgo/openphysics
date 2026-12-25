# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only adapter of Studio's 2D physics page that reports progress: the scalar test adapter
(``physics2d_scalar_adapter``) whose solve takes ``steps`` steps of ``sleep`` seconds each to an end time ``end``
and calls ``progress(t, accepted, rejected)`` after each (every third step is also counted rejected)."""
from __future__ import annotations

import time

from physics2d_scalar_adapter import (MAX_TRIANGLES, TITLE, Doc, check_extra, mesh, read, record,  # noqa: F401
                                      triangles)
from physics2d_scalar_adapter import solve as scalar_solve

ID = "progress-test"
TYPES = ("test.progress2d",)
PROGRESS = True


def end_time(document):
    return float(document.entry.get("end", 1.0))


def solve(document, meshed, progress=None):
    steps, end = int(document.entry.get("steps", 4)), end_time(document)
    for k in range(1, steps + 1):
        time.sleep(float(document.entry.get("sleep", 0)))
        if progress is not None:
            progress(end * k / steps, k, k // 3)
    return scalar_solve(Doc({**document.entry, "sleep": 0}), meshed)
