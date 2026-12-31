# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""End a run's child process that another thread also waits for."""
from __future__ import annotations

import time
from multiprocessing import connection

#: how long to wait for the other thread to write the exit code of an ended process down (s)
SETTLE = 0.5


def stop(process, patience: float = 2.0) -> bool:
    """Terminate ``process``, then kill it, each with ``patience`` seconds to end; whether it has ended.

    The question goes to ``process.sentinel``, not only to ``process.is_alive()``. The thread that receives a
    run's messages joins the same process, and of two threads that collect one child at once the later finds none
    left: until the other has written the exit code down, ``is_alive()`` answers True for a process that is gone.
    That moment is waited out, ``SETTLE`` seconds at most, so that ``is_alive()`` is right after this returns too.
    """
    def ended(seconds: float) -> bool:
        if not connection.wait([process.sentinel], seconds):
            return not process.is_alive()
        settled = time.monotonic() + SETTLE
        while process.is_alive() and time.monotonic() < settled:        # is_alive() also collects it if nobody has
            time.sleep(0.001)
        return True

    if not process.is_alive() or ended(0):
        return True
    process.terminate()
    if ended(patience):
        return True
    process.kill()
    return ended(patience)
