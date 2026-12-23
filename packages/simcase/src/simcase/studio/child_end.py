# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""End a run's child process that another thread also waits for."""
from __future__ import annotations

from multiprocessing import connection


def stop(process, patience: float = 2.0) -> bool:
    """Terminate ``process``, then kill it, each with ``patience`` seconds to end; whether it has ended.

    The question goes to ``process.sentinel``, not only to ``process.is_alive()``. The thread that receives a
    run's messages joins the same process, and of two threads that collect one child at once the later finds none
    left: until the other has written the exit code down, ``is_alive()`` answers True for a process that is gone.
    """
    def ended(seconds: float) -> bool:
        return bool(connection.wait([process.sentinel], seconds)) or not process.is_alive()

    if ended(0):
        return True
    process.terminate()
    if ended(patience):
        return True
    process.kill()
    return ended(patience)
