# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cancelling a 2D physics or frame run: the reply says whether the run's process has ended, also while the thread that
receives the run's messages collects the same process."""
from __future__ import annotations

import multiprocessing

import pytest

from simcase.studio.child_end import stop
from simcase.studio.frame_runs import FrameRuns
from simcase.studio.frame_runs import Run as FrameRun
from simcase.studio.physics2d_runs import Physics2DRuns
from simcase.studio.physics2d_runs import Run as Physics2DRun


class Collected:
    """A process that ends at ``ends_at`` and whose exit code another thread has collected but not yet written down:
    ``is_alive()`` still answers True."""

    def __init__(self, ends_at):
        self.sentinel, self.held = multiprocessing.Pipe(duplex=False)
        self.ends_at, self.asked = ends_at, []

    def is_alive(self):
        return True

    def end(self, how):
        self.asked.append(how)
        if how == self.ends_at:
            self.held.close()               # the sentinel becomes ready

    def terminate(self):
        self.end("terminate")

    def kill(self):
        self.end("kill")


@pytest.mark.parametrize("ends_at, asked", [("terminate", ["terminate"]), ("kill", ["terminate", "kill"])])
def test_a_process_another_thread_collected_has_ended(ends_at, asked):
    process = Collected(ends_at)
    assert stop(process, patience=0.2) is True and process.asked == asked
    assert stop(process, patience=0.2) is True and process.asked == asked       # ended: asked nothing more


def test_a_process_that_does_not_end_is_alive():
    process = Collected("never")
    assert stop(process, patience=0.05) is False and process.asked == ["terminate", "kill"]
    process.held.close()


@pytest.mark.parametrize("runs, run", [(Physics2DRuns(), Physics2DRun("r", "a", {})), (FrameRuns(), FrameRun("r", {}))],
                         ids=["physics2d", "frame"])
def test_the_cancel_reply_says_the_process_has_ended(runs, run):
    run.process = Collected("terminate")
    runs.runs["r"] = run
    assert runs.cancel("r") == {"run": "r", "status": "cancelled", "alive": False}
    assert runs.cancel("r") == {"run": "r", "status": "cancelled"}
