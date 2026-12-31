# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cancelling a run of Studio (2D physics, frame, fit, 3D model, 3D mesh): the reply says whether the run's process has ended, also while the thread that
receives the run's messages collects the same process."""
from __future__ import annotations

import multiprocessing

import pytest

from simcase.studio.child_end import stop
from simcase.studio.fit_runs import FitRuns
from simcase.studio.fit_runs import Run as FitRun
from simcase.studio.frame_runs import FrameRuns
from simcase.studio.frame_runs import Run as FrameRun
from simcase.studio.heat3d_runs import Heat3DRuns
from simcase.studio.heat3d_runs import Run as Heat3DRun
from simcase.studio.mesh3d_jobs import Job, Mesh3DJobs
from simcase.studio.physics2d_runs import Physics2DRuns
from simcase.studio.physics2d_runs import Run as Physics2DRun


class Collected:
    """A process that ends at ``ends_at`` and whose exit code another thread has collected but not yet written down:
    ``is_alive()`` still answers True."""

    def __init__(self, ends_at):
        self.sentinel, self.held = multiprocessing.Pipe(duplex=False)
        self.ends_at, self.asked, self.pid = ends_at, [], 1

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

    def join(self, timeout=None):
        """Returns at once: the exit code is the other thread's."""


@pytest.mark.parametrize("ends_at, asked", [("terminate", ["terminate"]), ("kill", ["terminate", "kill"])])
def test_a_process_another_thread_collected_has_ended(ends_at, asked):
    process = Collected(ends_at)
    assert stop(process, patience=0.2) is True and process.asked == asked
    assert stop(process, patience=0.2) is True and process.asked == asked       # ended: asked nothing more


def test_a_process_that_does_not_end_is_alive():
    process = Collected("never")
    assert stop(process, patience=0.05) is False and process.asked == ["terminate", "kill"]
    process.held.close()


@pytest.mark.parametrize("runs, run", [(Physics2DRuns(), Physics2DRun("r", "a", {})), (FrameRuns(), FrameRun("r", {})),
                                       (FitRuns(), FitRun("r", {}, {}, "", ""))],
                         ids=["physics2d", "frame", "fit"])
def test_the_cancel_reply_says_the_process_has_ended(runs, run):
    run.process = Collected("terminate")
    runs.runs["r"] = run
    assert runs.cancel("r") == {"run": "r", "status": "cancelled", "alive": False}
    assert runs.cancel("r") == {"run": "r", "status": "cancelled"}


def test_the_cancel_replies_of_a_3d_run_and_a_3d_mesh_say_the_process_has_ended():
    meshes = Mesh3DJobs()
    solves = Heat3DRuns(meshes)
    solves.runs["h3d-0123456789ab"] = Heat3DRun("h3d-0123456789ab", "key", "c", {}, 1.0, step="solve", solve_process=Collected("terminate"))
    reply = solves.cancel("h3d-0123456789ab")
    assert reply["cancelled"] is True and reply["solve"] == {"exited": True}
    meshes.jobs["m"] = Job("m", "key", "c", 1.0, {}, process=Collected("kill"))
    reply = meshes.cancel_job("m")
    assert reply["cancelled"] is True and reply["exited"] is True


def test_is_alive_is_right_after_stop_once_the_other_thread_has_written_the_exit_code_down():
    class Written(Collected):
        """The exit code is written down at the third question after the end."""
        questions = 0

        def is_alive(self):
            self.questions += self.held.closed
            return self.questions < 3

    process = Written("terminate")
    assert stop(process, patience=0.2) is True and not process.is_alive() and process.asked == ["terminate"]
