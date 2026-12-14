# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The measured cost of a Studio CAD run (cad_document_v12.md section 10): ``measured``
``{elapsed_s, phases, max_rss_mb}`` beside a record, outside what the record means.

``phases`` holds the seconds of each phase the run went through, in the order it went through them:
``mesh`` is everything before the first solve phase (the checks, the worker's replay, meshing, and the
solve child's own set-up of the mesh), then ``electric``, ``heat`` and ``structure`` as the solve child
enters them. ``max_rss_mb`` is the peak resident memory the solve child reports for itself, or None on
platforms other than Linux: the high-water mark of its own address space (``VmHWM`` of
``/proc/self/status``) at its end. ``getrusage(RUSAGE_SELF).ru_maxrss`` is not that: Linux carries the
old address space's high-water mark across ``exec`` into it, so a child started by a large server
reports the server's peak (a child doing nothing reported 325.8 MB under a parent holding 300 MB, and
9.1 MB as VmHWM); and the children's total the server could read (``RUSAGE_CHILDREN``) is a maximum over
every child it ever ran, not one run's.
"""
import sys
import time

PHASES = ("mesh", "electric", "heat", "structure")


def own_peak_mb():
    """This process's own peak resident memory in MB (``VmHWM``, kB, of ``/proc/self/status``), or None where
    there is no such file (platforms other than Linux)."""
    if not sys.platform.startswith("linux"):
        return None
    try:
        with open("/proc/self/status", encoding="ascii") as status:
            for line in status:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:
        return None
    return None


class Clock:
    """Seconds per phase from the moments phases begin; the first phase is ``mesh``."""

    def __init__(self, start=None):
        self.start = time.perf_counter() if start is None else start
        self.phase, self.since, self.phases = "mesh", self.start, {}

    def enter(self, phase):
        if phase == self.phase:
            return
        now = time.perf_counter()
        self.phases[self.phase] = self.phases.get(self.phase, 0.0) + (now - self.since)
        self.phase, self.since = phase, now

    def stop(self):
        """The seconds per phase, the running phase closed now."""
        self.enter(None)
        return {k: v for k, v in self.phases.items() if k is not None}


def child_measured(clock):
    """What a solve child reports beside its answer: its phases and its own peak memory."""
    return dict(phases=clock.stop(), max_rss_mb=own_peak_mb())


def measured(start, child_start, child, end=None):
    """``measured`` of a run that began at ``start`` (``time.perf_counter``) and started its solve child at
    ``child_start``: the time before the child counts as ``mesh``, the child's phases follow. ``child`` is
    ``child_measured``'s answer, or None when the child reported nothing."""
    end = time.perf_counter() if end is None else end
    child = child or dict(phases={}, max_rss_mb=None)
    phases = {"mesh": max(0.0, child_start - start)}
    for name, seconds in child["phases"].items():
        phases[name] = phases.get(name, 0.0) + seconds
    return dict(elapsed_s=_seconds(end - start), phases={k: _seconds(v) for k, v in phases.items()},
                max_rss_mb=None if child["max_rss_mb"] is None else round(float(child["max_rss_mb"]), 1))


def _seconds(x):
    return round(max(0.0, float(x)), 3)
