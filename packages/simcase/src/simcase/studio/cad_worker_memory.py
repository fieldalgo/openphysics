# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory limit of the CAD worker (cad_document_v16.md section 30): half of the computer's memory, or what
``OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB`` sets.

The server reads the resident memory of the worker it started every ``POLL_S`` and ends the worker once it is past the
limit; the request is then refused with CAD_WORKER ``memory``. The worker itself knows nothing of the limit, so a reply
that comes is the reply it always was. Not an address-space limit: under one, an allocation that fails inside the kernel
can come back as a refusal of the person's part.

Where the computer's memory or the worker's cannot be read there is no limit, and nothing fails. The limit covers the
worker alone: not the mesher, not a solve (``cad_memory``), and not what the server needs to read a large reply.
"""
import ctypes
import math
import os
import sys
import threading

#: the environment variable that sets the limit: a positive whole number of MB, or ``OFF``
VARIABLE = "OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB"
#: the variable's value for no limit
OFF = "off"
#: the default limit's share of the computer's memory
SHARE = 0.5
#: s between two readings of the worker's memory
POLL_S = 0.02
_MB = 1 << 20


class OverMemory(Exception):
    """The worker was ended because its resident memory passed the limit."""

    def __init__(self, limit_mb, peak_mb):
        super().__init__(f"the CAD worker passed its memory limit of {limit_mb} MB ({peak_mb:.1f} MB)")
        self.limit_mb, self.peak_mb = limit_mb, peak_mb


def limit_mb():
    """The limit in whole MB, or None for no limit: ``VARIABLE`` when set (``ValueError`` for a value that is neither a
    positive whole number nor ``OFF``), else ``SHARE`` of ``memory_mb``."""
    text = (os.environ.get(VARIABLE) or "").strip()
    if not text:
        memory = memory_mb()
        return None if memory is None else max(1, int(SHARE * memory))
    if text.lower() == OFF:
        return None
    try:
        value = float(text)
    except ValueError:
        value = 0.0
    if not (value > 0 and value.is_integer()):
        raise ValueError(f"{VARIABLE} must be a positive whole number of MB, or {OFF}, got {text!r}")
    return int(value)


def memory_mb():
    """The memory this process can use, in MB: the computer's physical memory, or the limit of the container (cgroup) it
    runs in where that is smaller. None when the computer's cannot be read."""
    physical = _physical_mb()
    if physical is None:
        return None
    return min([physical, *_cgroup_limits_mb()])


def _physical_mb():
    try:
        if sys.platform == "win32":
            return _windows_physical_mb()
        from . import cad_limits
        return cad_limits.machine_mb()
    except (OSError, ValueError, AttributeError):
        return None


def _cgroup_limits_mb(root="/sys/fs/cgroup", own="/proc/self/cgroup"):
    """The memory limits in MB of the cgroups this process is in, up to the root: version 2's ``memory.max`` and version
    1's ``memory.limit_in_bytes``. A container without a cgroup namespace names paths that are not mounted in it; its
    own limit is then the one at the root."""
    if not sys.platform.startswith("linux"):
        return []
    try:
        with open(own, encoding="utf-8") as f:
            lines = f.read().splitlines()
    except (OSError, ValueError):
        return []
    limits = []
    for line in lines:
        _, _, rest = line.partition(":")
        controllers, _, path = rest.partition(":")
        if controllers == "":
            top, name = root, "memory.max"
        elif "memory" in controllers.split(","):
            top, name = os.path.join(root, "memory"), "memory.limit_in_bytes"
        else:
            continue
        parts = [p for p in path.split("/") if p and p != ".."]
        for n in range(len(parts), -1, -1):
            try:
                with open(os.path.join(top, *parts[:n], name), encoding="ascii") as f:
                    limits.append(int(f.read()) / _MB)
            except (OSError, ValueError):          # not there, or "max"
                pass
    return [mb for mb in limits if mb > 0]


def resident_mb(process):
    """The resident memory of ``process`` (a ``subprocess.Popen``) now, in MB, as ``cad_memory`` reads a solve child's:
    Linux VmRSS, macOS the physical footprint, Windows the working set. None when it cannot be read, as once it has
    ended."""
    try:
        if sys.platform.startswith("linux"):
            with open(f"/proc/{process.pid}/statm", encoding="ascii") as f:
                return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / _MB
        if sys.platform == "darwin":
            return _macos_footprint_mb(process.pid)
        if sys.platform == "win32":
            return _windows_working_set_mb(int(process._handle))
    except (OSError, ValueError, IndexError, AttributeError):
        pass
    return None


class Watch:
    """While it is entered, ends ``process`` once its resident memory is past ``limit_mb`` (None: does nothing).
    ``over`` is then the ``OverMemory`` to raise, else None."""

    def __init__(self, process, limit_mb):
        self.process, self.limit_mb, self.over = process, limit_mb, None
        self._ended = threading.Event()
        self._thread = None

    def __enter__(self):
        if self.limit_mb is not None:
            self._thread = threading.Thread(target=self._run, daemon=True, name="cad-worker-memory")
            self._thread.start()
        return self

    def __exit__(self, *exc):
        self._ended.set()
        if self._thread is not None:
            self._thread.join()

    def _run(self):
        while True:
            now = resident_mb(self.process)
            if now is None:
                return
            if now > self.limit_mb:
                self.over = OverMemory(self.limit_mb, now)
                self.process.kill()
                return
            if self._ended.wait(POLL_S):
                return


def refusal(error, listing=False):
    """The refusal of a request whose worker was ended at the limit (``OverMemory``): CAD_WORKER ``memory``, ``params``
    ``{reason, limit_mb, peak_mb}``, the peak rounded up to one decimal, so that it is never given as the limit itself.
    ``listing``: the request only reads a file's solids."""
    needed = f"The CAD worker needed more than the {error.limit_mb:,} MB memory limit"
    words = (f"{needed} to read this file and was stopped. The model is unchanged. Use a file with fewer or simpler solids."
             if listing else
             f"{needed} and was stopped. The model is unchanged. Use fewer instances or a simpler part.")
    return dict(ok=False, code="CAD_WORKER", refused=words,
                params=dict(reason="memory", limit_mb=error.limit_mb, peak_mb=math.ceil(error.peak_mb * 10) / 10))


# ---- macOS -------------------------------------------------------------------------------------------------

def _macos_footprint_mb(pid):
    """``ri_phys_footprint`` of ``proc_pid_rusage``: the memory macOS charges the process, compressed pages included."""
    u64 = ctypes.c_uint64

    class RusageInfoV0(ctypes.Structure):
        _fields_ = [("uuid", ctypes.c_uint8 * 16), ("user_time", u64), ("system_time", u64), ("pkg_idle_wkups", u64),
                    ("interrupt_wkups", u64), ("pageins", u64), ("wired_size", u64), ("resident_size", u64),
                    ("phys_footprint", u64), ("proc_start_abstime", u64), ("proc_exit_abstime", u64)]

    read = ctypes.CDLL(None, use_errno=True).proc_pid_rusage
    read.argtypes, read.restype = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p], ctypes.c_int
    info = RusageInfoV0()
    if read(pid, 0, ctypes.byref(info)) != 0:                # 0: RUSAGE_INFO_V0
        raise OSError(ctypes.get_errno(), "proc_pid_rusage failed")
    return info.phys_footprint / _MB


# ---- Windows -----------------------------------------------------------------------------------------------

def _windows_physical_mb():
    u64, u32 = ctypes.c_ulonglong, ctypes.c_ulong

    class MemoryStatus(ctypes.Structure):
        _fields_ = [("length", u32), ("load", u32), ("total_physical", u64), ("available_physical", u64),
                    ("total_page_file", u64), ("available_page_file", u64), ("total_virtual", u64),
                    ("available_virtual", u64), ("available_extended_virtual", u64)]

    status = MemoryStatus()
    status.length = ctypes.sizeof(status)
    if not ctypes.WinDLL("kernel32", use_last_error=True).GlobalMemoryStatusEx(ctypes.byref(status)):
        raise ctypes.WinError(ctypes.get_last_error())
    return status.total_physical / _MB


def _windows_working_set_mb(handle):
    size = ctypes.c_size_t

    class Counters(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("page_faults", ctypes.c_ulong), ("peak_working_set", size),
                    ("working_set", size), ("quota_peak_paged", size), ("quota_paged", size),
                    ("quota_peak_nonpaged", size), ("quota_nonpaged", size), ("pagefile", size), ("peak_pagefile", size)]

    read = ctypes.WinDLL("kernel32", use_last_error=True).K32GetProcessMemoryInfo
    read.argtypes, read.restype = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong], ctypes.c_int
    counters = Counters()
    counters.cb = ctypes.sizeof(counters)
    if not read(handle, ctypes.byref(counters), counters.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return counters.working_set / _MB
