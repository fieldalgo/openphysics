# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Peak memory, an address-space limit and spawned children, on every OS the tests run on.

The standard ``resource`` module exists on POSIX only. A test that imported it on Windows
failed there with ``ModuleNotFoundError``; where the import sat in a spawned child, outside
the child's ``try``, the child died without a reply and the parent waited for its two-hour
``poll``, because it still held the child's end of the pipe open.

- ``peak_rss_bytes``: the process's peak resident memory in bytes. On Linux it is ``VmHWM`` of
  ``/proc/self/status``: ``ru_maxrss`` of a started child begins at its parent's peak, so a child
  of a pytest process that once held 9 GB reported 9 GB. macOS reports ``ru_maxrss`` in bytes; on
  Windows it is the peak working set (``GetProcessMemoryInfo``).
- ``limit_address_space``: ``RLIMIT_AS`` where ``resource`` exists; elsewhere it raises
  ``OSError``, so a run that asked for a limit is reported as not run rather than run without it.
- ``child_env``: ``os.environ`` with this module's folder first on ``PYTHONPATH``, for a
  ``python -c`` child that imports it.
- ``spawn_call``: ``target(*args, conn)`` in a spawned child; returns its reply, or
  ``("error", ...)`` with the exit code as soon as the child exits without one.
"""

import multiprocessing as mp
import os
import sys

__all__ = ["child_env", "limit_address_space", "peak_rss_bytes", "spawn_call"]


def peak_rss_bytes() -> int:
    """This process's peak resident memory, in bytes."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):  # PROCESS_MEMORY_COUNTERS
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                        ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                        ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        kernel32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        kernel32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
        counters = Counters()
        counters.cb = ctypes.sizeof(Counters)
        if not kernel32.K32GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        return int(counters.PeakWorkingSetSize)
    if sys.platform.startswith("linux"):
        with open("/proc/self/status", encoding="ascii", errors="replace") as status:
            for line in status:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) * 1024
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak) if sys.platform == "darwin" else int(peak) * 1024


def limit_address_space(limit_bytes: int) -> None:
    """Limit this process's address space to ``limit_bytes``; ``OSError`` where that is not available."""
    try:
        import resource
    except ImportError:
        raise OSError(f"no address-space limit on {sys.platform}: the resource module is POSIX only") from None
    resource.setrlimit(resource.RLIMIT_AS, (limit_bytes, limit_bytes))


def child_env() -> dict:
    """``os.environ`` with the folder holding this module first on ``PYTHONPATH``."""
    env = dict(os.environ)
    here = os.path.dirname(os.path.abspath(__file__))
    env["PYTHONPATH"] = os.pathsep.join([here] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    return env


def spawn_call(target, args=(), timeout=7200.0):
    """Run ``target(*args, conn)`` in a spawned child and return ``(reply, exitcode)``.

    ``target`` sends one reply on ``conn``. The parent closes its copy of the child's end, so
    a child that exits without replying ends the wait at once: the reply is then
    ``("error", "the child exited with code N without a reply")``. A child that is silent for
    ``timeout`` seconds is killed and reported the same way.
    """
    ctx = mp.get_context("spawn")
    parent, child = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=target, args=(*args, child))
    proc.start()
    child.close()
    reply, timed_out = None, False
    try:
        if parent.poll(timeout):
            reply = parent.recv()
        else:
            timed_out = True
            proc.kill()
    except EOFError:
        pass
    finally:
        parent.close()
    proc.join()
    if timed_out:
        reply = ("error", f"no reply in {timeout} s; the child was killed")
    elif reply is None:
        reply = ("error", f"the child exited with code {proc.exitcode} without a reply")
    return reply, proc.exitcode
