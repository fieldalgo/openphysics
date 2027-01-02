# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory this process can still take, for a solve that would otherwise be ended by the system without an error.

``available_bytes()`` is the smaller of the machine's available memory and what is left under the memory limits of the
control groups the process is in (a container's limit; version 2 or 1), whose reclaimable file cache counts as free.
Windows gives its own number; on macOS it is the free and the inactive pages, which the system takes back before it
compresses or swaps anything. None where it cannot be read: a caller then decides nothing from it.
"""
from __future__ import annotations

import sys
from pathlib import Path


def available_bytes(platform: str | None = None, root: str | Path = "/") -> int | None:
    """Bytes, or None if unknown. ``platform`` and ``root`` (where /proc and /sys are read) are for tests."""
    platform = sys.platform if platform is None else platform
    if platform.startswith("linux"):
        root = Path(root)
        known = [v for v in (_machine(root), *_groups(root)) if v is not None]
        return min(known) if known else None
    if platform == "win32":
        status = _windows()
        return None if status is None else int(status.available)
    return _macos() if platform == "darwin" else None


def physical_bytes() -> int | None:
    """The machine's memory in bytes, used or not; None if unknown."""
    import os
    if sys.platform == "win32":
        status = _windows()
        return None if status is None else int(status.total)
    try:
        return int(os.sysconf("SC_PAGE_SIZE")) * int(os.sysconf("SC_PHYS_PAGES"))
    except (AttributeError, ValueError, OSError):
        return None


def resident_bytes() -> tuple[int | None, int | None]:
    """``(now, peak)`` of this process's resident memory; None for what cannot be read. The peak on Linux is the process's
    own (``VmHWM``): ``ru_maxrss`` there can carry over what its parent had."""
    if sys.platform.startswith("linux"):
        found = dict(line.split(":", 1) for line in (_read(Path("/proc/self/status")) or "").splitlines() if ":" in line)
        now, peak = (int(found[key].split()[0]) * 1024 if key in found else None for key in ("VmRSS", "VmHWM"))
        return now, peak
    if sys.platform == "darwin":
        return _macos_resident()
    return _windows_resident() if sys.platform == "win32" else (None, None)


def _read(path: Path) -> str | None:
    try:
        return path.read_text(encoding="ascii", errors="replace")
    except OSError:
        return None


def _integer(path: Path) -> int | None:
    text = _read(path)
    return int(text) if text is not None and text.strip().isdigit() else None


def _machine(root: Path) -> int | None:
    for line in (_read(root / "proc/meminfo") or "").splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) * 1024
    return None


def _groups(root: Path):
    """What each memory-limited control group of the process leaves, from its own up to the root of the hierarchy."""
    for line in (_read(root / "proc/self/cgroup") or "").splitlines():
        _, controllers, path = line.split(":", 2)
        if controllers == "":
            top, files = root / "sys/fs/cgroup", ("memory.max", "memory.current", "inactive_file")
        elif "memory" in controllers.split(","):
            top = root / "sys/fs/cgroup/memory"
            files = ("memory.limit_in_bytes", "memory.usage_in_bytes", "total_inactive_file")
        else:
            continue
        parts = [part for part in path.split("/") if part not in ("", "..")]
        for depth in range(len(parts), -1, -1):
            yield _left(top.joinpath(*parts[:depth]), *files)


def _left(group: Path, limit_file: str, usage_file: str, cache_key: str) -> int | None:
    limit, usage = _integer(group / limit_file), _integer(group / usage_file)      # "max" (no limit) is no integer
    if limit is None or usage is None:
        return None
    cache = 0
    for line in (_read(group / "memory.stat") or "").splitlines():
        if line.startswith(cache_key + " "):
            cache = int(line.split()[1])
    return max(0, limit - max(0, usage - cache))


def _macos() -> int | None:
    """What ``host_statistics64`` counts as free (the speculative pages among them) and as inactive."""
    import ctypes
    import os
    counts = (ctypes.c_uint32 * 64)()                  # vm_statistics64: free, active, inactive and wired pages come first
    size = ctypes.c_uint32(len(counts))
    try:
        libc = ctypes.CDLL(None)
        libc.mach_host_self.restype = ctypes.c_uint32
        libc.host_statistics64.argtypes = [ctypes.c_uint32, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]
        if libc.host_statistics64(libc.mach_host_self(), 4, counts, ctypes.byref(size)) != 0:      # 4: HOST_VM_INFO64
            return None
        return (counts[0] + counts[2]) * int(os.sysconf("SC_PAGE_SIZE"))
    except (AttributeError, OSError, TypeError, ValueError):
        return None


def _macos_resident() -> tuple[int | None, int | None]:
    import ctypes

    class Basic(ctypes.Structure):
        _fields_ = [(name, ctypes.c_uint64) for name in ("virtual", "resident", "largest")] + [("times", ctypes.c_int32 * 6)]
    found = Basic()
    size = ctypes.c_uint32(ctypes.sizeof(found) // 4)
    try:
        libc = ctypes.CDLL(None)
        task = ctypes.c_uint32.in_dll(libc, "mach_task_self_")
        libc.task_info.argtypes = [ctypes.c_uint32, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]
        if libc.task_info(task, 20, ctypes.byref(found), ctypes.byref(size)) != 0:                # 20: MACH_TASK_BASIC_INFO
            return None, None
    except (AttributeError, OSError, TypeError, ValueError):
        return None, None
    return int(found.resident), int(found.largest)


def _windows_resident() -> tuple[int | None, int | None]:
    import ctypes

    class Counters(ctypes.Structure):
        _fields_ = [("size", ctypes.c_uint32), ("faults", ctypes.c_uint32)] + [
            (name, ctypes.c_size_t) for name in ("largest", "resident", "peak_paged", "paged", "peak_nonpaged", "nonpaged",
                                                 "pagefile", "peak_pagefile")]
    found = Counters(size=ctypes.sizeof(Counters))
    kernel = ctypes.WinDLL("kernel32")
    kernel.GetCurrentProcess.restype = ctypes.c_void_p                     # a handle has 64 bits
    kernel.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint32]
    if not kernel.K32GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(found), found.size):
        return None, None
    return int(found.resident), int(found.largest)


def _windows():
    """``GlobalMemoryStatusEx``, or None."""
    import ctypes

    class Status(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (name, ctypes.c_ulonglong) for name in ("total", "available", "page_total", "page_available",
                                                    "virtual_total", "virtual_available", "extended")]
    status = Status(length=ctypes.sizeof(Status))
    ok = ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))
    return status if ok else None
