# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory this process can still take, for a solve that would otherwise be ended by the system without an error.

``available_bytes()`` is the smaller of the machine's available memory and what is left under the memory limits of the
control groups the process is in (a container's limit; version 2 or 1), whose reclaimable file cache counts as free.
None where it cannot be read, as on macOS: a caller then decides nothing from it.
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
    return _windows() if platform == "win32" else None


def resident_bytes() -> tuple[int | None, int | None]:
    """``(now, peak)`` of this process's resident memory; None for what cannot be read. The peak on Linux is the process's
    own (``VmHWM``): ``ru_maxrss`` there can carry over what its parent had."""
    if sys.platform.startswith("linux"):
        found = dict(line.split(":", 1) for line in (_read(Path("/proc/self/status")) or "").splitlines() if ":" in line)
        now, peak = (int(found[key].split()[0]) * 1024 if key in found else None for key in ("VmRSS", "VmHWM"))
        return now, peak
    if sys.platform == "darwin":
        import resource
        return None, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return None, None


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


def _windows() -> int | None:
    import ctypes

    class Status(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (name, ctypes.c_ulonglong) for name in ("total", "available", "page_total", "page_available",
                                                    "virtual_total", "virtual_available", "extended")]
    status = Status(length=ctypes.sizeof(Status))
    ok = ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))
    return int(status.available) if ok else None
