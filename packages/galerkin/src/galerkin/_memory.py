# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory available to this process, in bytes. Internal module: not part of galerkin's public API."""
import sys

#: cgroup limits at or above this are "no limit" (cgroup v1 writes a huge number for it)
NO_LIMIT = 2 ** 60


def read_text(path):
    """The stripped text of a file, or None if it cannot be read (the memory probes read through this)."""
    try:
        with open(path, encoding="ascii") as f:
            return f.read().strip()
    except (OSError, UnicodeDecodeError):
        return None


def cgroup_dirs():
    """The cgroup directories whose memory limits bind this process, innermost first, from /proc/self/cgroup:
    (v2 dirs, v1 memory dirs). Each list runs from the process's own group up to the mount's root; a nested group
    (a systemd slice, a batch job, a container) is limited by every ancestor. The roots alone without the file."""
    v2, v1 = [], []
    own = read_text("/proc/self/cgroup")
    for line in (own.splitlines() if own else []):
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        hierarchy, controllers, path = parts
        if hierarchy == "0" and controllers == "":
            root, out = "/sys/fs/cgroup", v2
        elif "memory" in controllers.split(","):
            root, out = "/sys/fs/cgroup/memory", v1
        else:
            continue
        rel = path.strip("/")
        steps = rel.split("/") if rel else []
        for k in range(len(steps), -1, -1):
            out.append("/".join([root] + steps[:k]))
    return (v2 or ["/sys/fs/cgroup"]), (v1 or ["/sys/fs/cgroup/memory"])


def system_memory():
    """What Windows calls available, and macOS's free and inactive pages, which it takes back before it compresses or
    swaps anything; None where the system does not say."""
    import ctypes
    import os
    try:
        if sys.platform == "win32":
            status = (ctypes.c_uint64 * 8)()                   # length and load in the first, then total and available
            ctypes.cast(status, ctypes.POINTER(ctypes.c_uint32))[0] = ctypes.sizeof(status)
            return int(status[2]) if ctypes.WinDLL("kernel32").GlobalMemoryStatusEx(status) else None
        counts = (ctypes.c_uint32 * 64)()                      # vm_statistics64: free, active, inactive, wired, ...
        size = ctypes.c_uint32(len(counts))
        libc = ctypes.CDLL(None)
        libc.mach_host_self.restype = ctypes.c_uint32
        libc.host_statistics64.argtypes = [ctypes.c_uint32, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]
        if libc.host_statistics64(libc.mach_host_self(), 4, counts, ctypes.byref(size)) != 0:      # 4: HOST_VM_INFO64
            return None
        return (counts[0] + counts[2]) * int(os.sysconf("SC_PAGE_SIZE"))
    except (AttributeError, OSError, ValueError):
        return None


def available_memory():
    """Bytes available to this process: the smallest of Linux MemAvailable and the room left under every cgroup v2
    (memory.max - memory.current) or v1 (memory.limit_in_bytes - memory.usage_in_bytes) limit of the process's group
    and its ancestors (/proc/self/cgroup); on Windows and macOS what the system has left. None if none of them can be read."""
    if sys.platform in ("win32", "darwin"):
        return system_memory()
    found = []
    meminfo = read_text("/proc/meminfo")
    if meminfo:
        for line in meminfo.splitlines():
            if line.startswith("MemAvailable:"):
                try:
                    found.append(int(line.split()[1]) * 1024)
                except (IndexError, ValueError):
                    pass
    v2, v1 = cgroup_dirs()
    pairs = ([(f"{d}/memory.max", f"{d}/memory.current") for d in v2]
             + [(f"{d}/memory.limit_in_bytes", f"{d}/memory.usage_in_bytes") for d in v1])
    for limit_path, usage_path in pairs:
        limit, usage = read_text(limit_path), read_text(usage_path)
        if limit is None or usage is None or limit == "max":
            continue
        try:
            limit_bytes, used = int(limit), int(usage)
        except ValueError:
            continue
        if limit_bytes < NO_LIMIT:
            found.append(max(limit_bytes - used, 0))
    return min(found) if found else None
