# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory available to this process on Linux, in bytes. Internal module: not part of galerkin's public API."""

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


def available_memory():
    """Bytes available to this process: the smallest of Linux MemAvailable and the room left under every cgroup v2
    (memory.max - memory.current) or v1 (memory.limit_in_bytes - memory.usage_in_bytes) limit of the process's group
    and its ancestors (/proc/self/cgroup); None if none of them can be read."""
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
