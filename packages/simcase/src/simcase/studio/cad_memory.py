# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory limit of a CAD solve child (cad_document_v12.md section 8, v14 section 9): the study memory limit
enforced while the child runs, so that a solve whose sparse factorization outgrows it is refused with
CAD_RESULT_LIMIT ``memory`` and no record, instead of exhausting the machine.

One call on each side:

- the parent starts the child with ``popen(args, limit_mb, ...)``: the limit travels in ``CAP_ENV``; on Windows
  the child is also put in a Job Object (the backstop below) before any input is written to it;
- the child calls ``enter_child(on_exceed)`` before solving.

The limit bounds the child's resident memory, the quantity the calibrated memory model predicts. A watchdog
thread reads it every ``WATCHDOG_POLL_S`` (Linux VmRSS, macOS the physical footprint, Windows the working set)
and, past ``threshold_mb(limit)``, calls ``on_exceed(mechanism)`` (which writes the refusal) and ends the
process. Its margin below the limit, ``min(512 MB, 5 % of the limit)``, is smaller than the largest rise
measured within one poll (up to about 19 % of a structural solve's resident peak, single allocations being
touched), so a run can pass the limit by that difference before it is refused: the watchdog is best-effort.

A backstop the system enforces bounds the worst case: Linux RLIMIT_AS, Windows a Job Object's per-process
commit limit, at ``BACKSTOP_FACTOR`` times the limit plus a constant. Address space and commit are not resident
memory: a sparse direct solve reserves up to 2.25 times its resident peak (a 394k-tetrahedron bar: 8,078 MB
against 3,562 MB), so the factor (3) is above the 2.25 that keeps every measured run under 95 % of its backstop. On Linux the
address space the child has reserved but not made resident when the limit applies (the libraries, the thread
stacks; about 430 MB on a 4-core machine) is added. macOS has no backstop. An allocation the backstop refuses
raises MemoryError, which the caller maps with ``refusal``.

OpenBLAS (scipy's, 0.3.34) allocates its per-thread buffers at the first threaded BLAS call, and when that
allocation fails it prints "OpenBLAS error: Memory allocation still failed after 10 retries, giving up." and
exits the process (code 1) instead of returning an error. ``enter_child`` therefore makes one threaded BLAS call
before the backstop applies, and ``child_failure`` maps a capped child that still ends that way to the refusal.
"""
import json
import os
import sys
import threading

#: the environment variable that gives a solve child its limit in MB
CAP_ENV = "OPENPHYSICS_CAD_SOLVE_LIMIT_MB"
#: s between the watchdog's readings of resident memory
WATCHDOG_POLL_S = 0.02
#: the watchdog's margin below the limit: the smaller of this many MB and this fraction of the limit
WATCHDOG_MARGIN_MB = 512
WATCHDOG_MARGIN_FRACTION = 0.05
#: the backstop is BACKSTOP_FACTOR times the limit plus BACKSTOP_CONSTANT_MB (Linux also plus ``unbacked_mb``):
#: every measured run, taking its resident peak as the limit, stays under 95 % of it with a factor of 2.25 (a
#: 394k-tetrahedron bar; every other run under 1.91); 3 leaves room for slender shapes not measured; provisional
BACKSTOP_FACTOR = 3
BACKSTOP_CONSTANT_MB = 64
#: Windows: MB of commit a child has at the start, which the parent cannot read before assigning the job
#: (provisional until a Windows run records it)
WINDOWS_ENTRY_COMMIT_MB = 512
_MB = 1 << 20


def backend(platform=None):
    """``"linux"``, ``"windows"``, ``"macos"`` or None (no enforcement on this system)."""
    platform = sys.platform if platform is None else platform
    if platform.startswith("linux"):
        return "linux"
    if platform == "win32":
        return "windows"
    if platform == "darwin":
        return "macos"
    return None


#: the ``mechanism`` of a refusal by the watchdog, per backend (cad_document_v14.md section 11)
WATCHDOGS = {"linux": "rss_watchdog", "windows": "working_set_watchdog", "macos": "footprint_watchdog"}
#: the ``mechanism`` of a refusal by the backstop, per backend (none on macOS)
BACKSTOPS = {"linux": "rlimit_as", "windows": "job_object"}


def threshold_mb(limit_mb):
    """The resident memory in MB past which the watchdog refuses the run: the limit less its margin."""
    return float(limit_mb) - min(float(WATCHDOG_MARGIN_MB), WATCHDOG_MARGIN_FRACTION * float(limit_mb))


def backstop_mb(limit_mb, platform=None, unbacked=0.0):
    """The backstop in MB for the limit ``limit_mb`` (None on macOS and elsewhere): ``BACKSTOP_FACTOR`` times the
    limit plus ``BACKSTOP_CONSTANT_MB``, plus ``unbacked`` on Linux and ``WINDOWS_ENTRY_COMMIT_MB`` on Windows."""
    kind = backend(platform)
    if kind not in BACKSTOPS:
        return None
    extra = float(unbacked) if kind == "linux" else float(WINDOWS_ENTRY_COMMIT_MB)
    return BACKSTOP_FACTOR * float(limit_mb) + BACKSTOP_CONSTANT_MB + extra


def refusal(limit_mb, peak_mb=None, mechanism=None):
    """CAD_RESULT_LIMIT ``memory`` of a solve stopped at its limit (no record): ``params`` ``{reason, limit,
    mechanism, peak_mb}``, ``limit`` the study limit in MB, ``mechanism`` what stopped it (``WATCHDOGS`` or
    ``BACKSTOPS``), ``peak_mb`` the child's resident peak in MB when known (``resident_peak_mb``), else None."""
    return dict(ok=False, code="CAD_RESULT_LIMIT",
                params=dict(reason="memory", limit=int(limit_mb), mechanism=mechanism,
                            peak_mb=None if peak_mb is None else round(float(peak_mb), 1)),
                refused=f"The solve needed more than the {int(limit_mb):,} MB memory limit and was stopped; "
                        "use a larger mesh size.")


def resident_peak_mb():
    """This process's resident peak in MB: Linux VmHWM, macOS ru_maxrss (bytes there), Windows PeakWorkingSetSize;
    None elsewhere or when the system does not give it."""
    kind = backend()
    try:
        if kind == "linux":
            with open("/proc/self/status", encoding="ascii") as status:
                for line in status:
                    if line.startswith("VmHWM:"):
                        return int(line.split()[1]) / 1024.0
        elif kind == "macos":
            import resource
            return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / _MB
        elif kind == "windows":
            return _windows_counters().PeakWorkingSetSize / _MB
    except OSError:
        return None
    return None


_PAGE_MB = None


def resident_mb():
    """This process's resident memory now, in MB, as the watchdog reads it: Linux VmRSS (``/proc/self/statm``),
    macOS the physical footprint, Windows the working set; None elsewhere."""
    global _PAGE_MB
    kind = backend()
    if kind == "linux":
        if _PAGE_MB is None:
            _PAGE_MB = os.sysconf("SC_PAGE_SIZE") / _MB
        with open("/proc/self/statm", encoding="ascii") as statm:
            return int(statm.read().split()[1]) * _PAGE_MB
    if kind == "macos":
        return _macos_footprint() / _MB
    if kind == "windows":
        return _windows_counters().WorkingSetSize / _MB
    return None


def unbacked_mb():
    """Linux: the address space this process has reserved but not made resident, in MB (VmSize less VmRSS):
    the shared libraries' unread pages, the thread stacks and the allocator arenas it starts with; added to the
    backstop when it applies. 0 elsewhere."""
    if backend() != "linux":
        return 0.0
    fields = {}
    with open("/proc/self/status", encoding="ascii") as status:
        for line in status:
            if line.startswith(("VmSize:", "VmRSS:")):
                fields[line.split(":")[0]] = int(line.split()[1]) / 1024.0
    return max(0.0, fields["VmSize"] - fields["VmRSS"])


def popen(args, limit_mb, **kwargs):
    """``subprocess.Popen(args, **kwargs)`` for a solve child limited to ``limit_mb``: the limit in ``CAP_ENV``,
    and on Windows the child in a Job Object at the backstop before anything is written to its stdin
    (``stdin=PIPE`` keeps it waiting for its input). The job's handle is kept on the process object for as long
    as it lives."""
    import subprocess
    env = dict(kwargs.pop("env", None) or os.environ)
    env[CAP_ENV] = str(int(limit_mb))
    proc = subprocess.Popen(args, env=env, **kwargs)
    if backend() == "windows":
        try:
            proc._cad_job = _windows_job(proc, int(backstop_mb(limit_mb) * _MB))
        except OSError:
            proc.kill()
            raise
    return proc


def enter_child(on_exceed, warm=True, watch=True, backstop=True):
    """In a solve child, before solving: enforce the limit ``CAP_ENV`` gives (nothing without it). The watchdog
    calls ``on_exceed(mechanism)`` (it writes the refusal) and ends the process; an allocation past the backstop
    raises MemoryError, which the caller maps with ``refusal``. ``warm``, ``watch`` and ``backstop`` False skip
    the BLAS warm-up, the watchdog and the Linux backstop (only to test each part alone). Returns the limit in
    MB, or None."""
    value = os.environ.get(CAP_ENV)
    if not value:
        return None
    limit = int(value)
    if warm:
        _warm_blas()
    kind = backend()
    if kind == "linux" and backstop:
        import resource
        _, hard = resource.getrlimit(resource.RLIMIT_AS)
        cap = int(backstop_mb(limit, unbacked=unbacked_mb()) * _MB)
        resource.setrlimit(resource.RLIMIT_AS, (cap if hard == resource.RLIM_INFINITY else min(cap, hard), hard))
    if watch and kind in WATCHDOGS:
        threading.Thread(target=_watch, args=(threshold_mb(limit), WATCHDOGS[kind], on_exceed), daemon=True,
                         name="cad-memory-watchdog").start()
    return limit


#: the line OpenBLAS prints before it exits the process on a failed buffer allocation (v14 section 9)
BLAS_ALLOCATION_FAILURE = b"OpenBLAS error: Memory allocation still failed after 10 retries, giving up."


def memory_error_refusal(limit_mb, platform=None):
    """The refusal for a MemoryError raised in a solve child: the backstop made the allocation fail, so its
    ``mechanism`` is this system's backstop (``BACKSTOPS``) and ``peak_mb`` the resident peak. None where the
    system has no backstop (macOS): the watchdog did not fire, so the MemoryError stays the generic failure."""
    mechanism = BACKSTOPS.get(backend(platform))
    if mechanism is None:
        return None
    return refusal(limit_mb, resident_peak_mb(), mechanism)


def child_failure(returncode, stderr, limit_mb):
    """The refusal for a capped child (``limit_mb`` set) that ended without answering because its BLAS could not
    allocate under the backstop: exit code 1 and a line of its stderr that is exactly the one OpenBLAS prints
    before exiting (``BLAS_ALLOCATION_FAILURE``, surrounding whitespace aside);
    ``mechanism`` and ``peak_mb`` are None (cad_document_v14.md section 9). None for any other failure, which
    stays an error."""
    if limit_mb and returncode == 1 and any(line.strip() == BLAS_ALLOCATION_FAILURE
                                            for line in (stderr or b"").splitlines()):
        return refusal(limit_mb)          # the child ended: what stopped it and its peak are unknown (null)
    return None


def worker_error(stderr):
    """``{"error", "galerkin"?}`` from the stderr of a solve child that ended with an exception, or None without one:
    ``error`` its last exception line, file paths cut to their last part (so no directory or user name is shown)
    and at most 200 characters; ``galerkin`` ``{installed, required}`` when the error is a name or module of
    galerkin that the installed galerkin lacks (an older build than this simcase was made with)."""
    import re
    text = stderr.decode(errors="replace") if isinstance(stderr, (bytes, bytearray)) else (stderr or "")
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    last = next((line for line in reversed(lines)
                 if re.match(r"^[A-Za-z_][\w.]*(Error|Exception|Exit|Interrupt)\b", line)), None)
    if last is None:
        return None
    error = re.sub(r"(?:[A-Za-z]:)?(?:[\\/][^\\/\s'\":]+)+[\\/]([^\\/\s'\":]+)", r"\1", last)[:200]
    out = dict(error=error)
    if re.match(r"^(AttributeError|ImportError|ModuleNotFoundError)\b", error) and "galerkin" in error:
        out["galerkin"] = galerkin_versions()
    return out


def galerkin_versions():
    """``{installed, required}``: the installed galerkin's version and this simcase's requirement on it (None
    where the metadata does not say)."""
    from importlib import metadata
    try:
        installed = metadata.version("galerkin")
    except metadata.PackageNotFoundError:
        installed = None
    try:
        required = next((r.split(";")[0].strip() for r in (metadata.requires("simcase") or [])
                         if r.split("[")[0].split("=")[0].split("<")[0].split(">")[0].strip() == "galerkin"
                         and "extra ==" not in r), None)
    except metadata.PackageNotFoundError:
        required = None
    return dict(installed=installed, required=required)


def worker_refusal(stderr, code="CAD_HEAT"):
    """The refusal of a solve child that ended without answering and was not stopped for memory: "The study worker
    did not finish", with the reason its stderr gives (``worker_error``) in the words and in ``params``; a galerkin
    that does not match this simcase is named as such."""
    found = worker_error(stderr)
    if found is None:
        return dict(ok=False, code=code, refused="The study worker did not finish.")
    if "galerkin" in found:
        versions = found["galerkin"]
        installed, required = versions["installed"], versions["required"]
        if installed is not None and required == f"galerkin=={installed}":
            # the same version number: a galerkin built before this simcase (a development install)
            mismatch = f"the installed galerkin {installed} is an older build than this simcase needs"
        else:
            mismatch = (f"the installed galerkin {installed or '(unknown version)'} does not match this simcase, "
                        f"which needs {required or 'its own galerkin'}")
        why = f"{mismatch}; reinstall them together ({found['error']})"
    else:
        why = found["error"]
    return dict(ok=False, code=code, refused=f"The study worker did not finish: {why}.",
                params=dict(reason="worker_failed", **found))


def _warm_blas():
    """One threaded matrix product, so that OpenBLAS's per-thread buffers are allocated before the backstop."""
    import numpy as np
    a = np.ones((1024, 1024))
    (a @ a).sum()


def emit_refusal_line(limit_mb, measured=None):
    """``on_exceed`` for a child that answers with one JSON line on stdout: the refusal, flushed."""
    def emit(mechanism=None):
        answer = refusal(limit_mb, resident_peak_mb(), mechanism)
        if measured is not None:
            answer["measured"] = measured()
        sys.stdout.write(json.dumps(answer, separators=(",", ":"), allow_nan=False) + "\n")
        sys.stdout.flush()
    return emit


def _watch(threshold, mechanism, on_exceed):
    import time
    while True:
        if resident_mb() > threshold:
            try:
                on_exceed(mechanism)
            finally:
                os._exit(0)
        time.sleep(WATCHDOG_POLL_S)


# ---- macOS -------------------------------------------------------------------------------------------------

def _macos_footprint():
    """``phys_footprint`` of TASK_VM_INFO (bytes): the memory macOS charges the process, compressed pages included."""
    import ctypes
    import ctypes.util
    c_u64, c_i32 = ctypes.c_uint64, ctypes.c_int32

    class TaskVmInfo(ctypes.Structure):
        _fields_ = [("virtual_size", c_u64), ("region_count", c_i32), ("page_size", c_i32),
                    ("resident_size", c_u64), ("resident_size_peak", c_u64), ("device", c_u64), ("device_peak", c_u64),
                    ("internal", c_u64), ("internal_peak", c_u64), ("external", c_u64), ("external_peak", c_u64),
                    ("reusable", c_u64), ("reusable_peak", c_u64), ("purgeable_volatile_pmap", c_u64),
                    ("purgeable_volatile_resident", c_u64), ("purgeable_volatile_virtual", c_u64),
                    ("compressed", c_u64), ("compressed_peak", c_u64), ("compressed_lifetime", c_u64),
                    ("phys_footprint", c_u64)]

    libc = ctypes.CDLL(ctypes.util.find_library("c"))
    task = ctypes.c_uint.in_dll(libc, "mach_task_self_")
    info = TaskVmInfo()
    count = ctypes.c_uint(ctypes.sizeof(info) // 4)
    if libc.task_info(task, 22, ctypes.byref(info), ctypes.byref(count)) != 0:      # TASK_VM_INFO
        raise OSError("task_info(TASK_VM_INFO) failed")
    return int(info.phys_footprint)


# ---- Windows -----------------------------------------------------------------------------------------------

def _windows_job(proc, cap_bytes):
    """A Job Object with a per-process memory limit of ``cap_bytes``, with ``proc`` assigned to it."""
    import ctypes
    from ctypes import wintypes
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)

    class IoCounters(ctypes.Structure):
        _fields_ = [(name, ctypes.c_ulonglong) for name in ("ReadOperationCount", "WriteOperationCount",
                                                            "OtherOperationCount", "ReadTransferCount",
                                                            "WriteTransferCount", "OtherTransferCount")]

    class BasicLimits(ctypes.Structure):
        _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64), ("PerJobUserTimeLimit", ctypes.c_int64),
                    ("LimitFlags", wintypes.DWORD), ("MinimumWorkingSetSize", ctypes.c_size_t),
                    ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wintypes.DWORD),
                    ("Affinity", ctypes.c_size_t), ("PriorityClass", wintypes.DWORD),
                    ("SchedulingClass", wintypes.DWORD)]

    class ExtendedLimits(ctypes.Structure):
        _fields_ = [("BasicLimitInformation", BasicLimits), ("IoInfo", IoCounters),
                    ("ProcessMemoryLimit", ctypes.c_size_t), ("JobMemoryLimit", ctypes.c_size_t),
                    ("PeakProcessMemoryUsed", ctypes.c_size_t), ("PeakJobMemoryUsed", ctypes.c_size_t)]

    kernel32.CreateJobObjectW.restype = wintypes.HANDLE
    job = kernel32.CreateJobObjectW(None, None)
    if not job:
        raise ctypes.WinError(ctypes.get_last_error())
    limits = ExtendedLimits()
    limits.BasicLimitInformation.LimitFlags = 0x100 | 0x2000      # PROCESS_MEMORY | KILL_ON_JOB_CLOSE
    limits.ProcessMemoryLimit = int(cap_bytes)
    if not kernel32.SetInformationJobObject(job, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
        raise ctypes.WinError(ctypes.get_last_error())                # 9: JobObjectExtendedLimitInformation
    if not kernel32.AssignProcessToJobObject(job, wintypes.HANDLE(int(proc._handle))):
        raise ctypes.WinError(ctypes.get_last_error())
    return job



def _windows_counters():
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t),
                    ("PrivateUsage", ctypes.c_size_t)]

    # A private kernel32 with declared types: GetCurrentProcess returns the pseudo-handle (HANDLE)-1, which the
    # default int restype and an undeclared argument pass on as a 32-bit int, not a 64-bit handle.
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    kernel32.GetCurrentProcess.argtypes = []
    kernel32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
    kernel32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    counters = Counters()
    counters.cb = ctypes.sizeof(counters)
    if not kernel32.K32GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return counters
