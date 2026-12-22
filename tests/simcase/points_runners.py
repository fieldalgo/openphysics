# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Runners that tests give ``simcase.run_points`` (as "points_runners:<name>"): each runs a point as the
default runner does, and reports or does something about the process it ran in. A worker imports this
module by name, so it lives on the tests' path and imports nothing from the tests themselves."""
from __future__ import annotations

import ctypes
import os
import sys

from simcase.optimization import _run_point
from simcase.points import BLAS_VARIABLES

#: an environment variable naming a directory; when set, each run first claims the next number there, as a file
#: created exclusively (two processes appending to one file can lose a line on Windows)
COUNT_FILE = "SIMCASE_POINTS_TEST_COUNT"
#: an environment variable naming a file; the run that creates it ends its own worker
KILL_FILE = "SIMCASE_POINTS_TEST_KILL_ONCE"
#: an environment variable: the run number (1-based, over all workers) that ends its worker once
KILL_AT = "SIMCASE_POINTS_TEST_KILL_AT"


def _count() -> int:
    path = os.environ.get(COUNT_FILE)
    if not path:
        return 0
    os.makedirs(path, exist_ok=True)
    n = 1
    while True:
        try:
            os.close(os.open(os.path.join(path, str(n)), os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            return n
        except FileExistsError:
            n += 1


def runs_counted(path) -> int:
    """The number of runs counted in the directory COUNT_FILE names."""
    return len(os.listdir(path))


def _end_self(code: int = 9) -> None:
    if code == -9 and hasattr(__import__("signal"), "SIGKILL"):
        import signal
        os.kill(os.getpid(), signal.SIGKILL)
    os._exit(code)


def counting(point, max_nodes):
    """The default runner; each run is counted, and the KILL_AT-th run over all workers ends its own
    process once (a file created exclusively marks that it happened)."""
    n = _count()
    at = os.environ.get(KILL_AT)
    if at and n == int(at):
        try:
            fd = os.open(os.environ[KILL_FILE], os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.close(fd)
            _end_self(-9 if sys.platform != "win32" else 9)
        except FileExistsError:
            pass
    return _run_point(point, max_nodes)


def marked(point, max_nodes):
    """A point's "_test" key: "raise", "exit3" (os._exit(3)) or "sigkill" (POSIX); else the default."""
    point = dict(point)
    mark = point.pop("_test", None)
    if mark == "raise":
        raise ValueError("this point raises")
    if mark == "exit3":
        os._exit(3)
    if mark == "sigkill":
        _end_self(-9)
    return _run_point(point, max_nodes)


def blas_threads() -> int | None:
    """openblas_get_num_threads() of the OpenBLAS this process loaded, where ctypes finds it."""
    if not sys.platform.startswith("linux"):
        return None
    import numpy  # noqa: F401 - loads numpy's OpenBLAS
    with open("/proc/self/maps", encoding="utf-8") as f:
        libs = sorted({line.split()[-1] for line in f if "openblas" in line.lower() and line.split()[-1].startswith("/")})
    for lib in libs:
        handle = ctypes.CDLL(lib)
        for name in ("scipy_openblas_get_num_threads64_", "openblas_get_num_threads64_",
                     "openblas_get_num_threads", "scipy_openblas_get_num_threads"):
            fn = getattr(handle, name, None)
            if fn is not None:
                fn.restype = ctypes.c_int
                return int(fn())
    return None


def _process(extra: dict) -> dict:
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "_support"))
    from process_memory import peak_rss_bytes
    return {**extra, "pid": os.getpid(), "env": {k: os.environ.get(k) for k in BLAS_VARIABLES},
            "blas_threads": blas_threads(), "peak_rss": peak_rss_bytes(), "pytest_loaded": "pytest" in sys.modules}


def with_process(point, max_nodes):
    """The default runner's summary with "_process": the worker's pid, BLAS variables and threads,
    peak RSS, and whether pytest is loaded there (it is not in a spawned worker)."""
    summary = _run_point(point, max_nodes)
    return {**summary, "_process": _process({})}


def process_only(point, max_nodes):
    """"_process" of a worker that has imported simcase and runs nothing: the import cost."""
    return {"_process": _process({})}


def stopped(point, max_nodes):
    """Raises a DocumentError carrying an unpicklable ``partial`` for a point marked "_test": "stopped"."""
    from simcase.diagnostics import DocumentError
    point = dict(point)
    if point.pop("_test", None) == "stopped":
        exc = DocumentError("physics.solid: the load path stopped at step 7 of 20 (E-PATH-STOPPED)")
        import threading
        exc.partial = {"lock": threading.Lock(), "field": bytearray(50_000_000)}
        raise exc
    return _run_point(point, max_nodes)
