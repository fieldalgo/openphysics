# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One BLAS thread for a stretch of many small calls.

Internal module, consistent units: not part of galerkin's public API. OpenBLAS splits a product of a few hundred rows over
all its threads and waits for the slowest: when other work holds a core, each of thousands of calls waits for a time slice.
A factor of 5 s with one thread then took 81 s with four, on four cores with other work, and gained 1 s on idle ones. One thread
also gives the same bits whatever number of threads is set.
"""
import ctypes
import functools
import threading
from contextlib import contextmanager
from pathlib import Path

import scipy
from scipy.linalg import _fblas

#: OpenBLAS's names in SciPy's wheels, and as it names them itself
PREFIXES = ("scipy_openblas", "openblas")
_lock, _depth, _before = threading.Lock(), 0, 0


@functools.cache
def _controls():
    """``(threads in use, set them)`` of the OpenBLAS that ``scipy.linalg`` calls, or None with another BLAS. The extension module
    shows the names of the library it is linked to; on Windows it does not, and the library beside SciPy is asked."""
    beside = Path(scipy.__file__).parent.parent / "scipy.libs"
    for path in (_fblas.__file__, *(sorted(map(str, beside.glob("*openblas*.dll"))) if beside.is_dir() else ())):
        try:
            library = ctypes.CDLL(path)
        except OSError:
            continue
        for prefix in PREFIXES:
            for suffix in ("", "64_"):
                try:
                    get, put = (getattr(library, f"{prefix}_{verb}_num_threads{suffix}") for verb in ("get", "set"))
                except AttributeError:
                    continue
                get.restype, get.argtypes, put.restype, put.argtypes = ctypes.c_int, [], None, [ctypes.c_int]
                return get, put
    return None


@contextmanager
def one_blas_thread():
    """Within it ``scipy.linalg``'s OpenBLAS uses one thread; the number of before comes back when the last of several overlapping
    ones ends. Where the number cannot be set nothing changes."""
    _hold(1)
    try:
        yield
    finally:
        _hold(-1)


@contextmanager
def blas_threads_of_before():
    """Within ``one_blas_thread``, a stretch with the number of threads from before it, for work that is not part of the small
    calls. While another ``one_blas_thread`` overlaps, the one thread stays. Outside of any, nothing changes."""
    held = _hold(-1)
    try:
        yield
    finally:
        if held:
            _hold(1)


def _hold(change) -> bool:
    """Count one more, or one less, that holds the one thread; False where there is nothing to hold or to let go."""
    global _depth, _before
    controls = _controls()
    if controls is None:
        return False
    get, put = controls
    with _lock:
        if _depth + change < 0:
            return False
        if _depth == 0:
            _before = get()
            put(1)
        _depth += change
        if _depth == 0:
            put(_before)
    return True
