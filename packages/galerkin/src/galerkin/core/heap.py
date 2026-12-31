# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Freed memory given back to the operating system.

Internal module, consistent units: not part of galerkin's public API. A C library keeps freed blocks for its next
requests, and a program that drops gigabytes of medium-sized arrays before it asks for other ones holds both. No number
of any solve depends on it. The elastic solves call it once after a Cholesky factor that is refused, with first-order
elements too, and a natural-frequency search once after its factor by dense fronts; each call runs one full collection of Python's garbage (``gc.collect``).
"""
import gc
import sys


def give_back():
    """Ask the C library to return the memory it holds free: glibc's ``malloc_trim``, macOS's
    ``malloc_zone_pressure_relief``, the C runtime's ``_heapmin`` on Windows. Where there is none, or it fails, nothing
    happens. True when the call was made."""
    gc.collect()
    try:
        import ctypes
        if sys.platform == "win32":
            ctypes.CDLL("ucrtbase")["_heapmin"]()
        elif sys.platform == "darwin":
            relief = ctypes.CDLL(None).malloc_zone_pressure_relief
            relief.argtypes, relief.restype = (ctypes.c_void_p, ctypes.c_size_t), ctypes.c_size_t
            relief(None, 0)
        else:
            trim = ctypes.CDLL(None).malloc_trim
            trim.argtypes = (ctypes.c_size_t,)
            trim(0)
    except (ImportError, AttributeError, OSError, TypeError):
        return False
    return True
