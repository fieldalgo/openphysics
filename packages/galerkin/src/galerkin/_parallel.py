# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Opt-in worker threads for independent pieces of a panel assembly.

Internal module: not part of galerkin's public API. ``ordered_map`` runs a function over
items that write no shared state and returns the results in input order, so a caller that
assigns them in that order computes exactly what the serial loop computes, for any thread
count: the work units and every operation inside them are the same, only their timing
differs. One thread is the default; ``OPENPHYSICS_GALERKIN_THREADS`` sets another count
(an integer 1..64, or ``auto`` for the CPUs this process may use). Where threads cannot
start (WebAssembly builds such as Pyodide, or a refused thread), the items run serially.
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

__all__ = []

VARIABLE = 'OPENPHYSICS_GALERKIN_THREADS'


def thread_count():
    """Worker threads requested by ``OPENPHYSICS_GALERKIN_THREADS``; 1 when unset."""
    value = os.environ.get(VARIABLE, '').strip()
    if not value:
        return 1
    if value.lower() == 'auto':
        count = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
        return max(1, min(64, count))
    try:
        count = int(value)
    except ValueError:
        count = 0
    if not 1 <= count <= 64:
        raise ValueError(f'{VARIABLE} must be an integer 1..64 or auto, not {value!r}')
    return count


def _serial(function, items):
    return [function(item) for item in items]


def ordered_map(function, items):
    """``[function(item) for item in items]``, on worker threads when more than one is requested.

    The first item to raise, in input order, raises here, as in the serial loop; the other
    items are finished or cancelled first. ``function`` must not write shared state.
    """
    items = list(items)
    count = min(thread_count(), len(items))
    if count <= 1 or sys.platform == 'emscripten':
        return _serial(function, items)
    executor = ThreadPoolExecutor(count)
    try:
        try:
            futures = [executor.submit(function, item) for item in items]
        except RuntimeError:
            # No thread could start: run everything serially (the items are pure).
            executor.shutdown(wait=True, cancel_futures=True)
            return _serial(function, items)
        return [future.result() for future in futures]
    finally:
        executor.shutdown(wait=True, cancel_futures=True)
