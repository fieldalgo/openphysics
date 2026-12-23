# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Opt-in worker threads for independent pieces of an assembly or a matrix-vector product.

Internal module, consistent units: not part of galerkin's public API. It sits in core, so that core's
assembly (p1csr, tets) and every layer above may use it; it imports nothing from galerkin. ``ordered_map`` runs a function over
items that write no shared state and returns the results in input order, so a caller that
assigns them in that order computes exactly what the serial loop computes, for any thread
count: the work units and every operation inside them are the same, only their timing
differs. One thread is the default; ``OPENPHYSICS_GALERKIN_THREADS`` sets another count
(an integer 1..64, or ``auto`` for the CPUs this process may use). Where threads cannot
start (WebAssembly builds such as Pyodide, or a refused thread), the items run serially.

``ordered_stream`` does the same lazily, holding at most one result per thread ahead of the one
the caller is consuming, so a chunked assembly keeps its memory bounded. ``RowSplitMatvec`` computes
``A @ x`` of a CSR matrix as contiguous row blocks on threads: every row's sum is the one SciPy's
serial product computes, so the product is the same bit for bit.
"""
import os
import sys
from collections import deque
from concurrent.futures import ThreadPoolExecutor

import numpy as np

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


def _threads_for(length):
    count = min(thread_count(), length)
    return 1 if sys.platform == 'emscripten' else count


def ordered_stream(function, items):
    """Yield ``function(item)`` for each item in input order, computed on worker threads when more
    than one is requested, with at most one pending result per thread. ``function`` must not write
    shared state. Where a thread cannot start, the remaining items run serially, in order."""
    items = list(items)
    count = _threads_for(len(items))
    if count <= 1:
        for item in items:
            yield function(item)
        return
    executor = ThreadPoolExecutor(count)
    pending = deque()          # futures, or items to compute serially, in input order
    queue = iter(items)
    serial = [False]

    def fill():
        while len(pending) < count:
            try:
                item = next(queue)
            except StopIteration:
                return
            if serial[0]:
                pending.append((item,))
                continue
            try:
                pending.append(executor.submit(function, item))
            except RuntimeError:
                serial[0] = True                    # no thread could start: the rest runs here
                pending.append((item,))
    try:
        fill()
        while pending:
            head = pending.popleft()
            result = function(head[0]) if isinstance(head, tuple) else head.result()
            fill()
            yield result
    finally:
        executor.shutdown(wait=True, cancel_futures=True)


#: fewest rows for which RowSplitMatvec uses threads (below it the product is too short to gain)
ROW_SPLIT_MIN_ROWS = 20_000


class RowSplitMatvec:
    """``A @ x`` for a SciPy CSR or BSR matrix and a 1D float vector, split into contiguous row blocks
    (whole block rows for BSR) on worker threads. The blocks share A's data and indices (no copy). Each
    output entry is the sum SciPy's serial product computes, in the same order, so the result is the
    same bit for bit. One thread, another sparse format, or fewer than ``ROW_SPLIT_MIN_ROWS`` rows: plain
    ``A @ x``. Use as a context manager, so its threads end with the solve (or ``close``)."""

    def __init__(self, A):
        import scipy.sparse as sp
        self.A = A
        self.blocks = None
        self.executor = None
        rows = A.shape[0]
        count = _threads_for(rows)
        if count <= 1 or rows < ROW_SPLIT_MIN_ROWS or not (sp.issparse(A) and A.format in ('csr', 'bsr')):
            return
        # a row of indptr is a row (CSR) or a block row of ``r`` rows (BSR)
        r, c = A.blocksize if A.format == 'bsr' else (1, 1)
        bounds = np.linspace(0, rows // r, count + 1).astype(np.int64)
        indptr = A.indptr
        cls = type(A)
        blocks = []
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            start, stop = int(indptr[lo]), int(indptr[hi])
            # The constructor copies its arrays even with copy=False, so the block is made empty and then
            # given views of A's arrays (its rebased indptr is the only new array).
            shape = (int(hi - lo) * r, A.shape[1])
            block = cls(shape, dtype=A.dtype) if r == c == 1 and A.format == 'csr' else \
                cls(shape, blocksize=(r, c), dtype=A.dtype)
            block.data = A.data[start:stop]
            block.indices = A.indices[start:stop]
            block.indptr = (indptr[lo:hi + 1] - start).astype(indptr.dtype, copy=False)
            blocks.append((int(lo) * r, int(hi) * r, block))
        try:
            self.executor = ThreadPoolExecutor(count)
        except RuntimeError:
            return
        self.blocks = blocks

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        """End the worker threads; later products are plain ``A @ x``."""
        if self.executor is not None:
            self.executor.shutdown(wait=True, cancel_futures=True)
            self.executor = None
        self.blocks = None

    def __call__(self, x):
        if self.blocks is None:
            return self.A @ x
        y = np.empty(self.A.shape[0], dtype=np.result_type(self.A.dtype, x.dtype))

        def part(block):
            lo, hi, B = block
            y[lo:hi] = B @ x
        try:
            futures = [self.executor.submit(part, block) for block in self.blocks]
        except RuntimeError:
            return self.A @ x
        for future in futures:
            future.result()
        return y
