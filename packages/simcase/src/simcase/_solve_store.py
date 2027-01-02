# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The answer of a stage of a solve, used again where everything the stage reads is the same, byte for byte.

``once(stage, reads, compute)`` is ``compute()``. Inside ``using(store)`` it is the answer kept in ``store`` when the last
``compute`` of that stage had the same ``reads``. A sweep opens a store around its points (``simcase.multiphysics_sweep``),
so that a voltage does not solve the flow again. Nothing is concluded from which value is swept: ``reads`` holds every
argument of the stage, and its digest decides. A value that the digest does not know makes the stage run.

The store also holds the last factor of a heat matrix (``galerkin.core.kept_factor``), used again where the matrix is the
same byte for byte, whatever is swept. ``release()`` lets go of it, for a stage that changes the matrix and needs memory.
``keeping_factors()`` holds that factor alone, for the iterations of a loop (``multiphysics``).

One answer per stage is kept, the last one, so a store does not grow with the points. An answer is shared between its users, who do not
change it. The warnings of ``compute`` are given again with a kept answer. A ``compute`` that raises keeps nothing.
"""
from __future__ import annotations

import contextvars
import hashlib
import warnings
from collections.abc import Mapping
from contextlib import contextmanager
from decimal import Decimal

import numpy as np

from .engine_warnings import _HOOK

__all__ = ["Store", "using", "keeping_factors", "once", "release", "digest", "Unknown"]


class Unknown(TypeError):
    """A value whose bytes the digest cannot tell."""


class Store:
    """``kept`` ``{stage: (digest of its reads, warnings, answer)}`` and ``factors``."""

    def __init__(self):
        from galerkin.kernels import KeptFactors
        self.kept, self.factors = {}, KeptFactors()


_OPEN: contextvars.ContextVar = contextvars.ContextVar("simcase_solve_store", default=None)


@contextmanager
def using(store: Store):
    from galerkin.kernels import keeping_factors
    token = _OPEN.set(store)
    try:
        with keeping_factors(store.factors):
            yield store
    finally:
        _OPEN.reset(token)


@contextmanager
def keeping_factors():
    """Hold the last factor inside, and let go of it at the end. Inside an open store that store's factor is the one held, and it stays."""
    if _OPEN.get() is not None:
        yield
        return
    from galerkin import kernels
    kept = kernels.KeptFactors()
    try:
        with kernels.keeping_factors(kept):
            yield
    finally:
        kept.clear()


def digest(value) -> bytes:
    """A digest of a value's types and bytes, in order. A 3D mesh is its public attributes, as the names that begin with
    ``_`` hold what is computed from them; a function is what its attribute ``reads`` holds. Any other function or object
    is ``Unknown``."""
    sink = hashlib.sha256()
    _feed(sink, value)
    return sink.digest()


def _feed(sink, value) -> None:
    def put(kind, data: bytes = b""):
        sink.update(f"{kind}:{len(data)}:".encode())
        sink.update(data)
    if value is None or isinstance(value, (bool, int, str, Decimal)):
        put(type(value).__name__, str(value).encode("utf-8", "surrogatepass"))
    elif isinstance(value, float):
        put(type(value).__name__, float.hex(value).encode())
    elif isinstance(value, bytes):
        put("bytes", value)
    elif isinstance(value, (np.ndarray, np.generic)):
        array = np.asarray(value)
        if array.dtype.hasobject:
            raise Unknown("an array of objects")
        put(f"{type(value).__name__} {array.dtype.str} {array.shape}", array.tobytes())
    elif isinstance(value, (tuple, list)):
        put(f"{type(value).__name__} {len(value)}")
        for item in value:
            _feed(sink, item)
    elif isinstance(value, Mapping):
        put(f"mapping {len(value)}")
        for key, item in value.items():
            _feed(sink, key)
            _feed(sink, item)
    elif callable(value):
        if getattr(value, "reads", None) is None:
            raise Unknown(f"the function {getattr(value, '__qualname__', value)!r}")
        put(f"function {getattr(value, '__module__', '')}.{getattr(value, '__qualname__', '')}")
        _feed(sink, value.reads)
    elif type(value) in _meshes():
        put(f"object {type(value).__qualname__}")
        _feed(sink, {name: item for name, item in vars(value).items() if not name.startswith("_")})
    else:
        raise Unknown(type(value).__name__)


def _meshes() -> tuple:
    from galerkin import Mesh3D, QuadraticMesh3D
    return Mesh3D, QuadraticMesh3D


@contextmanager
def _recorded():
    """The warnings raised inside, as ``(message, category, filename, lineno)``. Inside a collection of
    ``engine_warnings`` they are taken through its hook, which keeps the threads of a process apart."""
    caught: list = []
    if warnings.showwarning == _HOOK.show:
        _HOOK.open(lambda message, category, filename, lineno, file=None, line=None:
                   caught.append((message, category, filename, lineno)))
        try:
            yield caught
        finally:
            _HOOK.close()
        return
    with warnings.catch_warnings(record=True) as found:
        warnings.simplefilter("always")
        try:
            yield caught
        finally:
            caught += [(w.message, w.category, w.filename, w.lineno) for w in found]


def release() -> None:
    """Let go of the kept factors."""
    store = _OPEN.get()
    if store is not None:
        store.factors.clear()


def once(stage: str, reads, compute):
    """``compute()``, or its kept answer. ``reads``: everything ``compute`` depends on."""
    store = _OPEN.get()
    if store is None:
        return compute()
    try:
        key = digest(reads)
    except Unknown:
        store.kept.pop(stage, None)
        return compute()
    held = store.kept.get(stage)
    if held is not None and held[0] == key:
        _give(held[1])
        return held[2]
    store.kept.pop(stage, None)                       # let go before the next one is made: one at a time in memory
    caught: list = []
    try:
        with _recorded() as caught:
            answer = compute()
    finally:
        _give(caught)
    store.kept[stage] = (key, tuple(caught), answer)
    return answer


def _give(caught) -> None:
    for warning in caught:
        warnings.warn_explicit(*warning)
