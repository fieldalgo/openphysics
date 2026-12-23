# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bounded interleaved static wedge-harmonic Green matrices above one grounded line.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

The panel-pair loop of an identical geometry is assembled once per process and
then copied from a small bounded cache; ``set_harmonic_assembly_cache_limits``,
``clear_harmonic_assembly_cache`` and ``harmonic_assembly_cache_info`` bound,
empty and report it. While it is on, the blocks of single panel pairs are kept
too, so conductors in another order, or in the mirrored place, are not
integrated again. While it is off, that holds within one assembly only. The
matrices are bit-identical either way.
"""
from collections import OrderedDict
from dataclasses import dataclass
import math
import threading
from typing import NamedTuple

import numpy as np

from .laplace_corner_harmonic import power_panel_harmonic_self_log
from .laplace_corner_harmonic_interactions import (
    power_panel_harmonic_far_log as far,
    power_panel_harmonic_shared_vertex_log as vertex,
    power_panel_harmonic_separated_log as separated,
    power_panel_harmonic_constant_log_partitioned as mixed,
    kept_blocks as _kept_blocks,
)
from .laplace_corner_assembly import offsets as _offsets
from .laplace_corner_geometry import (
    CornerPanelGeometry,
    immutable as _immutable,
    prepare_two_ground_corner_panels)


def _block(g,i,j,p,q,image=False):
 a=g['direction'][i];b=g['direction'][j].copy();o=_offsets(g,i,j,image)[0]
 if image:b*=np.array([1.,-1.])
 if not image and i==j:
  value=power_panel_harmonic_self_log(math.hypot(*a),p);return value,value
 la,lb,lo=[math.hypot(*x) for x in (a,b,o)]
 if lo>=4*(la+lb) and min(la,lb)/max(la,lb)>=1/64:
  result=far(a,b,o,p,q,quadrature_order=32)
 elif q==1:
  signs=np.ones(2)
  if not image and g['ends'][j] in (g['starts'][i],g['ends'][i]):
   b=-b;o=np.zeros(2) if g['ends'][j]==g['starts'][i] else a.copy();signs[1]=-1
  result=mixed(a,b,o,p)
  return result.coarse_mean_log_distance*signs[None],result.mean_log_distance*signs[None]
 elif p==1:
  coarse,fine=_block(g,j,i,q,p,image);return coarse.T,fine.T
 elif not image and g['starts'][i]==g['starts'][j]:result=vertex(a,b,p,q,quadrature_order=64)
 else:result=separated(a,b,o,p,q,quadrature_order=32)
 return result.coarse_mean_log_distance,result.mean_log_distance

# Reuse of identical assemblies within one process. ``_assemble_pairs`` is a pure
# function of the five geometry arrays read below and of the block functions
# named in ``_cache_key``, so an entry is filed under the exact dtype, shape and
# bytes of those arrays and the identity of those functions. One entry holds the
# coarse and the fine matrix, 2*(2*n)**2*8 bytes for n panels, and the 72*n key
# bytes: 16.8 MB at the 512-panel limit of the assemblers. The default byte
# limit is four such entries (67.3 MB), so by default it binds no earlier than
# the entry limit. Only an assembly that returned is kept; every caller
# receives arrays of its own.
HARMONIC_ASSEMBLY_CACHE_ENTRIES = 4
HARMONIC_ASSEMBLY_CACHE_BYTES = 4 * (2 * (2 * 512) ** 2 * 8 + 72 * 512)
_cache = OrderedDict()
# The panel-pair blocks of laplace_corner_harmonic_interactions.kept_blocks: at most 2**16 of about 890 bytes, 58 MB
# (measured), beside the matrices and not in ``nbytes``. Between assemblies they stay only below the byte limit.
_pair_blocks = {}
PAIR_BLOCK_BYTES = 900
_cache_lock = threading.Lock()
_cache_state = {'entry_limit': HARMONIC_ASSEMBLY_CACHE_ENTRIES,
                    'byte_limit': HARMONIC_ASSEMBLY_CACHE_BYTES, 'nbytes': 0, 'hits': 0, 'misses': 0}


class HarmonicAssemblyCacheInfo(NamedTuple):
    """Current content, limits and use of the harmonic assembly cache."""

    entries: int
    nbytes: int
    entry_limit: int
    byte_limit: int
    hits: int
    misses: int


def _cache_info():
    state = _cache_state
    return HarmonicAssemblyCacheInfo(len(_cache), state["nbytes"], state["entry_limit"],
                                     state["byte_limit"], state["hits"], state["misses"])


def _cache_trim():
    state = _cache_state
    while _cache and (len(_cache) > state["entry_limit"] or state["nbytes"] > state["byte_limit"]):
        state["nbytes"] -= _cache.popitem(last=False)[1][3]


def _trim_pair_blocks():
    state = _cache_state
    if not state["entry_limit"] or len(_pair_blocks) * PAIR_BLOCK_BYTES > state["byte_limit"]:
        _pair_blocks.clear()


def harmonic_assembly_cache_info():
    """Return the entries and bytes held, both limits, and the hits and misses so far.

    ``nbytes`` counts the two stored matrices and the key bytes of every entry.
    A call made while the cache is off counts as neither a hit nor a miss.
    """
    with _cache_lock:
        return _cache_info()


def clear_harmonic_assembly_cache():
    """Forget every kept harmonic assembly and release its memory; limits are unchanged."""
    with _cache_lock:
        _cache.clear()
        _pair_blocks.clear()
        _cache_state["nbytes"] = 0


def set_harmonic_assembly_cache_limits(*, entries=None, max_bytes=None):
    """Set how many assemblies, and how many bytes of them, this process keeps.

    ``entries`` and ``max_bytes`` are non-negative integers; None leaves a limit
    as it is. The defaults are ``HARMONIC_ASSEMBLY_CACHE_ENTRIES`` (4) and
    ``HARMONIC_ASSEMBLY_CACHE_BYTES`` (67 256 320, four 512-panel assemblies). Zero for either turns reuse off:
    nothing is kept from one call to the next, the panel-pair blocks are dropped too, and every call assembles. Within
    one call equal and mirrored panel pairs are still integrated once. Lowering a limit
    drops the least recently used entries at once. An assembly larger than
    ``max_bytes`` is never kept. Returns the resulting
    ``HarmonicAssemblyCacheInfo``.
    """
    limits = {}
    for name, value in (("entry_limit", entries), ("byte_limit", max_bytes)):
        if value is None:
            continue
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError("harmonic assembly cache limits must be non-negative integers")
        limits[name] = value
    with _cache_lock:
        _cache_state.update(limits)
        _cache_trim()
        _trim_pair_blocks()
        return _cache_info()


def _cache_key(geometry):
    """Key of everything ``_assemble_pairs`` reads, or None when the call must assemble.

    The arrays are the ones the pair loop, ``_block`` and ``_offsets`` index;
    ``panel_count`` is the length of ``exponents``. Two calls share a key
    exactly when those arrays agree in dtype, shape and every byte and the
    functions are the same objects, so a value one ulp away, another dtype or a
    replaced function assembles afresh. The functions themselves are stored
    with the entry, which keeps their ids from being reused. Anything other
    than plain numeric ndarrays is left to the assembly.
    """
    arrays = (geometry.normalized_anchors, geometry.normalized_local_starts,
              geometry.normalized_directions, geometry.endpoint_ids, geometry.exponents)
    if any(type(array) is not np.ndarray or array.dtype.kind not in "iuf" for array in arrays):
        return None
    functions = (_assemble_pairs, _block, _offsets, power_panel_harmonic_self_log,
                 far, vertex, separated, mixed)
    content = tuple((array.dtype.str, array.shape, array.tobytes()) for array in arrays)
    return (content, tuple(map(id, functions))), functions


def _assemble(geometry):
    """Return writable coarse and fine matrices, reusing an identical earlier assembly."""
    with _cache_lock:
        active = _cache_state["entry_limit"] > 0 and _cache_state["byte_limit"] > 0
    with _kept_blocks(_pair_blocks if active else {}):
        result = _assemble_or_copy(geometry, active)
    with _cache_lock:
        _trim_pair_blocks()
    return result


def _assemble_or_copy(geometry, active):
    key = _cache_key(geometry) if active else None
    if key is None:
        return _assemble_pairs(geometry)
    lookup, functions = key
    with _cache_lock:
        entry = _cache.get(lookup)
        if entry is None:
            _cache_state["misses"] += 1
        else:
            _cache_state["hits"] += 1
            _cache.move_to_end(lookup)
    if entry is not None:
        return entry[1].copy(), entry[2].copy()
    coarse, fine = _assemble_pairs(geometry)
    kept = coarse.copy(), fine.copy()
    for array in kept:
        array.flags.writeable = False
    size = sum(array.nbytes for array in kept) + sum(len(item[2]) for item in lookup[0])
    with _cache_lock:
        # Two threads that missed the same key both assemble; the later one replaces
        # the earlier entry with identical matrices.
        previous = _cache.pop(lookup, None)
        if previous is not None:
            _cache_state["nbytes"] -= previous[3]
        if size <= _cache_state["byte_limit"] and _cache_state["entry_limit"] > 0:
            _cache[lookup] = (functions, *kept, size)
            _cache_state["nbytes"] += size
            _cache_trim()
    return coarse, fine


def _assemble_pairs(geometry):
    count = geometry.panel_count
    local = {
        'anchor': geometry.normalized_anchors,
        'local': geometry.normalized_local_starts,
        'direction': geometry.normalized_directions,
        'starts': geometry.endpoint_ids[:, 0],
        'ends': geometry.endpoint_ids[:, 1],
    }
    coarse = np.empty((2 * count, 2 * count))
    fine = np.empty_like(coarse)
    for i in range(count):
        for j in range(count):
            try:
                args = (local, i, j, geometry.exponents[i], geometry.exponents[j])
                real0, real1 = _block(*args)
                image0, image1 = _block(*args, image=True)
            except ValueError as exc:
                raise ValueError(f"harmonic panel pair {i}/{j}: {exc}") from exc
            rows, columns = slice(2 * i, 2 * i + 2), slice(2 * j, 2 * j + 2)
            coarse[rows, columns] = image0 - real0
            fine[rows, columns] = image1 - real1
    return coarse, fine


@dataclass(frozen=True)
class HarmonicCornerHalfSpaceMatrix:
    """Dimensionless raw Green blocks with two modes per physical panel.

    The modes are rho_p and sqrt(3)*(rho_2p-rho_p), where
    rho_a=a/h*u**(a-1) on the physical panel. These are static spatial modes.
    Density index 2*i is the unit-mass power mode; 2*i+1 is the zero-mass
    harmonic mode on geometry panel i. There is no symmetry averaging, charge
    solve, upper-plane or side-wall correction. The rectangle admits and
    normalizes geometry only; the Green function contains the y=0 ground.
    """

    geometry: CornerPanelGeometry
    coarse_matrix: np.ndarray
    matrix: np.ndarray
    quadrature_error: float
    reciprocity_error: float

    def __post_init__(self):
        for name in ("coarse_matrix", "matrix"):
            object.__setattr__(self, name, _immutable(getattr(self, name)))


def assemble_harmonic_corner_half_space(polygons, *, width, height, panels_per_edge=16):
    """Assemble bounded, two-mode static wedge-panel half-space Green matrices.

    Reuse convex, disjoint, strictly interior geometry admission in metres,
    even 16..512 subdivisions, and the existing merge of the first four
    cubic intervals at each edge end. Admit at most 512 physical panels
    (1024 density modes). Upper-plane and side-wall fields are absent.

    Exact self, bounded far, shared-origin, separated and explicitly partitioned mixed
    unit-source blocks keep
    physical basis masses and refinement evidence. Reversing a unit-power
    source endpoint flips its harmonic mode; a nonunit singularity is never
    reversed. Refuse unresolved pairs, normalized refinement or raw
    reciprocity above 1e-10, before any caller's symmetry averaging.
    Assembly checks alone do not establish field, panel-convergence or
    other-platform accuracy. Existing assemblers and solvers are unchanged.

    The pair loop of a geometry assembled earlier in this process is copied
    from a bounded cache (``set_harmonic_assembly_cache_limits``; zero turns it
    off); the matrices are bit-identical and every check here still runs.
    """
    geometry = prepare_two_ground_corner_panels(
        polygons, width=width, height=height, panels_per_edge=panels_per_edge
    )
    if geometry.panel_count > 512:
        raise ValueError("harmonic half-space assembly exceeds 512 physical panels")
    coarse, fine = _assemble(geometry)
    expected = (2 * geometry.panel_count,) * 2
    if (coarse.shape != expected or fine.shape != expected
            or not np.isfinite(coarse).all() or not np.isfinite(fine).all()):
        raise ValueError("harmonic half-space matrices must have finite two-mode shape")
    magnitude = float(np.max(abs(fine)))
    if not magnitude > 0:
        raise ValueError("harmonic half-space matrix scale must be positive")
    error = float(np.max(abs(fine - coarse)) / magnitude)
    reciprocity = max(
        float(np.max(abs(matrix - matrix.T)) / np.max(abs(matrix)))
        if np.max(abs(matrix)) > 0 else float("inf")
        for matrix in (coarse, fine)
    )
    if max(error, reciprocity) > 1e-10:
        raise ValueError("harmonic half-space quadrature or raw reciprocity failed")
    return HarmonicCornerHalfSpaceMatrix(geometry, coarse, fine, error, reciprocity)


__all__ = [
    "HARMONIC_ASSEMBLY_CACHE_BYTES",
    "HARMONIC_ASSEMBLY_CACHE_ENTRIES",
    "HarmonicAssemblyCacheInfo",
    "HarmonicCornerHalfSpaceMatrix",
    "assemble_harmonic_corner_half_space",
    "clear_harmonic_assembly_cache",
    "harmonic_assembly_cache_info",
    "set_harmonic_assembly_cache_limits",
]


# Public names of helpers shared with other galerkin panel modules (tests/galerkin/test_layers.py).
assemble = _assemble
