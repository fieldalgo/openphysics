# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reuse of identical harmonic half-space assemblies within one process.

K1    a first call, a reused call and a call with reuse off return the same bytes
K2    every caller owns writable arrays; changing them does not reach the cache
K3    a replaced block function never meets an entry made with another one
K4    another dtype, byte order, shape or a value one step away assembles afresh;
      anything but plain numeric arrays is never kept
K5    an assembly that raised is not kept
K6    limits: least recently used entry dropped by count and by bytes, an entry
      above the byte limit not kept, zero turns reuse off, clear keeps limits
K7    concurrent calls return the right matrices and keep the accounting exact
"""
import hashlib
import threading
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import numpy as np
import pytest

import galerkin.laplace_corner_harmonic_assembly as module
from galerkin.laplace_corner_harmonic_assembly import (
    HARMONIC_ASSEMBLY_CACHE_BYTES,
    HARMONIC_ASSEMBLY_CACHE_ENTRIES,
    assemble_harmonic_corner_half_space,
    clear_harmonic_assembly_cache,
    harmonic_assembly_cache_info,
    set_harmonic_assembly_cache_limits,
)

W, H = .008, .002
TRIANGLE = np.array([[.0038,.0008],[.0042,.0008],[.0038,.0012]])
KEY_FUNCTIONS = ["_assemble_pairs", "_block", "_offsets", "power_panel_harmonic_self_log",
                 "far", "vertex", "separated", "mixed"]


@pytest.fixture(autouse=True)
def fresh_cache():
    def reset():
        set_harmonic_assembly_cache_limits(entries=HARMONIC_ASSEMBLY_CACHE_ENTRIES,
                                           max_bytes=HARMONIC_ASSEMBLY_CACHE_BYTES)
        clear_harmonic_assembly_cache()
    reset()
    yield
    reset()


def digest(*arrays):
    return hashlib.sha256(b"".join(array.tobytes() for array in arrays)).hexdigest()


def geometry(seed=0, count=3):
    """Arrays shaped like a panel geometry; the stand-in assembly below reads only these."""
    return SimpleNamespace(
        panel_count=count,
        normalized_anchors=np.full((count, 2), .5+seed),
        normalized_local_starts=np.full((count, 2), .25),
        normalized_directions=np.full((count, 2), .125),
        endpoint_ids=np.arange(2*count, dtype=np.int64).reshape(count, 2),
        exponents=np.full(count, .75),
    )


def expected(shape):
    size = 2*shape.panel_count
    value = float(np.sum(shape.normalized_anchors))
    return np.full((size, size), value), np.full((size, size), value+1)


@pytest.fixture
def calls(monkeypatch):
    """Replace the pair loop by a counted stand-in, so limits are tested without quadrature."""
    made = []
    def pairs(shape):
        made.append(shape)
        return expected(shape)
    monkeypatch.setattr(module, "_assemble_pairs", pairs)
    return made


def entry_bytes(count):
    return 2*(2*count)**2*8+72*count


def test_first_reused_and_uncached_assemblies_are_bit_identical():
    """K1, on the real quadrature; also the entry size the documentation states."""
    def solve():
        return assemble_harmonic_corner_half_space([TRIANGLE], width=W, height=H, panels_per_edge=16)
    start = harmonic_assembly_cache_info()
    first = solve()
    after_first = harmonic_assembly_cache_info()
    reused = solve()
    after_reuse = harmonic_assembly_cache_info()
    assert (after_first.entries, after_first.misses-start.misses, after_first.hits-start.hits) == (1, 1, 0)
    assert (after_reuse.entries, after_reuse.misses-start.misses, after_reuse.hits-start.hits) == (1, 1, 1)
    assert after_first.nbytes == after_reuse.nbytes == entry_bytes(first.geometry.panel_count)
    off = set_harmonic_assembly_cache_limits(entries=0)
    assert (off.entries, off.nbytes) == (0, 0)
    uncached = solve()
    assert harmonic_assembly_cache_info() == off
    reference = digest(first.coarse_matrix, first.matrix)
    assert digest(reused.coarse_matrix, reused.matrix) == reference
    assert digest(uncached.coarse_matrix, uncached.matrix) == reference
    assert (reused.quadrature_error, reused.reciprocity_error) == (first.quadrature_error, first.reciprocity_error)
    assert not np.shares_memory(first.matrix, reused.matrix)


def test_reused_assembly_does_not_hide_a_replaced_block(monkeypatch):
    """K3 end to end: the refusal of the existing test still fires after a kept assembly."""
    def solve():
        return assemble_harmonic_corner_half_space([TRIANGLE], width=W, height=H, panels_per_edge=16)
    solve()
    assert harmonic_assembly_cache_info().entries == 1
    def unresolved(*args, **kwargs): raise ValueError("reference refinement unresolved")
    monkeypatch.setattr(module, "_block", unresolved)
    with pytest.raises(ValueError, match="harmonic panel pair 0/0: reference refinement unresolved"):
        solve()
    assert harmonic_assembly_cache_info().entries == 1


def test_compact_assembler_shares_the_same_entry_point():
    import galerkin._laplace_corner_compact_harmonic_assembly as compact
    assert compact._assemble is module.assemble is module._assemble


def test_callers_own_writable_arrays(calls):
    """K2."""
    shape = geometry()
    first = module._assemble(shape)
    for array in first:
        assert array.flags.writeable
        array[:] = np.nan
    second = module._assemble(shape)
    third = module._assemble(shape)
    assert len(calls) == 1
    for got, want, other, changed in zip(second, expected(shape), third, first):
        np.testing.assert_array_equal(got, want)
        assert got.flags.writeable and other.flags.writeable
        assert not np.shares_memory(got, other) and not np.shares_memory(got, changed)
    second[0][0, 0] = -1
    np.testing.assert_array_equal(module._assemble(shape)[0], expected(shape)[0])


@pytest.mark.parametrize("name", KEY_FUNCTIONS)
def test_replaced_function_never_meets_an_older_entry(monkeypatch, name):
    """K3: each function the pair loop calls is part of the key."""
    made = []
    def pairs(shape):
        made.append(shape)
        return expected(shape)
    monkeypatch.setattr(module, "_assemble_pairs", pairs)
    shape = geometry()
    module._assemble(shape)
    module._assemble(shape)
    assert len(made) == 1
    with monkeypatch.context() as patch:
        if name == "_assemble_pairs":
            patch.setattr(module, name, lambda shape: (made.append(shape), expected(shape))[1])
        else:
            patch.setattr(module, name, lambda *args, **kwargs: pytest.fail("stand-in is not called"))
        module._assemble(shape)
        assert len(made) == 2
        module._assemble(shape)
        assert len(made) == 2
    module._assemble(shape)
    assert len(made) == 2 and harmonic_assembly_cache_info().entries == 2


def changed(name, change):
    shape = geometry()
    setattr(shape, name, change(getattr(shape, name)))
    return shape


def step(array):
    array = array.copy()
    array.flat[-1] = np.nextafter(array.flat[-1], np.inf) if array.dtype.kind == "f" else array.flat[-1]+1
    return array


FIELDS = ["normalized_anchors", "normalized_local_starts", "normalized_directions",
          "endpoint_ids", "exponents"]


@pytest.mark.parametrize("name", FIELDS)
@pytest.mark.parametrize("change", [
    step,
    lambda array: array.astype(np.float32 if array.dtype.kind == "f" else np.int32),
    lambda array: array.astype(array.dtype.newbyteorder()),
    lambda array: array.reshape(array.shape+(1,)),
    lambda array: -array if array.dtype.kind == "f" else array[::-1],
], ids=["one-step", "dtype", "byte-order", "shape", "sign-or-order"])
def test_any_difference_in_a_read_array_assembles_afresh(calls, name, change):
    """K4: equal values in another dtype, byte order or shape are a different key."""
    module._assemble(geometry())
    assert len(calls) == 1
    other = changed(name, change)
    module._assemble(other)
    assert len(calls) == 2
    module._assemble(other)
    module._assemble(geometry())
    assert len(calls) == 2 and harmonic_assembly_cache_info().entries == 2


def test_signed_zero_is_a_different_key(calls):
    """K4: the key is the bytes, not the value."""
    plus = changed("normalized_local_starts", lambda array: array*0.)
    minus = changed("normalized_local_starts", lambda array: array*-0.)
    assert np.array_equal(plus.normalized_local_starts, minus.normalized_local_starts)
    module._assemble(plus)
    module._assemble(minus)
    assert len(calls) == 2


@pytest.mark.parametrize("change", [
    lambda array: array.tolist(),
    lambda array: array.astype(object),
    lambda array: array.view(np.ma.MaskedArray),
], ids=["list", "object", "subclass"])
def test_other_array_types_are_never_kept(calls, change):
    """K4."""
    shape = changed("exponents", change)
    start = harmonic_assembly_cache_info()
    module._assemble(shape)
    module._assemble(shape)
    assert len(calls) == 2 and harmonic_assembly_cache_info() == start


def test_array_changed_in_place_is_a_new_key(calls):
    shape = geometry()
    module._assemble(shape)
    shape.normalized_directions[0, 0] += 1
    module._assemble(shape)
    assert len(calls) == 2


def test_failed_assembly_is_not_kept(monkeypatch):
    """K5."""
    state = {"fail": True, "calls": 0}
    def pairs(shape):
        state["calls"] += 1
        if state["fail"]:
            raise ValueError("harmonic panel pair 0/0: unresolved")
        return expected(shape)
    monkeypatch.setattr(module, "_assemble_pairs", pairs)
    shape = geometry()
    for _ in range(2):
        with pytest.raises(ValueError, match="unresolved"):
            module._assemble(shape)
    assert state["calls"] == 2 and harmonic_assembly_cache_info().entries == 0
    state["fail"] = False
    module._assemble(shape)
    module._assemble(shape)
    assert state["calls"] == 3 and harmonic_assembly_cache_info().entries == 1


def test_least_recently_used_entry_is_dropped_by_count(calls):
    """K6."""
    shapes = [geometry(seed) for seed in range(HARMONIC_ASSEMBLY_CACHE_ENTRIES+1)]
    for shape in shapes[:-1]:
        module._assemble(shape)
    module._assemble(shapes[0])
    module._assemble(shapes[-1])
    info = harmonic_assembly_cache_info()
    assert info.entries == HARMONIC_ASSEMBLY_CACHE_ENTRIES and len(calls) == len(shapes)
    assert info.nbytes == info.entries*entry_bytes(3)
    module._assemble(shapes[0])
    assert len(calls) == len(shapes)
    module._assemble(shapes[1])
    assert len(calls) == len(shapes)+1


def test_byte_limit_drops_and_refuses_entries(calls):
    """K6."""
    small, large = entry_bytes(3), entry_bytes(5)
    info = set_harmonic_assembly_cache_limits(max_bytes=2*small+large-1)
    assert (info.entry_limit, info.byte_limit) == (HARMONIC_ASSEMBLY_CACHE_ENTRIES, 2*small+large-1)
    first, second, big = geometry(0), geometry(1), geometry(2, count=5)
    module._assemble(first)
    module._assemble(second)
    assert harmonic_assembly_cache_info().nbytes == 2*small
    module._assemble(big)
    info = harmonic_assembly_cache_info()
    assert (info.entries, info.nbytes) == (2, small+large)
    module._assemble(second)
    module._assemble(big)
    assert len(calls) == 3
    module._assemble(first)
    assert len(calls) == 4
    info = set_harmonic_assembly_cache_limits(max_bytes=large-1)
    assert (info.entries, info.nbytes) == (1, small)
    module._assemble(big)
    module._assemble(big)
    assert len(calls) == 6 and harmonic_assembly_cache_info().nbytes == small


def test_lowering_the_entry_limit_drops_at_once(calls):
    """K6."""
    shapes = [geometry(seed) for seed in range(3)]
    for shape in shapes:
        module._assemble(shape)
    info = set_harmonic_assembly_cache_limits(entries=1)
    assert (info.entries, info.nbytes, info.entry_limit) == (1, entry_bytes(3), 1)
    module._assemble(shapes[2])
    assert len(calls) == 3


@pytest.mark.parametrize("limits", [dict(entries=0), dict(max_bytes=0)], ids=["entries", "bytes"])
def test_zero_limit_turns_reuse_off(calls, limits):
    """K6."""
    shape = geometry()
    module._assemble(shape)
    before = harmonic_assembly_cache_info()
    info = set_harmonic_assembly_cache_limits(**limits)
    assert (info.entries, info.nbytes) == (0, 0)
    for _ in range(2):
        for got, want in zip(module._assemble(shape), expected(shape)):
            np.testing.assert_array_equal(got, want)
    after = harmonic_assembly_cache_info()
    assert len(calls) == 3 and (after.entries, after.hits, after.misses) == (0, before.hits, before.misses)
    set_harmonic_assembly_cache_limits(entries=HARMONIC_ASSEMBLY_CACHE_ENTRIES,
                                       max_bytes=HARMONIC_ASSEMBLY_CACHE_BYTES)
    module._assemble(shape)
    module._assemble(shape)
    assert len(calls) == 4


def test_clear_releases_entries_and_keeps_limits(calls):
    """K6."""
    set_harmonic_assembly_cache_limits(entries=2, max_bytes=10**6)
    shape = geometry()
    module._assemble(shape)
    clear_harmonic_assembly_cache()
    info = harmonic_assembly_cache_info()
    assert (info.entries, info.nbytes, info.entry_limit, info.byte_limit) == (0, 0, 2, 10**6)
    module._assemble(shape)
    assert len(calls) == 2


@pytest.mark.parametrize("limits", [
    dict(entries=-1), dict(max_bytes=-1), dict(entries=True), dict(entries=1.5),
    dict(max_bytes="4"), dict(entries=2, max_bytes=2.**20),
])
def test_invalid_limits_are_refused_without_change(calls, limits):
    module._assemble(geometry())
    before = harmonic_assembly_cache_info()
    with pytest.raises(ValueError, match="non-negative integers"):
        set_harmonic_assembly_cache_limits(**limits)
    assert harmonic_assembly_cache_info() == before


def test_default_limits_hold_four_assemblies_at_the_panel_limit(calls):
    """K6: the documented bound, 4*(2*1024**2*8+72*512) bytes."""
    assert HARMONIC_ASSEMBLY_CACHE_ENTRIES == 4
    assert HARMONIC_ASSEMBLY_CACHE_BYTES == 4*entry_bytes(512) == 67_256_320
    for seed in range(5):
        module._assemble(geometry(seed, count=512))
    info = harmonic_assembly_cache_info()
    assert (info.entries, info.nbytes) == (4, HARMONIC_ASSEMBLY_CACHE_BYTES)


def test_concurrent_calls_return_their_own_matrices(monkeypatch):
    """K7."""
    made = []
    gate = threading.Barrier(8)
    def pairs(shape):
        made.append(shape)
        return expected(shape)
    monkeypatch.setattr(module, "_assemble_pairs", pairs)
    shapes = [geometry(seed, count=4+seed) for seed in range(6)]
    def work(index):
        gate.wait(timeout=30)
        results = []
        for turn in range(200):
            shape = shapes[(index+turn) % len(shapes)]
            coarse, fine = module._assemble(shape)
            want = expected(shape)
            results.append(np.array_equal(coarse, want[0]) and np.array_equal(fine, want[1]))
            coarse[:] = -1
            if index == 0 and turn % 50 == 49:
                clear_harmonic_assembly_cache()
            if index == 1 and turn % 40 == 39:
                set_harmonic_assembly_cache_limits(entries=1+turn % 4)
        return all(results)
    with ThreadPoolExecutor(8) as pool:
        assert all(pool.map(work, range(8)))
    set_harmonic_assembly_cache_limits(entries=HARMONIC_ASSEMBLY_CACHE_ENTRIES)
    info = harmonic_assembly_cache_info()
    assert info.entries <= HARMONIC_ASSEMBLY_CACHE_ENTRIES
    assert info.nbytes == sum(entry[3] for entry in module._cache.values())
    assert len(made) < 8*200
    for shape in shapes:
        for got, want in zip(module._assemble(shape), expected(shape)):
            np.testing.assert_array_equal(got, want)


def test_reordered_conductors_reuse_the_panel_blocks_bit_for_bit(monkeypatch):
    # Another order of the conductors is another matrix made of the same panel pairs. It is assembled from the kept
    # blocks without an integration, and equals the assembly with reuse off, which starts from no kept block and
    # integrates each distinct pair itself.
    from galerkin import laplace_corner_harmonic_interactions as interactions
    pair = [[(.4, .2), (.48, .2), (.48, .24), (.4, .24)], [(.52, .2), (.6, .2), (.6, .24), (.52, .24)]]
    one = pair[:1]

    def assembled(polygons):
        result = module.assemble_harmonic_corner_half_space(polygons, width=1., height=1., panels_per_edge=16)
        return result.coarse_matrix.tobytes(), result.matrix.tobytes()

    before = module.harmonic_assembly_cache_info()
    try:
        module.set_harmonic_assembly_cache_limits(entries=0)
        fresh = assembled(pair[::-1])
        assert not module._pair_blocks
        module.set_harmonic_assembly_cache_limits(entries=4)
        assembled(pair)
        held = len(module._pair_blocks)
        assert held > 0
        with monkeypatch.context() as patch:
            patch.setattr(interactions, '_rule', lambda *a: pytest.fail('integrated again'))
            patch.setattr(interactions, '_measure', lambda *a: pytest.fail('integrated again'))
            assert assembled(pair[::-1]) == fresh
        assert len(module._pair_blocks) == held
        module.set_harmonic_assembly_cache_limits(max_bytes=module.PAIR_BLOCK_BYTES)
        assert not module._pair_blocks
        assembled(one)
        assert not module._pair_blocks       # more than the byte limit: not kept after the assembly either
        module.set_harmonic_assembly_cache_limits(max_bytes=before.byte_limit)
        module.clear_harmonic_assembly_cache()
        assembled(one)
        assert module._pair_blocks
        module.clear_harmonic_assembly_cache()
        assert not module._pair_blocks
    finally:
        module.clear_harmonic_assembly_cache()
        module.set_harmonic_assembly_cache_limits(entries=before.entry_limit, max_bytes=before.byte_limit)
