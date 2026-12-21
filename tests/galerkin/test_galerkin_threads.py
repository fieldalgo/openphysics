# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Opt-in worker threads (``OPENPHYSICS_GALERKIN_THREADS``) leave every result bit for bit unchanged.

The corner solves split their assembly into fixed independent units (128-row blocks of the
constant half-space matrices, 512-pair chunks of the near constant pairs, one unit per power
panel, the two interpolation degrees, the two ground-series orders) and assign the units'
results in input order, so the thread count changes only the timing. The checks compare every
array of the results at 1, 2, 3 and 8 threads, and the helper's ordering, refusals and fallbacks.
"""
import dataclasses
import threading

import numpy as np
import pytest

from galerkin.core import threads as _parallel
from galerkin.laplace_boundary import solve_grounded_corner_rectangle_edges as grounded
from galerkin.laplace_two_ground import solve_two_ground_corner_rectangle_edges as two_ground

MM, T = 1e-3, 35e-6


def rect(x0, y0, width):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + T], [x0, y0 + T]])


def arrays(result, prefix=''):
    for field in dataclasses.fields(result):
        value = getattr(result, field.name)
        if dataclasses.is_dataclass(value):
            yield from arrays(value, prefix + field.name + '.')
        else:
            yield prefix + field.name, np.asarray(value)


def assert_bit_identical(a, b):
    for (name, x), (_, y) in zip(arrays(a), arrays(b), strict=True):
        assert x.dtype == y.dtype and x.shape == y.shape and x.tobytes() == y.tobytes(), name


PAIR = [rect(2.6 * MM, .2 * MM, .3 * MM), rect(3.1 * MM, .2 * MM, .3 * MM)]
NEAR = [rect(.6 * MM, .2 * MM, .3 * MM), rect(1.1 * MM, .2 * MM, .3 * MM)]  # 2 mm box: wall boxes
SOLVES = {
    'grounded pair, three stages': lambda: grounded(PAIR, width=6 * MM, height=3 * MM, panels_per_edge=32),
    'grounded pair near the walls, two stages': lambda: grounded(
        NEAR, width=2 * MM, height=1.2 * MM, panels_per_edge=16, extrapolation_stages=2),
    'two-ground corner pair': lambda: two_ground(
        [rect(2.6 * MM, .4 * MM, .3 * MM), rect(3.1 * MM, .4 * MM, .3 * MM)], width=6 * MM, height=1 * MM,
        panels_per_edge=16),
}


@pytest.mark.parametrize('name', list(SOLVES))
def test_thread_counts_give_bit_identical_results(name, monkeypatch):
    monkeypatch.delenv(_parallel.VARIABLE, raising=False)
    serial = SOLVES[name]()
    for count in ('2', '3', '8'):
        monkeypatch.setenv(_parallel.VARIABLE, count)
        assert_bit_identical(serial, SOLVES[name]())


def test_default_is_one_thread_and_values_are_parsed(monkeypatch):
    monkeypatch.delenv(_parallel.VARIABLE, raising=False)
    assert _parallel.thread_count() == 1
    for value, expected in (('1', 1), (' 4 ', 4), ('64', 64)):
        monkeypatch.setenv(_parallel.VARIABLE, value)
        assert _parallel.thread_count() == expected
    monkeypatch.setenv(_parallel.VARIABLE, 'auto')
    assert 1 <= _parallel.thread_count() <= 64
    for value in ('0', '65', '-2', 'two', '1.5'):
        monkeypatch.setenv(_parallel.VARIABLE, value)
        with pytest.raises(ValueError, match='OPENPHYSICS_GALERKIN_THREADS'):
            _parallel.thread_count()


def test_results_keep_input_order_on_worker_threads(monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, '4')
    names = set()

    def work(item):
        names.add(threading.current_thread().name)
        return item * item
    assert _parallel.ordered_map(work, range(50)) == [i * i for i in range(50)]
    assert threading.main_thread().name not in names


def test_the_first_failure_in_input_order_is_raised(monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, '4')

    def work(item):
        if item in (3, 7):
            raise ValueError(f'unit {item}')
        return item
    with pytest.raises(ValueError, match='unit 3'):
        _parallel.ordered_map(work, range(10))


def test_webassembly_runs_serially(monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, '4')
    monkeypatch.setattr(_parallel.sys, 'platform', 'emscripten')
    main = threading.main_thread()
    assert _parallel.ordered_map(lambda item: threading.current_thread() is main, range(5)) == [True] * 5


def test_a_refused_thread_runs_everything_serially(monkeypatch):
    monkeypatch.setenv(_parallel.VARIABLE, '4')

    class Refusing:
        def __init__(self, count):
            pass

        def submit(self, function, item):
            raise RuntimeError("can't start new thread")

        def shutdown(self, wait=True, cancel_futures=False):
            pass
    monkeypatch.setattr(_parallel, 'ThreadPoolExecutor', Refusing)
    assert _parallel.ordered_map(lambda item: item + 1, range(5)) == [1, 2, 3, 4, 5]
