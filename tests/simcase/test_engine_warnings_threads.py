# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.engine_warnings.collecting`` when several runs go at once, as in Studio, whose runs solve in threads."""
from __future__ import annotations

import threading
import warnings
from concurrent.futures import ThreadPoolExecutor

import pytest

from simcase.engine_warnings import collecting


class Doc:
    """What ``collecting`` uses of a document."""

    def __init__(self):
        self.data, self.diagnostics, self.si = {"physics": {"p": {}}}, [], None

    @property
    def said(self) -> list:
        return [d.message for d in self.diagnostics]


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_two_runs_that_overlap_keep_their_warnings_apart():
    """The first to start ends first: with one hook set and restored by each run, the second lost its warnings and the first's
    hook stayed for the rest of the process."""
    shown, filters = warnings.showwarning, list(warnings.filters)
    one, two, second_open, first_closed = Doc(), Doc(), threading.Event(), threading.Event()

    def first():
        with collecting(one):
            assert second_open.wait(10)
            warnings.warn("of the first", stacklevel=1)
        first_closed.set()

    def second():
        with collecting(two):
            second_open.set()
            assert first_closed.wait(10)
            warnings.warn("of the second", stacklevel=1)

    with ThreadPoolExecutor(2) as pool:
        for job in [pool.submit(first), pool.submit(second)]:
            job.result(20)
    assert one.said == ["UserWarning: of the first"] and two.said == ["UserWarning: of the second"]
    assert warnings.showwarning is shown and list(warnings.filters) == filters


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_a_warning_from_a_worker_thread_belongs_to_the_only_run():
    doc = Doc()
    with collecting(doc), ThreadPoolExecutor(1) as pool:
        pool.submit(warnings.warn, "of a worker").result(10)
    assert doc.said == ["UserWarning: of a worker"]


def test_a_run_inside_a_run_gives_its_warning_to_both_and_then_to_the_caller():
    outer, inner = Doc(), Doc()
    with pytest.warns(UserWarning, match="^deep$") as caught:
        with collecting(outer):
            with collecting(inner):
                warnings.warn("deep", stacklevel=1)
    assert inner.said == outer.said == ["UserWarning: deep"] and len(caught) == 1


def test_it_records_when_the_run_raises():
    doc = Doc()
    with pytest.warns(UserWarning, match="before"), pytest.raises(ValueError, match="stopped"):
        with collecting(doc):
            warnings.warn("before", stacklevel=1)
            raise ValueError("stopped")
    assert doc.said == ["UserWarning: before"]
