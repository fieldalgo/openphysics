# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/first_release_numbers.py finds each stated number, and names a stale one.

It does not compare the pages with today's counts: those change with almost every change that lands,
and the version-change PR corrects them.
"""

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import first_release_numbers as tool  # noqa: E402


def stated():
    english = tool.page(tool.ENGLISH)
    numbers = {}
    for what, (sentence, _) in tool.SENTENCES.items():
        before, after = (re.escape(part) for part in sentence.split("{}"))
        found = re.findall(rf"{before}(\d+){after}", english)
        assert len(found) == 1, what
        numbers[what] = int(found[0])
    return numbers


def test_the_pages_state_the_same_numbers():
    assert tool.disagreements(stated()) == []


@pytest.mark.parametrize("what", tool.SENTENCES)
def test_a_changed_count_is_reported_for_both_pages(what):
    numbers = stated()
    numbers[what] += 1
    errors = tool.disagreements(numbers)
    states = 2 + sum(name == what for name, _, _ in tool.ELSEWHERE)
    assert len(errors) == states and all(f"{what}: counted {numbers[what]}" in error for error in errors)


def test_every_number_is_counted():
    pytest.importorskip("fastapi")
    numbers = tool.counts()
    assert set(numbers) == set(tool.SENTENCES) and all(number > 0 for number in numbers.values())
