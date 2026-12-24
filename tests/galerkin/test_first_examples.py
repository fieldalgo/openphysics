# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first Python block of the pages a to e of docs/packages/galerkin runs as printed, and every Korean page holds the
same code. The rules and the exceptions are in first_examples_cases.py; the pages f to z are in
test_first_examples_f_to_z.py."""
import pytest

from first_examples_cases import (COMMANDS, KOREAN, LEFT_OUT, NEEDS, ON_MAIN, PAGES, SLOW, WITHOUT_KOREAN_CODE, execute,
                                  first_block, runs, tokens)


@pytest.mark.parametrize("name", runs("a", "e"))
def test_the_first_example_runs_as_printed(name, tmp_path, monkeypatch, request):
    execute(name, tmp_path, monkeypatch, request.config)


def test_the_lists_name_pages_with_an_example():
    assert COMMANDS | set(SLOW) | set(ON_MAIN) | set(NEEDS) | WITHOUT_KOREAN_CODE <= set(PAGES)
    assert len(runs("a", "e")) + len(runs("f", "z")) == len(PAGES) - len(LEFT_OUT)      # every page is in one file


@pytest.mark.parametrize("name", sorted(set(PAGES) - WITHOUT_KOREAN_CODE))
def test_the_korean_page_holds_the_same_code(name):
    assert tokens(first_block(KOREAN / f"{name}.md")) == tokens(first_block(PAGES[name]))
