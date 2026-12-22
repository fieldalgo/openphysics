# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The capability table agrees with the registry, galerkin's modules, Studio and the docs, and says so when not."""

from __future__ import annotations

import dataclasses
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import capability_table as table  # noqa: E402

pytest.importorskip("fastapi", reason="the Studio run tables need simcase[studio]")


def _index(predicate) -> int:
    return next(i for i, row in enumerate(table.ROWS) if predicate(row))


def _with(index: int, **changes) -> tuple:
    rows = list(table.ROWS)
    rows[index] = dataclasses.replace(rows[index], **changes)
    return tuple(rows)


def test_the_rows_agree_with_the_code_and_the_docs():
    assert table.check() == []


def test_the_pages_hold_the_rendered_tables():
    assert table.main(["--check"]) == 0


def test_a_registered_type_in_no_row_is_reported():
    i = _index(lambda r: r.documents == ("thermal.transient2d",))
    assert "thermal.transient2d (kind thermal.transient2d) is registered but in no row" in table.check(
        _with(i, documents=()))


def test_a_type_in_two_rows_and_an_unknown_type_are_reported():
    i = _index(lambda r: r.documents == ("thermal.steady3d",))
    problems = table.check(_with(i, documents=("thermal.steady3d", "thermal.transient2d", "thermal.steady4d")))
    assert any(p.startswith("thermal.transient2d is in rows") for p in problems)
    assert any("thermal.steady4d is not a registered document type" in p for p in problems)


def test_an_unclassified_or_missing_galerkin_module_is_reported():
    i = _index(lambda r: r.engine == ("weak_form",))
    problems = table.check(_with(i, engine=("weak_form_missing",)))
    assert "galerkin.weak_form is in no row and not listed as infrastructure" in problems
    assert any("galerkin has no module weak_form_missing" in p for p in problems)


def test_a_module_both_in_a_row_and_infrastructure_is_reported():
    i = _index(lambda r: r.engine == ("weak_form",))
    problems = table.check(_with(i, engine=("weak_form", "solver")))
    assert "galerkin.solver is both in a row and listed as infrastructure" in problems


def test_a_missing_validation_page_or_heading_is_reported():
    i = _index(lambda r: r.engine == ("fsi",))
    problems = table.check(_with(i, validation="docs/packages/galerkin/fsi.md#no-such-heading"))
    assert any("fsi.md has no heading #no-such-heading" in p for p in problems)
    problems = table.check(_with(i, validation="docs/packages/galerkin/no_such_page.md"))
    assert any("no_such_page.md does not exist" in p for p in problems)


def test_the_studio_column_follows_the_run_tables():
    studio = table.studio_types()
    from simcase.studio.run_kinds import RUN_KINDS

    assert set(RUN_KINDS) <= studio
    for row in table.ROWS:
        expected = sum(t in studio for t in row.documents)
        cell = table.studio_cell(row, studio)
        assert cell == ("no" if expected == 0 else "yes" if expected == len(row.documents) else "partly")


def test_a_stale_page_is_reported(tmp_path, monkeypatch):
    page = tmp_path / "capabilities.md"
    page.write_text(f"# Capabilities\n\n{table.BEGIN}\n| stale |\n{table.END}\n", encoding="utf-8")
    monkeypatch.setitem(table.PAGES, "en", page)
    assert table.main(["--check"]) == 1
