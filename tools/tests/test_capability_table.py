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
    problems = table.check(_with(i, documents=()))
    assert len(problems) == 1
    assert problems[0].startswith("document type thermal.transient2d (simcase kind thermal.transient2d) is "
                                  "registered but in no row: add a Row(...) naming it to ROWS (tools/capability_table.py:")


def test_a_type_in_two_rows_and_an_unknown_type_are_reported():
    i = _index(lambda r: r.documents == ("thermal.steady3d",))
    problems = table.check(_with(i, documents=("thermal.steady3d", "thermal.transient2d", "thermal.steady4d")))
    line = table.source_lines()["rows"][i]
    assert any(p.startswith(f"tools/capability_table.py:{line}: row \"Steady heat conduction\" (3D) names document "
                            "type thermal.transient2d, which tools/capability_table.py:") for p in problems)
    assert any("names document type thermal.steady4d, which simcase.registry does not register" in p
               for p in problems)


def test_a_request_that_no_document_key_holds_is_reported():
    i = _index(lambda r: r.request == "results.fatigue")
    assert "`results.fatigue`" in table.render("en") and table.ROWS[i].documents == ()
    problem, = table.check(_with(i, request="results.no_such"))
    assert "names the document key results.no_such, which simcase's slot table does not hold" in problem


def test_an_unclassified_or_missing_galerkin_module_is_reported():
    i = _index(lambda r: r.engine == ("weak_form",))
    problems = table.check(_with(i, engine=("weak_form_missing",)))
    assert any(p.startswith("public module galerkin.weak_form (packages/galerkin/src/galerkin/weak_form.py) is in no "
                            "row") and "INFRASTRUCTURE (tools/capability_table.py:" in p for p in problems)
    assert any("names galerkin.weak_form_missing, but packages/galerkin/src/galerkin/weak_form_missing.py does not "
               "exist" in p for p in problems)


def test_a_module_both_in_a_row_and_infrastructure_is_reported():
    i = _index(lambda r: r.engine == ("weak_form",))
    problems = table.check(_with(i, engine=("weak_form", "solver")))
    assert any("names galerkin.solver, which INFRASTRUCTURE (tools/capability_table.py:" in p for p in problems)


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
        expected = sum(t in studio for t in row.documents + row.studio_keys)
        cell = table.studio_cell(row, studio)
        assert cell == ("no" if expected == 0 else "yes" if expected == len(row.documents + row.keys_of) else "partly")


def test_a_studio_route_missing_from_the_run_tables_is_reported(monkeypatch):
    sources = tuple(s for s in table.STUDIO_SOURCES if s[0] != "simcase.studio.shell_runs")
    monkeypatch.setattr(table, "STUDIO_SOURCES", sources)
    problems = table.check()
    for t in ("mechanics.plate2d", "mechanics.shell3d"):
        assert any(f"studio/shell_runs.py names document type {t}, which no run table in STUDIO_SOURCES" in p
                   for p in problems), t


def test_a_stale_page_is_reported(tmp_path, monkeypatch):
    page = tmp_path / "capabilities.md"
    page.write_text(f"# Capabilities\n\n{table.BEGIN}\n| stale |\n{table.END}\n", encoding="utf-8")
    monkeypatch.setitem(table.PAGES, "en", page)
    assert table.main(["--check"]) == 1


def test_a_page_on_another_windows_drive_gets_a_full_path(monkeypatch):
    def relpath(path, start):
        raise ValueError("path is on mount 'D:', start on mount 'C:'")
    monkeypatch.setattr(table.os.path, "relpath", relpath)
    target = table.ROOT / "docs" / "capabilities.md"
    assert table.relative(target, table.ROOT) == target.as_posix()


def test_a_capability_inside_another_rows_documents():
    i = _index(lambda r: r.engine == ("porous_acoustics",))
    assert table.ROWS[i].documents == () and table.ROWS[i].keys_of == ("acoustics.pressure3d", "acoustics.thermoviscous2d")
    line = next(l for l in table.render("en").splitlines() if "`porous_acoustics`" in l)
    assert "`acoustics.pressure3d`, `acoustics.thermoviscous2d`" in line and "Python only" not in line
    assert table.studio_cell(table.ROWS[i], table.studio_types()) == "partly"                 # the 2D page takes them, the 3D page does not
    assert any("studio_keys names thermal.steady3d" in p for p in table.check(_with(i, studio_keys=("thermal.steady3d",))))
    assert any("keys_of names thermal.steady4d" in p for p in table.check(_with(i, keys_of=("thermal.steady4d",))))
