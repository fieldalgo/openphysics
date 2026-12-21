# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The meshloom acceptance record (docs/packages/meshloom/acceptance.md and its Korean page) against the pre-registered
3D plan (docs/packages/meshine/validation3d.md): each of the plan's rows V1-V37 appears exactly once in each language,
with the plan's gate, an allowed status, and the same status in both languages. Since the plan's amendment of
2026-12-21 the record has two scopes: meshloom version 1 (every row but V20 and V34-V37) and triangle-surface import
(V20 and V34-V37 only). Each scope's verdict says "accepted" only if every "yes" row of that scope is met."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "docs/packages/meshine/validation3d.md"
RECORDS = {"en": ROOT / "docs/packages/meshloom/acceptance.md",
           "ko": ROOT / "docs/locales/ko/pages/packages/meshloom/acceptance.md"}
STATUSES = {"met", "failed", "not evaluated", "reported", "not applicable"}
ROW = re.compile(r"^\| (V\d+) \|(.*)\|\s*$")
IMPORT_ROWS = ["V20", "V34", "V35", "V36", "V37"]
#: the headings of the two scopes, version 1 first
SCOPES = {"en": ("## meshloom version 1", "## Triangle-surface import"),
          "ko": ("## meshloom 버전 1", "## 삼각형 표면 import")}


def plan_gates():
    gates = {}
    for line in PLAN.read_text(encoding="utf-8").splitlines():
        m = ROW.match(line)
        if m:
            gates[m.group(1)] = m.group(2).split("|")[-1].strip()
    return gates


def record(lang):
    """(row, gate, status, scope) in page order; scope 0 is version 1, 1 the import, None before both headings."""
    rows, scope = [], None
    for line in RECORDS[lang].read_text(encoding="utf-8").splitlines():
        for k, heading in enumerate(SCOPES[lang]):
            if line.startswith(heading):
                scope = k
        m = ROW.match(line)
        if m:
            cells = [c.strip() for c in m.group(2).split("|")]
            status = re.fullmatch(r"`([^`]+)`", cells[1])
            rows.append((m.group(1), cells[0], status.group(1) if status else cells[1], scope))
    return rows


def test_the_plan_has_rows_v1_to_v37():
    assert list(plan_gates()) == [f"V{i}" for i in range(1, 38)]


def test_each_row_once_with_the_plan_s_gate_and_an_allowed_status():
    gates = plan_gates()
    for lang in RECORDS:
        rows = record(lang)
        assert sorted(r[0] for r in rows) == sorted(gates), lang
        assert len(rows) == len(gates), lang
        for vid, gate, status, _ in rows:
            assert gate == gates[vid], (lang, vid, gate, gates[vid])
            assert status in STATUSES, (lang, vid, status)


def test_both_languages_give_the_same_status_and_scope():
    assert [(r[0], r[2], r[3]) for r in record("en")] == [(r[0], r[2], r[3]) for r in record("ko")]


def test_the_scopes_split_as_amended():
    gates = plan_gates()
    for lang in RECORDS:
        rows = record(lang)
        assert [r[0] for r in rows if r[3] == 0] == [v for v in gates if v not in IMPORT_ROWS], lang
        assert [r[0] for r in rows if r[3] == 1] == IMPORT_ROWS, lang


def test_each_verdict_follows_the_yes_rows_of_its_scope():
    text = RECORDS["en"].read_text(encoding="utf-8")
    for scope, label in ((0, "Version 1"), (1, "Import")):
        yes = [status for _, gate, status, s in record("en") if s == scope and gate == "yes"]
        if all(status == "met" for status in yes):
            expected = "accepted"
        elif scope == 1 and all(status == "not evaluated" for status in yes):
            expected = "not evaluated"
        else:
            expected = "not accepted"
        verdicts = re.findall(rf"\*\*{label} verdict: ([a-z ]+)\.\*\*", text)
        assert verdicts == [expected], (label, verdicts, expected)
