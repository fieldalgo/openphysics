# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The meshloom acceptance record (docs/packages/meshloom/acceptance.md and its Korean page) against the pre-registered
3D plan (docs/packages/meshine/validation3d.md): each of the plan's rows V1-V37 appears exactly once in each language,
with the plan's gate, an allowed status, and the same status in both languages; the page's verdict says "accepted"
only if every "yes" row is met."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "docs/packages/meshine/validation3d.md"
RECORDS = {"en": ROOT / "docs/packages/meshloom/acceptance.md",
           "ko": ROOT / "docs/locales/ko/pages/packages/meshloom/acceptance.md"}
STATUSES = {"met", "failed", "not evaluated", "reported", "not applicable"}
ROW = re.compile(r"^\| (V\d+) \|(.*)\|\s*$")


def plan_gates():
    gates = {}
    for line in PLAN.read_text(encoding="utf-8").splitlines():
        m = ROW.match(line)
        if m:
            gates[m.group(1)] = m.group(2).split("|")[-1].strip()
    return gates


def record(lang):
    rows = []
    for line in RECORDS[lang].read_text(encoding="utf-8").splitlines():
        m = ROW.match(line)
        if m:
            cells = [c.strip() for c in m.group(2).split("|")]
            status = re.fullmatch(r"`([^`]+)`", cells[1])
            rows.append((m.group(1), cells[0], status.group(1) if status else cells[1]))
    return rows


def test_the_plan_has_rows_v1_to_v37():
    assert list(plan_gates()) == [f"V{i}" for i in range(1, 38)]


def test_each_row_once_with_the_plan_s_gate_and_an_allowed_status():
    gates = plan_gates()
    for lang in RECORDS:
        rows = record(lang)
        assert [r[0] for r in rows] == list(gates), lang
        for vid, gate, status in rows:
            assert gate == gates[vid], (lang, vid, gate, gates[vid])
            assert status in STATUSES, (lang, vid, status)


def test_both_languages_give_the_same_status():
    assert [(r[0], r[2]) for r in record("en")] == [(r[0], r[2]) for r in record("ko")]


def test_the_verdict_follows_the_yes_rows():
    accepted = all(status == "met" for _, gate, status in record("en") if gate == "yes")
    text = RECORDS["en"].read_text(encoding="utf-8")
    assert ("**Verdict: accepted.**" in text) == accepted
    assert ("**Verdict: not accepted.**" in text) == (not accepted)
