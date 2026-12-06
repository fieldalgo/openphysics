# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The copied volume references of the grounded corner-panel tests equal the benchmark's Results tables.

``tests/galerkin/grounded_corner/evidence/volume-references.json`` holds v and U_vol of the 28
microstrip and coupled-microstrip face entries of ``benchmarks/panel_edge_currents_volume.md``, so
the installed-wheel suite (which does not ship ``benchmarks/``) can read them. This source-tree
check fails when the table and the copy differ.
"""
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "benchmarks" / "panel_edge_currents_volume.md"
COPY = ROOT / "tests" / "galerkin" / "grounded_corner" / "evidence" / "volume-references.json"
CASES = ("microstrip", "coupled microstrip")


def table_rows():
    rows, section = [], None
    for line in TABLE.read_text(encoding="utf-8").splitlines():
        if line.startswith("### "):
            section = line[4:].strip()
        m = re.match(r"\| (\d) (bottom|right|top|left) \((\d), (\d)\) \|(.*)", line)
        if m and section in CASES:
            cells = [c.strip() for c in m.group(5).split("|")]
            rows.append(dict(case=section, conductor=int(m.group(1)), face=m.group(2),
                             entry=[int(m.group(3)), int(m.group(4))],
                             v_per_m=float(cells[2]), u_vol_per_m=float(cells[3].split()[0])))
    return rows


def test_copied_references_equal_the_benchmark_tables():
    copy = json.loads(COPY.read_text(encoding="utf-8"))
    assert copy["schema"] == "openphysics.panel-edge-volume-references/1"
    assert copy["source"] == "benchmarks/panel_edge_currents_volume.md"
    rows = table_rows()
    assert len(rows) == 28
    assert copy["rows"] == rows
