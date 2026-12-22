# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P7: Studio's plates-and-shells records against stored fixtures.

Pre-registered (fixed before implementation, 2026-12-22; never loosened): five record fixtures ((p1), (p2'), (p3),
(s1), (s2)), order-independent (each record is written from its own simcase.run); exact apart from solve results;
float64 within 1e-9 of its scale; float32 within 1e-6 of its largest entry; no fixture pins engine bits; each passes
under SkylakeX, Haswell, Sandybridge, Nehalem and Prescott with one thread; together under 1.5 MB.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_shell_fixtures as fx  # noqa: E402


@pytest.mark.parametrize("name", list(fx.NAMES))
def test_p7_the_record_matches_its_fixture(name):
    want = json.loads(fx.record_path(name).read_text(encoding="utf-8"))
    got = fx.fresh_record(name)
    problems, w64, w32 = fx.compare(got, want)
    print(f"P7 {name}: float64 {w64:.2e}, float32 {w32:.2e}")
    assert not problems, problems
    assert w64 <= fx.F64_TOL and w32 <= fx.F32_TOL, (w64, w32)


def test_p7_the_fixtures_are_small():
    total = sum(fx.record_path(name).stat().st_size for name in fx.NAMES)
    print(f"P7 fixtures: {total} bytes")
    assert total < 1_500_000, total
