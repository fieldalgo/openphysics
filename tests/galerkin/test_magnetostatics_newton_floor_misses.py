# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered Newton floor gates that miss, asserted as registered (keep out of the batch).

- C1 light N1: k = 1 stops by the 1e-10 criteria with its last two residuals both at about 2.2e-16.
- C1 light N3: the last two residuals' ratio is 0.0103 (> 1e-2).
- C3 light N2: the 0.5 x start's linkage differs by 2.8e-10 (> 1e-11).
- H1: stops by the 1e-10 criteria (floor ratio 244); the 0.5 x start's energy differs by 7.6e-11.
- H3: the 0.5 x start's energy differs by 1.9e-10.
- H4: stops by the 1e-10 criteria (floor ratio 744).
Do not change the numbers here; the passing gates are in test_magnetostatics_newton_floor.py.
"""
import pytest

import test_magnetostatics_newton_floor as floor


def test_c_light_n1(monkeypatch, record_property):
    floor.check_floor_n1_slab_light(monkeypatch, record_property)


def test_c_light_n2(monkeypatch, record_property):
    floor.check_floor_n2_coax_curved_light(monkeypatch, record_property)


def test_c_light_n3(monkeypatch, record_property):
    floor.check_floor_n3_solenoid_light(monkeypatch, record_property)


@pytest.mark.parametrize("case", ["H1", "H3", "H4"])
def test_holdout_misses(case, monkeypatch, record_property):
    floor.test_holdout(case, monkeypatch, record_property)
