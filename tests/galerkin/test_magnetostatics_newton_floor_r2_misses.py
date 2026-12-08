# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The second Newton floor registration's holdout miss, asserted as registered (keep out of the batch).

- H5d (P2 straight-edged coax, b = 3.5 mm): H5-b misses (errors 5.5e-4 / 4.2e-4 against P1 / 10 =
  1.6e-4 / 1.9e-4); every other item passes.
Do not change the numbers here; the passing cases are in test_magnetostatics_newton_floor_r2.py.
"""
import test_magnetostatics_newton_floor_r2 as r2


def test_h5d(record_property):
    r2.test_h5("H5d", record_property)
