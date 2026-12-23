# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The length check of V8 (viscoelastic-flow registration): the 4:1 contraction at Wi 1.0 with both channels 1.5
times as long (60 L and 75 L) changes L_c (amendment 3: on the upstream horizontal wall) by at most 0.005. Slow;
the case is described in test_viscoelastic_flow2d_contraction.py."""
import pytest

from test_viscoelastic_flow2d_contraction import _chain

pytestmark = pytest.mark.slow


def test_v8_length_check(record_property):
    base = _chain(1.0, [0.5, 1.0])[1.0]
    longer = _chain(1.5, [0.5, 1.0])[1.0]
    record_property("lengths", (base, longer))
    print("V8 length check: L_c", base, "longer domain", longer, "change", abs(longer - base))
    assert abs(longer - base) <= 0.005, (base, longer)
