# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""T1 of galerkin.transient_navier_stokes3d's solver="gmres" on TB n = 8 (4 steps of T/16), split from
test_transient_navier_stokes3d_gmres.py so that each file runs in under two minutes; gates and the registered, not
met pressure clause as described there."""
import pytest

import test_transient_navier_stokes3d_gmres as t1

pytest.importorskip("pyamg")


def test_t1_agreement_with_the_direct_solve_tb_n8(record_property):
    t1.test_t1_agreement_with_the_direct_solve("TB n8 4 x T/16", record_property)
