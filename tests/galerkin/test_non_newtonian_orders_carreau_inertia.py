# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G4 of the non-Newtonian flow registration, case 'carreau_rho10': convergence orders on the manufactured solution of
non_newtonian_mms (velocity L2 >= 2.8, velocity H1 >= 1.8, pressure L2 >= 1.8 on the last two pairs of 8, 16, 32, 64).
One case per file to keep each file under the suite's per-file time limit."""
from non_newtonian_mms import check_orders


def test_g4_manufactured_orders(record_property):
    check_orders('carreau_rho10', record_property)
