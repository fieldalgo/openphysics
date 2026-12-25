# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the 3D reacting-species verification: the 2D V1 Danckwerts reactor reproduced on a box.

Registration S1 with amendment 1 item 2: the box 0.1 x 0.005 x 0.005 m, box_mesh levels (32, 2, 2), (64, 4, 4) and
(128, 8, 8) (all three directions refined together), faces other than x0 natural, u = (1e-3, 0, 0) m/s,
k = 1e-2 1/s, Pe 1 and 10 (Da 1), inlet x0 by MassTransfer(u, 1). Gates: the exit ratio against the closed form
(Wehner and Wilhelm 1956, refsol.reacting_species.danckwerts_reactor) <= 1e-3 at (128, 8, 8); the L2 order in
[1.85, 2.15] over the 3 levels; the 3D minus the 2D exit ratio (the V1 strips (32, 2), (64, 4), (128, 8)) at equal
h <= the larger of their two errors. Runs at the shipped Newton tolerance; the closures are reported (S4 judges them
at 1e-12).
"""
import numpy as np
import pytest

from species_transport3d_cases import S1_LEVELS, closure_share, exit_mean, l2_error, orders, s1_run, s1_run_2d


@pytest.mark.parametrize("peclet", [1.0, 10.0])
def test_s1_danckwerts_reactor_on_a_box(peclet, record_property):
    l2, exit3, exit2, closures = [], [], [], []
    exact = None
    for level in S1_LEVELS:
        mesh, result, ref = s1_run(peclet, level)
        c = result.concentration["A"]
        l2.append(l2_error(mesh, c, ref.concentration))
        exit3.append(exit_mean(mesh, c))
        e2, exact = s1_run_2d(peclet, level)
        exit2.append(e2)
        closures.append(closure_share(result.balance["A"]))
    err3 = [abs(e - exact) / exact for e in exit3]
    err2 = [abs(e - exact) / exact for e in exit2]
    difference = [abs(a - b) / exact for a, b in zip(exit3, exit2)]
    record_property("l2", l2)
    record_property("l2_orders", orders(l2).tolist())
    record_property("exit_errors_3d", err3)
    record_property("exit_errors_2d", err2)
    record_property("exit_3d_minus_2d", difference)
    record_property("closures", closures)
    print(f"\nS1 Pe={peclet}: L2 {l2}, orders {orders(l2)}; exit 3D {err3}, 2D {err2}, |3D - 2D| {difference}; "
          f"closures {closures}")
    assert err3[-1] <= 1e-3
    assert np.all((orders(l2) >= 1.85) & (orders(l2) <= 2.15)), orders(l2)
    assert all(d <= max(a, b) for d, a, b in zip(difference, err3, err2)), (difference, err3, err2)
