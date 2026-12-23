# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d: the interface load at interface nodes that also lie on another fluid face (default run).

Registered before the fix (2026-12-23):
- A, the plug: a solid plug in the floor of a fluid box at rest under a uniform pressure p, its top (the interface)
  flush with the floor, its sides on rollers. The fluid's force on the solid is p A exactly (relative 1e-10) and every
  interface vertex's u_y is the closed form of confined compression within 1e-6 relative; at p = 10 Pa, at
  p = 1e5 Pa (large displacement) and with every length times 1e-3. The residual load gave 1 + 2/(3n) p A, n cells
  per metre: the floor's share at the interface's edge nodes went to the solid.
- Q: the exact Couette + Poiseuille flow of a duct over a solid floor; the fluid's interface P2 forces equal the
  consistent load of the exact traction at every interface node (edges on the inflow, the outflow and the slip
  sides included) within 1e-10 of the largest nodal load.
"""
import pytest

import fsi3d_cases as c3


@pytest.mark.parametrize("p,scale", [(10.0, 1.0), (1e5, 1.0), (10.0, 1e-3)])
def test_a_the_plug_takes_exactly_p_a(p, scale, record_property):
    out, _result = c3.run_plug_3d(2, p=p, scale=scale)
    record_property("load_ratio", out["load_ratio"])
    record_property("worst_uy_error", out["worst_uy_error"])
    assert abs(out["load_ratio"] - 1) <= 1e-10, out
    assert out["worst_uy_error"] <= 1e-6, out


def test_q_couette_poiseuille_load_at_every_interface_node(record_property):
    out = c3.couette_poiseuille_load(2)
    for key in ("worst_error", "inner_error", "edge_error", "flow_error"):
        record_property(key, out[key])
    assert out["flow_error"] <= 1e-10, out
    assert out["edge_nodes"] > 0
    assert out["worst_error"] <= 1e-10, out
