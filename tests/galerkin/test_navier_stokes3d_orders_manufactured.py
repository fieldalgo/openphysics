# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes: the registered V1 convergence orders of the manufactured (M) case.

Finest-pair orders >= 2.8 / 1.8 / 1.8 (velocity L2, H1 seminorm, pressure L2) at n = 2, 4, 8; the same gates at
n = 2, 4, 8, 16 only when OPENPHYSICS_NS3D_HEAVY=1 (CI does not run those rows). The cases and the registration are
in test_navier_stokes3d.py and docs/packages/galerkin/navier_stokes3d.md.
"""
import pytest

from test_navier_stokes3d import HEAVY, orders_case, solve_m


@pytest.mark.parametrize("rho", [1.0, 20.0])
def test_v1_manufactured_orders(rho, record_property):
    orders_case(solve_m, rho, (2, 4, 8), record_property, f"v1_m_rho{rho:g}")


if HEAVY:
    @pytest.mark.parametrize("rho", [1.0, 20.0])
    def test_v1_manufactured_orders_to_n16(rho, record_property):
        orders_case(solve_m, rho, (2, 4, 8, 16), record_property, f"v1_m_rho{rho:g}_n16")
