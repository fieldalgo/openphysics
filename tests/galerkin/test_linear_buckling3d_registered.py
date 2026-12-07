# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear buckling: the registered clauses that are NOT met, asserted as written.

These tests fail. They hold the registration as it stands, in their own commit kept out of the
batch (no skip, no xfail); the clauses that pass are gated in test_linear_buckling3d.py. Measured
values and causes are in docs/packages/galerkin/linear_buckling3d.md.
"""
import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.linear_buckling3d import solve_linear_buckling_3d
from test_linear_buckling3d import B, E, L, NU, _clamp, column, plate


@pytest.mark.slow
@pytest.mark.parametrize("case, levels", [("a", (1, 2, 4, 8)), ("b", (1, 2, 4, 8))])
def test_registered_b1_observed_order_at_least_3(case, levels):
    # Measured 1.55 (a) and 2.00 (b): the clamped corner's singular stress limits P2.
    values = [column(case, n)[0].buckling_load_factor[0]*column(case, n)[1] if case == "b"
              else column(case, n)[0].buckling_load_factor[0] for n in levels]
    differences = np.abs(np.diff(values))
    assert np.log2(differences[-2]/differences[-1]) >= 3


def test_registered_b2_extrapolation_within_1e2_at_b_over_t_50():
    # Measured -1.54e-2.
    values = []
    for n in (4, 8, 16, 32):
        result, reference = plate(n, 0.002)
        values.append(result.buckling_load_factor[0])
    differences = np.abs(np.diff(values))
    order = np.log2(differences[-2]/differences[-1])
    assert abs((values[-1] + (values[-1] - values[-2])/(2**order - 1))/reference - 1) <= 1e-2


def test_registered_b3_load_proportionality_to_1e12():
    # Measured 3.2e-9: the rounding floor of a slender column's Rayleigh quotient.
    mesh = QuadraticMesh3D.from_mesh(box_mesh(B, B, L, 2, 2, 20))
    runs = [solve_linear_buckling_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh, "z0"),
                                     traction={"z1": [0.0, 0.0, -scale/(B*B)]}, mode_count=2).buckling_load_factor*scale
            for scale in (1.0, 2.5)]
    assert np.max(np.abs(runs[1]/runs[0] - 1)) <= 1e-12


def test_registered_b3_equal_lowest_pair_to_1e10():
    # Registration error: one reflection (x <-> y) does not force a degenerate pair; measured 3.7e-4.
    values = column("a", 2)[0].buckling_load_factor
    assert abs(values[1]/values[0] - 1) <= 1e-10
