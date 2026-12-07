# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""E2 at a/delta = 3: the pre-registered observed-order criterion, asserted as registered.

The stage-2 registration required observed orders >= 1.5 for R' and L' of the round wire between
neighbouring meshes of the series s = 1, 0.5, 0.35, 0.25, 0.18. Measured (2026-12-07): R 2.13,
2.37, 1.52, 0.40; X 1.35, 1.30, 1.20, 1.36. The criterion is NOT met, and this test fails on
purpose: it records the registered judgement unchanged rather than weakening it. It is kept in its
own file and commit at the tip of the branch so a batch can leave it out
(docs/packages/galerkin/eddy_current_3d.md, limits).
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.eddy_current3d import Conductor, region_conductivity, solve_eddy_current_3d
from magnetostatics3d_cases import faces_between, gmsh_command, wire_impedance_per_length, wire_mesh

SIGMA, A, B = 5.8e7, 0.01, 0.03
SERIES = (1.0, 0.5, 0.35, 0.25, 0.18)


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_wire_a_over_delta_3_observed_orders_as_registered():
    delta = A / 3.0
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    ref = wire_impedance_per_length(A, B, SIGMA, omega)
    r_err, x_err = [], []
    for s in SERIES:
        skin = delta / 4 * s
        mesh = wire_mesh(A, B, skin, skin, A / 3 * s, 1)
        term = (faces_between(mesh, "z0", 0, A), faces_between(mesh, "z1", 0, A))
        z = solve_eddy_current_3d(mesh, angular_frequency=omega,
                                  electrical_conductivity=region_conductivity(mesh, {"wire": SIGMA}),
                                  flux_walls=["z0", "z1", "side"],
                                  conductors=[Conductor("wire", term)]).impedance[0, 0] / skin
        r_err.append(abs(z.real / ref.real - 1))
        x_err.append(abs(z.imag / ref.imag - 1))
    h = np.array(SERIES)
    orders_r = np.log(np.array(r_err[:-1]) / np.array(r_err[1:])) / np.log(h[:-1] / h[1:])
    orders_x = np.log(np.array(x_err[:-1]) / np.array(x_err[1:])) / np.log(h[:-1] / h[1:])
    assert np.all(orders_r >= 1.5), f"R' orders {np.round(orders_r, 2)} below the registered 1.5"
    assert np.all(orders_x >= 1.5), f"L' orders {np.round(orders_x, 2)} below the registered 1.5"
