# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G7 of the non-Newtonian flow registration: the lid-driven cavity at Re = 100.

The power law with n = 1 (mu_r = K = 0.01 Pa s at 1 1/s, rho = 1, lid U = 1: Re = rho U^(2-n) L^n / K = 100),
solved through the quadrature-point path (a PowerLaw, not the Newtonian shortcut) on the 64 x 64 alternating-
diagonal mesh, against the only Ghia, Ghia & Shin (1982) Re 100 values already cited in this repository: the minimum
of u / U on the vertical centre line, -0.21090 at y = 0.4531 (tests/simcase/test_flow2d_navier_stokes.py), and
u(0.5, 0.5) / U = -0.20581 (tests/galerkin/reference_values/scikit-fem/navier_stokes_cavity_re100.json).
Registered: both within 0.02 U (amendment 1, item 8).

The power-law cases n = 0.5 and 1.5 are "registered, not met: no source": no published table was reachable and no
numbers are taken from memory; the non-Newtonian cavity is covered by G6 (test_crosscheck_skfem_non_newtonian).
"""
import numpy as np

import stokes_cases as cases
import galerkin.non_newtonian as nn

GHIA_MINIMUM, GHIA_Y, GHIA_CENTRE = -0.21090, 0.4531, -0.20581


def test_g7_newtonian_power_law_cavity_against_ghia(record_property):
    mesh = cases.box_mesh(1.0, 1.0, 64, 64)
    lid = lambda x, y: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)   # noqa: E731
    walls = {"top": lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0)}
    law = nn.PowerLaw(reference_dynamic_viscosity=0.01, reference_shear_rate=1.0, flow_behavior_index=1.0,
                      minimum_dynamic_viscosity=1e-5, maximum_dynamic_viscosity=10.0)
    result = nn.solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=1.0, prescribed_velocity=walls)
    assert result.continuation == ("target",) and result.iteration_count > 0     # the general path ran
    points = cases.p2_points(mesh, result.edges)
    line = np.isclose(points[:, 0], 0.5)
    k = int(np.argmin(result.velocity[line, 0]))
    minimum, at = float(result.velocity[line, 0][k]), float(points[line, 1][k])
    centre = float(result.velocity[np.flatnonzero(line & np.isclose(points[:, 1], 0.5))[0], 0])
    record_property("centre_line_minimum", [minimum, at])
    record_property("centre_velocity", centre)
    print("minimum", minimum, "at", at, "centre", centre)
    assert abs(minimum - GHIA_MINIMUM) <= 0.02 and abs(centre - GHIA_CENTRE) <= 0.02
