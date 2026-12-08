# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The thermoelastic J registration's two rows that are not met, asserted as registered (they fail).

Kept outside the batch: (c1) free expansion within 1e-10 of the non-zero scales, and (c4) the combined load's J
against (K_I^2 + K_II^2)/E' within 2e-2 in plane strain. See test_fracture2d_thermal.py for the values and causes.
"""
import numpy as np
import pytest

from galerkin.fracture import crack_tip_integrals

from test_fracture2d import notch_disc
from test_fracture2d_thermal import (A, ALPHA, ANNULI, E, NU, effective, flux_integrals, flux_plate, flux_solve,
                                     free_expansion)


@pytest.mark.parametrize("h", [1 / 32, 1 / 64])
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c1_as_registered(h, plane):
    mesh = notch_disc(h)
    r = crack_tip_integrals(free_expansion(mesh, plane), mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane=plane, integration_annulus_radii=[(0.2, 0.6)])
    j_s, k_s = effective(plane) * (ALPHA * 100.0) ** 2, effective(plane) * ALPHA * 100.0
    assert max(abs(r.j_integral[0]) / j_s, abs(r.opening_stress_intensity_factor[0]) / k_s,
               abs(r.sliding_stress_intensity_factor[0]) / k_s) <= 1e-10


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c4_j_against_k_as_registered(plane):
    mesh = flux_plate(A / 64)
    both, traction = flux_solve(mesh, plane, shear=10e6)
    rb = flux_integrals(mesh, both, plane, [ANNULI[1]], traction)
    assert abs(rb.j_integral[0] - rb.energy_release_rate[0]) <= 2e-2 * abs(rb.j_integral[0])
