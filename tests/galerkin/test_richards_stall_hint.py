# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: a refusal names air_entry_head where Newton stops at saturation in a van Genuchten-Mualem soil
with n < 2 (registered before the code: the lab study openphysics-galerkin-richards2d, stall-hint.md).

- H1: a loam column forced to fail near saturation (one iteration: not a stall) does not name it (addendum 1, the
  stall condition, post hoc after AE16 of the air-entry gates); H2: the same in sand (n 2.68) does not; the stall
  itself is D1.
- The n < 1.2 hint of amendment 3 is unchanged (its gate is in test_richards_amendment3.py); D1, the real stall, is
  in tests/simcase/test_richards2d_review_atmospheric.py (AK21).
"""
import numpy as np
import pytest

import richards_cases as rc
from galerkin.richards import RichardsConvergenceError, VanGenuchtenMualem, solve_richards

LOAM = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                          van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=0.2496 / 86400)
SAND = VanGenuchtenMualem(residual_water_content=0.045, saturated_water_content=0.43, van_genuchten_alpha=14.5,
                          van_genuchten_exponent=2.68, saturated_hydraulic_conductivity=7.128 / 86400)


def refused(soil):
    mesh = rc.strip(1.0, 10)
    with pytest.raises(RichardsConvergenceError) as info:
        solve_richards(mesh, soil=soil, gravity_direction=(0.0, -1.0), time=np.array([0.0, 3600.0]),
                       initial_pressure_head=-0.01,
                       inward_volumetric_flux={"top": 10 * soil.saturated_hydraulic_conductivity},
                       iteration_limit=1, step_halvings=0)
    return str(info.value)


def test_h1_a_cut_off_iteration_is_not_a_stall():
    assert "air_entry_head" not in refused(LOAM)


def test_h2_no_hint_for_a_soil_with_n_above_2():
    assert "air_entry_head" not in refused(SAND)
