# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc, not a gate: V7's Giesekus case on C3 at alpha 0.01, Wi 0.7 with rho = 1 kg/m^3, the density Becker et al.
used (V7 is judged at the registered rho = 0). One case per file; see test_viscoelastic_flow2d_cylinder.py."""
import pytest

from test_viscoelastic_flow2d_cylinder import _FRESH, case

ALPHA, WI = 0.01, 0.7


@pytest.mark.slow
def test_v7_post_hoc_density_of_the_reference(record_property):
    K = case("C3", WI, "giesekus", ALPHA, mass_density=1.0)
    record_property("K_rho_1", K)
    print("V7 post hoc rho = 1", ALPHA, "Wi", WI, "K", K, flush=True)
    rho0 = _FRESH.get(("C3", "giesekus", ALPHA, 0.0, WI))
    if rho0:
        print("V7 post hoc: K(rho 1) / K(rho 0) - 1", K / rho0 - 1)
