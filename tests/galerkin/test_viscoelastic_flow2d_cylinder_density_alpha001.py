# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc, not a gate: V7's Giesekus chain on C3 at alpha = 0.01 with rho = 1 kg/m^3, the density Becker et al. used
(V7 is judged at the registered rho = 0). Slow (about 1 h alone)."""
import pytest

from test_viscoelastic_flow2d_cylinder import (BECKER_M3, ETA_P, ETA_S, K_REF, V6B_MEASURED, _CACHE, chain,  # noqa: F401
                                               cylinder_mesh, drag)
import galerkin.viscoelastic_flow2d as ve
import viscoelastic_flow2d_cases as vc


@pytest.mark.slow
def test_v7_post_hoc_density_of_the_reference(record_property):
    alpha = 0.01
    """Post hoc, not a gate: Becker et al. used rho = 1 kg/m^3; the same chain on C3 with rho = 1 measures the size
    of that difference in conditions (V7 is judged at the registered rho = 0)."""
    previous, out = None, {}
    for Wi in BECKER_M3[alpha]:
        mesh = cylinder_mesh("C3")
        record = ve.Giesekus(polymer_viscosity=ETA_P, relaxation_time=Wi, mobility_factor=alpha)
        walls, inflow = vc.cylinder_conditions(record, ETA_S)
        previous = ve.solve_viscoelastic_flow(mesh, model=record, solvent_viscosity=ETA_S, mass_density=1.0,
                                              prescribed_velocity=walls, inflow_conformation=inflow,
                                              initial_state=previous)
        out[Wi] = drag(previous)
        print("V7 post hoc rho = 1", alpha, "Wi", Wi, "K", out[Wi], flush=True)
    record_property("K_rho_1", out)
    rho0 = _CACHE.get(("C3", "giesekus", alpha), {})
    if rho0:
        print("V7 post hoc: K(rho 1) / K(rho 0) - 1", {Wi: out[Wi] / rho0[Wi][0] - 1 for Wi in out if Wi in rho0})
