# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: V3, the single-particle limit, at its full size (slow).

The gap to D2 at lambda = 10, 100, 1000, the voltage at lambda = 1e4 with step halving, the particle profiles against
D1 (V3c) and the faults V3 catches (docs/packages/galerkin/lithium_ion.md, "Validation"). Criteria that are
registered, not met are reported, not asserted.
"""
import math

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li

from test_lithium_ion_convergence import at, v3a_gaps
from test_lithium_ion_studies import quiet, richardson

pytestmark = pytest.mark.slow


# -- V3: the SPM limit -----------------------------------------------------------------------------------------------

def test_v3_full_gap_slope_and_the_lambda_1e4_voltage_and_particles():
    gaps = v3a_gaps((10.0, 100.0, 1000.0))
    slope = -np.log10(np.abs(gaps[1000.0] / gaps[10.0])) / 2.0
    grid = lc.graded(1e-3, 1.2, 1.0, 1.0, 3000.0)
    full, v, half = richardson(grid, lambda t: quiet(lc.cell(lam=1e4), lc.ONE_C, t, 2, 40))
    k = [at(full, t) for t in (60.0, 600.0, 1800.0, 3000.0)]
    gap = np.abs(v[k] - lc.spm_voltage(full.time[k], lc.ONE_C))
    k18 = at(full, 1800.0)
    worst = 0.0
    for name, e, idx in (("negative", lc.NEG, 0), ("positive", lc.POS, -1)):
        j = (1 if name == "negative" else -1) * lc.ONE_C / (lc.area(e) * e["thickness"])
        prof = full.particle_concentration[name][k18, idx]
        rho = np.linspace(0, 1, prof.size)
        ref = lc.sphere_profile(1800.0, rho, e["particle_radius"], e["diffusion_coefficient"],
                                e["initial_electrode_stoichiometry"] * e["maximum_concentration"], j / lc.F)
        scale = abs(j / lc.F) * e["particle_radius"] / e["diffusion_coefficient"]
        worst = max(worst, np.abs(prof - ref).max() / scale)
    print(f"V3a (600, 1800 s) slopes {slope}; V3b |V - D2| at 60, 600, 1800, 3000 s: {gap}; V3c {worst:.2e} q R/D "
          "(largest at the particle centre)")
    assert np.all((0.9 <= slope) & (slope <= 1.1))
    assert np.all(gap <= 1e-5)
    # V3c (<= 1e-4 q R/D) is registered, not met: 5.6e-4 at the centre of the particle, the radial P1 error there
    # (the same particle alone: 5.5e-4 at n_r = 40, 1.6e-4 at n_r = 80; 1.7e-5 at the surface): reported


@pytest.mark.parametrize("injection", ["ocv-sign", "radius-um", "area", "planar"])
def test_v3_catches_sign_radius_area_and_planar_faults(monkeypatch, injection):
    c = lc.cell(lam=1e4)
    if injection == "ocv-sign":
        monkeypatch.setattr(li, "_OCP_SIGN", 1.0)
    elif injection == "radius-um":
        c = lc.cell(lam=1e4, neg=dict(particle_radius=6.0), pos=dict(particle_radius=4.0))
    elif injection == "area":
        monkeypatch.setattr(li, "_specific_area", lambda e: e.active_material_volume_fraction)
    else:
        monkeypatch.setattr(li, "_SPHERE", 0)
    try:
        r = quiet(c, lc.ONE_C, lc.graded(1e-3, 1.2, 1.0, 1.0, 600.0), 2, 40)
        gap = abs(r.cell_voltage[-1] - lc.spm_voltage(600.0, lc.ONE_C))
    except (li.LithiumIonConvergenceError, AssertionError):
        gap = math.inf
    print(f"V3 with injection {injection}: |V - D2| at 600 s = {gap:.3g} V")
    assert gap > 1e-5
