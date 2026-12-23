# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Crack-tip J and K with a thermal strain: two narrower measurements registered after the first registration's
(c1) and (c4) plane-strain rows were not met. Those rows stay not met; these do not replace them.

R1, the slit limit of free expansion. T1 of test_fracture2d_thermal.py (the notched disc, theta = -100 K,
annulus (0.2R, 0.6R)) at notch widths delta/R = 1e-9, 1e-10, 1e-11, both planes, h = R/32 and R/64. For each
of J/J_s, K_I/K_s and K_II/K_s (signed), the least-squares line a + b delta/R through the three widths; the
intercept a, the slit's value, must be at most 1e-10 in all 12 cells. On a finite notch, plane-strain J is not
zero: free expansion keeps sigma_zz = -E alpha theta, and the uniform zz energy density times the slant of the
lower face's first segment at the tip gives J = W delta, which is the slope b, not the intercept. The fault
injection (the solver's thermal load scaled by 1 + 1e-3, the reported stress kept with the result's own
alpha) must move an intercept above 1e-10 in every plane and mesh.

R4, J against K with loads that add. T4 (h_tip = a/64, annulus (0.2a, 0.6a)) with the remote shear reversed,
tau = -10 MPa, so that the thermal and the shear K_II have the same sign: linearity of K at most 1e-10, and
|J - (K_I^2 + K_II^2)/E'| / |J| at most 2e-2, both planes. Of the registered injections (the thermal terms'
factor -1, 2, 0), -1 and 0 are caught and asserted here; 2 is not caught in plane strain: it
raises J and (K_I^2 + K_II^2)/E' almost alike. test_fracture2d_thermal.py's (c2) and (c3) catch that fault.
"""
import numpy as np
import pytest

import galerkin.fracture as fracture
import galerkin.thermoelasticity as thermoelasticity
import test_fracture2d
import test_fracture2d_thermal as tt
from galerkin.fracture import crack_tip_integrals

NOTCHES = (1e-9, 1e-10, 1e-11)
R1_LIMIT, LINEARITY, J_AGAINST_K = 1e-10, 1e-10, 2e-2
TAU = -10e6


def r1_intercepts(plane, h, monkeypatch):
    values = []
    for notch in NOTCHES:
        monkeypatch.setattr(test_fracture2d, "NOTCH", notch)
        mesh = test_fracture2d.notch_disc(h)
        r = crack_tip_integrals(tt.free_expansion(mesh, plane), mesh, position=(0.0, 0.0),
                                crack_direction=(1.0, 0.0), youngs_modulus=tt.E, poisson_ratio=tt.NU, plane=plane,
                                integration_annulus_radii=[(0.2, 0.6)])
        j_s = tt.effective(plane) * (tt.ALPHA * 100.0) ** 2
        k_s = tt.effective(plane) * tt.ALPHA * 100.0
        values.append((r.j_integral[0] / j_s, r.opening_stress_intensity_factor[0] / k_s,
                       r.sliding_stress_intensity_factor[0] / k_s))
    values = np.array(values)
    return {q: float(np.polyfit(NOTCHES, values[:, i], 1)[1]) for i, q in enumerate(("J", "K_I", "K_II"))}


@pytest.mark.parametrize("h", [1 / 32, 1 / 64])
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_r1_the_slit_limit_of_free_expansion_is_zero(plane, h, monkeypatch):
    intercepts = r1_intercepts(plane, h, monkeypatch)
    assert max(abs(a) for a in intercepts.values()) <= R1_LIMIT, intercepts


@pytest.mark.parametrize("h", [1 / 32, 1 / 64])
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_r1_an_inconsistent_thermal_load_is_caught(plane, h, monkeypatch):
    original = thermoelasticity._thermal_load
    monkeypatch.setattr(thermoelasticity, "_thermal_load", lambda *args: (1 + 1e-3) * original(*args))
    intercepts = r1_intercepts(plane, h, monkeypatch)
    assert max(abs(a) for a in intercepts.values()) > R1_LIMIT, intercepts


@pytest.fixture(scope="module")
def plate64():
    return tt.flux_plate(tt.A / 64)


def r4(plate, plane):
    out = {}
    for name, kw in (("thermal", {}), ("shear", {"thermal": False, "shear": TAU}), ("sum", {"shear": TAU})):
        result, traction = tt.flux_solve(plate, plane, **kw)
        out[name] = tt.flux_integrals(plate, result, plane, [tt.ANNULI[1]], traction)
    return out


def j_against_k(r):
    return abs(r.j_integral[0] - r.energy_release_rate[0]) / abs(r.j_integral[0])


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_r4_loads_that_add_keep_j_and_k_consistent(plate64, plane):
    r = r4(plate64, plane)
    assert (r["thermal"].sliding_stress_intensity_factor[0] > 0) == (r["shear"].sliding_stress_intensity_factor[0] > 0)
    s = r["sum"]
    scale = max(abs(s.opening_stress_intensity_factor[0]), abs(s.sliding_stress_intensity_factor[0]))
    for name in ("opening_stress_intensity_factor", "sliding_stress_intensity_factor"):
        total = getattr(s, name)[0]
        assert abs(total - getattr(r["thermal"], name)[0] - getattr(r["shear"], name)[0]) <= LINEARITY * scale
    assert j_against_k(s) <= J_AGAINST_K


@pytest.mark.parametrize("factor", [-1.0, 0.0])
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_r4_injections_that_are_caught(plate64, plane, factor, monkeypatch):
    monkeypatch.setattr(fracture, "_THERMAL_TERM", factor)
    assert j_against_k(r4(plate64, plane)["sum"]) > J_AGAINST_K
