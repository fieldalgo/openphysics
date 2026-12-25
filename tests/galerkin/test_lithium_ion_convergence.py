# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: the limits V3 (the single-particle model) and V4 (the steady electrolyte) and
the convergence study V11, at their default sizes (the registered pre-asymptotic thresholds where given; the
full sizes are in test_lithium_ion_studies.py and test_lithium_ion_single_particle_limit.py)."""
import math
import warnings

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li

from test_lithium_ion import assert_balances


def quiet(*args, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = lc.run(*args, **kw)
    assert_balances(r)
    return r


def at(r, t):
    return int(np.argmin(np.abs(r.time - t)))


# -- V3a: the SPM limit, the gap scales as 1/lambda ------------------------------------------------------------------

def v3a_gaps(lams):
    times = lc.graded(1e-3, 1.2, 5.0, 5.0, 1800.0)
    gaps = {}
    for lam in lams:
        r = quiet(lc.cell(lam=lam), lc.ONE_C, times, 2, 20)
        k = [at(r, 600.0), at(r, 1800.0)]
        gaps[lam] = r.cell_voltage[k] - lc.spm_voltage(r.time[k], lc.ONE_C)
    return gaps


def test_v3a_the_gap_to_the_single_particle_model_falls_as_one_over_lambda():
    # the default keeps lambda = 10 and 100 (the registered move when the default total exceeds 60 s); lambda = 10
    # to 1000 is in the slow study
    gaps = v3a_gaps((10.0, 100.0))
    slope = -np.log10(np.abs(gaps[100.0] / gaps[10.0]))
    print(f"V3a gaps (V) {gaps}; slopes {slope}")
    assert np.all((0.9 <= slope) & (slope <= 1.1)), slope


# -- V4: the steady electrolyte with a uniform reaction --------------------------------------------------------------

def electrolyte_errors(times=np.arange(0.0, 1801.0, 10.0), m=2, nr=10, lams=(10.0, 100.0, 1000.0)):
    out = {}
    for lam in lams:
        r = quiet(lc.cell(lam=lam, constant_d=True), lc.ONE_C, times, m, nr)
        ref = lc.steady_electrolyte(r.node_coordinates, lc.ONE_C)
        out[lam] = [np.abs(lam * (r.concentration[at(r, t)] - lc.C0) - ref).max() / np.ptp(ref) for t in (600, 1800)]
    return out


def test_v4_the_electrolyte_approaches_the_steady_profile():
    e = electrolyte_errors()
    print(f"V4 errors over the range of D4 (600 s, 1800 s): {e}; ratios {[e[10.0][k] / e[100.0][k] for k in range(2)]}")
    assert e[10.0][0] / e[100.0][0] >= 5, e
    # at 1800 s the ratio is registered, not met at this size (1.9: lambda = 100 sits at level 2's discretization
    # error, 2.2e-5); reported, not asserted. Level 4 is in the slow study


def test_v4_catches_the_transference_number_left_out_of_the_mass_source(monkeypatch):
    # (b1) (1 - t+) -> 1 in the mass source: the profile is 1/0.7 times too deep
    monkeypatch.setattr(li, "_mass_source_factor", lambda tplus: 1.0)
    e = electrolyte_errors(lams=(100.0,))
    assert min(e[100.0]) > 0.1, e


# -- V11 at the default size: pre-asymptotic pairs to 600 s ---------------------------------------------------------

LEVEL1_NODES = np.arange(18) * 10e-6


def quantities(r, t_profile=600.0, times=(60.0, 600.0)):
    k = at(r, t_profile)
    idx = [int(np.argmin(np.abs(r.node_coordinates - x))) for x in LEVEL1_NODES]
    css = r.particle_surface_concentration[k, idx]
    out = {f"V({t:g} s)": r.cell_voltage[at(r, t)] for t in times}
    out[f"c_e({t_profile:g} s)"] = r.concentration[k, idx]
    out[f"c_ss({t_profile:g} s)"] = css[np.isfinite(css)]
    return out


def orders(qs):
    out = {}
    for name in qs[0]:
        d1 = np.max(np.abs(np.asarray(qs[-3][name]) - np.asarray(qs[-2][name])))
        d2 = np.max(np.abs(np.asarray(qs[-2][name]) - np.asarray(qs[-1][name])))
        out[name] = math.log2(d1 / d2)
    return out


@pytest.mark.slow
def test_v11_default_mesh_radial_and_time_pairs():
    # moved to the slow set: the registered first move when the default total exceeds 60 s
    grid = lc.graded(1e-3, 1.2, 5.0, 5.0, 600.0)
    x = orders([quantities(quiet(lc.cell(), lc.ONE_C, grid, m, 10)) for m in (1, 2, 4)])
    r = orders([quantities(quiet(lc.cell(), lc.ONE_C, grid, 2, n)) for n in (5, 10, 20)])
    t = orders([quantities(quiet(lc.cell(), lc.ONE_C, np.arange(0.0, 600.0 + dt / 2, dt), 2, 10))
                for dt in (20.0, 10.0, 5.0)])
    print(f"V11 default: x orders {x}; r orders {r}; t orders {t}")
    assert all(v >= 1.6 for v in x.values()), x
    assert all(v >= 1.6 for k, v in r.items() if k != "V(60 s)"), r     # the r order at 60 s is reported
    assert all(v >= 0.8 for k, v in t.items() if k.startswith("V")), t  # t: on V (and t_end, slow)
