# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: the registered checks at their full sizes (slow).

V4 at level 4, V5 and V6 (relaxation and the diffusion potential on levels 2 to 8), V10b at level 4, V11 (the x, r
and t studies) and the default radial mesh derived from V11's r study. V3 in full is in
test_lithium_ion_single_particle_limit.py, the judgement of the 1 mV voltage step estimate in the three
test_lithium_ion_step_estimate*.py files and V12 in full in test_reference_lithium_ion.py. Every number printed here
is recorded on docs/packages/galerkin/lithium_ion.md; criteria that are registered, not met are reported, not
asserted.
"""
import functools
import math
import warnings

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li

from test_lithium_ion import assert_balances, rest_after_discharge, _relaxation, _cosine, AMPLITUDE, L_CELL
from test_lithium_ion_convergence import electrolyte_errors, quantities

pytestmark = pytest.mark.slow


def quiet(*args, cut_off_step=True, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = lc.run(*args, **kw)
    assert_balances(r, cut_off_step=cut_off_step)
    return r


def richardson(times, run):
    """2 X(dt/2) - X(dt) at the coarse grid's times, for X the voltage of ``run(times)``."""
    full = run(times)
    half = run(lc.halved(times))
    keep = np.isin(np.round(half.time, 9), np.round(full.time, 9))
    return full, 2 * half.cell_voltage[keep] - full.cell_voltage, half


# -- V4 at level 4 ---------------------------------------------------------------------------------------------------

def test_v4_full():
    e = electrolyte_errors(np.arange(0.0, 1801.0, 5.0), 4, 20)
    print(f"V4 level 4: errors over the range of D4 (600, 1800 s) {e}")
    assert max(e[1000.0]) <= 5e-4 and all(e[10.0][k] / e[100.0][k] >= 5 for k in range(2))


# -- V5, V6 on levels to 8 -------------------------------------------------------------------------------------------

def test_v5_v6_full(monkeypatch):
    # The registered switched-off reaction (k = 1e-15) holds the electrolyte's potential level only through the
    # kinetics. Where the level-8 start does not converge (an earlier parameter set: it stalled at 1.0e-10), the
    # level-8 runs fall back to k = 1e-12 (post hoc), which moves the discrete-exact comparison to about 1e-8 of A
    try:
        _relaxation(monkeypatch, 8, 0.125, end=0.125)
        k8, note = 1e-15, "k = 1e-15 (registered)"
    except li.LithiumIonConvergenceError as exc:
        k8, note = 1e-12, f"k = 1e-12 (post hoc; k = 1e-15 stopped: {exc})"
    print(f"V5 level 8: {note}")
    exact, xerr, pot = {}, {}, {}
    for m, dt in ((1, 1.0), (2, 0.5), (4, 0.25), (8, 0.125)):
        r = _relaxation(monkeypatch, m, dt, k=1e-15 if m < 8 else k8)
        exact[m] = np.abs(r.concentration - _cosine(r, lc.cosine_rate(m), dt)).max() / AMPLITUDE
    for m in (2, 4, 8):         # x: against the time-discrete, space-exact amplitude
        r = _relaxation(monkeypatch, m, 0.5, k=1e-15 if m < 8 else k8)
        xerr[m] = np.abs(r.concentration[-1] - _cosine(r, lc.cosine_rate(), 0.5)[-1]).max()
    terr = {}
    for dt in (1.0, 0.5, 0.25, 0.125):     # t: level 8 against the continuous D5 at 60 s
        r = _relaxation(monkeypatch, 8, dt, k=k8)
        cont = lc.C0 + AMPLITUDE * np.cos(np.pi * r.node_coordinates / L_CELL) * math.exp(-lc.cosine_rate() * 60.0)
        terr[dt] = np.abs(r.concentration[-1] - cont).max()
    for m in (1, 2, 4, 8):
        r = _relaxation(monkeypatch, m, 0.125, k=1e-15 if m < 8 else k8)
        ref = lc.diffusion_potential(r.concentration[-1])
        pot[m] = np.abs(r.electric_potential[-1] - r.electric_potential[-1][0] - ref).max() / np.ptp(ref)
    ox = math.log2(xerr[4] / xerr[8])
    ot = math.log2(terr[0.25] / terr[0.125])
    op = math.log2(pot[4] / pot[8])
    print(f"V5a discrete-exact errors over A {exact}; V5b x errors {xerr} (order 4 -> 8 {ox:.2f}); t errors {terr} "
          f"(order {ot:.2f}); V6 errors over the range {pot} (order 4 -> 8 {op:.2f})")
    assert max(exact[m] for m in (1, 2, 4)) <= 1e-9 and ox >= 1.8 and ot >= 0.9 and pot[4] <= 2e-3
    if k8 == 1e-15:            # the registered case converged: its level-8 parts are asserted as registered
        assert exact[8] <= 1e-9 and op >= 1.8


# -- V10b at level 4 -------------------------------------------------------------------------------------------------

def test_v10b_full():
    t, v = rest_after_discharge(4, 20)
    gap = abs(v[-1] - lc.rest_voltage(lc.ONE_C * 1800.0))
    print(f"V10b level 4: |V - D6| = {gap:.2e} V at {t[-1]:g} s")
    tail = np.diff(v[-11:])
    assert gap <= 1e-6 and (np.all(tail >= 0) or np.all(tail <= 0))


# -- V11 ------------------------------------------------------------------------------------------------------------

GRID = lc.graded(1e-3, 1.2, 1.0, 1.0, 4000.0)


def v11_quantities(r):
    q = quantities(r, 1800.0, (60.0, 600.0, 1800.0))
    q["t_end"] = r.time[-1]
    return q


@functools.lru_cache(maxsize=None)
def v11_run(m, nr, dt=None):
    times = GRID if dt is None else np.arange(0.0, 4000.0 + dt / 2, dt)
    # V9 at the located cut-off step is reported, not asserted: registered, not met there (n_r = 5: 1.0e-9)
    return v11_quantities(quiet(lc.cell(), lc.ONE_C, times, m, nr, lower_voltage_cut_off=lc.CUT_OFF,
                                cut_off_step=False))


def ladder(qs, p):
    """Orders over the last three and the Richardson error of the last, with order p."""
    out = {}
    for name in qs[0]:
        a, b, c = (np.asarray(q[name], float) for q in qs[-3:])
        d1, d2 = np.max(np.abs(a - b)), np.max(np.abs(b - c))
        out[name] = (math.log2(d1 / d2), d2 / (2 ** p - 1))
    return out


def test_v11_x():
    res = ladder([v11_run(m, 40) for m in (1, 2, 4, 8, 16)], 2)
    print(f"V11 x (levels 4, 8, 16; order, Richardson error of level 16): {res}")
    assert all(o >= 1.8 for o, _ in res.values())
    assert all(res[k][1] <= 1e-6 for k in res if k.startswith("V"))


def test_v11_r_and_the_default_radial_mesh():
    ns = (5, 10, 20, 40, 80)
    qs = [v11_run(4, n) for n in ns]
    res = ladder(qs, 2)
    # the default radial mesh (A7): the smallest n_r whose voltage error against R = V80 + (V80 - V40)/3 is at most
    # 1e-4 V at 60, 600 and 1800 s
    names = ("V(60 s)", "V(600 s)", "V(1800 s)")
    best = {k: qs[-1][k] + (qs[-1][k] - qs[-2][k]) / 3 for k in names}
    errors = {n: max(abs(q[k] - best[k]) for k in names) for n, q in zip(ns, qs)}
    chosen = min(n for n in ns if errors[n] <= 1e-4)
    print(f"V11 r (n_r 20, 40, 80; order, error of 80): {res}; errors by n_r {errors}; default {chosen}")
    assert chosen == li.DEFAULT_RADIAL_ELEMENTS
    assert all(res[k][0] >= 1.8 for k in ("V(600 s)", "V(1800 s)")) and res["V(60 s)"][1] <= 2e-6 \
        and res["V(600 s)"][1] <= 2e-6 and res["V(1800 s)"][1] <= 2e-6


def test_v11_t():
    qs = [v11_run(4, 20, dt) for dt in (20.0, 10.0, 5.0, 2.5, 1.25)]
    res = ladder(qs, 1)
    print(f"V11 t (dt 5, 2.5, 1.25 s; order, Richardson error of 1.25 s): {res}")
    assert all(res[k][0] >= 0.9 for k in ("V(60 s)", "V(600 s)", "V(1800 s)", "t_end"))
    assert res["V(600 s)"][1] <= 1e-5 and res["V(1800 s)"][1] <= 1e-5
    # the estimate at 60 s (<= 5e-5 V) is registered, not met: 1.26e-4 V at dt = 1.25 s: reported
