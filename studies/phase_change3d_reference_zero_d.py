# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The lumped bodies A5 and A6 of galerkin.phase_change3d: the 0D backward Euler recursions of a lumped body, and the step size.
Body: 1 cm cube (V/A = 1e-2/6 m), c = 2e6 J/(m^3 K) in both phases, L = 3e8 J/m^3, mushy 268.15-273.15 K (linear),
start 278.15 K. A5: convection h = 10 W/(m^2 K), T_amb 253.15 K. A6: radiation eps = 0.9, T_amb = 200 K.
'200 steps to full freezing' is fixed here, before any engine result: t_end = 1.1 x the time at which the continuous
lumped ODE V dH/dt = -A q(T) reaches the solidus enthalpy (H = 0), computed with Radau at rtol 1e-12; then 200 equal
steps of t_end / 200. The recursion V (H_n - H_{n-1})/dt = -A q(T(H_n)) is solved per step by bisection to 1e-14 of
the enthalpy range. Outputs per step: mean liquid fraction f_0D and temperature T_0D. NumPy/SciPy only."""
import json, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.constants import Stefan_Boltzmann as SIGMA

c, L, Ts, Tl, T0 = 2e6, 3e8, 268.15, 273.15, 278.15
VA = 1e-2 / 6
Hl = c * (Tl - Ts) + L


def H_of(T):
    if T <= Ts:
        return c * (T - Ts)
    if T < Tl:
        return (c + L / (Tl - Ts)) * (T - Ts)
    return Hl + c * (T - Tl)


def T_of(H):
    if H <= 0:
        return Ts + H / c
    if H < Hl:
        return Ts + H / (c + L / (Tl - Ts))
    return Tl + (H - Hl) / c


def f_of(H):
    return min(max(H / Hl, 0.0), 1.0)          # (T - Ts)/(Tl - Ts) in the mushy range


CASES = {"A5": lambda T: 10.0 * (T - 253.15), "A6": lambda T: 0.9 * SIGMA * (T ** 4 - 200.0 ** 4)}


def case(name):
    q = CASES[name]
    H0 = H_of(T0)
    ev = lambda t, y: y[0]
    ev.terminal = True
    sol = solve_ivp(lambda t, y: [-q(T_of(y[0])) / VA], (0, 1e9), [H0], method="Radau", rtol=1e-12, atol=1e-6,
                    events=ev)
    t_freeze = float(sol.t_events[0][0])
    t_end = 1.1 * t_freeze
    dt = t_end / 200
    H, rows = H0, [dict(t=0.0, f=f_of(H0), T=T0)]
    lo, hi = H_of(150.0), H0 + 1.0
    for n in range(1, 201):
        g = lambda x, Hp=H: VA * (x - Hp) / dt + q(T_of(x))
        H = brentq(g, lo, hi, xtol=1e-14 * (hi - lo), rtol=1e-15, maxiter=500)
        rows.append(dict(t=n * dt, f=f_of(H), T=T_of(H)))
    return dict(t_freeze=t_freeze, t_end=t_end, steps=200, rows=rows)


if __name__ == "__main__":
    out = {name: case(name) for name in CASES}
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    for name, o in out.items():
        print(f"{name}: continuous freezing time {o['t_freeze']:.6f} s, t_end {o['t_end']:.6f} s; "
              f"f at steps 50/100/200: {o['rows'][50]['f']:.6f} {o['rows'][100]['f']:.6f} {o['rows'][200]['f']:.6f}; "
              f"T at 200: {o['rows'][200]['T']:.6f} K")
