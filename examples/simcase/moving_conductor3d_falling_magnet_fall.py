# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The fall of the magnet through the copper pipe, from em.moving_conductor3d's drag.

The kind solves steady motion only. The fall in time is its drag F(v) used in Newton's law for the magnet,

    n m z'' = n m g - F(z'),   z(0) = z'(0) = 0,   until z = 1.7 m (the pipe's length),

which holds while the pipe wall's L/R time (0.54 ms) is short against the time the speed takes to settle (6-7 ms).
F(v) is the drag at 0.25, 0.5, 1 and 2 times the measured speed, interpolated linearly between those speeds,
through 0 below the slowest and extrapolated linearly above the fastest.

    python examples/simcase/moving_conductor3d_falling_magnet_fall.py            # the stored drags
    python examples/simcase/moving_conductor3d_falling_magnet_fall.py --solve    # solve the n = 1 example at the four
                                                                                 # speeds first (about 9 min each,
                                                                                 # 8.7 GB, one thread)
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

EXAMPLE = Path(__file__).with_name("moving_conductor3d_falling_magnet.json")
MASS, G, PIPE_LENGTH = 0.006, 9.81, 1.7                       # kg per magnet, m/s^2, m
#: {n magnets: (the measured fall time in s, speeds in m/s, the solved drags |F_z| in N)}
STORED = {
    1: (22.9, (0.0185, 0.037, 0.074, 0.148),
        (0.01873178809321849, 0.03746348811650512, 0.07492629206816233, 0.14984719263441484)),
    2: (26.7, (0.016, 0.032, 0.064, 0.128),
        (0.03437883754699189, 0.0687575643749476, 0.13751425283077973, 0.27502153786526295)),
    3: (23.7, (0.018, 0.036, 0.072, 0.144),
        (0.046828032088462854, 0.09365594171405038, 0.1873107278162984, 0.37461150746775845)),
}
SAMPLE_TIMES = (0.01, 0.03, 0.1)


def drag_law(speeds, drags):
    """F(v): linear between the speeds, through 0 below the slowest, linear beyond the fastest."""
    sp, dr = np.r_[0.0, speeds], np.r_[0.0, drags]

    def F(v):
        if v <= sp[-1]:
            return float(np.interp(v, sp, dr))
        return float(dr[-1] + (dr[-1] - dr[-2]) / (sp[-1] - sp[-2]) * (v - sp[-1]))
    return F


def fall(mass, speeds, drags, length=1.7, g=9.81):
    """{"T": the time to reach z = length, "v_T": the speed there, "samples": {t: (v, z)} at SAMPLE_TIMES and T}."""
    from scipy.integrate import solve_ivp
    F = drag_law(speeds, drags)

    def bottom(t, y):
        return y[0] - length
    bottom.terminal, bottom.direction = True, 1
    sol = solve_ivp(lambda t, y: [y[1], g - F(y[1]) / mass], (0.0, 1e3), [0.0, 0.0], rtol=1e-10, atol=1e-12,
                    events=bottom, t_eval=SAMPLE_TIMES)
    T = float(sol.t_events[0][0])
    zT, vT = (float(x) for x in sol.y_events[0][0])
    samples = {t: (float(sol.y[1][i]), float(sol.y[0][i])) for i, t in enumerate(SAMPLE_TIMES)}
    samples[T] = (vT, zT)
    return {"T": T, "v_T": vT, "samples": samples}


def linear_exact(k, mass, t, g=9.81):
    """(v, z) at t for the linear drag F = k v from rest: v = v_T (1 - e^(-t/tau)), z = v_T (t - tau (1 - e^(-t/tau)))."""
    vT, tau = mass * g / k, mass / k
    return vT * (1 - math.exp(-t / tau)), vT * (t - tau * (1 - math.exp(-t / tau)))


def solve_drags(speeds):
    """The n = 1 example's drag |F_z| at each speed (one steady solve each)."""
    from simcase import Document, run
    out = []
    for v in speeds:
        d = json.loads(EXAMPLE.read_text(encoding="utf-8"))
        d["physics"]["fall"]["motion"]["pipe"]["translation"]["velocity"][2] = f"{v:.12g} m/s"
        out.append(abs(float(run(Document.from_dict(d), verbose=False).lorentz_force[0][2])))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--solve", action="store_true", help="solve the n = 1 example at the four speeds first")
    args = parser.parse_args()
    for n, (T_meas, speeds, drags) in STORED.items():
        if args.solve:
            if n != 1:
                continue
            drags = solve_drags(speeds)
        f = fall(n * MASS, speeds, drags, PIPE_LENGTH, G)
        print(f"n = {n}: T_pred {f['T']:.2f} s (measured {T_meas} s, {f['T'] / T_meas - 1:+.1%}), "
              f"terminal speed {f['v_T'] * 100:.2f} cm/s")


if __name__ == "__main__":
    main()
