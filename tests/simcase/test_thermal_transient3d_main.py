# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient3d`` TH3 and TH3t (main-only): a heater pulse in a bar against its Fourier series.

Check (fixed before measuring; docs/packages/simcase/thermal_transient3d.md): the bar 0.05 x 0.05 x
0.2 m on the meshine.extrude route, z0 and z1 at 300 K (the initial temperature too), the sides
insulated, k = 2 W/(m K), C = 1000 J/(m^3 K), Q = 1000 W/m^3 on 1-3 s, dt = 1/16 s to 7 s, at
h = 0.05, 0.025 and 0.0125 m. The reference is the one-dimensional series of
docs/packages/galerkin/transient_heater_3d.md, written out here: for odd n, lambda_n = (k/C)(n pi/L)^2,
a = clamp(t - 1, 0, 2), b = max(t - 3, 0) and
A_n(t) = [4Q / (C n pi lambda_n)] [1 - exp(-lambda_n a)] exp(-lambda_n b), theta = sum A_n sin(n pi z/L).
The full-history error, max over every time and node of |T - 300 K - theta|, is at most 6 % of the
peak of theta at h = 0.0125 m, and decreases from 0.05 to 0.025 to 0.0125 m. The "decreasing" clause
failed on its first measurement (2.3955 %, 0.4508 %, 0.7437 %) and is recorded as FAILED (HQ decision
2026-11-29-openphysics-thermal-transient3d-th3-after-result); the test prints it and gates the 6 % clause.

TH3t (fixed before measuring; HQ decision 2026-11-29-openphysics-thermal-transient3d-th3-after-result):
the same bar at h = 0.0125 m with the pulse on 0.5-2.5 s instead, on [0, 3.5] s at dt = 1/8, 1/16 and
1/32 s (29, 57 and 113 times), against the same series for that window: the full-history error
decreases with dt, and the observed order log2(e(1/16) / e(1/32)) is at least 0.8.

TH3 and TH3t are defined only with OPENPHYSICS_GEOMETRY3D_FULL=1 (no skip): the geometry3d-full job
runs them on main pushes and manual dispatch and checks in its JUnit report that they ran. The file is
self-contained, so that job can run it from a copy outside the checkout. One check runs everywhere, so
the file always reports a result (the installed-test runner requires one per file): the series with the
source on for good tends to the exact steady profile Q z (L - z) / (2k), within 1e-9 of its peak. It
checks the reference, not the kind.
"""

import os

import numpy as np

from simcase import Document, run

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
K, C, Q, L = 2.0, 1000.0, 1000.0, 0.2
TIMES = [i / 16 for i in range(113)]                    # 0 to 7 s
SIZES = (0.05, 0.025, 0.0125)
#: regression guards (measured 2026-11-29 on Linux x86-64, the pinned environment): TH3's error over the
#: peak at the three sizes, TH3t's at the three steps, and TH3t's order from 1/16 to 1/32 s
TH3_MEASURED = (0.023955, 0.004508, 0.007437)
TH3T_MEASURED = (0.016599, 0.007437, 0.002778)
TH3T_ORDER = 1.4207


def bar(h, window=("1 s", "3 s"), times=TIMES):
    return {"openphysics": "0.3", "name": "Heater pulse in a bar",
            "materials": {"bar": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 0.2, "material": "bar"}]}]}}},
            "physics": {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                 "heat_source_density": "1000 W/m^3", "heat_source_window": list(window)}},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "mesh": {"element_size": f"{h} m"}}


def fourier_rise(t, z, terms=4001, on=1.0, off=3.0):
    """theta(t, z) in K of the slab with the source on [on, off] s, odd sine modes 1..terms."""
    t = np.asarray(t, dtype=float)[:, None, None]
    n = np.arange(1, terms + 1, 2, dtype=float)[None, None, :]
    lam = (K / C) * (n * np.pi / L) ** 2
    a = np.clip(t - on, 0.0, off - on)
    b = np.maximum(t - off, 0.0)
    amplitude = 4.0 * Q / (C * n * np.pi * lam) * (1.0 - np.exp(-lam * a)) * np.exp(-lam * b)
    return (amplitude * np.sin(n * np.pi * np.asarray(z, dtype=float)[None, :, None] / L)).sum(axis=2)


def test_the_series_tends_to_the_exact_steady_profile():
    z = np.linspace(0.0, L, 41)
    steady = Q * z * (L - z) / (2.0 * K)
    late = fourier_rise([1000.0], z, on=0.0, off=2000.0)[0]
    assert float(np.max(np.abs(late - steady))) <= 1e-9 * float(steady.max())


if FULL:
    def test_th3_a_heater_pulse_bar_converges_to_its_fourier_series():
        errors = []
        for h in SIZES:
            result = run(Document.from_dict(bar(h)), verbose=False)
            assert result.route == "extrude"
            exact = fourier_rise(result.time, result.node_coordinates[:, 2])
            peak = float(exact.max())
            error = float(np.max(np.abs(result.temperature - 300.0 - exact)))
            errors.append(error / peak)
            print(f"TH3: h = {h} m, {result.mesh.num_nodes} nodes: full-history error {error:.6e} K, "
                  f"{100 * error / peak:.4f} % of the peak {peak:.6f} K")
        assert errors[-1] <= 0.06, errors
        # The "decreasing" clause failed on its first measurement (2.3955 %, 0.4508 %, 0.7437 %) and
        # stays recorded as FAILED (HQ decision 2026-11-29-openphysics-thermal-transient3d-th3-after-result):
        # it is printed, not gated. The 6 % clause above stays a regression gate.
        print(f"TH3 decreasing clause (recorded FAILED): {', '.join(f'{100 * e:.4f} %' for e in errors)}")
        # Regression guard, not new evidence: the measured errors, to 1e-2 relative (discretization
        # errors, so no rounding margin is involved).
        assert np.allclose(errors, TH3_MEASURED, rtol=1e-2, atol=0.0), errors

    def test_th3t_the_pulse_error_decreases_with_the_time_step():
        errors = []
        for dt in (1 / 8, 1 / 16, 1 / 32):
            times = [i * dt for i in range(round(3.5 / dt) + 1)]
            result = run(Document.from_dict(bar(0.0125, window=("0.5 s", "2.5 s"), times=times)), verbose=False)
            assert result.route == "extrude" and len(result.time) == len(times)
            exact = fourier_rise(result.time, result.node_coordinates[:, 2], on=0.5, off=2.5)
            peak = float(exact.max())
            error = float(np.max(np.abs(result.temperature - 300.0 - exact)))
            errors.append(error)
            print(f"TH3t: dt = 1/{round(1 / dt)} s, {len(times)} times: full-history error {error:.6e} K, "
                  f"{100 * error / peak:.4f} % of the peak {peak:.6f} K")
        order = float(np.log2(errors[1] / errors[2]))
        print(f"TH3t: observed order from 1/16 to 1/32 s: {order:.4f}")
        assert errors[0] > errors[1] > errors[2], errors
        assert order >= 0.8, order
        # Regression guard, not new evidence: the measured errors and order, to 1e-2 relative.
        assert np.allclose(np.asarray(errors) / peak, TH3T_MEASURED, rtol=1e-2, atol=0.0), errors
        assert abs(order - TH3T_ORDER) <= 1e-2 * TH3T_ORDER, order
