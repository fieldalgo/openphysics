# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.transient3d`` with sigma(T) on a non-uniform temperature, against an independent 1D reference.

Pre-registered (2026-11-29, R1; the first form, against a time-exact reference, failed its
"decreasing with h" gate because the backward-Euler time error at 160 intervals dominates):

- Document: the bar 0.05 x 0.05 x 0.2 m along z, sigma = 10 S/m / (1 + 0.25 (T - 300 K)) (valid 298-400 K),
  k = 2 W/(m K), C = 1000 J/(m^3 K), 2 V between the z0 and z1 faces (the only fixed potentials, so the
  current runs along z), z0 held at 300 K and every other face insulated, 0 to 2 s in 160 equal intervals.
  Nothing varies across the section, so T = T(z, t), the current density is uniform on each section and the
  problem is one-dimensional.
- Reference (no galerkin): finite volumes along z, 4000 cells; I = V / sum(dz / (sigma A)) in series and
  q = I^2 / (sigma A^2) per cell; integrated with the same 160 implicit-Euler steps, each solved to 1e-12 K
  by Newton with sigma at the new temperature. That is the kind's scheme once its Picard iteration has
  converged: backward Euler, fully implicit in T and in sigma(T) (asserted: every interval converged). The
  reference's own space error, by halving its cells: <= 1e-6 K.
- Gate: the largest nodal |T_h - T_ref| at t = 2 s over the largest rise <= 1 % at the finest h and
  decreasing with h over h = 0.025, 0.0125, 0.00625 m; the observed order reported. The two coarser meshes
  run in the pull-request tier (the decrease between them and <= 1 % at 0.0125 m); the three-mesh gate
  with the finest mesh (about 130 s) runs in the main-only tier.
- Reported, not gated: the same comparison against a time-exact (BDF) reference, where at 160 intervals the
  time error dominates below h = 0.0125 m; the total current against both references; and the
  reference's own time error (implicit Euler at 160 steps against BDF).
"""

from functools import lru_cache

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

L, W, V, S0, K, C, B, T0, END, STEPS = 0.2, 0.05, 2.0, 10.0, 2.0, 1000.0, 0.25, 300.0, 2.0, 160
AREA = W * W
MODEL = {"model": "linear_resistivity", "reference_conductivity": f"{S0} S/m", "reference_temperature": f"{T0} K",
         "resistivity_temperature_coefficient": f"{B} 1/K", "valid": {"temperature": ["298 K", "400 K"]}}


def sigma(t):
    return S0 / (1 + B * (t - T0))


def document(h):
    return {"openphysics": "0.3", "name": "sigma(T) bar fixed at one end",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": W, "ymin": 0, "ymax": W, "zmin": 0, "zmax": L},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": L, "material": "rod"}]}]}}},
            "materials": {"rod": {"electrical_conductivity": dict(MODEL), "thermal_conductivity": f"{K} W/(m K)",
                                  "volumetric_heat_capacity": f"{C} J/(m^3 K)"}},
            "physics": {"joule": {"type": "joule.transient3d",
                                  "prescribed_electric_potential": {"z0": f"{V} V", "z1": "0 V"},
                                  "prescribed_temperature": {"z0": f"{T0} K"}, "initial_temperature": f"{T0} K",
                                  "iteration": {"temperature_tolerance": "1e-10 K", "relative_tolerance": 1e-10}}},
            "mesh": {"element_size": f"{h} m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": np.linspace(0, END, STEPS + 1).tolist()}}}


def _operator(cells):
    """The diffusion operator of the finite volumes as three diagonals (W/(m^3 K) per K): a fixed face at z = 0
    (half a cell to the first centre), an insulated face at z = L."""
    dz = L / cells
    lower = np.full(cells, -K / dz ** 2)
    upper = np.full(cells, -K / dz ** 2)
    main = np.full(cells, 2 * K / dz ** 2)
    main[0] = K / dz ** 2 + K / (dz * dz / 2)
    main[-1] = K / dz ** 2
    upper[-1] = lower[0] = 0.0
    return dz, lower, main, upper


def _source(theta, dz):
    s = sigma(theta)
    resistance = np.sum(dz / (s * AREA))
    current = V / resistance
    return s, resistance, current, current ** 2 / (s * AREA ** 2)


def _thomas(lower, main, upper, rhs):
    """Solve the tridiagonal system (lower[i] couples i to i - 1, upper[i] couples i to i + 1)."""
    n = len(main)
    c, d = np.empty(n), np.empty(n)
    c[0], d[0] = upper[0] / main[0], rhs[0] / main[0]
    for i in range(1, n):
        m = main[i] - lower[i] * c[i - 1]
        c[i] = upper[i] / m
        d[i] = (rhs[i] - lower[i] * d[i - 1]) / m
    x = np.empty(n)
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def reference_backward_euler(cells=4000, steps=STEPS):
    """``(z, T at t = END, current at END)``: implicit Euler, Newton on each step. The Jacobian is the
    tridiagonal C/dt + K minus the Joule term's diagonal and rank-one parts (q couples every cell through
    the total resistance), solved by Sherman-Morrison."""
    dz, lower, main, upper = _operator(cells)
    dt = END / steps
    fixed = np.zeros(cells)
    fixed[0] = K / (dz * dz / 2) * T0
    theta = np.full(cells, T0)
    for _ in range(steps):
        previous = theta.copy()
        for _newton in range(50):
            s, resistance, current, q = _source(theta, dz)
            diffusion = main * theta
            diffusion[1:] += lower[1:] * theta[:-1]
            diffusion[:-1] += upper[:-1] * theta[1:]
            residual = C * (theta - previous) / dt + diffusion - fixed - q
            ds = -B * s ** 2 / S0                                        # d sigma / dT
            d = -q * ds / s                                              # the diagonal part of dq/dT
            u = -2 * V ** 2 / (resistance ** 3 * s * AREA ** 2)          # dq_i/dR
            w = -dz * ds / (s ** 2 * AREA)                               # dR/dT_j
            diagonal = main + C / dt - d
            y = _thomas(lower, diagonal, upper, residual)
            z = _thomas(lower, diagonal, upper, u)
            step = y + z * (w @ y) / (1 - w @ z)                         # (A - u w^T)^-1 residual
            theta = theta - step
            if np.max(np.abs(step)) <= 1e-12:
                break
        else:
            raise AssertionError("the reference's Newton iteration did not converge")
    centres = (np.arange(cells) + 0.5) * dz
    return np.concatenate([[0.0], centres]), np.concatenate([[T0], theta]), _source(theta, dz)[2]


def reference_time_exact(cells=4000):
    """The same finite volumes integrated by BDF at rtol = atol = 1e-12 (reported only)."""
    from scipy.integrate import solve_ivp
    dz, lower, main, upper = _operator(cells)
    fixed = np.zeros(cells)
    fixed[0] = K / (dz * dz / 2) * T0

    def rhs(_t, theta):
        diffusion = main * theta
        diffusion[1:] += lower[1:] * theta[:-1]
        diffusion[:-1] += upper[:-1] * theta[1:]
        return (fixed - diffusion + _source(theta, dz)[3]) / C

    theta = solve_ivp(rhs, (0, END), np.full(cells, T0), method="BDF", rtol=1e-12, atol=1e-12, t_eval=[END]).y[:, -1]
    centres = (np.arange(cells) + 0.5) * dz
    return np.concatenate([[0.0], centres]), np.concatenate([[T0], theta]), _source(theta, dz)[2]


def compare(h, ref):
    z_ref, t_ref, current_ref = ref
    result = run(Document.from_dict(document(h)), verbose=False)
    counts = np.asarray(result.solution.iteration_count)
    assert np.all(counts < 100), "the kind's iteration must converge on every interval"
    t_end = np.asarray(result.solution.heat.temperature)[-1]
    error = np.max(np.abs(t_end - np.interp(result.mesh.nodes[:, 2], z_ref, t_ref)))
    rise = float(t_ref.max() - T0)
    return result, error / rise, float(result.inward_current()["z0"][-1]) / current_ref - 1


@pytest.fixture(scope="module")
def reference():
    return reference_backward_euler(4000)


@pytest.fixture(scope="module")
def compared(reference):
    """compare(h) against the reference, each mesh solved once for the tests that ask for it."""
    return lru_cache(maxsize=None)(lambda h: compare(h, reference))


def test_the_reference_resolves_its_own_space_error(reference):
    """Halving the reference's cells moves it by <= 1e-6 K (measured 3.55e-7 K)."""
    z_half, t_half, _ = reference_backward_euler(2000)
    z, t, _ = reference
    assert np.max(np.abs(np.interp(z_half, z, t) - t_half)) <= 1e-6


def test_the_two_coarser_meshes_converge_to_the_reference(compared):
    """Pull-request tier: h = 0.025 and 0.0125 m; the error decreases and is <= 1 % of the largest rise at
    0.0125 m (measured 3.88e-3 and 9.79e-4)."""
    coarse = compared(0.025)[1]
    fine = compared(0.0125)[1]
    print(f"sigma(T) bar against the backward-Euler reference: {coarse:.3e}, {fine:.3e} of the largest rise")
    assert fine < coarse
    assert fine <= 0.01


@pytest.mark.slow
def test_three_meshes_converge_to_the_reference(compared):
    """Main-only tier: the pre-registered gate over h = 0.025, 0.0125, 0.00625 m (the finest about 130 s):
    <= 1 % at the finest and decreasing (measured 3.88e-3, 9.79e-4, 2.56e-4; observed order 1.99, 1.94).
    Reported: against the time-exact reference the finest is 1.08e-3, larger than at 0.0125 m, because
    the time error of 160 intervals (the reference's own: 2.1e-3 K) dominates there."""
    errors = [compared(h)[1] for h in (0.025, 0.0125, 0.00625)]
    orders = [np.log2(errors[k] / errors[k + 1]) for k in range(2)]
    print("sigma(T) bar, three meshes: " + ", ".join(f"{e:.3e}" for e in errors)
          + "; observed order " + ", ".join(f"{o:.2f}" for o in orders))
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] <= 0.01
    # Chosen after the measurement (2026-11-29), not pre-registered: the observed spatial order, at least 1.8 on
    # both refinements (measured 1.99 and 1.94 under five CPU settings).
    assert all(order >= 1.8 for order in orders)
    # Regression guards, not evidence: each error within 1 % of its measured value.
    np.testing.assert_allclose(errors, [3.884e-3, 9.794e-4, 2.558e-4], rtol=1e-2)
