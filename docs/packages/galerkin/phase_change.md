# Phase change by the enthalpy method

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_change.md)

New here? Start with the guided example: [First freezing calculation: ice growing from a cold wall](phase_change_tutorial.md).

**At a glance**

- **What it does:** `galerkin.phase_change.solve_phase_change_heat` advances 2D transient heat conduction with solid–liquid phase change on a fixed P1 triangle mesh. Latent heat is absorbed at one melting temperature (isothermal) or released linearly across a mushy range between a solidus and a liquidus temperature. The unknown is the nodal volumetric enthalpy. Each backward-Euler step is solved by a semismooth Newton method.
- **1D:** solve a 1D problem on a one-cell strip `rectangle_mesh(X, X/n, n, 1)` with its top and bottom edges left insulated. On that mesh the P1 system is the 1D one.
- **Limits:** planar only; constant boundary data and source; no region tables; no radiation; no density change on melting (no flow, no shrinkage); no 3D. The initial state is given as temperatures, so a node exactly at an isothermal melting temperature starts solid.
- **Validation:** one- and two-phase Stefan problems against the Neumann similarity solution, energy conservation, time and mesh convergence, the zero-latent-heat limit against [transient heat](transient_heat.md), mushy-range smoothing and scikit-fem on the same discretization. Several registered convergence orders were **not met** (see [Validation](#validation)).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat

mesh = rectangle_mesh(0.05, 0.05 / 100, 100, 1)          # a 1D strip, metres
wall = mesh.boundary["left"]
initial = np.full(mesh.num_nodes, 295.0)
initial[wall] = 320.0                                     # the wall starts at 320 K
result = solve_phase_change_heat(
    mesh, thermal_conductivity={"solid": 0.24, "liquid": 0.15},          # W/(m K)
    volumetric_heat_capacity={"solid": 1.8e6, "liquid": 1.9e6},         # J/(m^3 K)
    volumetric_latent_heat=1.9e8,                                        # J/m^3
    solidus_temperature=300.0, liquidus_temperature=300.0,               # K, isothermal
    time=np.linspace(0.0, 3600.0, 121), initial_temperature=initial,
    prescribed_temperature={int(i): 320.0 for i in wall})
melted = result.liquid_fraction[-1]
```

The values in this example illustrate the units; they are not a validated material
record, and the solve result is not quoted here.

The exact keyword-only API is:

```text
solve_phase_change_heat(
    mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
    solidus_temperature, liquidus_temperature, time, initial_temperature,
    prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
    convection=None, lumped_mass=True)
```

## Model

The volumetric enthalpy H (J/m³) is zero for the solid at the solidus temperature T_s.
c_s, c_l are the phase heat capacities, c_m = (c_s + c_l)/2, L the latent heat per unit
volume and T_l the liquidus temperature:

```text
H(T) = c_s (T - T_s)                                   T <= T_s
     = c_m (T - T_s) + L (T - T_s)/(T_l - T_s)        T_s < T < T_l   (mushy)
     = c_m (T_l - T_s) + L + c_l (T - T_l)             T >= T_l
```

With T_s = T_l (isothermal) the middle line is a plateau: T = T_m while H goes from 0 to L.
The liquid fraction f is 0 in the solid, (T − T_s)/(T_l − T_s) in the mushy range (H/L on an
isothermal plateau) and 1 in the liquid. The conductivity is k_s in the solid, k_l in the
liquid and linear in T between them. Conduction uses the Kirchhoff variable

```text
u(T) = integral from T_s to T of k(T') dT'
```

so that div(k grad T) = div(grad u). T(H), u(H) and f(H) are piecewise functions of the
nodal H.

## Discretization and solve

```text
M (H_n - H_{n-1})/dt_n + K1 u(H_n) + Hc T(H_n) - B + G - F = 0
```

- K1 is the P1 stiffness of k = 1.
- M is the P1 mass of density 1: lumped (`lumped_mass=True`, the default) or consistent.
- Hc and B are the convection edge mass and ambient load; G is the outward flux load
  (g = 0.0 − q_in); F is the source load. All are exact for the constant data accepted here.
- Dirichlet nodes hold H = H(T_D). H(T) is one-to-one off an isothermal plateau, so a
  prescribed value equal to an isothermal melting temperature is refused.
- With k_s = k_l the Kirchhoff term equals k K1 T, and with L = 0 the system is the linear
  backward-Euler heat equation.

Each step starts from the previous enthalpy and runs a semismooth Newton method. The tangent is
M/dt + K1 diag(du/dH) + Hc diag(dT/dH). At a kink (H = 0 or the liquidus enthalpy) a node takes
the one-sided derivative on the side its step moves it to. A backtracking line search on the free
residual halves the step up to 20 times. If no descent is found, five steps of the linear relaxation
(M/dt + μ K1) ΔH = −R follow, μ ≥ max du/dH; this relaxation converges for any step size. Newton
then resumes.

The iteration stops when the normalized free residual is at most 1e-12, or below 1e-8 and no longer
halving. A step takes at least one iteration unless its residual is zero. A step that reaches 50 iterations, or ends above 1e-8, raises `PhaseChangeConvergenceError`
(a ValueError) with `time_index`, `time`, `history` and `reason`. Each accepted step is also checked
for its heat balance within 1e-10 of its summed rates plus the rounding of the sum, at most 1e-6 of those rates (the rule
of the other heat solves). Before 2026-12-23 the rounding was left out, and small sources were refused: at 300 K,
1e-4 W/m³ with steps of 1 s. They are now solved to 1e-7 W/m³, with a temperature rise within 1.2e-6 of the rise at 1 W/m³
per source. Smaller sources can still be refused. Conduction and convection
are computed from temperature differences, so a body at one temperature with nothing applied does not drift; before, its
rounding left heat rates that did not balance, and it could be refused.

The consistent mass is offered for comparison with [transient heat](transient_heat.md). At a sharp
front it gives non-monotone temperatures (a known property of consistent-mass enthalpy schemes), so
the lumped mass is the default.

## Inputs and results

| Input | Contract |
|---|---|
| thermal_conductivity, volumetric_heat_capacity | finite > 0 scalar for both phases, or `{"solid": value, "liquid": value}` (exactly these keys) |
| volumetric_latent_heat | finite ≥ 0, J/m³ |
| solidus_temperature, liquidus_temperature | finite K, solidus ≤ liquidus; equal values give an isothermal change |
| time | 1D, at least two, nonnegative, strictly increasing seconds |
| initial_temperature | finite (N,) K; must agree with prescribed values at time[0] within 32 eps of the larger one, or, near 0, of 1 K or of the largest temperature of the problem (initial, solidus, liquidus, prescribed at any time) where that is smaller |
| prescribed_temperature | node → K or callback(time) → K |
| heat_source_density | `None` or a constant W/m³ |
| inward_heat_flux | `None` or `{boundary_edges tag: q_in}`, constant W/m², positive enters |
| convection | `None` or `{boundary_edges tag: (h, T_amb)}`, constant, h ≥ 0 |
| lumped_mass | `True` (default) or `False` |

A string for a quantity raises TypeError; other malformed input raises ValueError.

`PhaseChangeHeatResult` is frozen, its arrays are read-only copies, and `.units` maps each
quantity field to its SI unit. Its fields are:

- `time` (Nt,).
- `temperature`, `liquid_fraction` and `volumetric_enthalpy`, each (Nt, N).
- `heat_flux` (Nt, M, 2): −grad of the P1 Kirchhoff interpolant on each triangle, W/m².
- `stored_heat_per_depth` (Nt,) = 1ᵀ M H, J/m.
- `generated_heat_rate_per_depth` (Nt, N).
- The step rates, each (Nt−1, N): `reaction_heat_rate_per_depth` (at fixed nodes, positive
  injects), `residual_heat_rate_per_depth`, `heat_storage_rate_per_depth`,
  `outward_prescribed_heat_rate_per_depth` and `outward_convective_heat_rate_per_depth`. The last
  two are None without flux or convection data.
- `iteration_count` and `newton_residuals`, per step.
- The material constants, and copies of the mesh and the prescribed history.

On every step the sum of storage equals the sum of generated plus reaction minus prescribed minus
convective rates. Rates are per metre of depth (W/m); multiply by the thickness for W.

## Validation

Pre-registered on 2026-12-16 before the code and the results, and measured the same day on Linux
(Python 3.13, NumPy and SciPy as pinned in `tools/requirements-py312-linux.txt`). Tests:
`tests/galerkin/test_phase_change.py` and `test_crosscheck_skfem_phase_change.py`.

**Shared setup.**

- T_m = 273.15 K. The left wall is held at 283.15 K and the right end is insulated.
- The exact Neumann field is placed at t0 = 0.01 s and compared at 0.25 s.
- 1D cases use a one-cell strip with n cells and 2n steps.
- e_s is the relative error of the melted length l_h = Σ w_i f_i / height, with w_i the lumped
  weights. Temperature errors are the lumped L2 and nodal maximum norms, divided by the wall-to-initial
  temperature difference.
- An order is the log2 ratio of successive errors; the last two pairs must each reach the threshold.

**Reference.** The one-phase solution is s = 2λ√(α_l t) with λ e^{λ²} erf λ = St/√π. The
two-phase solution uses

```text
St_l / (e^{λ²} erf λ) − St_s / (ν e^{ν²λ²} erfc(νλ)) = λ √π,    ν = sqrt(α_l / α_s)
```

**Correction after the results:** the registration wrote St_s ν in place of St_s / ν. The
Stefan condition L ds/dt = −k_l T_l,x + k_s T_s,x with the registered profiles gives St_s / ν,
and the test checks that the closed form satisfies it. The profiles and every threshold are as
registered. With the uncorrected root, P2 stayed at 13–14 % on every mesh.

| Gate | Case | Threshold | Measured | |
|---|---|---|---|---|
| P1 | one phase, k = c = 1, L = 10 (St = 1), n = 25 … 400 | finest e_s, L2 ≤ 5e-3, max ≤ 2e-2; orders ≥ 0.8 | e_s 3.1e-7, L2 1.3e-4, max 2.3e-4; e_s orders 1.56, 2.04, 0.789, 9.76; L2 orders 1.79, 0.38, −0.15, 1.41 | **registered, not met**: orders 0.789 (e_s) and −0.154 (L2); the magnitudes pass |
| P2 | two phase, k_s 2, c_s 1.5, T_i 263.15 K, X = 4 m, n = 50 … 800 | as P1; wall heat within 1e-2 | e_s 2.0e-3 (orders 1.21, 1.39), L2 1.8e-4 (orders 0.882, 0.789), max 2.1e-3, wall heat 1.2e-3 | **registered, not met**: L2 order 0.789; the rest passes |
| P3 | P2 at n = 200, 50 … 1600 steps (self-convergence) | orders ≥ 0.8 | melted length 0.98, 1.00; temperature 1.01, 1.01 | passed |
| P4 | heat balance: P2 n = 200; 2D rectangle with convection, flux, source, lumped and consistent | step ≤ 1e-12, cumulative ≤ 1e-10 | 3.5e-16, 5.3e-14 | passed |
| P5 | L = 0, k 2, c 3, 4 × 4 square, moving Dirichlet, convection, flux, source | consistent mass vs `solve_transient_heat` ≤ 1e-10; lumped vs a dense backward Euler ≤ 1e-12; ≤ 2 corrections | 5.1e-15 (not bit for bit), 2.1e-14, 1 | passed |
| P6 | P2, n = 400, mushy width δ = 0 … 1.6 K | converges in ≤ 20; δ = 1e-9 within 1e-6 of δ = 0; D(δ) ≤ 1e-2 for δ ≤ 0.4 K | ≤ 5 corrections; 4.7e-7, 2.9e-11; D 2.6e-3, 4.9e-3, 8.2e-3, **1.32e-2** at 0.05, 0.1, 0.2, 0.4 K | **registered, not met** at 0.4 K |
| P7 | P2 on a distorted 4 × 0.25 m strip (interior nodes moved up to 0.2 h), n_x = 64, 128, 256 | finest e_s, L2 ≤ 1e-2; orders ≥ 0.8 | e_s 6.1e-3 (orders 3.16, −0.242), L2 3.1e-4 (orders 0.89, 2.19) | **registered, not met**: e_s order −0.242 |
| P8 | scikit-fem 12.0.2 (BSD-3-Clause), P7 n_x = 64, 20 steps, own laws and a relaxation solve | ≤ 1e-9 | T 5.1e-14, H 2.9e-12 | passed |
| P9 | refusals and non-convergence | errors raised | as listed in the test | passed |

**Smoothing width.** In P6 (wall superheat 10 K) the melted length moves away from the isothermal
result roughly in proportion to the mushy width δ:

| δ (K) | 0.05 | 0.1 | 0.2 | 0.4 | 0.8 | 1.6 |
|---|---|---|---|---|---|---|
| D(δ) | 2.6e-3 | 4.9e-3 | 8.2e-3 | 1.3e-2 | 2.2e-2 | 3.9e-2 |

A mushy range is a model choice, not a numerical aid: the solver converges as well for δ = 0. Keep δ
at about 2 % of the driving temperature difference or less if 1 % on the front position matters.

**Reading the failures.** Every failed gate is a pairwise convergence order; every magnitude passes.
The isothermal enthalpy method's nodal temperatures and melted length do not converge monotonically,
because the error depends on where the front lies inside a cell when the comparison is made (the
staircase behaviour of fixed-grid enthalpy schemes). Refining the time step alone (P3) gives a clean
first order. These are observations after the results; the gates stand as registered.

## Limitations

- Planar 2D only (1D through a strip); no axisymmetric or 3D solve. No region tables, time-dependent
  flux, convection or source, radiation, or JAX/PyTorch inputs.
- One material: no density change, flow in the melt, supercooling or nucleation.
- The initial state comes from temperatures. A node exactly at an isothermal melting temperature starts
  solid; a partly melted isothermal initial state cannot be given.
- The consistent-mass option oscillates at sharp fronts.
- Time steps are the requested ones; there is no adaptive stepping. Factorizations are recomputed at
  every Newton iteration (no performance claim).
- The scikit-fem comparison was written by the same author as the engine and checks the discrete
  solution, not the physics.
