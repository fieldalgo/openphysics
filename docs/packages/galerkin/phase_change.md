# Phase change by the enthalpy method

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_change.md)

New here? Start with the guided example: [First freezing calculation: ice growing from a cold wall](phase_change_tutorial.md).

**At a glance**

- **What it does:** `galerkin.phase_change.solve_phase_change_heat` advances 2D transient heat conduction with solid–liquid phase change on a fixed P1 triangle mesh. Latent heat is absorbed at one melting temperature (isothermal) or released linearly across a mushy range between a solidus and a liquidus temperature. The unknown is the nodal volumetric enthalpy. Each backward-Euler step is solved by a semismooth Newton method.
- **1D:** solve a 1D problem on a one-cell strip `rectangle_mesh(X, X/n, n, 1)` with its top and bottom edges left insulated. On that mesh the P1 system is the 1D one. With the lumped mass, the one-cell strip equals the 1D system only where both end columns are prescribed: at an insulated end the two end nodes have lumped weights in the ratio 1 : 2 with equal conduction rows, so the end column is not x-only.
- **Several materials:** `solve_phase_change_heat_regions` takes one material per mesh region, inert or melting, with
  k(T) tables by phase; see [Several material regions](#several-material-regions). The document kind
  `thermal.phase_change2d` runs it from a version 1 region document
  ([material regions](../simcase/thermal_phase_change2d.md#material-regions)).
- **Limits:** planar only; constant boundary data and source; no radiation; no density change on melting (no flow, no shrinkage); 3D is a separate engine, [phase change in 3D](phase_change3d.md). The initial state is given as temperatures, so a node exactly at an isothermal melting temperature starts solid.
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

- K1 is the P1 stiffness of k = 1. The residual evaluates K1 u edge by edge: each edge (i, j) gives one flux
  K1_ij (u_j − u_i), added to row i and subtracted from row j. That is K1 u in exact arithmetic. Each pair of fluxes
  cancels exactly; only the additions into a row round, so the node sum is of the order of eps Σ |f_ij|, which
  depends on differences of u, not u (measured on the D8 one-step strip: 1.7e-15 against eps Σ |f_ij| = 1.1e-13,
  where K1 u summed to 1.4e-10). The tangent uses K1 with each diagonal set to minus its
  row's off-diagonal sum. See [The conduction sum](#the-conduction-sum-and-the-newton-failures).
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
halving, and when its heat balance holds within 1e-10 of its summed rates plus the rounding of the sum, at most 1e-6 of
those rates (the rule of the other heat solves). A step takes at least one iteration unless its residual is zero. A
step may take 1000 iterations plus 8 per free node (`MAX_ITERATIONS`, `ITERATIONS_PER_NODE`). Near an isothermal
front the line search can accept very short steps, and the residual then falls slowly but steadily. Up to 5.3
iterations per free node were measured, and 2890 in one step of a 400-cell ice strip in 25 steps. A step that reaches
its cap, or ends above 1e-8, raises `PhaseChangeConvergenceError`
(a ValueError) with `time_index`, `time`, `history` and `reason`. A step can meet the residual target with the
residual's sum still outside the balance tolerance, for example one that starts at a near-steady state. Such a step
iterates on. If its residual reaches the rounding floor while the balance still fails, the step first shifts every free node by
one temperature, found by a secant, so that the sum balances. The shift is taken only where the imbalance equals the
sum of the free rows within 0.1 of it: conduction sums to zero, so where the two differ heat is lost outside the
rows and no shift may cover it. It is kept only if the shifted rows still round at their floor; otherwise the step is
refused with a reason of its own that names the balance. The shift is for a body near its ambient with a small
h L/k: its rows round at eps k |T - T_s| per edge (the Kirchhoff variable counts from the solidus), above a uniform
error's part of each row, while the edge terms cancel exactly in the sum. Bodies of steel (0.1 m), copper (5 mm)
and silicon (0.5 mm) far below their melting range, cooled for 60 time constants, were refused after some 47 to 63,
in the one-material, the region and the 3D solve; with the shift (2e-12 to 4e-9 K) they run through, as do two
bodies over 200 time constants and, stated before they were run, brass, titanium (consistent mass) and a region
solve with two conductivities. What passes unseen: in leak injections (each conduction row plus 1e-6 to 1e-10 of
the summed conduction, heat flowing) the solves refuse and accept the same leaks as before the shift. Not covered:
a body with a side held at its ambient is still refused (steel, at 10 time constants): there the throughput is
itself the rounding of the enthalpies, and the move the sum needs is below their resolution. Before 2026-12-23 the rounding was left out, and small sources were refused: at 300 K,
1e-4 W/m³ with steps of 1 s. They are now solved to 1e-7 W/m³, with a temperature rise within 1.2e-6 of the rise at
1 W/m³ per source. Smaller sources can still be refused. Conduction and convection are computed from temperature
differences, so a body at one temperature with nothing applied does not drift; before, its rounding left heat rates
that did not balance, and it could be refused. The same holds in the region solve, and for a body whose convection
ambient equals its own temperature (a room at 20 °C before the heater starts). There the net rates are rounding only,
so a rounding term capped at 1e-6 of them refused 42 of 48 such runs. A balance is therefore also kept when its
imbalance is within 4 eps of the convection term's own summands, h A |T| (with the law's reference temperatures, from
which H counts) and the ambient load; this bound is not capped by the rates. The 48 runs measured at most 0.17 of it.

**The residual's scale at a Kelvin level.** The free residual is normalized by the terms as they drive the step:
storage, conduction by differences of the Kirchhoff variable, convection from the common temperature, flux and
source. The same terms at the absolute temperature level, with the enthalpies themselves, set only a floor at
their rounding (100 eps / 1e-12 of them, `galerkin._rounding_floor`, shared with the buoyant flow engines). A
step stops below 1e-8 without halving only when its residual is within 1e4 eps of those absolute terms, or below
1e-8 of the driving ones. The decision is `galerkin._rounding_floor.rounding_stop`, the rule of the buoyant flow engines: the floor accepts only a stalled iteration, never ends a falling one. Before 2026-12-23 the scale held conduction and convection at the absolute temperature
(about h × 300 K) while the drive is h ΔT. In a strip at 300 K melting from one convecting end, with a mushy range
of 0.1 ΔT and the latent heat scaled with ΔT, the liquid fraction must not depend on ΔT; it was off by 3e-2 to
4e-2 below 1e-4 K, with the melted total right. It now follows the resolution of the temperatures:

| ΔT (K) | 1e3 … 1 | 1e-2 | 1e-4 | 1e-5 | 1e-6 | 1e-7, 1e-8 |
|---|---|---|---|---|---|---|
| liquid fraction against the scaled answer | ≤ 5.9e-13 | 5.6e-11 | 6.4e-9 | 5.1e-8 | 5.8e-7 | refused |

A problem driven only by temperatures whose spread is below 1e-7 of their level, eps max|T| / (max T − min T)
(below about 7e-7 K at 300 K), is refused with that number: its liquid fraction would be wrong by about ten
times it. A narrow melting range in a problem with a larger drive is fine: its fraction follows the enthalpy (P6
keeps a 1e-9 K range). A problem driven by a flux or a source is not judged by this rule. Measure the temperatures
from a nearby reference (T − T_ref, the same physics) where a smaller drive is needed. The ordinary cases are
bit-identical (same steps, iterations and fields); the paraffin-in-aluminium example (regions) moves by at most
1.3e-9 K (1.7e-10 of its range) and 1.0e-10 in the liquid fraction, with one more iteration in 21 of its 240
steps (641 to 662).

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

The edges of `inward_heat_flux` and `convection` are validated as `solve_transient_heat` validates them. Each must be an
exterior edge (one incident triangle), and it may appear only once over all tags of one condition, in either
orientation. An edge listed twice was once loaded twice. A flux or convection on an edge whose two nodes are both
prescribed is refused. The region solve validates its edges the same way.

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

## Several material regions

`solve_phase_change_heat_regions(mesh, *, regions, time, initial_temperature, prescribed_temperature,
heat_source_density=None, inward_heat_flux=None, convection=None, lumped_mass=True)` solves the same problem with
one material per mesh region (`mesh.regions`, `mesh.region_names`). `regions` maps every region name to a material.

| Material key | Contract |
|---|---|
| thermal_conductivity | a value, or `{"solid": v, "liquid": v}` for a melting region; each v a finite > 0 value or a table `{"temperature": [K...], "value": [W/(m K)...]}` with strictly increasing points, linear between them |
| volumetric_heat_capacity | a value, or `{"solid": v, "liquid": v}` for a melting region |
| solidus_temperature, liquidus_temperature | both or neither, K; without them the region is inert (one phase, one c, no latent heat) |
| volumetric_latent_heat | ≥ 0 J/m³, default 0; needs a solidus and a liquidus |

- **One temperature per node.** A node shared by regions has one temperature. Its unknown is the lumped mixture
  enthalpy H̄_i = Σ_r w_i^r H_r(T_i) / w_i, with w_i^r the node's lumped weight from region r's triangles. The node's
  T(H̄) is inverted from that monotone law: it has a kink at every solidus and liquidus of its regions, and a flat
  piece of height w_i^r L_r / w_i at each isothermal melting temperature.
- **Conduction.** Each region's conduction is evaluated on its own triangles, in edge form, from its Kirchhoff
  function u_r = ∫ k_r dT at the nodal temperatures. The normal flux is continuous at an interface in the weak
  sense, with no contact resistance.
- **References.** A melting region's u and H start at its solidus. An inert region's start at the mean initial
  temperature of its nodes, which keeps u small (this matters for rounding; see below). With a start by region
  (next item) an inert region's reference is its own initial temperature.
- **Start by region.** `initial_temperature` may also be a mapping `{region name: K}` with every region named. Each
  node's unknown is then set directly to H̄_i = Σ_r w_i^r H_r(T_r) / w_i, each region at its own temperature, not
  from one nodal temperature. So a shared node on an isothermal plateau keeps how much of it is melted, and the
  total initial heat is each region's own. The result's temperature and liquid fraction at `time[0]` are the node
  law's values for that H̄. At a shared node all regions then have one temperature, so the start moves some heat
  between regions there; the total is kept. A region's value exactly at its own isothermal melting temperature is
  refused, and every region touching a prescribed node must start at that node's value at `time[0]` (32 eps, near 0
  of the problem's largest temperature where that is below 1 K, as in the one-material solve; also with a nodal start).
- **k(T) tables.** Each is integrated exactly. In the mushy range k is linear in T between the solid value at the
  solidus and the liquid value at the liquidus, as with constants. A temperature outside a table is refused with the
  region and the temperature, at the step where it happens; it is not extrapolated.
- **Mass.** `lumped_mass=False` is refused when a node shared by regions belongs to a region with latent heat,
  because the region's share of the enthalpy at such a node is not fixed by T on a plateau. With inert regions only,
  the consistent mass is used per region.
- **Solve.** The Newton method, limits, stopping test and step balance check are those of the one-material solve,
  so its [Newton failures](#the-conduction-sum-and-the-newton-failures) apply here too.
- **One region.** It gives the one-material results within 1e-12 relative, not bit for bit. The one-material
  function itself is unchanged.

`PhaseChangeRegionsHeatResult` has the one-material nodal fields. Two of them are mixture values at a shared node:
`volumetric_enthalpy` is H̄, and `liquid_fraction` is the latent-heat-weighted mean over the node's regions with
L > 0. For an isothermal region the side of its plateau is read from H̄: a node above the top is liquid and one below
the bottom solid, also where its temperature rounds to the melting temperature itself (before this was read from
the enthalpy, a node a few ulp above the plateau reported f = 0). `heat_flux` uses each triangle's own region. It adds, per region in mesh order (Nt, R):
- `latent_heat_per_depth` = Σ_i w_i^r L_r f_r,i;
- `sensible_heat_per_depth`, the region's stored heat minus its latent heat;
- `melted_area` = Σ_i w_i^r f_r,i.

At a shared node on a region's plateau, f_r,i is read from H̄: the share of the plateau height reached. Regions that
share the same melting temperature at a node split that share in proportion to w_i^r L_r; this is a convention.
`regions` keeps the material values by name.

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
| P4 | heat balance: P2 n = 200; 2D rectangle with convection, flux, source, lumped and consistent | step ≤ 1e-12, cumulative ≤ 1e-10 | 4.6e-16, 6.9e-17 (re-recorded with the edge form; the earlier form gives 4.6e-16, 5.3e-14 on the same script) | passed |
| P5 | L = 0, k 2, c 3, 4 × 4 square, moving Dirichlet, convection, flux, source | consistent mass vs `solve_transient_heat` ≤ 1e-10; lumped vs a dense backward Euler ≤ 1e-12; ≤ 2 corrections | 5.1e-15 (not bit for bit), 2.1e-14, 1 | passed |
| P6 | P2, n = 400, mushy width δ = 0 … 1.6 K | converges in ≤ 20; δ = 1e-9 within 1e-6 of δ = 0; D(δ) ≤ 1e-2 for δ ≤ 0.4 K | ≤ 5 corrections; 4.7e-7, 2.9e-11; D 2.6e-3, 4.9e-3, 8.2e-3, **1.32e-2** at 0.05, 0.1, 0.2, 0.4 K | **registered, not met** at 0.4 K |
| P7 | P2 on a distorted 4 × 0.25 m strip (interior nodes moved up to 0.2 h), n_x = 64, 128, 256 | finest e_s, L2 ≤ 1e-2; orders ≥ 0.8 | e_s 6.1e-3 (orders 3.16, −0.242), L2 3.1e-4 (orders 0.89, 2.19) | **registered, not met**: e_s order −0.242 |
| P8 | scikit-fem 12.0.2 (BSD-3-Clause), P7 n_x = 64, 20 steps, own laws and a relaxation solve | ≤ 1e-9 | T 5.1e-14, H 2.9e-12 | passed |
| P9 | refusals and non-convergence | errors raised | as listed in the test | passed |

**Smoothing width.** In P6 (wall superheat 10 K, n = 400) the melted length moves away from the
isothermal result as the mushy width δ grows. The study below finds this shift mostly a discretization
error of the mushy front (it falls by about a quarter from n = 400 to 800), not proportional to δ:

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

### Causes of the missed gates (study after the results)

A study registered after these results, before its own experiments, tested the staircase reading above and the
mushy-width explanation of P6. `studies/phase_change_unmet_causes.py` reruns it (about 5 minutes on one thread). Each
experiment decides a cause only when its predicted signature appears and the competing one does not. The gates
and thresholds above are unchanged. Linux, one OpenBLAS thread: the Haswell and SkylakeX kernels give the same
verdicts and the same digits.

The study's measurements reproduced the gates first: P1 e_s 3.06e-7, P2 2.05e-3, P7 6.09e-3, P6 D(0.4 K) 1.324e-2.

**Staircase (P1, P2, P7): not decided for any of the three.**

- **The test.** Compare at every time step of a window holding at least five cell crossings: n = 200 over
  [0.20, 0.25] s for P1, [0.05, 0.25] s for P2 and n_x = 256 for P7. From the detrended error, measure the
  period, twice the mean zero-crossing spacing, and compare it with the mean time the front takes to cross one
  cell.
- **Melted length.** The period matches the cell-crossing time within 0.5 % (P1), 0.6 % (P2) and 1.4 % (P7).
- **Temperature L2 error.** The period matches it within 0.6 % for P1, but is half of it for P2 and P7 (ratio 0.49).
- **Across 60 mesh sizes (P1).** The error scaled by n is not a function of the front's position in its cell. The
  spread inside eight position bins is 0.62 (melted length) and 0.37 (temperature) of the spread between bins,
  against 0.3 for the staircase.
- **Rivals in P1.** At P1's small errors (about 1e-4), four times as many steps changes e_s by 1.2e-4, and moving
  the start time to 0.005 or 0.02 s changes it by up to 1.1e-3. Both exceed the oscillation amplitude (8.8e-5), so
  the time step and the start time matter as much as the front's position.
- **Rivals in P2 and P7.** The step and the start time change e_s and the temperature error by at most 9 % of the amplitude (P2 1.3e-2,
  P7 6.0e-3).
- **Post hoc** (not part of the decision): binning across mesh sizes, as for P1, gives 0.14 and 0.22 (P2) and 0.06
  and 0.12 (P7).
- **Reading.** For P2's melted length and for P7, every signature measured on that case points to the staircase,
  but the cross-size test was registered on P1, where it fails. For P2's temperature error, the oscillation has
  half the cell-crossing period. No next action is established.

**P6, mushy width: the mesh-dependent part dominates.**

- D(δ) at 0.1, 0.2 and 0.4 K is:

  | Mesh | 0.1 K | 0.2 K | 0.4 K |
  |---|---|---|---|
  | n = 200 | 6.41e-3 | 1.13e-2 | 1.77e-2 |
  | n = 400 | 4.90e-3 | 8.15e-3 | 1.32e-2 |
  | n = 800 | 3.54e-3 | 5.96e-3 | 1.02e-2 |

- From n = 400 to 800, D falls by 28 %, 27 % and 23 %, against at most 10 % for a model effect.
- The registered D(δ) at n = 400 is therefore largely a discretization error of the mushy front, not the
  continuous problem's response to δ.
- Its log–log slope over the six registered widths is 0.76, so D is not proportional to δ either.
- The guidance on δ above comes from the n = 400 values.

### The conduction sum and the Newton failures

This section covers a study registered on 2026-12-22, after a document kind built on this engine showed two
problems. In a uniform strip heated by a constant flux, a one-step run lost 1.45e-11 of the heat. A run of 200 steps
across a 2 K mushy range stopped with "residual above 1e-8".

**The conduction sum (adopted post hoc).**
- The lost heat is the rounding of K1 u. The column sums of K1 are not exactly zero in floating point (up to
  1.8e-15 against entries of 10), and u, measured from the solidus, is about 2000 W/m there. The sum of K1 u is
  1.39e-11 and 1.75e-11 of the step's rate, which is nearly all of the loss; the residual's own sum is 6e-13.
- Neither one more Newton step nor a tighter stopping test can remove it (registered, not met), and setting the
  diagonal to minus the off-diagonal sum does not either (1.4e-11 to 2.0e-11).
- The edge form above brings the loss to 6.6e-14 on both OpenBLAS kernels. It was adopted after the registered
  options failed (post hoc). On 81 strip runs and P1–P9 it changes results by at most 1.2e-10 relative, gives the
  same P1–P9 verdicts and needs the same iterations.
- Re-recorded with it, every P1–P3 and P5–P7 number in the table is unchanged to four digits; only P4's cumulative
  balance moves (5.3e-14 to 6.9e-17).

**Newton failures on nearly uniform strips (registered, not met; corrected 2026-12-23).**

*Correction after an independent review.* The failures below were the iteration cap, then 50 per step, and not a
failure of Newton. The steps were still converging: the line search took short steps and the residual fell about
1 % per iteration. With the cap raised to 1000 plus 8 per free node, all 81 strip runs converge (at most 317
iterations in a step). So do 25 runs of a 5 cm ice block melted from a warm wall (25 to 400 cells, 25 to 1600 steps;
at most 2890). The text that follows is kept as the record of the study. Its cause was half right. The trial
Newton steps do send many nodes across the kink: in one ice step, 150 of 400. But the converged steps of the ice
block change only a few nodes. "Nearly every node crosses the melting range in the same step" describes these
uniform strips, not why their steps stopped.
- The case is a 0.1 × 0.01 m strip with k = 200, cs 2e6, cl 4e6 and L = 3e8, heated by a constant flux. The
  temperature spread across the strip is about 0.25 K, so nearly every node crosses the melting range in the same
  step. The smallest failing case is n = 50 cells and 50 steps with a 0.01 K mushy range.
- Over 81 strip runs (k 2, 20 and 200; n 25, 50 and 100; 50, 200 and 800 steps; isothermal, 0.5 K and 2 K), 57
  converge. The failures include isothermal runs.
- The cause, by rules fixed before the runs: the full Newton step moves almost every node across the solidus kink,
  then the line search creeps (alpha down to 2e-6) without the phases changing. In the smallest case 40 of 42
  iterations cut alpha to 1/8 or below, and every rejected trial crossed a kink. There is no two-cycle, and the
  residual is far above rounding.
- The candidates tried:

  | Candidate | Runs converged of 81 | Why it was not adopted |
  |---|---|---|
  | Each node's step clipped at the first kink it crosses | 65 | 10 runs that converge today fail the heat-balance check |
  | The same, with a stopping test built from the step's own terms | 80 | that test has a rounding floor (6.4e-8 on a 1e-9 s step), and it doubles the iterations on P1–P9 |
  | A switch of variable along the line-search path | 69 | it fails the 2 K strip itself |
  | A source-based linearization with today's line search | 0 | it stalls as today's method does |
  | The clipped step with today's scale, stopping also on the step's heat balance (registered separately) | 81 | it met every gate but one, a case meant to test a step that starts converged, which fails at its first step under every method; it would also raise the kind's one-step D8 error to 1.5e-12 |

- The Newton method and its stopping test are unchanged (the last candidate was registered, not met). A run that
  does not converge raises `PhaseChangeConvergenceError` and returns nothing.
- **Where it fails.** Of the 81 strip runs, these 24 fail. Here n is the number of cells along the 0.1 m strip and
  the steps are counted over 10 h:
  - k = 2: n = 100 with 50 steps (isothermal and 0.5 K).
  - k = 20: n = 50 with 50 steps; n = 100 with 50 steps; n = 100 with 200 steps (isothermal and 2 K); n = 100 with
    800 steps (isothermal).
  - k = 200: n = 25 with 50 steps at 2 K; n = 50 with a mushy range at every step count, except 800 steps at
    0.5 K; n = 100 with 50 steps, and with 200 or 800 steps when there is a mushy range.

  In words: fine strips under large steps, and strongly conducting strips with a mushy range.
- **How often a change helps, measured on those 24.** Half the cells converts 14 of them, twice the steps 7, half
  the steps 3, and a wider mushy range (0.5 K for an isothermal run, 2 K for a 0.5 K one) 3 of 14. No change converts
  two thirds of them, so neither this page nor the error message names a remedy.
- A Newton step clipped at the first kink each node would cross converged in all 81 strip runs of the study, but it
  is not in the solver: it failed one of its registered checks.

### Several material regions (registered 2026-12-22)

Registered before the region code; `tests/galerkin/test_phase_change_regions.py`. Linux, one thread. The Haswell and
SkylakeX kernels give the same verdicts and, except R1, the same digits.

**Reference for R2.** Two semi-infinite media are put in contact at x = 0.
- The hot inert substrate has k_w 4, c_w 2 and T_w 300 K. The solid PCM has k_s 2, c_s 1.5, k_l 1, c_l 1, L 10 and
  T_m 273.15 K, and starts at T_i 263.15 K.
- The similarity solution has an erfc profile in the substrate, an erf profile in the liquid and an erfc profile in
  the solid. The contact temperature T_c is constant, and the front is 2λ√(α_l t).
- T_c and λ come from flux continuity at x = 0 and the Stefan condition, solved in the test from the closed form
  (T_c = 287.47 K, λ = 0.3752).
- Each half is 6 m long, at least 8√(α t) for every α. The shared node starts at T_c, and the comparison is at
  0.25 s.

| Gate | Case | Threshold | Measured | |
|---|---|---|---|---|
| R1 | one region against the one-material solve: the P1, P2 and P4 cases | ≤ 1e-12 relative | at most 1.9e-13 (P1, heat flux; SkylakeX 1.3e-13) | met |
| R2 | contact melting, 400 cells per half, 800 steps | front e_s ≤ 1e-2; T_c within 1e-2 of T_w − T_m; L2 ≤ 5e-3, max ≤ 2e-2 of T_w − T_i | e_s 2.6e-3, T_c 1.2e-3, L2 3.3e-4, max 1.4e-3 | met |
| R2, reported | 100 and 200 cells | – | e_s 2.1e-2 and 4.0e-4; T_c 5.4e-3 and 2.4e-3; L2 1.6e-3 and 6.1e-4; max 1.4e-2 and 4.4e-3. Pairwise orders to 400 cells: e_s 5.69, −2.70 (not monotone, as in P2); T_c 1.16, 1.01; L2 1.43, 0.90; max 1.71, 1.61 | – |
| R2, reported | one shared node's law written out by hand; a node between two regions with different T_m | inverse and fractions exact | met | – |
| R3 | each step: the heat entering the substrate and the PCM sums to zero (100 cells, 200 steps) | ≤ 1e-12 of the step's largest region rate | first, from differences of the regions' stored-heat totals: 2.09e-12, **registered, not met** in that form; post hoc, from each region's per-node storage: 7.1e-14 | see below |
| R4 | two inert layers with three-point k(T) tables between fixed walls, steady | nodal max ≤ 1e-4 of the wall difference at n = 200; orders ≥ 1.8 at n = 50, 100, 200 | 2.9e-10 at every n; orders −8.8e-5 and 8.1e-5 | magnitude met; orders **registered, not met** |
| R5 | two inert regions, consistent mass, against `solve_transient_heat` with the same region tables | ≤ 1e-10 | 6.9e-15, one correction per step | met |
| R6 | refusals | raised by name | as listed in the test | met |

- **R3.** The registered gate was first computed from differences of the regions' stored-heat totals. Those totals
  are about 1e4 times a step's change, and every node's region enthalpy was rebuilt from T, so the comparison sat
  at rounding (2.09e-12). Two changes followed, both post hoc. A node inside one region now keeps its own enthalpy,
  which brings the totals form to 5.4e-13. The rate is now taken per node, Σ_i w_i^r (H_r,i − H_r,i^old)/dt, the
  region's own storage term, which gives 7.1e-14 (and 7.3e-14 at 400 cells).
- **R4.** In 1D, P1 with each region's Kirchhoff function is nodally exact for layered steady conduction, so no
  order can be measured. The 2.9e-10 that remains is the one finite step of 1e8 s used to reach steady state.
  - As first written, the run took two such steps. The second began at the converged state (normalized residual
    4.8e-13) and failed the heat balance check (5.3e-9 against 1e-10). That is the stopping-test weakness of
    [the Newton failures](#the-conduction-sum-and-the-newton-failures): a residual below 1e-12 of the scale can
    still sum to more than 1e-10 of a near-steady step's rates.
  - The run was changed to one step afterwards (post hoc). The gate was not.

## Limitations

- Near an isothermal front a step can need hundreds or thousands of Newton iterations: the line search takes short
  steps and the residual falls slowly. The iterations grow with the mesh (up to 5.3 per free node measured). A step
  that reaches the cap of 1000 plus 8 per free node raises.
- Planar 2D only (1D through a strip); no axisymmetric or 3D solve. No time-dependent flux, convection or
  source, radiation, or JAX/PyTorch inputs. One heat source density for all regions.
- Regions share temperatures at their nodes: no contact resistance and no jump in T at an interface. No density
  change, flow in the melt, supercooling or nucleation.
- The initial state comes from temperatures. A node exactly at an isothermal melting temperature starts
  solid; a partly melted isothermal initial state cannot be given.
- The consistent-mass option oscillates at sharp fronts.
- Time steps are the requested ones; there is no adaptive stepping. Factorizations are recomputed at
  every Newton iteration (no performance claim).
- The scikit-fem comparison was written by the same author as the engine and checks the discrete
  solution, not the physics.
