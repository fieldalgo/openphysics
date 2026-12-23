# 2D variably saturated flow (Richards equation)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/richards.md)

`galerkin.richards` solves water flow through a variably saturated soil in 2D, per metre of depth, in SI units:

```text
dW(h)/dt + div q = 0,      q = -K(h) (grad h - g_hat),      W(h) = theta(h) + S_s max(h, 0)
```

`h` is the pressure head (m, negative where the soil is unsaturated), `theta` the volumetric water content, `K` the
hydraulic conductivity, `g_hat` the unit gravity direction and `S_s` an optional specific storage that acts only
where `h > 0`. The head lives on P1 triangles. For fully saturated flow with a pressure in Pa, see
[`galerkin.porous_flow`](porous_flow.md); in the saturated limit the two solve the same discrete equations (SAT1,
SAT2 below).

```python
from galerkin.richards import (ExponentialGardner, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)
```

## Soils

| Class | Law (`h < 0`; saturated for `h >= 0`) |
|---|---|
| `VanGenuchtenMualem(residual_water_content, saturated_water_content, van_genuchten_alpha, van_genuchten_exponent, saturated_hydraulic_conductivity, pore_connectivity=0.5)` | `Se = [1 + (alpha |h|)^n]^(-m)`, `m = 1 - 1/n`; `theta = theta_r + (theta_s - theta_r) Se`; `K = Ks Se^l [1 - (1 - Se^(1/m))^m]^2` (van Genuchten 1980, Mualem 1976) |
| `ExponentialGardner(residual_water_content, saturated_water_content, gardner_alpha, saturated_hydraulic_conductivity)` | `K = Ks e^(alpha h)`, `theta = theta_r + (theta_s - theta_r) e^(alpha h)`: theta linear in K, the form of Srivastava and Yeh (1991) and Tracy (2006) |

All arguments are keyword-only. They need `0 <= theta_r < theta_s <= 1`, `alpha > 0`, `Ks > 0` (m/s), `n > 1` and a
finite `l`. Each class has `water_content(pressure_head=...)`, `conductivity(pressure_head=...)` and
`capacity(pressure_head=...)` (`C = d theta/dh`, 1/m).

## Inputs

| Argument | Meaning |
|---|---|
| `soil` | One soil, or `{region name: soil}` matching `mesh.region_names` exactly. A node on a soil interface stores each side's water with that side's law. |
| `gravity_direction` | Required: a `(2,)` unit vector (to 1e-12), for example `(0, -1)` when y is up, or `(0, 0)` for no gravity. |
| `time` | `solve_richards` only: increasing instants in s (at least two). Each interval is one backward-Euler step. |
| `initial_pressure_head` | m: a scalar, `(N,)` at the nodes, or a callback `(points)`. For `solve_steady_richards` it is the guess (default: the mean prescribed head, 0 without one). |
| `prescribed_pressure_head` | `{tag of mesh.boundary_edges: m or callback (points[, t])}`, held at the tag's nodes at the end of every step. |
| `inward_volumetric_flux` | `{tag: m/s or callback (points, outward_normals[, t])}`, positive into the body. It is applied whatever `h` becomes: ponding is not modelled. `max_flux_tag_head` reports the largest head on each such tag. |
| `free_drainage` | Tags with `grad h . n = 0`: the outward flux is `K(h) g_hat . n`, integrated with the nodal `K`. A tag with an edge facing against gravity is refused. |
| `seepage_face` | Tags whose nodes are held at `h = 0` while they seep and carry no flow otherwise (the rule below). A node that is also on a prescribed-head tag keeps the prescribed head. |
| `specific_storage` | `S_s` in 1/m, `>= 0`, scalar or region table; `None` is 0. |
| `mass` | `"lumped"` (row sums, the default) or `"consistent"` (not monotone; for the saturated equality with `porous_flow`). |
| `nonlinear_solver` | `"picard"` (modified Picard, the default) or `"newton"` (the exact Jacobian of the same residual, with backtracking). The steady solver always uses Newton. |
| `head_tolerance`, `residual_tolerance` | The stopping rule (below); `None` is 1e-8 m, and the default residual tolerance is 1e-10. |
| `iteration_limit`, `step_halvings`, `seepage_passes` | 100, 8 and 20 by default: a step that does not converge, or whose seepage faces do not settle, is solved again as two half steps, recursively, at most `step_halvings` times; then the solve is refused with the time and the last residual. |
| `continuation_steps` | Steady only, 4 by default: equal fractions of the fluxes and of `(h_data - h_guess)`, each solved by Newton from the last. |

A tag takes one kind of condition. Untagged exterior edges carry no flow. Shared corners follow the
[`porous_flow`](porous_flow.md) rule: two prescribed values at a node must agree, and a row's residual is shared
equally among the tags that prescribe it.

## Results

`RichardsResult` (index 0 is the initial state; arrays are read-only):

| Field | Meaning |
|---|---|
| `time`, `pressure_head` | `(S+1,)` s; `(S+1, N)` m |
| `water_content`, `saturation` | `(S+1, N)`: `theta` and `theta/theta_s`; at an interface node, the area-weighted mean over its soils |
| `darcy_flux` | `(S+1, M, 2)` m/s at each triangle's centroid, `-K_e (grad h - g_hat)` |
| `outward_flow_rate_per_depth` | `{tag: (S+1,)}` m²/s. A prescribed-head or active seepage row gives minus its residual; flux and drainage tags give their integrals. A halved interval gives the dt-weighted mean of its substeps. |
| `cumulative_inflow_per_depth` | `{tag: (S+1,)}` m², the sum of `dt × (−rate)` |
| `stored_water_per_depth` | `(S+1,)` m², `sum_i m_i W_i(h_i)` |
| `mass_balance_residual` | `(ΔW − dt × net inflow)` of each step over the largest `|ΔW| + dt × sum of |tag rates|` of the run |
| `mass_balance_step_residual` | the same over the step's own sum; reported only |
| `iterations`, `substeps`, `seepage_passes` | `(S+1,)` int, per interval; reported, never gated |
| `seepage_active`, `seepage_nodes` | `{tag: (S+1, n)}` bool at `{tag: (n,)}` nodes |
| `max_flux_tag_head` | `{tag: (S+1,)}` m |

`SteadyRichardsResult` has the same fields without the time axis, plus `balance_residual` (the sum of the tag
rates over the sum of their absolute values) and the total Newton `iterations`.

## Refusals

Text, units strings and non-NumPy values are refused (`TypeError`). `ValueError` is raised for: a mesh that is not
a `galerkin.mesh.Mesh`; region tables that do not match; soil parameters out of range (a soil of another type is a
`TypeError`); a gravity direction that is not unit or zero; unknown tags, a tag under two kinds, shared corners with
different heads and a free-drainage tag facing up; `element_order` other than 1 and any `time_integration`; an unknown
`mass` or `nonlinear_solver`; a time grid that is not increasing or has fewer than two instants; a non-finite initial
head; a steady solve with no prescribed-head, seepage or free-drainage tag; a transient solve that starts saturated
with `S_s = 0` and no head or seepage data.

A solve that does not converge raises `galerkin.richards.RichardsConvergenceError`, a subclass of `ValueError`, so
code that catches the refusals above still catches it: a transient step that still fails after `step_halvings`
halvings (`solve_richards: the step to t = … s failed after … halvings: …`, with the time and the last reason), and a
steady continuation step with no converged solution (`solve_steady_richards: no converged solution at continuation
step … of …: …`). Every other refusal is a plain `ValueError`.

## Numerics

- **Mixed form, backward Euler** (Celia, Bouloutas and Zarba 1990):
  `m_i (W_i(h^{n+1}) − W_i(h^n))/dt + sum_e K_e int grad w_i . (grad h^{n+1} − g_hat) − boundary terms = 0`.
  Summing the rows gives the stored-water change equal to the net boundary inflow, to the nonlinear residual.
- **Lumped storage.** `m_i W_i` is the sum over the triangles at node `i` of `area/3` times that triangle's own
  soil at `h_i`. Consistent mass oscillates at sharp dry fronts (fault injection I4 below).
- **Conductivity.** `K_e` is the mean of the element's three nodal `K`, with the element's soil. Arithmetic means
  advance a dry front too fast on coarse grids (Szymkiewicz 2009).
- **Modified Picard.** `K` lagged at the iterate, the storage linearized with `C = dW/dh`, the full mixed residual.
  The free-drainage term carries its derivative in both solvers.
- **Stopping rule.** Both must hold: the largest head update is at most `head_tolerance`, and `dt × sum |R_i|` over
  the free rows is at most `residual_tolerance × max(|ΔW| + dt × sum over tags of |tag rate|, 64 eps × stored
  water)`: the scale of the mass balance, so `mass_balance_residual` is at most about `residual_tolerance`.
- **Seepage switching**, iterated within each step: a node active at the end of a step stays active (initially:
  `h >= 0`); after every iterate an inactive node with `h > 10 × head_tolerance` becomes active at `h = 0`; after
  convergence an active node whose outflow is below `−10 × residual_tolerance` times the step's rate scale becomes
  inactive and the step is solved again from there. The rule is node by node (Scudeler et al. 2017 discuss the
  alternatives); the exit point depends on the mesh.

## Validation

`tests/galerkin/test_richards.py` (default, 43 s on one thread) and `tests/galerkin/test_richards_convergence.py`
(`slow`, 157 s). The gates were registered before any engine code, with one amendment (strips one element across
and `dz` wide; the stopping rule on the mass-balance scale; seepage tolerances; LAY-W, M2 and VG2D). The
references are in `tests/galerkin/richards_references.py`, checked on their own in
`tests/galerkin/test_richards_references.py`. Strips are columns one element across with no-flow sides; `g_hat =
(0, −1)`; errors are nodal heads unless stated.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| VG | `theta`, `K`, `C` of the Celia soil at 4 heads and Gardner at 3, against the closed forms; `C` against central differences | 1e-12 relative; `C` 1e-7 | met; theta(−0.75 m) = 0.2003657839 | met |
| FD | free drainage, Gardner, 2 m strip, inflow 0.5 Ks, steady, nz = 10, 40 | `h = ln 0.5` ≤ 1e-10 m; outflow = inflow ≤ 1e-12 | 2.8e-14 m; 2.2e-14 | met |
| FDT | the same from h = −2 m, dt = 0.05 units, to 60 units (nz = 40) | ≤ 1e-6 m; outflow/inflow − 1 ≤ 1e-6 | 2.4e-14 m; 1.7e-14 | met |
| LAY | two Gardner layers, steady, nz = 20, 40, 80 | max ≤ 1e-4 m at 80; order (40 → 80) ≥ 1.9 | 4.72e-5 m; 1.98 | met |
| LAY-W | LAY at nz = 80: stored water against `width × ∫ theta(h_exact) dz` | ≤ 1e-4 relative | 3.7e-5 | met |
| SY | Srivastava–Yeh type column, nz = 25, 50, dt = (25/nz)²/100 units, T = 0.25, 1, 4 | nz = 50: 1.5e-2, 6e-3, 1.5e-3 m; order ≥ 1.8 | 1.07e-2, 4.49e-3, 1.15e-3 m; 2.14, 1.97, 2.00 | met |
| SYs | SY at nz = 100 (slow) | 3.5e-3, 1.5e-3, 4e-4 m; order (50 → 100) ≥ 1.85 | 2.59e-3, 1.12e-3, 2.86e-4 m; 2.05, 2.00, 2.01 | met |
| SYt | nz = 200, dt = 1/40, 1/80, 1/160 units | order ≥ 0.85 per pair and T | 0.91 to 1.01 | met |
| ROT | SY at nz = 25 with the mesh and `g_hat` turned by 30° | ≤ 1e-9 of the head span; rates 1e-9 | 3.3e-15; 2.1e-14 | met |
| TR1 | Tracy (2006) steady, h_r = −2 m, n = 16, 32, 64 | L2 ≤ 2e-4 m at 64; L2 and max orders ≥ 1.9 | 1.40e-4 m; 1.99, 1.98 | met |
| TR2 | Tracy steady, h_r = −10 m | L2(K/Ks) ≤ 4e-3, order ≥ 1.2; L2(h) ≤ 8e-2 m | 3.10e-3, 1.42; 5.8e-2 m | met |
| TR3 | Tracy transient, n = 32, dt = tau/400, at 0.2 tau and tau | L2 ≤ 3.5e-3 and 1.6e-3 m | 2.47e-3, 1.13e-3 m | met |
| TR3s | n = 64, dt = tau/1600 (slow) | ≤ 1.2e-3 and 6e-4 m | 6.40e-4, 2.81e-4 m | met |
| TR4 | n = 32, dt = tau/100, /200, /400; successive differences at tau (slow, moved for the time budget) | order ≥ 0.9 | 0.99 | met |
| C1 | Celia, cumulative inflow over stored-water change at 1 day | ≤ 1e-8 | 1.7e-12 | met |
| C2 | front, infiltration and profile against the stored profile | front ≤ 0.3 cm; infiltration within 1 % of 4.1080 cm; profile ≤ 2 % | 50.335 against 50.382 cm; 4.0940 cm (−0.34 %); 0.25 % | met |
| MON | the Celia run, every node and step | within [−10, −0.75] m to 1e-9 m | min −10 − 7e-15 m | met |
| N1 | the Celia run with Newton, both without substeps | ≤ 1e-6 m | 2.7e-9 m | met |
| M1, M2 | every transient run (16) | ≤ 1e-9 | M1 ≤ 7.5e-12, M2 ≤ 2.5e-12 | met |
| SAT1 | saturated steady box against `solve_darcy` | 1e-10 of the span; rates 1e-10 | 8.9e-16; 1.2e-15 | met |
| SAT2 | saturated transient, consistent mass, against `solve_transient_darcy` (BE) | 1e-10; rates 1e-10 | 1.5e-13; 4.3e-13 | met |
| SP1 | lysimeter with a seepage base, nz = 100, to 80 units | complementarity; outflow/inflow − 1 ≤ 1e-6; h ≤ 4e-4 m from the exact steady state | held (first active at 8.88 units); 8.1e-11; 1.98e-4 m | met |
| SP2 | rectangular dam, 80 × 48, alpha = 5, 10, 20 1/m | complementarity and state; Kirchhoff identity ≤ 5e-4; `Q > Q_D`, excess falling | held; 9.8e-5, 1.05e-4, 1.45e-4; excess 4.9e-7, 3.0e-7, 1.7e-7 m²/s | met |
| SP2s | the identity on 40 × 24, 80 × 48, 160 × 96 (slow) | order ≥ 1 (last pair) | 1.91, 1.85, 1.90 | met |
| G1 | SY nz = 25 and C1, twice in process and in a fresh process | bit-identical | identical | met |
| G2 | the refusals above | named errors | all | met |
| VG2D | 2D Celia-soil box with a flux patch and free drainage, Newton against Picard, both without substeps | ≤ 1e-6 m | Picard needed 4 substeps; 0.095 m | **registered, not met** |

The Celia case (1.00 m column, initial and bottom head −10 m, top −0.75 m, one day, nz = 200, dt = 600 s) is
restated by later sources; its column length and end time are not confirmed against the paper. Its reference,
`tests/galerkin/reference_values/richards/celia1990_vg_1d.json`, is the same scheme in 1D at nz = 800 and dt = 10 s
with a self-convergence ladder, written by the generator beside it: code-to-code evidence by the same author, not a
published value. A comparison with Celia's figure is not registered.

### VG2D

VG2D is **registered, not met.** On its first step (dt = 300 s, a flux of 0.1 Ks into soil at −2 m) modified
Picard alternates between two states, with the patch nodes near +8 m and near −2 m, and does not converge in any
number of iterations; the step is halved into 4 substeps, so the two runs no longer solve the same discrete
equations, and their heads differ by up to 0.095 m. Newton converges in 5 to 8 iterations per step without substeps.
The test prints the verdict and asserts only Newton's substeps; both runs keep M1 and M2 (≤ 1.8e-14). Next action:
not registered; the Picard default stays, and Newton is the option for strong flux into dry soil.

### Fault injections

Each fault was applied in a scratch copy and the gate it targets was run.

| Id | Fault | Gate | Result |
|---|---|---|---|
| I1 | head form `C(h)(h^{n+1} − h^n)` | M1 ≥ 1e6×; C1 ≥ 1e6× | M1 0.74 (7e8×); C1 0.27 (3e7×) |
| I2 | Mualem square → 1 | C2 front ≥ 10×; VG | front 80.75 cm (101×); K off by 2.2e3 |
| I3 | gravity sign reversed | SY ≥ 10×; FD; C2 | SY 35×; FD 3.1 m; front 28.61 cm (73×) |
| I4 | consistent mass in the Celia run | MON ≥ 1e6× | undershoot 0.216 m (2e8×) |
| I5 | seepage held at h = 0 | SP1 (b) ≥ 1e6×; SP2 (d) | first step takes in 14.2 times the top flux, inflow on 198 steps (5e8×); SP2: 24 active nodes take water in |
| I6 | seepage face always no flow | SP1 (c); SP2 (d) | SP1 refused once the column saturates (no outflow, a singular step); SP2: 6 inactive nodes above 1e-7 m (up to 0.047 m) |
| I7 | one Picard iteration per step | M1 ≥ 1e3× | M1 0.93 (9e8×) |
| I8 | Gardner `theta` with `e^(alpha h/2)` | TR3 ≥ 10× | 21× |
| I9 | `gamma_2` without `lambda_k²` as the TR3 reference | TR3 ≥ 10× | that series has no real head at 480 of 1089 nodes at 0.2 tau, so TR3 has no finite value; in K/Ks its L2 gap is 17.6 against 5.5e-4 |
| I10 | element `K` from one corner node | LAY ≥ 10× and order | 3.41e-3 m (34×); order 1.01 |
| I11 | one soil per interface node | LAY-W ≥ 10× | 4.0e-3 (40×) |

### Departures from the registered text

- The soil classes take keyword-only registry names (`van_genuchten_alpha`, `van_genuchten_exponent`,
  `gardner_alpha`, `saturated_hydraulic_conductivity`) and their functions a keyword `pressure_head`; the flux
  argument is `inward_volumetric_flux`. The units convention of the public API needs registry names, keyword-only.
- `specific_storage` and `head_tolerance` default to `None` (0 and 1e-8 m): a dimensional default is refused by the
  same convention.
- A steady solve with a free-drainage tag and no head or seepage tag is accepted: free drainage fixes the level
  through `K(h)`, and FD needs it.

## Limits

- 2D planar, isotropic scalar `K`, no hysteresis and no air entry. For `n < 2`, `dK/dh` is unbounded as `h → 0−`
  (Ippisch et al. 2006); Newton may then need the Picard default.
- Elastic storage only where `h > 0`.
- Arithmetic-mean element `K`: dry fronts on coarse grids run fast.
- Monotonicity holds on non-obtuse meshes in the tested regime; where `alpha h_e` is large the gravity term can
  break it, and that is not tested.
- Ponding is not modelled: flux tags force the given flux.
- The seepage rule is node by node and the exit point is mesh dependent (SP2s).
- Backward Euler only, first order in time (SYt, TR4). Modified Picard can fail to converge for a strong flux into
  dry soil (VG2D); the step is then halved.
- The Celia comparison is code-to-code (C2).
